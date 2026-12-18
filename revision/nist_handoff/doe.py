#!/usr/bin/env python3
"""Clustering-only DOE: no compound identifiers or local validation assumed."""
import argparse
from collections import Counter
import csv
import itertools
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time

from run import (TUNABLE, check_binary, cli_args, digest, exclusion_reason, grid_configurations,
                 normalize_config, records, require, write_json)


# The runner writes only nonzero signed charges, so --drop-unknown-charge is a
# guard. Approximate-search and streaming thresholds stay at the CLI defaults
# (30,000 and 200,000) unless a design tunes approx_threshold.
FIXED = ['--preset', 'metabolomics', '--drop-unknown-charge', '--filter-stats',
         '--low-mem-threshold', '200000']
FACTORS = {
    'epsilon': [.2, .8],
    'fragment_tolerance': ['0.02da', '0.05da'],
    'precursor_tolerance': ['10ppm', '20ppm'],
    'transform': ['none', 'sqrt'],
    'top_n_peaks': [50, 150],
    'min_peaks': [3, 5],
    'min_mz_range': [50, 100],
    'min_relative_intensity': [0, .01],
}
# Linking options added after the archived manuscript CLI. Each overlap setting
# pairs a threshold with the measure it is meant for; rep_min_cosine None = off.
FEATURES = {
    'epsilon': [.3, .5, .7],
    'hash_size': [800],
    'linkage': ['single', 'complete'],
    'neighbor_overlap': [(0, 'jaccard'), (.3, 'jaccard'), (1, 'smaller')],
    'min_shared_peaks': [0, 3],
    'rep_min_cosine': [None, .7],
}
BASELINE = dict(epsilon=.5, hash_size=800)
TUNABLE_NAMES = tuple(TUNABLE)
DESIGNS = ('pilot', 'epsilon-hash', 'factorial', 'features', 'custom')


def features():
    cells = []
    for levels in itertools.product(*FEATURES.values()):
        c = dict(zip(FEATURES, levels))
        c['min_neighbor_overlap'], c['overlap_measure'] = c.pop('neighbor_overlap')
        cells.append(normalize_config(c))
    return cells


def custom(spec):
    """{"grid": {parameter: [levels]}} and/or {"cells": [{parameter: value}]}."""
    require(isinstance(spec, dict) and set(spec) <= {'grid', 'cells', 'description'} and ('grid' in spec or 'cells' in spec),
            'Design file needs "grid" and/or "cells" (optional "description")')
    cells = grid_configurations(spec['grid']) if 'grid' in spec else []
    for c in spec.get('cells', []):
        c = normalize_config(c)
        if c not in cells:
            cells.append(c)
    return cells


def design(name, spec=None):
    require(name in DESIGNS, f'Unknown design {name}')
    require((name == 'custom') == (spec is not None), '--design-file is required for, and only used by, the custom design')
    if name == 'pilot':
        cells = [dict(epsilon=e, hash_size=800) for e in [.3, .5, .7]]
    elif name == 'epsilon-hash':
        cells = [dict(epsilon=e, hash_size=h) for e, h in itertools.product([.1,.2,.3,.4,.5,.6,.7,.8], [400,800,1600])]
    elif name == 'factorial':
        cells = [dict(zip(FACTORS, levels), hash_size=800) for levels in itertools.product(*FACTORS.values())]
    elif name == 'features':
        cells = features()
    else:
        cells = custom(spec)
    cells = [normalize_config(c) for c in cells]
    # The original preset is always run so every design has the same reference.
    if BASELINE not in cells:
        cells.append(dict(BASELINE))
    require(len({json.dumps(c, sort_keys=True) for c in cells}) == len(cells), 'Duplicate cells')
    collisions = {f for c in cells for f in cli_args(c) if f.startswith('--')} & set(FIXED)
    require(not collisions, f'Design sets fixed arguments {sorted(collisions)}')
    factors = {'factorial': FACTORS, 'features': {k: [list(v) if isinstance(v, tuple) else v for v in vs] for k, vs in FEATURES.items()},
               'custom': spec}.get(name, {})
    return dict(version='nist-clustering-doe-v2', name=name, fixed_cli_args=FIXED,
                factors=factors, baseline=BASELINE,
                cells=[dict(cell=f'cell_{i:03}', parameters=c) for i, c in enumerate(cells)])


def ion_metadata(meta, ms2_only, default_charge):
    if (meta.get('spectrumid', '').startswith('NIST')
            and meta.get('charge', '').strip() in ('0', '1')
            and meta.get('adduct', '').startswith(('M', '2M', '3M', 'Cat'))):
        # This export uses unsigned CHARGE=1 for both polarities and 0 for
        # multiply charged ions. Abort rather than silently misroute/exclude it.
        raise RuntimeError('Raw NIST20 export requires conversion with the supplied nist_mgf.py to-mgf command first; see NIST20.md. Do not use a default charge.')
    level = meta.get('mslevel', meta.get('spectrumtype', '')).upper().replace(' ', '')
    require(level in ('2', 'MS2', 'MS/MS') or (not level and ms2_only), 'not_explicit_ms2')
    value = meta.get('precursormz', meta.get('pepmass', ''))
    require(value and ',' not in value, 'missing_or_invalid_precursor')
    mz = float(value.split()[0])
    require(math.isfinite(mz) and mz > 0, 'missing_or_invalid_precursor')
    charge = meta.get('charge', meta.get('precursorcharge', '')).strip()
    adduct = re.sub(r'\s+', '', meta.get('precursortype', meta.get('adduct', meta.get('iontype', ''))))
    match = re.fullmatch(r'\[[^\]]+\](\d*)([+-])', adduct)
    ion_charge = int(match[1] or 1)*(1 if match[2] == '+' else -1) if match else None
    source = 'charge_header'
    if charge:
        charge = int(charge[:-1])*(1 if charge[-1] == '+' else -1) if charge[-1] in '+-' else int(charge)
        require(ion_charge is None or charge == ion_charge, 'charge_adduct_conflict')
    elif ion_charge is not None:
        charge, source = ion_charge, 'adduct'
    else:
        charge, source = default_charge, 'explicit_user_default'
    require(charge is not None and 0 < abs(charge) < 128, 'missing_or_invalid_charge')
    return mz, charge, source


def prepare(a):
    work = a.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    plan = design(a.design, json.loads(a.design_file.read_text()) if a.design_file else None)
    write_json(work/'design.json', plan)
    counts, exclusions, charge_sources = Counter(), Counter(), Counter()
    handles = {p: (work/f'library_{p}.mgf').open('w') for p in ('positive', 'negative')}
    try:
        with (work/'private_record_mapping.csv').open('w', newline='') as mapping:
            writer = csv.writer(mapping)
            writer.writerow(['identifier', 'source_record_index', 'source_title', 'source_id'])
            for index, (meta, peaks) in enumerate(records(a.input), 1):
                counts['source_records'] += 1
                try:
                    mz, charge, charge_source = ion_metadata(meta, a.ms2_only_export, a.default_charge)
                    require(any(v > 0 for _, v in peaks), 'no_positive_peaks')
                except (ValueError, TypeError) as e:
                    exclusions[exclusion_reason(e)] += 1
                    continue
                polarity = 'positive' if charge > 0 else 'negative'
                charge_sources[charge_source] += 1
                counts[polarity] += 1
                stem = f'library_{polarity}'
                writer.writerow([f'mzspec:USI000000:{stem}:scan:{index}', index,
                                 meta.get('title', meta.get('name', '')),
                                 meta.get('nistno', meta.get('db', meta.get('spectrumid', '')))])
                f = handles[polarity]
                f.write(f'BEGIN IONS\nTITLE=record_{index}\nSCANS={index}\nPEPMASS={mz:.17g}\nCHARGE={abs(charge)}{"+" if charge > 0 else "-"}\n')
                for mass, intensity in peaks:
                    f.write(f'{mass:.17g} {intensity:.17g}\n')
                f.write('END IONS\n\n')
    finally:
        for f in handles.values():
            f.close()
    require(counts['positive']+counts['negative'] > 0, 'No eligible records; inspect metadata/export settings')
    write_json(work/'manifest.json', dict(source_path=str(a.input.resolve()), source_sha256=digest(a.input),
               release=a.release, role='development_only_no_independence_claim', counts=dict(counts),
               exclusions=dict(exclusions), charge_sources=dict(charge_sources),
               ms2_only_export_declared=a.ms2_only_export, explicit_default_charge=a.default_charge,
               design_sha256=digest(work/'design.json'),
               runner_sha256={p: digest(Path(__file__).with_name(p)) for p in ('run.py', 'doe.py')},
               prepared_sha256={p.name: digest(p) for p in work.glob('*.mgf')},
               mapping_sha256=digest(work/'private_record_mapping.csv'),
               identities='not required; validation delegated to collaborators',
               duplicate_policy='Records retained. Compound/duplicate/source grouping must be audited by validators.'))
    # A reviewable configuration table is available before running any cells.
    with (work/'design.csv').open('w', newline='') as f:
        columns = ['cell'] + sorted({k for cell in plan['cells'] for k in cell['parameters']}) + ['cli_args']
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        for cell in plan['cells']:
            writer.writerow(dict(cell=cell['cell'], **cell['parameters'], cli_args=' '.join(plan['fixed_cli_args'] + cli_args(cell['parameters']))))
    print(json.dumps(dict(design=a.design, cells=len(plan['cells']), counts=counts, exclusions=exclusions, charge_sources=charge_sources), indent=2))


def assignment_counts(path, expected_stem, allowed):
    sizes, seen = Counter(), set()
    with path.open(newline='') as f:
        for r in csv.DictReader(line for line in f if not line.startswith('#')):
            identifier = r['identifier']
            require(identifier.startswith(f'mzspec:USI000000:{expected_stem}:scan:') and identifier in allowed, 'Unknown assignment ID')
            require(identifier not in seen, 'Duplicate assignment ID')
            seen.add(identifier)
            c = int(r['cluster'])
            if c >= 0:
                sizes[c] += 1
    multi = [n for n in sizes.values() if n >= 2]
    return dict(clustered_spectra=sum(multi), clusters=len(multi), largest_cluster=max(multi, default=0))


def execute(a):
    work, binary = a.work.resolve(), a.binary.resolve()
    m = json.loads((work/'manifest.json').read_text())
    require(digest(work/'design.json') == m['design_sha256'], 'Frozen design changed')
    for name, expected in m['runner_sha256'].items():
        require(digest(Path(__file__).with_name(name)) == expected, 'Runner changed')
    for name, expected in m['prepared_sha256'].items():
        require(digest(work/name) == expected, 'Prepared spectra changed')
    require(digest(work/'private_record_mapping.csv') == m['mapping_sha256'], 'Record mapping changed')
    require(a.threads > 0, 'threads must be positive')
    plan = json.loads((work/'design.json').read_text())
    selected = [cell for cell in plan['cells'] if a.cell is None or cell['cell'] == a.cell]
    require(selected, 'Unknown cell ID')
    version = check_binary(binary, plan['fixed_cli_args'], [c['parameters'] for c in selected])
    environment = dict(binary_sha256=digest(binary), binary_version=version, manifest_sha256=digest(work/'manifest.json'), threads=a.threads)
    runroot = work/'runs'
    runroot.mkdir(exist_ok=True)
    # Cell-level directories permit scheduler arrays; each cell has its own
    # immutable environment and completion marker. Never run the same cell twice
    # concurrently. No shared mutable summary is written during clustering.
    allowed = {'positive': set(), 'negative': set()}
    with (work/'private_record_mapping.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            polarity = 'positive' if ':library_positive:' in row['identifier'] else 'negative'
            allowed[polarity].add(row['identifier'])
    for cell in selected:
        destination = runroot/cell['cell']
        if destination.exists():
            require(a.resume, f'{cell["cell"]} exists; use --resume after an interruption')
            require(json.loads((destination/'environment.json').read_text()) == environment, 'Resume environment changed')
            result_path = destination/'result.json'
            if (destination/'result.sha256').exists():
                require(digest(result_path) == (destination/'result.sha256').read_text().strip(), 'Cached result changed')
                result = json.loads(result_path.read_text())
                require(result['parameters'] == cell['parameters'], 'Cached parameters changed')
                for run in result['runs']:
                    require(digest(destination/(run['polarity']+'_clusters.csv')) == run['assignments_sha256'], 'Cached assignments changed')
                print(f'Reusing verified {cell["cell"]}', flush=True)
                continue
            destination.rename(destination.with_name(destination.name+f'.incomplete-{time.time_ns()}'))
        destination.mkdir()
        write_json(destination/'environment.json', environment)
        rows = []
        for polarity in ('positive', 'negative'):
            if not m['counts'].get(polarity):
                continue
            spill = destination/(polarity+'_spill')
            spill.mkdir()
            output = destination/(polarity+'_clusters.csv')
            args = cli_args(cell['parameters'])
            cmd = [str(binary), *plan['fixed_cli_args'], *args, '--spill-dir', str(spill), str(work/f'library_{polarity}.mgf'), '-o', str(output)]
            env = dict(os.environ, RAYON_NUM_THREADS=str(a.threads), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', TMPDIR=str(destination))
            print(f'{cell["cell"]} {polarity}: {cell["parameters"]}', flush=True)
            start = time.monotonic()
            with (destination/(polarity+'.log')).open('w') as log:
                subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
            result = assignment_counts(output, f'library_{polarity}', allowed[polarity])
            rows.append(dict(polarity=polarity, **result, eligible_input_spectra=m['counts'][polarity],
                             clustering_rate=result['clustered_spectra']/m['counts'][polarity],
                             wall_seconds=time.monotonic()-start, command=cmd, assignments_sha256=digest(output)))
        result_path = destination/'result.json'
        write_json(result_path, dict(**cell, runs=rows, environment=environment))
        (destination/'result.sha256').write_text(digest(result_path)+'\n')


def collect(a):
    work = a.work.resolve()
    m = json.loads((work/'manifest.json').read_text())
    require(digest(work/'design.json') == m['design_sha256'], 'Frozen design changed')
    plan = json.loads((work/'design.json').read_text())
    results, missing, envs = [], [], set()
    for cell in plan['cells']:
        path = work/'runs'/cell['cell']/'result.json'
        checksum = path.with_suffix('.sha256')
        if not checksum.exists():
            missing.append(cell['cell'])
            continue
        require(digest(path) == checksum.read_text().strip(), 'Cell result changed')
        r = json.loads(path.read_text())
        require(r['parameters'] == cell['parameters'] and r['environment']['manifest_sha256'] == digest(work/'manifest.json'), 'Cell provenance mismatch')
        envs.add(json.dumps(r['environment'], sort_keys=True))
        for row in r['runs']:
            require(digest(path.parent/(row['polarity']+'_clusters.csv')) == row['assignments_sha256'], 'Assignments changed')
            results.append(dict(cell=r['cell'], parameters=r['parameters'], **{k:v for k,v in row.items() if k != 'command'}))
    require(len(envs) <= 1, 'Cells used different binaries or thread budgets')
    shareable = work/'shareable'
    shareable.mkdir(exist_ok=True)
    write_json(shareable/'clustering_summary.json', dict(status='complete' if not missing else 'partial', release=m['release'],
               role=m['role'], design_sha256=m['design_sha256'], source_sha256=m['source_sha256'],
               prepared_sha256=m['prepared_sha256'], runner_sha256=m['runner_sha256'],
               environment=json.loads(next(iter(envs))) if envs else None,
               counts=m['counts'], exclusions=m['exclusions'], charge_sources=m['charge_sources'],
               missing_cells=missing, results=results, validation='NOT PERFORMED by this runner'))
    write_json(shareable/'design.json', plan)
    template = shareable/'validation_template.csv'
    # Do not overwrite collaborator-entered validation when recollecting.
    if not template.exists():
        fields = ['cell', 'polarity', 'label_definition', 'labelled_input', 'labelled_clustered',
                  'majority_labelled_clustered', 'eligible_identity_spectra', 'recovered_identity_spectra',
                  'labelled_pairs', 'wrong_labelled_pairs', 'purity', 'identity_completeness',
                  'pair_error', 'annotated_coverage', 'validation_notes']
        with template.open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()
            for row in results:
                writer.writerow(dict(cell=row['cell'], polarity=row['polarity']))
    print(f'{len(results)} polarity results; {len(missing)} missing cells. Shareable summaries: {shareable}')


def show_plan(a):
    plan = design(a.design, json.loads(a.design_file.read_text()) if a.design_file else None)
    for cell in plan['cells']:
        print(cell['cell'], ' '.join(plan['fixed_cli_args'] + cli_args(cell['parameters'])))
    print(f'{len(plan["cells"])} cells; SLURM array 0-{len(plan["cells"])-1}')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    q = sub.add_parser('prepare')
    q.add_argument('--input', type=Path, required=True)
    q.add_argument('--release', required=True)
    q.add_argument('--work', type=Path, required=True)
    q.add_argument('--design', choices=DESIGNS, default='pilot')
    q.add_argument('--design-file', type=Path, help='JSON for --design custom: {"grid": {param: [levels]}, "cells": [{param: value}]}; see designs/')
    q.add_argument('--ms2-only-export', action='store_true', help='Declare that records without an MS-level header are MS2; explicit non-MS2 records are still excluded')
    q.add_argument('--default-charge', type=int, help='Explicit fallback only for records without charge/adduct; do not use for mixed or unknown polarity')
    q = sub.add_parser('run')
    q.add_argument('--work', type=Path, required=True)
    q.add_argument('--binary', type=Path, required=True)
    q.add_argument('--threads', type=int, default=8)
    q.add_argument('--cell', help='Run one cell, e.g. cell_000, for a scheduler array')
    q.add_argument('--resume', action='store_true')
    q = sub.add_parser('plan', help='Print a design (cells and exact CLI arguments) without any data')
    q.add_argument('--design', choices=DESIGNS, default='pilot')
    q.add_argument('--design-file', type=Path)
    q = sub.add_parser('collect')
    q.add_argument('--work', type=Path, required=True)
    a = p.parse_args()
    {'prepare': prepare, 'run': execute, 'collect': collect, 'plan': show_plan}[a.command](a)


if __name__ == '__main__':
    main()
