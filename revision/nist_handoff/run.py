#!/usr/bin/env python3
"""NIST collaborator harness: standard library only; library data stay local.

Prepare freezes inputs/protocol, tune reads development data only, evaluate reads
the held-out split with the selected configuration and original preset only.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import platform
import re
import sqlite3
import subprocess
import sys
import time


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + '\n')


# Every RedshiftMS clustering/preprocessing option a DOE design or labelled
# protocol may set: name -> (type or allowed values, CLI default). A default of
# None means "the metabolomics preset decides", so the value is always passed.
# Other parameters equal to their CLI default are dropped, so configurations
# compare by meaning and the original preset stays recognisable.
TOLERANCE = re.compile(r'\d+(\.\d+)?\s*(ppm|da)', re.I)
TUNABLE = {
    'epsilon': (float, None),
    'hash_size': (int, None),
    'precursor_tolerance': (TOLERANCE, None),
    'fragment_tolerance': (TOLERANCE, None),
    'transform': (('none', 'sqrt', 'log', 'rank'), None),
    'top_n_peaks': (int, None),
    'min_peaks': (int, None),
    'min_mz_range': (float, None),
    'min_relative_intensity': (float, None),
    'min_mz': (float, None),
    'max_mz': (float, None),
    'remove_precursor_tol': (TOLERANCE, None),
    'remove_precursor_isotopes': (int, None),
    'contaminant_tol': (TOLERANCE, None),
    'min_shared_peaks': (int, 0),
    'linkage': (('single', 'complete'), 'single'),
    'min_neighbor_overlap': (float, 0),
    'overlap_measure': (('jaccard', 'smaller'), 'jaccard'),
    'rep_min_cosine': (float, None),
    'exact': (bool, False),
    'approx_threshold': (int, 30000),
    'batch_threshold': (int, 10000),
}
UNIT_INTERVAL = {'min_neighbor_overlap', 'rep_min_cosine', 'min_relative_intensity'}


def normalize_config(config):
    """Validate one parameter set and drop CLI-default values."""
    require(isinstance(config, dict), 'Configuration must be an object')
    unknown = sorted(set(config) - set(TUNABLE))
    require(not unknown, f'Unknown RedshiftMS parameter(s) {unknown}; allowed: {sorted(TUNABLE)}')
    out = {}
    for name, value in config.items():
        kind, default = TUNABLE[name]
        if value is None or value == default and default is not None:
            continue
        if kind is bool:
            require(value is True, f'{name} must be true or false')
        elif kind is int:
            require(isinstance(value, int) and not isinstance(value, bool) and value >= 0, f'{name} must be a non-negative integer')
        elif kind is float:
            require(isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) and value >= 0, f'{name} must be a non-negative number')
        elif isinstance(kind, tuple):
            require(value in kind, f'{name} must be one of {list(kind)}')
        else:
            require(isinstance(value, str) and kind.fullmatch(value.strip()), f'{name} must look like 20ppm or 0.05da')
        out[name] = value
    if 'epsilon' in out:
        require(0 < out['epsilon'] < 1, 'epsilon must be between 0 and 1')
    if 'hash_size' in out:
        require(out['hash_size'] > 0, 'hash_size must be positive')
    for name in UNIT_INTERVAL & set(out):
        require(out[name] <= 1, f'{name} must be between 0 and 1')
    if 'min_neighbor_overlap' not in out:
        # Without an overlap threshold the measure has no effect.
        out.pop('overlap_measure', None)
    return out


def cli_args(config):
    args = []
    for name, value in sorted(config.items()):
        flag = '--' + name.replace('_', '-')
        args += [flag] if value is True else [flag, str(value)]
    return args


def grid_configurations(grid, baseline=None):
    """Full factorial over a {parameter: [levels]} grid, deduplicated by meaning."""
    require(isinstance(grid, dict) and grid, 'Grid must map parameters to level lists')
    require(all(isinstance(v, list) and v for v in grid.values()), 'Every grid parameter needs a nonempty level list')
    configs = []
    for levels in itertools.product(*grid.values()):
        c = normalize_config(dict(zip(grid, levels)))
        if c not in configs:
            configs.append(c)
    if baseline is not None and normalize_config(baseline) not in configs:
        configs.append(normalize_config(baseline))
    return configs


def check_binary(binary, fixed_args, configs):
    """Fail before clustering if the binary predates any flag the design uses."""
    text = subprocess.run([str(binary), '--help'], capture_output=True, text=True, check=True).stdout
    flags = {a for a in fixed_args if a.startswith('--')} | {f for c in configs for f in cli_args(c) if f.startswith('--')}
    missing = sorted(f for f in flags if not re.search(re.escape(f) + r'(?![\w-])', text))
    require(not missing, f'{binary} does not support {missing}; use the bundled bin/redshift-ms or rebuild with build.sh')
    version = subprocess.run([str(binary), '--version'], capture_output=True, text=True, check=True).stdout.strip()
    return version


def key(s):
    return re.sub(r'[^a-z0-9]', '', s.lower())


def exclusion_reason(error):
    # Numeric conversion exceptions embed the original header value. Keep those
    # values out of aggregate summaries that collaborators may share.
    message = str(error)
    return message if re.fullmatch(r'[a-z][a-z0-9_]*', message) else 'invalid_numeric_metadata'


def records(path):
    """Strict streaming MSP/MGF parser, including quoted MSP peak annotations.

    Multiple MSP peak pairs per line are supported if separated by semicolons.
    Ambiguous/unrecognized peak syntax fails, rather than silently dropping peaks.
    """
    mgf = path.suffix.lower() == '.mgf'
    require(mgf or path.suffix.lower() == '.msp', 'Input must be .mgf or .msp')
    meta, peaks, active, expected = {}, [], False, None
    with path.open(encoding='utf-8-sig') as f:
        for line_no, raw in enumerate(f, 1):
            line = raw.strip()
            if not line:
                continue
            if mgf and line.upper() == 'BEGIN IONS':
                require(not active, f'Nested MGF record at line {line_no}')
                meta, peaks, active = {}, [], True
                continue
            if mgf and line.upper() == 'END IONS':
                require(active, f'MGF END without BEGIN at line {line_no}')
                yield meta, peaks
                active = False
                continue
            if not mgf and line.lower().startswith('name:'):
                if active:
                    require(expected is not None and len(peaks) == expected,
                            f'MSP peak count mismatch before line {line_no}')
                    yield meta, peaks
                meta, peaks, active, expected = {}, [], True, None
            if not active:
                require(line.startswith(('#', ';')), f'Unexpected content at line {line_no}')
                continue
            delim = '=' if mgf else ':'
            is_header = (mgf and delim in line) or (not mgf and expected is None and delim in line)
            if is_header:
                field, value = line.split(delim, 1)
                field = key(field)
                require(field not in meta or meta[field] == value.strip(),
                        f'Conflicting header {field} at line {line_no}')
                meta[field] = value.strip()
                if not mgf and field == 'numpeaks':
                    expected = int(value)
                    require(expected >= 0, 'Negative Num Peaks')
                continue
            # Strip quoted annotation before splitting semicolon-separated peaks.
            clean = re.sub(r'"[^"\\]*(?:\\.[^"\\]*)*"', '', line)
            for pair in clean.split(';'):
                if not pair.strip():
                    continue
                fields = pair.split()
                require(len(fields) == 2, f'Unsupported peak syntax at line {line_no}: {pair[:80]}')
                mz, intensity = map(float, fields)
                require(math.isfinite(mz) and math.isfinite(intensity) and mz > 0 and intensity >= 0,
                        f'Invalid peak at line {line_no}')
                peaks.append((mz, intensity))
    if active:
        require(not mgf, 'Unterminated MGF record')
        require(expected is not None and len(peaks) == expected, 'Final MSP peak count mismatch')
        yield meta, peaks


ALIASES = {
    'inchikey': ['inchikey'],
    'adduct': ['precursortype', 'adduct', 'iontype'],
    'charge': ['charge', 'precursorcharge'],
    'precursor_mz': ['precursormz', 'pepmass'],
    'ms_level': ['mslevel', 'spectrumtype'],
    'instrument': ['instrumenttype', 'instrument'],
    'collision_energy': ['collisionenergy', 'ce'],
}


def normalize(meta):
    out = {}
    for name, aliases in ALIASES.items():
        out[name] = next((meta[a] for a in aliases if meta.get(a)), '')
    require(re.fullmatch(r'[A-Z]{14}-[A-Z]{10}-[A-Z]', out['inchikey']), 'missing_or_invalid_inchikey')
    level = out['ms_level'].upper().replace(' ', '')
    require(level in ('2', 'MS2', 'MS/MS'), 'not_explicit_ms2')
    adduct = re.sub(r'\s+', '', out['adduct'])
    match = re.fullmatch(r'\[([^\]]+)\](\d*)([+-])', adduct)
    require(match is not None and match[1].startswith('M'), 'missing_or_unsupported_adduct')
    charge = int(match[2] or 1) * (1 if match[3] == '+' else -1)
    require(0 < abs(charge) < 128, 'unsupported_charge')
    raw = out['charge'].strip()
    if raw:
        explicit = int(raw[:-1]) * (1 if raw[-1] == '+' else -1) if raw[-1] in '+-' else int(raw)
        require(explicit == charge, 'charge_adduct_conflict')
    # MGF PEPMASS may include intensity; MSP MSn precursor lists are rejected.
    tokens = out['precursor_mz'].split()
    require(1 <= len(tokens) <= 2 and ',' not in out['precursor_mz'], 'missing_or_invalid_precursor')
    mz = float(tokens[0])
    require(math.isfinite(mz) and mz > 0, 'missing_or_invalid_precursor')
    out.update(adduct=f'[{match[1]}]{abs(charge) if abs(charge) != 1 else ""}{match[3]}',
               charge=charge, precursor_mz=mz, ms_level=2)
    out['group'] = out['inchikey'][:14]
    out['identity'] = json.dumps([out['inchikey'], out['adduct'], charge], separators=(',', ':'))
    return out


def split_group(group, protocol):
    n = int(hashlib.sha256((protocol['split_seed'] + ':' + group).encode()).hexdigest(), 16)
    return 'development' if n / 2**256 < protocol['development_fraction'] else 'heldout'


def prepare(a):
    out = a.work.resolve()
    out.mkdir(parents=True, exist_ok=False)
    protocol = json.loads(a.protocol.read_text())
    require(0 < protocol['development_fraction'] < 1 and 0 < protocol['purity_floor'] <= 1, 'Invalid protocol')
    require(protocol['selection'] == 'maximize_identity_completeness_at_purity_floor_then_minimize_pair_error_then_maximize_coverage_then_prefer_baseline_then_grid_order', 'Unsupported selection rule')
    configs = configurations(protocol)
    require(normalize_config(protocol['baseline']) in configs, 'Baseline must be in grid')
    flagged = {f for c in configs for f in cli_args(c) if f.startswith('--')} & set(protocol['fixed_cli_args'])
    require(not flagged, f'Grid parameters also set in fixed_cli_args: {sorted(flagged)}')
    write_json(out / 'protocol.json', protocol)
    excluded = set()
    if a.exclude_groups:
        excluded = {x.strip()[:14] for x in a.exclude_groups.read_text().splitlines() if x.strip()}
        require(all(re.fullmatch('[A-Z]{14}', x) for x in excluded), 'Invalid exclusion InChIKeys')
    overrides = {}
    if a.metadata:
        with a.metadata.open(newline='') as f:
            for row in csv.DictReader(f):
                index = int(row.pop('record_index'))
                require(index > 0 and index not in overrides, 'Duplicate/invalid metadata record_index')
                overrides[index] = {key(k): v for k, v in row.items() if v}
    db = sqlite3.connect(out / 'private_audit.sqlite')
    db.execute('CREATE TABLE fingerprints (hash TEXT PRIMARY KEY, identity TEXT NOT NULL)')
    counts, exclusions, metadata_counts = Counter(), Counter(), Counter()
    handles, writers, groups = {}, {}, {'development': set(), 'heldout': set()}
    fields = ['identifier', 'record_index', 'identity', 'group', 'inchikey', 'adduct', 'charge', 'precursor_mz', 'instrument', 'collision_energy']
    try:
        for split, polarity in itertools.product(groups, ('positive', 'negative')):
            stem = f'{split}_{polarity}'
            handles[stem] = (out / f'{stem}.mgf').open('w')
            f = (out / f'{stem}.csv').open('w', newline='')
            handles[stem + '_labels'] = f
            writers[stem] = csv.DictWriter(f, fieldnames=fields)
            writers[stem].writeheader()
        for index, (meta, peaks) in enumerate(records(a.input), 1):
            counts['source_records'] += 1
            patch = overrides.pop(index, {})
            require(set(patch) <= {alias for aliases in ALIASES.values() for alias in aliases}, 'Unknown metadata sidecar column')
            for aliases in ALIASES.values():
                replacement = next((patch[k] for k in aliases if k in patch), None)
                if replacement is not None:
                    for alias in aliases:
                        meta.pop(alias, None)
                    meta[aliases[0]] = replacement
            try:
                m = normalize(meta)
                require(m['group'] not in excluded, 'prior_development_structure')
                peaks = sorted((mz, v) for mz, v in peaks if v > 0)
                require(peaks, 'no_positive_peaks')
            except (ValueError, TypeError) as e:
                exclusions[exclusion_reason(e)] += 1
                continue
            # Exact numeric peak/precursor duplicates only, without rounding or
            # intensity rescaling. Conflicting identities fail the preparation.
            fingerprint = hashlib.sha256(json.dumps([m['precursor_mz'], m['charge'], peaks], separators=(',', ':')).encode()).hexdigest()
            old = db.execute('SELECT identity FROM fingerprints WHERE hash=?', (fingerprint,)).fetchone()
            if old:
                require(old[0] == m['identity'], f'Conflicting identities for identical spectrum at record {index}; curate source first')
                exclusions['exact_duplicate'] += 1
                continue
            db.execute('INSERT INTO fingerprints VALUES (?,?)', (fingerprint, m['identity']))
            split = split_group(m['group'], protocol)
            stem = split + ('_positive' if m['charge'] > 0 else '_negative')
            groups[split].add(m['group'])
            counts[stem] += 1
            for field in ('instrument', 'collision_energy'):
                metadata_counts[field + ('_present' if m[field] else '_missing')] += 1
            identifier = f'mzspec:USI000000:{stem}:scan:{index}'
            writers[stem].writerow({f: (identifier if f == 'identifier' else index if f == 'record_index' else m[f]) for f in fields})
            f = handles[stem]
            f.write(f'BEGIN IONS\nTITLE=record_{index}\nSCANS={index}\nPEPMASS={m["precursor_mz"]:.17g}\nCHARGE={abs(m["charge"])}{"+" if m["charge"] > 0 else "-"}\n')
            # No invented retention time. RT proxy is never used for scoring.
            for mz, intensity in peaks:
                f.write(f'{mz:.17g} {intensity:.17g}\n')
            f.write('END IONS\n\n')
            if index % 10000 == 0:
                db.commit()
                print(f'Prepared {index} source records', flush=True)
        require(not overrides, 'Metadata sidecar contains indices beyond input record count')
        require(all(groups.values()), 'Need compounds in both splits; preparation incomplete')
        require(not groups['development'] & groups['heldout'], 'Compound split leakage')
    finally:
        for f in handles.values():
            f.close()
        db.commit()
        db.close()
    files = {p.name: digest(p) for p in out.iterdir() if p.suffix in ('.mgf', '.csv')}
    source = {str(p.resolve()): digest(p) for p in (a.input, a.protocol, a.metadata, a.exclude_groups) if p}
    manifest = dict(release=a.release, source_sha256=source, prepared_sha256=files,
                    protocol_sha256=digest(out / 'protocol.json'), runner_sha256=digest(Path(__file__)),
                    counts=dict(counts), exclusions=dict(exclusions), metadata_counts=dict(metadata_counts),
                    compound_groups={s: len(g) for s, g in groups.items()},
                    prior_use_statement=a.prior_use_statement,
                    independence='UNVERIFIED: split separation is enforced; independence from prior manuscript development requires a separate provenance/overlap audit',
                    identity_policy=protocol['identity'], duplicate_policy='exact numeric precursor, charge and positive-peak list; same-label duplicates removed, conflicting labels abort')
    write_json(out / 'manifest.json', manifest)
    print(json.dumps(dict(counts=counts, exclusions=exclusions, compound_groups=manifest['compound_groups']), indent=2))


def configurations(protocol):
    # 'grid' tunes any RedshiftMS parameter; epsilons/hash_sizes is the v1 form.
    require(('grid' in protocol) != ('epsilons' in protocol or 'hash_sizes' in protocol), 'Protocol needs either grid or epsilons/hash_sizes')
    grid = protocol.get('grid') or dict(epsilon=protocol['epsilons'], hash_size=protocol['hash_sizes'])
    return grid_configurations(grid)


def load_frozen(work, split):
    m = json.loads((work / 'manifest.json').read_text())
    require(digest(work / 'protocol.json') == m['protocol_sha256'], 'Protocol changed after preparation')
    require(digest(Path(__file__)) == m['runner_sha256'], 'Runner changed after preparation; use frozen copy')
    for name, expected in m['prepared_sha256'].items():
        if name.startswith(split + '_'):
            require(digest(work / name) == expected, f'Prepared input changed: {name}')
    return m, json.loads((work / 'protocol.json').read_text())


def metrics(assignments, labels):
    """All eligible input labels define denominators, including dropped spectra."""
    clusters = defaultdict(Counter)
    seen = set()
    for identifier, cluster in assignments:
        require(identifier in labels, f'Unknown output identifier: {identifier}')
        require(identifier not in seen, f'Duplicate output identifier: {identifier}')
        seen.add(identifier)
        if cluster >= 0:
            clusters[cluster][labels[identifier]] += 1
    # Explicitly exclude singleton output clusters; IDs can be nonnegative.
    clusters = {c: v for c, v in clusters.items() if sum(v.values()) >= 2}
    full = Counter(labels.values())
    eligible = {k: n for k, n in full.items() if n >= 2}
    recovered = Counter()
    majority = n = correct_pairs = total_pairs = 0
    for counts in clusters.values():
        size = sum(counts.values())
        n += size
        majority += max(counts.values())
        total_pairs += size * (size - 1) // 2
        correct_pairs += sum(v * (v - 1) // 2 for v in counts.values())
        for identity, v in counts.items():
            recovered[identity] = max(recovered[identity], v)
    recovered_n = sum(recovered[k] for k in eligible)
    return dict(raw_total=len(labels), annotated_clustered=n, clustered=n,
                majority=majority, eligible_identity_spectra=sum(eligible.values()),
                recovered_identity_spectra=recovered_n,
                pairs=total_pairs, wrong_pairs=total_pairs-correct_pairs,
                multi_spectrum_identities=len(eligible), identities=len(full),
                purity=majority/n if n else None,
                identity_completeness=recovered_n/sum(eligible.values()) if eligible else None,
                clustering_rate=n/len(labels) if labels else None,
                annotated_coverage=n/len(labels) if labels else None,
                pair_error=(total_pairs-correct_pairs)/total_pairs if total_pairs else None)


def score_output(path, labels):
    with path.open(newline='') as f:
        return metrics(((r['identifier'], int(r['cluster'])) for r in csv.DictReader(line for line in f if not line.startswith('#'))), labels)


def pool(rows):
    keys = ['raw_total', 'annotated_clustered', 'clustered', 'majority', 'eligible_identity_spectra', 'recovered_identity_spectra', 'pairs', 'wrong_pairs', 'multi_spectrum_identities', 'identities']
    r = {k: sum(row[k] for row in rows) for k in keys}
    for name, top, bottom in [('purity', 'majority', 'clustered'), ('identity_completeness', 'recovered_identity_spectra', 'eligible_identity_spectra'), ('clustering_rate', 'clustered', 'raw_total'), ('annotated_coverage', 'clustered', 'raw_total'), ('pair_error', 'wrong_pairs', 'pairs')]:
        r[name] = r[top] / r[bottom] if r[bottom] else None
    return r


def run_cell(work, destination, binary, threads, protocol, split, config, resume=False):
    if destination.exists() and resume:
        result_path = destination/'result.json'
        checksum_path = destination/'result.sha256'
        if result_path.exists() and checksum_path.exists():
            require(digest(result_path) == checksum_path.read_text().strip(), 'Cached cell results changed')
            cached = json.loads(result_path.read_text())
            require(cached['configuration'] == config, 'Cached cell configuration changed')
            for row in cached['runs']:
                require(digest(destination/(row['polarity']+'_clusters.csv')) == row['output_sha256'], 'Cached assignments changed')
            print(f'Reusing verified {destination.name}', flush=True)
            return cached
        # Preserve diagnostics from an interrupted cell; rerun that cell only.
        destination.rename(destination.with_name(destination.name+f'.incomplete-{time.time_ns()}'))
    destination.mkdir(parents=True, exist_ok=False)
    rows, provenance = [], []
    for polarity in ('positive', 'negative'):
        stem = f'{split}_{polarity}'
        with (work / f'{stem}.csv').open(newline='') as f:
            label_rows = list(csv.DictReader(f))
        labels = {r['identifier']: r['identity'] for r in label_rows}
        require(len(labels) == len(label_rows), 'Duplicate input identifiers')
        if not labels:
            continue
        spill = destination / (polarity + '_spill')
        spill.mkdir()
        output = destination / (polarity + '_clusters.csv')
        cmd = [str(binary), *protocol['fixed_cli_args'], *cli_args(config), '--spill-dir', str(spill), str(work / f'{stem}.mgf'), '-o', str(output)]
        env = dict(os.environ, RAYON_NUM_THREADS=str(threads), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', TMPDIR=str(destination))
        start = time.monotonic()
        with (destination / f'{polarity}.log').open('w') as log:
            subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
        row = score_output(output, labels)
        rows.append(row)
        provenance.append(dict(polarity=polarity, command=cmd, wall_seconds=time.monotonic()-start, output_sha256=digest(output), metrics=row))
    result = dict(configuration=config, metrics=pool(rows), runs=provenance)
    write_json(destination / 'result.json', result)
    (destination/'result.sha256').write_text(digest(destination/'result.json')+'\n')
    return result


def choose(results, protocol):
    eligible = [r for r in results if r['metrics']['purity'] is not None and r['metrics']['purity'] >= protocol['purity_floor'] and r['metrics']['identity_completeness'] is not None]
    if not eligible:
        return None
    return max(eligible, key=lambda r: (r['metrics']['identity_completeness'], -(r['metrics']['pair_error'] if r['metrics']['pair_error'] is not None else 1), r['metrics']['clustering_rate'], r['configuration'] == normalize_config(protocol['baseline'])))


def execute(a):
    work, binary = a.work.resolve(), a.binary.resolve()
    split = 'development' if a.command == 'tune' else 'heldout'
    manifest, protocol = load_frozen(work, split)
    binary_sha = digest(binary)
    require(a.threads > 0, 'threads must be positive')
    version = check_binary(binary, protocol['fixed_cli_args'], configurations(protocol) + [normalize_config(protocol['baseline'])])
    common = dict(binary_sha256=binary_sha, binary_version=version, manifest_sha256=digest(work/'manifest.json'), protocol_sha256=digest(work/'protocol.json'), runner_sha256=digest(Path(__file__)), threads=a.threads, python=sys.version, platform=platform.platform())
    if a.command == 'tune':
        destination = work / 'tuning'
        configs = configurations(protocol)
    else:
        selection = json.loads((work/'selection.json').read_text())
        require(selection['selected'] is not None, 'No development setting met the purity floor; held-out evaluation disabled')
        require(all(selection[k] == common[k] for k in ('binary_sha256', 'manifest_sha256', 'protocol_sha256', 'runner_sha256', 'threads')), 'Frozen tuning provenance changed')
        require(digest(work/'tuning/results.json') == selection['development_results_sha256'], 'Development results changed after selection')
        expected = choose(json.loads((work/'tuning/results.json').read_text()), protocol)
        require(expected is not None and expected['configuration'] == selection['selected'], 'Selection does not match frozen rule')
        destination = work / 'evaluation'
        configs = [selection['selected']]
        if normalize_config(protocol['baseline']) not in configs:
            configs.append(normalize_config(protocol['baseline']))
        common['selection_sha256'] = digest(work/'selection.json')
    if destination.exists() and a.resume:
        require(json.loads((destination/'environment.json').read_text()) == common, 'Resume environment/provenance changed')
    else:
        destination.mkdir(exist_ok=False)
        write_json(destination/'environment.json', common)
    results = []
    for i, config in enumerate(configs):
        print(f'{split}: {i+1}/{len(configs)} {config}', flush=True)
        results.append(run_cell(work, destination/f'cell_{i:03}', binary, a.threads, protocol, split, config, a.resume))
        write_json(destination/'results.json', results)
    if a.command == 'tune':
        selected = choose(results, protocol)
        write_json(work/'selection.json', dict(**common, selected=selected['configuration'] if selected else None, purity_floor=protocol['purity_floor'], status='selected_on_development_only' if selected else 'no_feasible_setting', development_results_sha256=digest(destination/'results.json')))
    else:
        # Only aggregate fields are exported; no spectra, compounds or source paths.
        export = work/'shareable'
        export.mkdir(exist_ok=a.resume)
        def summary(r):
            return dict(configuration=r['configuration'], metrics=r['metrics'], by_polarity={v['polarity']: v['metrics'] for v in r['runs']})
        write_json(export/'report.json', dict(**common, release=manifest['release'], independence=manifest['independence'], prior_use_statement=manifest['prior_use_statement'], preparation_counts=manifest['counts'], exclusions=manifest['exclusions'], metadata_counts=manifest['metadata_counts'], compound_groups=manifest['compound_groups'], selected=selection['selected'], baseline=protocol['baseline'], development=[summary(r) for r in json.loads((work/'tuning/results.json').read_text())], heldout=[summary(r) for r in results], limitations=['Library spectra, not biological acquisitions or chromatographic features.', 'Exact numeric duplicates removed; consensus/near-duplicate origins require library provenance audit.', 'Primary identity is full InChIKey + adduct + signed charge; instruments and collision energies are pooled.', 'Descriptive finite-grid results, no confidence intervals or independent-validation certification.', 'Run times are diagnostic only; no controlled timing comparison.']))
        write_json(export/'protocol.json', protocol)
    print(f'Completed {a.command}: {destination}', flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    q = sub.add_parser('prepare')
    q.add_argument('--input', type=Path, required=True)
    q.add_argument('--protocol', type=Path, default=Path(__file__).with_name('protocol.json'))
    q.add_argument('--metadata', type=Path, help='Optional CSV with 1-based record_index and canonical header overrides')
    q.add_argument('--exclude-groups', type=Path, help='One previously used InChIKey/connectivity block per line')
    q.add_argument('--release', required=True)
    q.add_argument('--prior-use-statement', required=True, help='Describe overlap/provenance audit, or explicitly say unknown')
    q.add_argument('--work', type=Path, required=True)
    for name in ('tune', 'evaluate'):
        q = sub.add_parser(name)
        q.add_argument('--work', type=Path, required=True)
        q.add_argument('--binary', type=Path, required=True)
        q.add_argument('--threads', type=int, default=8)
        q.add_argument('--resume', action='store_true', help='Verify completed cells and rerun interrupted cells, preserving failed logs')
    a = p.parse_args()
    (prepare if a.command == 'prepare' else execute)(a)


if __name__ == '__main__':
    main()
