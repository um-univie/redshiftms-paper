"""Audit downloaded acquisitions and historical library overlap; never assign identities.

Run on Slurm using the locked revision Python environment. Fingerprint matches
are overlap candidates, not proof of acquisition reuse; absence of matches does
not exclude filtered/merged/rescaled library derivatives.
"""
import csv
import hashlib
import json
import os
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from pyteomics import mzml

ROOT = Path('/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109')
HISTORY = Path('/scr/kaldra/muhlir/projects_old/oxidems/dataset_manifests/metabolomics')


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def fingerprints(precursor, masses, intensities):
    """Positive peaks, sorted by mass; exact and rounded scale-invariant forms."""
    m, v = np.asarray(masses, dtype=float), np.asarray(intensities, dtype=float)
    good = np.isfinite(m) & np.isfinite(v) & (v > 0)
    m, v = m[good], v[good]
    if not np.isfinite(precursor) or len(m) < 3:
        return {}
    order = np.lexsort((v, m))
    m, v = m[order], v[order]
    exact = np.column_stack((m, v)).astype('<f8').tobytes()
    # Round m/z to 0.0001 Da and intensity to 1e-5 of the base peak.
    rounded = np.column_stack((np.rint(m * 1e4), np.rint(v / v.max() * 1e5))).astype('<i8').tobytes()
    return {
        'exact': hashlib.sha256(np.asarray([precursor], dtype='<f8').tobytes() + exact).hexdigest(),
        'rounded_normalized': hashlib.sha256(str(round(precursor * 1e4)).encode() + b':' + rounded).hexdigest(),
    }


def acquisition_audit(out):
    targets = defaultdict(list)
    summaries, manifest = [], json.loads((ROOT / 'input_manifest.json').read_text())
    fields = ['file', 'native_id', 'index', 'polarity', 'rt_seconds', 'precursor_mz',
              'charge', 'collision_energy', 'peaks', 'exact', 'rounded_normalized']
    with (out / 'ms2_scan_metadata.csv').open('w') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for entry in manifest:
            p = Path(entry['path'])
            assert p.stat().st_size == entry['bytes'] and sha256(p) == entry['sha256']
            count, polarities, charges, rt_units = Counter(), Counter(), Counter(), Counter()
            with mzml.MzML(str(p), use_index=False) as reader:
                for x in reader:
                    count[f"ms{x.get('ms level', 'unknown')}"] += 1
                    if x.get('ms level') != 2:
                        continue
                    scan = x.get('scanList', {}).get('scan', [{}])[0]
                    rt = scan.get('scan start time')
                    unit = str(getattr(rt, 'unit_info', 'missing'))
                    rt_units[unit] += 1
                    assert rt is not None and unit in ['minute', 'second'], (p, unit)
                    rt_seconds = float(rt) * (60 if unit == 'minute' else 1)
                    precursors = x.get('precursorList', {}).get('precursor', [])
                    precursor = precursors[0] if precursors else {}
                    ions = precursor.get('selectedIonList', {}).get('selectedIon', [])
                    ion = ions[0] if ions else {}
                    pmz = ion.get('selected ion m/z')
                    charge = ion.get('charge state')
                    ce = precursor.get('activation', {}).get('collision energy')
                    masses = x.get('m/z array', [])
                    intensity = x.get('intensity array', [])
                    assert len(masses) == len(intensity) == int(x['defaultArrayLength'])
                    polarity = 'positive' if 'positive scan' in x else 'negative' if 'negative scan' in x else 'unknown'
                    polarities[polarity] += 1
                    charges[str(charge)] += 1
                    count['nonempty_ms2'] += bool(len(masses))
                    count['ms2_with_precursor'] += pmz is not None
                    count['ms2_with_charge'] += charge is not None
                    count['ms2_with_collision_energy'] += ce is not None
                    count['multiple_precursors'] += len(precursors) > 1 or len(ions) > 1
                    fp = fingerprints(float(pmz), masses, intensity) if pmz is not None else {}
                    row = dict(file=p.name, native_id=x['id'], index=x['index'], polarity=polarity,
                               rt_seconds=rt_seconds, precursor_mz=pmz, charge=charge,
                               collision_energy=ce, peaks=len(masses), **fp)
                    writer.writerow(row)
                    for method, fingerprint in fp.items():
                        targets[(method, fingerprint)].append((p.name, x['id']))
            summary = dict(file=p.name, sha256=entry['sha256'], counts=dict(count),
                           polarities=dict(polarities), charges=dict(charges), rt_units=dict(rt_units))
            summaries.append(summary)
            print(json.dumps(summary), flush=True)
    (out / 'acquisition_summary.json').write_text(json.dumps(summaries, indent=2) + '\n')
    return targets


def mgf_records(path):
    header, masses, intensities = {}, [], []
    with path.open(errors='replace') as f:
        for raw in f:
            line = raw.strip()
            if line == 'BEGIN IONS':
                header, masses, intensities = {}, [], []
            elif line == 'END IONS':
                yield header, masses, intensities
            elif '=' in line:
                key, value = line.split('=', 1)
                header[key.upper()] = value
            elif line and line[0] in '0123456789.+-':
                parts = line.split()
                if len(parts) >= 2:
                    masses.append(float(parts[0]))
                    intensities.append(float(parts[1]))


def library_audit(targets, out):
    summaries, file_manifest = [], []
    with (out / 'overlap_candidates.jsonl').open('w') as matches:
        for dataset in ['mona', 'gnps', 'enamine_600k', 'ms3_1_3m']:
            counts = Counter()
            paths = sorted((HISTORY / dataset / 'mgf').glob('*.mgf'))
            assert paths, dataset
            for p in paths:
                file_manifest.append(dict(dataset=dataset, path=str(p), bytes=p.stat().st_size, sha256=sha256(p)))
                for header, masses, intensities in mgf_records(p):
                    counts['spectra'] += 1
                    text = ' '.join(header.values()).lower()
                    tokens = [s for s in ['mtbls1311', 'pathwaymetabolites', 'd0mo00030b'] if s in text]
                    if tokens:
                        counts['provenance_text_candidates'] += 1
                        matches.write(json.dumps(dict(type='provenance_text', library=str(p), header=header, tokens=tokens)) + '\n')
                    pm = header.get('PEPMASS', '').split()
                    if not pm:
                        counts['missing_precursor'] += 1
                        continue
                    fp = fingerprints(float(pm[0]), masses, intensities)
                    counts['fingerprinted_spectra'] += bool(fp)
                    for method, value in fp.items():
                        if (method, value) in targets:
                            counts[method + '_matching_library_records'] += 1
                            matches.write(json.dumps(dict(type=method, library=str(p), header=header,
                                                          acquisition_scans=targets[(method, value)])) + '\n')
            row = dict(dataset=dataset, files=len(paths), counts=dict(counts))
            summaries.append(row)
            print(json.dumps(row), flush=True)
    (out / 'historical_library_manifest.json').write_text(json.dumps(file_manifest, indent=2) + '\n')
    (out / 'overlap_summary.json').write_text(json.dumps(dict(
        libraries=summaries, methods=['all positive peaks exact floats', 'all positive peaks rounded m/z and base-peak-normalized intensity'],
        limitations='No-match results do not rule out filtered, merged, differently centroided or otherwise altered derivatives. No identity labels or independence declaration are generated.'), indent=2) + '\n')


if __name__ == '__main__':
    assert os.environ.get('SLURM_JOB_ID'), 'Submit a scheduled compute job'
    out = ROOT / 'audit'
    out.mkdir(exist_ok=False)
    (out / 'provenance.json').write_text(json.dumps(dict(job=os.environ['SLURM_JOB_ID'], script_sha256=sha256(Path(__file__))), indent=2) + '\n')
    library_audit(acquisition_audit(out), out)
