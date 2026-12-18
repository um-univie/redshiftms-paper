"""Verify conversion provenance and output identities; no quality scoring."""
import csv
import json
import re
from collections import Counter

from audit_mtbls1311 import ROOT, fingerprints, mgf_records, sha256


def main():
    prepared = ROOT / 'prepared'
    raw = {}
    with (ROOT / 'audit/ms2_scan_metadata.csv').open() as f:
        for row in csv.DictReader(f):
            if int(row['peaks']) > 0:
                raw[(row['file'], row['native_id'])] = row
    with (prepared / 'spectrum_map.csv').open() as f:
        rows = list(csv.DictReader(f))
    mapping = {x['identifier']: x for x in rows}
    assert len(mapping) == len(rows) == len(raw) == 10265
    assert {(x['source_file'], x['native_id']) for x in rows} == set(raw)
    assert all(x['charge'] == x['collision_energy'] == '' for x in rows)
    plan = json.loads((prepared / 'frozen_unscored_plan.json').read_text())
    verified_fingerprints, exported = 0, set()
    for item in plan['inputs']:
        from pathlib import Path
        p = Path(item['path'])
        assert sha256(p) == item['sha256']
        for header, masses, intensities in mgf_records(p):
            identifier = f"mzspec:USI000000:{p.stem}:scan:{header['SCANS']}"
            assert identifier not in exported and identifier in mapping
            exported.add(identifier)
            row = mapping[identifier]
            original = raw[(row['source_file'], row['native_id'])]
            assert header['TITLE'] == original['native_id']
            assert 'CHARGE' not in header
            assert int(header['SCANS']) == int(original['index']) + 1
            assert len(masses) == int(original['peaks'])
            assert float(header['PEPMASS']) == float(original['precursor_mz'])
            assert float(header['RTINSECONDS']) == float(original['rt_seconds'])
            fp = fingerprints(float(header['PEPMASS']), masses, intensities)
            if original['exact']:
                assert fp['exact'] == original['exact']
                assert fp['rounded_normalized'] == original['rounded_normalized']
                verified_fingerprints += 1
            else:
                assert not fp
    assert exported == set(mapping)
    summaries = []
    for mode in ['positive', 'negative']:
        with (prepared / f'{mode}_clusters.csv').open() as f:
            output = list(csv.DictReader(line for line in f if not line.startswith('#')))
        ids = [x['identifier'] for x in output]
        assert len(ids) == len(set(ids))
        assert all(x in mapping and mapping[x]['polarity'] == mode for x in ids)
        assert all(int(x['precursor_charge']) == 0 for x in output)
        groups = Counter(x['cluster'] for x in output if int(x['cluster']) >= 0)
        log = (prepared / f'{mode}_run.log').read_text()
        parsed, kept = map(int, re.search(r'Ingested (\d+) spectra.*Kept (\d+)', log).groups())
        clustered = sum(groups.values())
        assert clustered == int(re.search(r'succesfully clustered (\d+) spectra', log).group(1))
        assert parsed == sum(x['polarity'] == mode for x in rows)
        assert clustered <= kept <= parsed
        summaries.append(dict(polarity=mode, nonempty_ms2=parsed, retained=kept,
                              clustered=clustered, clusters=len(groups),
                              preprocessing_loss=parsed-kept, retained_unclustered=kept-clustered,
                              minimum_cluster_size=min(groups.values()),
                              maximum_cluster_size=max(groups.values()),
                              output_sha256=sha256(prepared / f'{mode}_clusters.csv')))
    result = dict(status='passed', scan_map_rows=len(rows), unique_output_ids=True,
                  exact_positive_peak_fingerprints_verified=verified_fingerprints,
                  sparse_spectra_without_fingerprint=len(rows)-verified_fingerprints,
                  sparse_verification='Metadata and peak counts verified; <3 positive peaks excluded from fingerprint comparison.',
                  spectrum_map_sha256=sha256(prepared / 'spectrum_map.csv'), runs=summaries,
                  quality_scores='not computed: no verified identity labels')
    (prepared / 'verification.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
