"""Export actual nonempty MS2 scans, preserving unknown charge, then run unscored.

The only CLI departure from the frozen evaluation command is the declared
unknown-charge retention policy. Polarities are run separately. This script
does not assign identities, calculate quality metrics, or certify independence.
"""
import csv
import hashlib
import json
import os
import subprocess
from pathlib import Path

from pyteomics import mzml

from audit_mtbls1311 import ROOT, sha256


def main():
    assert os.environ.get('SLURM_JOB_ID'), 'Submit a scheduled compute job'
    out = ROOT / 'prepared'
    out.mkdir(exist_ok=False)
    binary = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/bin/redshift-timing-v1')
    expected_binary = '615631dfe542b1fc61f160d84e586c448c642ee6268289c49c02638b57fb6cdc'
    assert sha256(binary) == expected_binary
    manifest = json.loads((ROOT / 'input_manifest.json').read_text())
    by_mode = {'positive': [], 'negative': []}
    inputs = []
    fields = ['identifier', 'source_file', 'native_id', 'source_index', 'polarity',
              'rt_seconds', 'precursor_mz', 'charge', 'collision_energy', 'peaks']
    with (out / 'spectrum_map.csv').open('w') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for item in manifest:
            source = Path(item['path'])
            assert sha256(source) == item['sha256']
            target = out / (source.name.removesuffix('.mzML') + '.mgf')
            expected_mode = 'positive' if '_PosIDA-' in source.name else 'negative'
            written, ms2, empty = 0, 0, 0
            with target.open('w') as mgf, mzml.MzML(str(source), use_index=False) as reader:
                for x in reader:
                    if x.get('ms level') != 2:
                        continue
                    ms2 += 1
                    masses, intensities = x.get('m/z array', []), x.get('intensity array', [])
                    assert len(masses) == len(intensities) == int(x['defaultArrayLength'])
                    if len(masses) == 0:
                        empty += 1
                        continue
                    mode = 'positive' if 'positive scan' in x else 'negative' if 'negative scan' in x else None
                    assert mode == expected_mode
                    precursors = x['precursorList']['precursor']
                    assert len(precursors) == 1
                    ions = precursors[0]['selectedIonList']['selectedIon']
                    assert len(ions) == 1
                    pmz = float(ions[0]['selected ion m/z'])
                    charge = ions[0].get('charge state')
                    ce = precursors[0].get('activation', {}).get('collision energy')
                    # Audited source has neither field. Do not insert guessed values.
                    assert charge is None and ce is None
                    rt = x['scanList']['scan'][0]['scan start time']
                    assert str(rt.unit_info) == 'minute'
                    rt_seconds = float(rt) * 60
                    scan_id = int(x['index']) + 1  # retain a stable, unique source index
                    mgf.write(f'BEGIN IONS\nSCANS={scan_id}\nTITLE={x["id"]}\nPEPMASS={pmz:.17g}\nRTINSECONDS={rt_seconds:.17g}\n')
                    for mass, intensity in zip(masses, intensities):
                        mgf.write(f'{float(mass):.17g} {float(intensity):.17g}\n')
                    mgf.write('END IONS\n')
                    writer.writerow(dict(identifier=f'mzspec:USI000000:{target.stem}:scan:{scan_id}',
                                         source_file=source.name, native_id=x['id'], source_index=x['index'],
                                         polarity=mode, rt_seconds=rt_seconds, precursor_mz=pmz,
                                         charge='', collision_energy='', peaks=len(masses)))
                    written += 1
            assert written + empty == ms2
            by_mode[expected_mode].append(str(target))
            record = dict(path=str(target), sha256=sha256(target), source_sha256=item['sha256'],
                          polarity=expected_mode, nonempty_ms2=written, empty_ms2=empty, all_ms2=ms2)
            inputs.append(record)
            print(json.dumps(record), flush=True)
    commands = {}
    for mode, files in by_mode.items():
        commands[mode] = [str(binary), '--preset', 'metabolomics', '--epsilon', '0.5',
                          '--filter-unknown', 'false', '--low-mem-threshold', '999999999',
                          *files, '-o', str(out / f'{mode}_clusters.csv')]
    plan = dict(job=os.environ['SLURM_JOB_ID'], binary_sha256=expected_binary,
                script_sha256=sha256(Path(__file__)), inputs=inputs, commands=commands,
                epsilon=0.5, preset='metabolomics', filter_unknown_charge=False,
                rationale='Retain genuinely unknown charge; separate polarities; no inferred charge or identity. Policy chosen from acquisition audit before quality scoring.',
                excluded_from_all_tuning=False, annotation_status='pending verified standards',
                purpose='Unscored preparation run only; not a held-out quality result.')
    # Write the complete plan before either run. Do not tune from the outputs.
    plan_path = out / 'frozen_unscored_plan.json'
    plan_path.write_text(json.dumps(plan, indent=2) + '\n')
    results = []
    for mode, cmd in commands.items():
        with (out / f'{mode}_run.log').open('w') as log:
            run = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        results.append(dict(polarity=mode, exit_code=run.returncode))
    (out / 'execution.json').write_text(json.dumps(dict(plan_sha256=sha256(plan_path), runs=results), indent=2) + '\n')
    assert all(x['exit_code'] == 0 for x in results), results


if __name__ == '__main__':
    main()
