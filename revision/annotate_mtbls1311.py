"""Cluster-blind, conservative mapping of author-verified ions and reference RT.

This program never reads clustering assignments. Labels are reference-mapped
compound ions, not an assertion that every scan in the input is identified.
"""
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

from openpyxl import load_workbook

ROOT = Path('/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-labels-20261110')
PREP = Path('/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109/prepared')
PPM = 15.0
RT_WINDOWS = [5.0, 10.0, 20.0]
PRIMARY_RT_WINDOW = 10.0


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def normalize(value):
    return ' '.join(str(value).upper().split())


def numeric(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def table(path, sheet):
    w = load_workbook(path, read_only=True, data_only=True)
    rows = list(w[sheet].values)
    w.close()
    return [dict(zip(rows[0], row), source_row=i+2) for i, row in enumerate(rows[1:])]


def reference_ions():
    s1 = table(ROOT/'references/supp_d0mo00030b2.xlsx', 'ISF')
    s2 = table(ROOT/'references/supp_d0mo00030b3.xlsx', 'MetaboliteSTDMix_identification')
    membership = defaultdict(list)
    for row in s2:
        membership[normalize(row['PRIMARY_NAME'])].append(row)
    ions, checks = [], []
    columns = [('M+H', 'positive', '[M+H]+', '1'), ('M+Na', 'positive', '[M+Na]+', '1'),
               ('M-H', 'negative', '[M-H]-', '-1')]
    other_columns = [('M+NH4', 'positive'), ('M+K', 'positive'), ('Dimers', 'positive'),
                     ('M+Li', 'positive'), ('[M+HCOO]-', 'negative'),
                     ('[M-H+Na]', 'negative'), ('[M-H+Cl]', 'negative'), ('Dimer', 'negative'),
                     *[(f'ISF{i}{suffix}', mode) for i in [1, 2, 3]
                       for suffix, mode in [('+', 'positive'), ('-', 'negative')]]]
    for parent in s1:
        name = normalize(parent['PRIMARY_NAME'])
        assert name in membership, name
        records = membership[name]
        assert all(normalize(r['MOLECULAR_FORMULA']) == normalize(parent['MOLECULAR_FORMULA']) for r in records)
        times = {float(r['TrueRT'])*60 for r in records if numeric(r['TrueRT'])}
        assert len(times) <= 1, (name, times)
        rt = next(iter(times)) if times else None
        isomer = any(r['Isomers'] is not None for r in records)
        checks.append(dict(name=name, s1_row=parent['source_row'], s2_rows=[r['source_row'] for r in records],
                           rt_seconds=rt, isomer_flag=isomer))
        if rt is None:
            continue
        for field, mode, adduct, charge in columns:
            mass = parent[field]
            if not numeric(mass):
                continue
            # S1 puts these permanent cations under "M+H". S2 explicitly
            # annotates both as "M 1+"; preserve the chemically correct ion.
            if field == 'M+H' and name in ['CHOLINE', 'ACETYLCHOLINE']:
                adduct = '[M]+'
            absent = any(str(r['Pos' if mode == 'positive' else 'Neg']).lower() == 'not detected' for r in records)
            # Round-number/integer m/z entries lack sufficient precision for
            # a 15-ppm reference window; retain them only as confounders.
            low_precision = abs(float(mass) - round(float(mass), 2)) < 1e-10
            ions.append(dict(name=name, identity='MTBLS1311:'+name, mode=mode,
                             source_field=field, source_row=parent['source_row'],
                             mass=float(mass), rt_seconds=rt, adduct=adduct, charge=charge,
                             eligible=not (isomer or absent or low_precision),
                             kind='parent', isomer_flag=isomer, not_detected=absent,
                             low_precision=low_precision))
        for field, mode in other_columns:
            mass = parent[field]
            if numeric(mass):
                ions.append(dict(name=name, identity='MTBLS1311:'+name, mode=mode,
                                 source_field=field, source_row=parent['source_row'],
                                 mass=float(mass), rt_seconds=rt, adduct=field, charge='',
                                 eligible=False, kind='ISF' if field.startswith('ISF') else 'other_adduct'))
    return ions, checks, s1, s2


def assign(scan, ions, window, rt_shift=0):
    mass, rt = float(scan['precursor_mz']), float(scan['rt_seconds'])
    near = [r for r in ions if r['mode'] == scan['polarity']
            and abs(mass-r['mass'])/r['mass']*1e6 <= PPM
            and abs(rt-r['rt_seconds']-rt_shift) <= window]
    identities = {(r['identity'], r['adduct'], r['charge']) for r in near if r['eligible']}
    if not identities:
        return None, 'no_eligible_reference', near
    if len(identities) > 1:
        return None, 'ambiguous_parent', near
    identity = next(iter(identities))
    # Any distinct reference ion (including a same-compound ISF) vetoes the
    # match. Duplicate S1 records of exactly the same ion are not ambiguity.
    if any((r['identity'], r['adduct'], r['charge']) != identity for r in near):
        return None, 'conflicting_reference_ion', near
    return identity, 'labelled', near


def main():
    out = ROOT/'annotations'
    out.mkdir(exist_ok=False)
    ions, checks, s1, s2 = reference_ions()
    sources = [ROOT/'references'/f'supp_d0mo00030b{i}.{ext}' for i, ext in [(1, 'pdf'), (2, 'xlsx'), (3, 'xlsx')]]
    policy = dict(accession='MTBLS1311', source_files=[dict(path=str(p), sha256=sha(p)) for p in sources],
                  scan_map_sha256=sha(PREP/'spectrum_map.csv'), script_sha256=sha(Path(__file__)),
                  primary_ppm=PPM, primary_rt_window_seconds=PRIMARY_RT_WINDOW,
                  rt_window_sensitivity_seconds=RT_WINDOWS,
                  rules=['Join S1/S2 by normalized name plus exact formula, never their incompatible Order columns.',
                         'Use empirical single-compound parent m/z from S1 and TrueRT in minutes from S2; convert RT to seconds.',
                         'Only M+H, M+Na and M-H parents; correct CHOLINE and ACETYLCHOLINE to M+ from explicit S2 records.',
                         'Exclude isomer-flagged, not-detected polarity, missing RT and insufficiently precise reference m/z.',
                         'Veto all conflicting parent/adduct/ISF reference-ion candidates in the same mass/RT window.',
                         'Duplicate source rows for the same ion are collapsed per scan.',
                         'No clustering assignments, cosine scores or parameter optimization enter label mapping.',
                         'Condition group is polarity-specific IDA series with CE explicitly unrecorded; do not infer CE or inject charge into clustering inputs.'],
                  label_type='reference_mapped_compound_ion', quality_scope='conditional on unambiguous reference mapping, not full-corpus ground truth',
                  independence_status='unconfirmed; do not set excluded_from_all_tuning true')
    (out/'frozen_annotation_policy.json').write_text(json.dumps(policy, indent=2)+'\n')
    (out/'reference_ions.json').write_text(json.dumps(ions, indent=2)+'\n')
    (out/'reference_join_audit.json').write_text(json.dumps(checks, indent=2)+'\n')
    with (PREP/'spectrum_map.csv').open() as f:
        scans = list(csv.DictReader(f))
    reports = []
    for window in RT_WINDOWS:
        labels, statuses, rejected = [], Counter(), []
        for scan in scans:
            key, status, near = assign(scan, ions, window)
            statuses[(scan['polarity'], status)] += 1
            if key:
                best = min(near, key=lambda r: abs(float(scan['precursor_mz'])-r['mass']))
                labels.append(dict(identifier=scan['identifier'], identity=key[0], adduct=key[1], charge=key[2],
                                   condition_group='MTBLS1311_'+scan['polarity']+'_IDA_CE_unrecorded',
                                   polarity=scan['polarity'], source_file=scan['source_file'], native_id=scan['native_id'],
                                   observed_mz=scan['precursor_mz'], observed_rt_seconds=scan['rt_seconds'],
                                   reference_mz=best['mass'], reference_rt_seconds=best['rt_seconds'],
                                   ppm_error=(float(scan['precursor_mz'])-best['mass'])/best['mass']*1e6,
                                   rt_error_seconds=float(scan['rt_seconds'])-best['rt_seconds'],
                                   s1_rows=';'.join(str(r['source_row']) for r in near)))
            elif status != 'no_eligible_reference':
                rejected.append(dict(identifier=scan['identifier'], status=status,
                                     candidates=[{k:r[k] for k in ['name','source_field','source_row','mass','rt_seconds','eligible']} for r in near]))
        assert labels and len(labels) == len({x['identifier'] for x in labels})
        target = out/f'labels_rt{int(window)}s.csv'
        with target.open('w') as f:
            w=csv.DictWriter(f, fieldnames=list(labels[0]));w.writeheader();w.writerows(labels)
        (out/f'ambiguous_rt{int(window)}s.json').write_text(json.dumps(rejected, indent=2)+'\n')
        reports.append(dict(rt_window_seconds=window, annotation_sha256=sha(target),
                            counts=[dict(polarity=p, status=s, count=n) for (p,s),n in sorted(statuses.items())],
                            unique_compounds=len({x['identity'] for x in labels}),
                            unique_compound_ions=len({(x['identity'],x['adduct'],x['condition_group']) for x in labels})))
    (out/'annotation_summary.json').write_text(json.dumps(dict(s1_rows=len(s1), s2_rows=len(s2),
        s1_unique_names=len({normalize(r['PRIMARY_NAME']) for r in s1}),
        s2_unique_names=len({normalize(r['PRIMARY_NAME']) for r in s2}),
        references_with_rt=len({r['name'] for r in checks if r['rt_seconds'] is not None}),
        labelled_windows=reports), indent=2)+'\n')
    print(json.dumps(reports, indent=2))


if __name__ == '__main__':
    main()
