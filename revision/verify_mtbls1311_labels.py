"""Check annotation reconstruction and ambiguity rules without cluster outputs."""
import csv
import json
from collections import Counter
import annotate_mtbls1311 as a


def main():
    base=dict(identity='A',adduct='[M+H]+',charge='1',mass=100.,rt_seconds=60.,mode='positive',eligible=True)
    scan=dict(precursor_mz='100',rt_seconds='60',polarity='positive')
    assert a.assign(scan,[base,base],10)[1]=='labelled'
    assert a.assign(scan,[base,dict(base,identity='B')],10)[1]=='ambiguous_parent'
    assert a.assign(scan,[base,dict(base,adduct='ISF1+',eligible=False)],10)[1]=='conflicting_reference_ion'
    assert a.assign(dict(scan,rt_seconds='71'),[base],10)[1]=='no_eligible_reference'
    assert a.assign(dict(scan,polarity='negative'),[base],10)[1]=='no_eligible_reference'
    ann=a.ROOT/'annotations'
    policy=json.loads((ann/'frozen_annotation_policy.json').read_text())
    assert a.sha(a.PREP/'spectrum_map.csv')==policy['scan_map_sha256']
    assert a.sha(a.Path(a.__file__))==policy['script_sha256']
    for source in policy['source_files']:
        assert a.sha(a.Path(source['path']))==source['sha256']
    ions,checks,s1,s2=a.reference_ions()
    assert ions==json.loads((ann/'reference_ions.json').read_text())
    with (a.PREP/'spectrum_map.csv').open() as f:
        scans=list(csv.DictReader(f))
    reports=[]
    for window in a.RT_WINDOWS:
        with (ann/f'labels_rt{int(window)}s.csv').open() as f:
            labels=list(csv.DictReader(f))
        expected={}
        for scan in scans:
            key,status,near=a.assign(scan,ions,window)
            if key:
                expected[scan['identifier']]=key
        observed={r['identifier']:(r['identity'],r['adduct'],r['charge']) for r in labels}
        assert observed==expected and len(labels)==len(observed)
        assert all(abs(float(r['ppm_error']))<=a.PPM and abs(float(r['rt_error_seconds']))<=window for r in labels)
        reports.append(dict(rt_seconds=window, labels=len(labels), by_run=dict(Counter(r['source_file'] for r in labels))))
    result=dict(tests='Duplicate ion collapse, ambiguous parents, ISF veto, RT window and polarity checks passed; all annotation keys reconstructed; source hashes and every mass/RT bound verified.', windows=reports)
    (a.ROOT/'annotation_verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
