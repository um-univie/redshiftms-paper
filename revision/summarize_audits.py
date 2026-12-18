from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109')
rows=[];sources=[]
for ds,sub,input_dir in [('PXD023047','ablation/PXD023047','/scr/kaldra/muhlir/data/mass_spec_data/PXD023047_mgf'),('PXD021518','audit/PXD021518','/scr/kaldra/muhlir/projects_old/oxidems/oxidems/tests/PXD021518'),('Astral','audit/Astral','/scr/kaldra/muhlir/projects_old/oxidems/oxidems/tests/Astral')]:
    p=ROOT/sub;d=pd.read_csv(p/'partitions.csv');counts=dict(l.split('=',1) for l in (p/'counts.txt').read_text().splitlines());files=sorted(Path(input_dir).glob('*.mgf'))
    rows.append(dict(dataset=ds,files=len(files),input_bytes=sum(f.stat().st_size for f in files),parsed=int(counts['parsed']),retained=int(counts['retained']),unknown_charge_filtered=int(counts.get('filter_unknown_charge',0)),partitions_including_singletons=len(d),nontrivial_partitions=int((d.n>1).sum()),nontrivial_spectra=int(d.loc[d.n>1,'n'].sum()),max_partition=int(d.n.max()),partitions_above30000=int((d.n>30000).sum()),max_mass_span_da=d.span_da.max(),max_span_tolerance_units=d.span_tolerance_units.max(),partitions_spanning_over100Da=int((d.span_da>100).sum())))
    for f in files:
        h=hashlib.sha256()
        with f.open('rb') as fh:
            for block in iter(lambda:fh.read(8*1024*1024),b''):h.update(block)
        sources.append(dict(dataset=ds,path=str(f),bytes=f.stat().st_size,sha256=h.hexdigest()))
    assert int(d.n.sum())==int(counts['retained'])
    assert int(counts['parsed'])-sum(int(v) for k,v in counts.items() if k.startswith('filter_'))==int(counts['retained'])
pd.DataFrame(rows).to_csv(ROOT/'partition_and_input_audit.csv',index=False)
(ROOT/'audit_input_manifest.json').write_text(json.dumps(sources,indent=2))
print(pd.DataFrame(rows).to_string(index=False))
