"""Locate human identification files by selected basename; reconcile run manifests."""
from pathlib import Path
import json
from audit_search_methods import ROOT, OLD, protocol, sha

out=ROOT/'search_audit'
index={}
for directory in [OLD/'msgf_full_run', OLD/'pxd004452_doe_sample']:
    for p in directory.glob('*/*.mzid'):
        index.setdefault(p.stem,[]).append(p)
reports=[]
for ds in ['PXD000561','PXD000865','PXD004452']:
    sample=(OLD/'dataset_manifests'/f'{ds}_doe_sample.txt').read_text().splitlines()
    selected=[]
    for line in sample:
        candidates=index.get(Path(line).stem,[])
        if len(candidates)==1:
            selected.append(candidates[0])
        if len(selected)==2:break
    for p in selected:
        result,raw=protocol(p);result['dataset']=ds;reports.append(result)
        (out/(ds+'_'+p.stem+'_header.xml')).write_text(raw)
    print(ds,'representative selected-file protocols:',len(selected),flush=True)
(out/'human_representative_protocols.json').write_text(json.dumps(reports,indent=2)+'\n')
audit=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json')
inputs=json.loads(audit.read_text());botanical=json.loads((out/'search_protocols.json').read_text())
selection=[]
for ds in ['PXD023047','PXD021518']:
    names={Path(x['path']).stem for x in inputs if x['dataset']==ds}
    found={Path(x['path']).stem for x in botanical if x['dataset']==ds}
    assert names<=found
    selection.append(dict(dataset=ds,selected_mgf=len(names),mzid_audited=len(found),extra_mzid=sorted(found-names),missing_selected=[]))
(out/'selected_run_reconciliation.json').write_text(json.dumps(dict(input_manifest_sha256=sha(audit),datasets=selection),indent=2)+'\n')
print(selection,flush=True)
