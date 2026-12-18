"""EX05/EX06 entry point. Requires an independently curated manifest, never a proxy.
Freeze the manifest before evaluating. Run once at the preset epsilon; no tuning.
"""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
import pandas as pd
from reanalyze import score
# Additional development/DOE evidence is recorded in DATASET_CANDIDATES.md.
KNOWN_USED={'PXD000561','PXD000865','PXD004452','PXD023047','PXD021518','ALL_GNPS','GNPS','MoNA','MSV000093526','MSV000080554','MSV000095946','MSV000093033'}
p=argparse.ArgumentParser();p.add_argument('manifest',type=Path);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
m=json.loads(a.manifest.read_text())
assert m['accession'] not in KNOWN_USED,'Already used in manuscript development/tuning/evaluation'
assert m['excluded_from_all_tuning'] is True and m['curation_provenance']
assert m['label_type'] in ['known_compound_ion','curated_chromatographic_feature']
assert m['preset'] in ['proteomics','metabolomics']
assert m['epsilon']==({'proteomics':.05,'metabolomics':.5}[m['preset']])
assert str(a.output.resolve()).startswith('/scr/kaldra/muhlir/')
assert os.environ.get('SLURM_JOB_ID'),'Submit a scheduled compute job'
a.output.mkdir(parents=True,exist_ok=False)
ann=pd.read_csv(m['annotation_csv'],dtype=str)
required=['identifier','identity','charge','adduct','condition_group']
assert ann[required].notna().all().all() and not ann.identifier.duplicated().any()
# Composite identities must already express scientifically defensible groupings.
ann['PeptideSequence']=ann[['identity','charge','adduct','condition_group']].apply(lambda r:json.dumps(r.tolist()),axis=1)
g=ann.rename(columns={'identifier':'USI'})[['USI','PeptideSequence']]
files=[Path(f) for f in m['input_files']];assert files and all(f.is_file() for f in files)
manifest_hash=hashlib.sha256(a.manifest.read_bytes()).hexdigest()
(a.output/'frozen_manifest.json').write_text(json.dumps(m,indent=2))
cmd=[m['binary'],'--preset',m['preset'],'--epsilon',str(m['epsilon']),'--low-mem-threshold','999999999',*[str(f) for f in files],'-o',str(a.output/'clusters.csv')]
with (a.output/'run.log').open('w') as fh:subprocess.run(cmd,stdout=fh,stderr=subprocess.STDOUT,check=True)
c=pd.read_csv(a.output/'clusters.csv',comment='#');r=score(c,g,int(m['raw_spectrum_count']))
(a.output/'metrics.json').write_text(json.dumps(dict(manifest_sha256=manifest_hash,accession=m['accession'],curation_provenance=m['curation_provenance'],metrics=r,limitations='Dataset independence and label validity depend on the documented curation audit; a successful run does not certify either.'),indent=2))
