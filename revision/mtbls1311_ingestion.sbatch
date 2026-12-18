#!/bin/bash
#SBATCH --job-name=redshift-mtbls1311-ingest
#SBATCH --partition=main
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109/logs/ingestion-%j.log
# Diagnostic only: no labels, quality score or independence claim.
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109/tmp
export RAYON_NUM_THREADS=2
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project python - <<'PY'
import hashlib,json,os,subprocess
from pathlib import Path
r=Path('/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109')
binary=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/bin/redshift-timing-v1')
out=r/'ingestion';out.mkdir(exist_ok=False)
files=sorted((r/'inputs').glob('*.mzML'));assert len(files)==6
cmd=[str(binary),'--preset','metabolomics','--epsilon','0.5','--low-mem-threshold','999999999',*[str(p) for p in files],'-o',str(out/'clusters.csv')]
with (out/'run.log').open('w') as f:
    result=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
record=dict(job=os.environ['SLURM_JOB_ID'],command=cmd,exit_code=result.returncode,
            binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
            input_manifest_sha256=hashlib.sha256((r/'input_manifest.json').read_bytes()).hexdigest(),
            purpose='Native frozen-preset ingestion diagnostic only; no identity-quality or held-out result.')
(out/'provenance.json').write_text(json.dumps(record,indent=2)+'\n')
print(json.dumps(record))
PY
