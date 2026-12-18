#!/bin/bash
# EX03 follow-up: exact recall of Falcon's neighbour graph (falcon_fine.py, recall mode).
# Not a timing run. Inputs are staged to node-local disk and verified (count + bytes) first.
#SBATCH --job-name=falcon-recall
#SBATCH --partition=main
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/falcon-recall-%x-%j.log
set -euo pipefail
DS=$1
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
OLD=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109
OUT=$A/falcon_fine/recall_$DS; mkdir "$OUT"
L=/scratch/tbi/muhlir/falcon_recall_$SLURM_JOB_ID; mkdir -p $L/in
trap 'rm -rf $L' EXIT
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
uv run --no-project python - "$DS" "$L/in" "$OUT" <<'PY'
import json,shutil,sys,os
from pathlib import Path
ds,dst,out=sys.argv[1:]
m=[x for x in json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json')) if x['dataset']==ds]
for x in m:shutil.copyfile(x['path'],Path(dst)/Path(x['path']).name)
got={p.name:p.stat().st_size for p in Path(dst).glob('*.mgf')}
want={Path(x['path']).name:x['bytes'] for x in m}
assert got==want,(len(got),len(want))
Path(out,'staged.json').write_text(json.dumps(dict(files=len(got),bytes=sum(got.values())),indent=1))
print('staged',len(got),sum(got.values()),flush=True)
PY
cd $OUT
FALCON_FINE_MODE=recall FALCON_FINE_OUT=$OUT NUMBA_CACHE_DIR=$OLD/numba-cache MPLCONFIGDIR=$OLD/mpl TMPDIR=$L \
  uv run --no-project --python $OLD/falcon-env/bin/python /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/falcon_fine.py \
  $L/in/*.mgf $OUT/clusters --work_dir $L/work
test -s $OUT/recall.json && touch $OUT/COMPLETE
