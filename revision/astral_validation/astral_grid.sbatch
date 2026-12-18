#!/bin/bash
# Astral option grid on one half (quality only).
#   sbatch --nodelist=<node> astral_grid.sbatch <redshift|falcon> <water|methanol> <CONFIGS> <EPSILONS>
#SBATCH --job-name=astral-grid
#SBATCH --partition=main
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=4-00:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/astral-grid-%j.log
set -euo pipefail
TOOL=$1; HALF=$2; CONFIGS=$3; EPS=$4
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
E=/scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/astral_validation
case $TOOL in
  redshift) BIN=${BIN:-$A/bin/redshift-ms-81e6762-core020d587} ;;
  falcon) BIN=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/falcon ;;
esac
L=/scratch/tbi/muhlir/agrid_${SLURM_JOB_ID}; mkdir -p $L/mgf $L/tmp; trap 'rm -rf "$L"' EXIT
python3 - $L/mgf $HALF <<'PY'
import json,shutil,sys
from pathlib import Path
d=Path(sys.argv[1]); water=sys.argv[2]=='water'
m=[x for x in json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json')) if x['dataset']=='Astral']
m=[x for x in m if (int(Path(x['path']).name[:3])<=24)==water]
for x in m: shutil.copyfile(x['path'],d/Path(x['path']).name)
got={p.name:p.stat().st_size for p in d.glob('*.mgf')}; assert got=={Path(x['path']).name:x['bytes'] for x in m} and len(got)==24
print('staged',len(got),sum(got.values()))
PY
echo "$(hostname) $TOOL $HALF $CONFIGS $EPS"; sha256sum $BIN
export RAYON_NUM_THREADS=8 OMP_NUM_THREADS=8 NUMBA_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 TMPDIR=$L/tmp UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
G=${GRIDDIR:-$A/astral_grid}; mkdir -p $G
uv run --no-project --with pandas --with numpy python $E/run_astral_grid.py $TOOL $BIN $L/mgf $HALF \
  $G/${TOOL}_${HALF}_$(echo $CONFIGS | tr ',' '+' | cut -c1-60).csv $CONFIGS $EPS
