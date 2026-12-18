#!/bin/bash
# Astral clusterings for compound/feature-level validation (quality only; no timing read from these runs).
#   stage   : copy the 48 benchmark MGFs to ds4-02 node-local disk and verify names + bytes
#   task 0-7: Falcon 0.1.3, config {msrt: defaults + 20 ppm/0.05 Da (as in the MS-RT study);
#             matched: RedshiftMS metabolomics preprocessing}, eps {0.1,0.2,0.3,0.5}
#   task 8  : RedshiftMS 0.1.5 metabolomics preset, eps 0.02..1.0
#SBATCH --job-name=astral-clu
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --cpus-per-task=4
#SBATCH --mem=60G
#SBATCH --time=12:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/astral_validation/logs/clu-%A_%a.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
O=$A/astral_validation/clusterings; mkdir -p $O
IN=/scratch/tbi/muhlir/astral_in
if [ "${1:-}" = stage ]; then
  rm -rf $IN; mkdir -p $IN
  uv run --no-project python - $IN <<'PY'
import json,shutil,sys
from pathlib import Path
d=Path(sys.argv[1]); m=[x for x in json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json')) if x['dataset']=='Astral']
for x in m: shutil.copyfile(x['path'],d/Path(x['path']).name)
got={p.name:p.stat().st_size for p in d.glob('*.mgf')}; assert got=={Path(x['path']).name:x['bytes'] for x in m}; print('staged',len(got),sum(got.values()))
PY
  exit 0
fi
test $(ls $IN/*.mgf | wc -l) = 48
T=$SLURM_ARRAY_TASK_ID
if [ $T -lt 8 ]; then
  CFG=$([ $T -lt 4 ] && echo msrt || echo matched); EPS=$(echo "0.1 0.2 0.3 0.5" | cut -d' ' -f$((T%4+1)))
  D=$O/falcon_${CFG}_eps$EPS; rm -rf $D; mkdir -p $D; cd $D
  EXTRA=""; [ $CFG = matched ] && EXTRA="--min_mz 50 --min_peaks 3 --min_mz_range 50 --min_intensity 0 --scaling off"
  export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
  /usr/bin/time -v taskset -c $(taskset -pc $$ | awk -F': ' '{print $2}' | cut -d, -f1 | cut -d- -f1) \
    $A/../redshiftms-revision-20261109/falcon-env/bin/falcon $IN/*.mgf falcon_out \
    --precursor_tol 20 ppm --fragment_tol 0.05 --eps $EPS $EXTRA > run.log 2>&1
  rm -rf falcon_out*.parquet nn* spectra* 2>/dev/null || true; ls
else
  B=$A/bin/redshift-ms-0.1.5
  for EPS in 0.02 0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0; do
    D=$O/redshift015_eps$EPS; mkdir -p $D
    RAYON_NUM_THREADS=4 $B -p metabolomics --epsilon $EPS $IN -o $D/clusters.csv > $D/run.log 2>&1; tail -1 $D/run.log
  done
fi
