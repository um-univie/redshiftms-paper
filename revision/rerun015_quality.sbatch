#!/bin/bash
# RedshiftMS 0.1.5 clustering outputs for the quality comparisons (no timing is read from this job).
#  - PXD023047, PXD021518: hashed and --exact, epsilon 0.02/0.05/0.1/0.2/0.3/0.5, proteomics preset,
#    directory input, exactly the archived sweep invocation (sweep_falcon013_20260805_000821).
#    Outputs are rescored afterwards with the corrected target labels (rescore015.py).
#  - Astral (MSV000093526, 48 files): metabolomics preset, epsilon 0.02..1.0, for 0.1.5 and the
#    archived 0.1.2 CLI, both scored with the archived MS-RT scorer (0.01 Da, 30 s).
#SBATCH --job-name=rerun015-quality
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --time=12:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/rerun015-quality-%j.log
set -euo pipefail
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
OUT=$A/rerun015_quality/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/rerun015q_$SLURM_JOB_ID; mkdir -p $W/in; trap 'rm -rf $W' EXIT
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv RAYON_NUM_THREADS=32
V015=$W/redshift-v015; cp $A/bin/redshift-ms-0.1.5 $V015
V012=$W/redshift-v012; cp /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/target/release/redshift-ms $V012
MSRT=/scr/kaldra/muhlir/projects_old/oxidems/baseline-427eb43/bin/msrt_purity_from_csv
{ hostname; sha256sum $V015 $V012 $MSRT; $V015 --version; } > $OUT/provenance.txt
# stage + verify inputs
uv run --no-project python - "$W/in" <<'PY'
import json,sys,shutil
from pathlib import Path
W=Path(sys.argv[1]); m=json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json'))
for ds in ['PXD023047','PXD021518','Astral']:
    d=W/ds; d.mkdir()
    for x in m:
        if x['dataset']==ds: shutil.copyfile(x['path'],d/Path(x['path']).name)
    got={p.name:p.stat().st_size for p in d.glob('*.mgf')}
    assert got=={Path(x['path']).name:x['bytes'] for x in m if x['dataset']==ds},ds
    print(ds,len(got),sum(got.values()))
PY
for ds in PXD023047 PXD021518; do
  for eps in 0.02 0.05 0.1 0.2 0.3 0.5; do
    for tool in redshift redshift_exact; do
      d=$OUT/sweep/$ds/eps_$eps/$tool; mkdir -p $d
      ex=(); fn=redshift_out.csv; [ $tool = redshift_exact ] && { ex=(--exact); fn=redshift_out_exact.csv; }
      $V015 -p proteomics --epsilon $eps "${ex[@]}" $W/in/$ds -o $d/$fn > $d/run.log 2>&1
      echo "$ds $eps $tool $(tail -1 $d/run.log)"
    done
  done
done
echo "binary,epsilon,line" > $OUT/astral_msrt.csv
for b in v015 v012; do
  for eps in 0.02 0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0; do
    bin=$V015; [ $b = v012 ] && bin=$V012
    $bin -p metabolomics --epsilon $eps $W/in/Astral -o $W/a.csv > $W/a.log 2>&1
    line=$($MSRT $W/a.csv .01 30 | tr '\n' ' ')
    echo "$b,$eps,\"$line\"" | tee -a $OUT/astral_msrt.csv
    [ $eps = 0.5 ] && cp $W/a.csv $OUT/astral_${b}_eps0.5.csv; true
  done
done
touch $OUT/COMPLETE
