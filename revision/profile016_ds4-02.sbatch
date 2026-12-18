#!/bin/bash
# Where do the time and memory of the 0.1.6 proteomics preset go on the full PXD000561 selection?
# rerun016 (job 230062): 0.1.5 preset 116 s / 7.8 GB, 0.1.6 preset 350 s / 18.6 GB (low-mem, hashed, 80 thr).
# The 0.1.6 preset changes three things at once: epsilon 0.05 -> 0.3, single -> complete linkage (graph
# similarities), unknown-charge spectra kept instead of dropped. This ablation switches them one at a time.
# ds4-02 (same hardware as ds4-01, which is drained), exclusive; inputs staged to node-local disk, verified.
#SBATCH --job-name=prof016
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=12:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/prof016-%j.log
set -euo pipefail
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
SRC=/scr/kaldra/muhlir/data/mass_spec_data/PXD000561_mgf
BYTES=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/audit/PXD000561/bytes.tsv
L=/scratch/tbi/muhlir/oxidems_bench_data/PXD000561_mgf   # kept: ds4-02 becomes a second bench node
OUT=$A/prof016/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/prof016_$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
declare -A BIN=([v016]=$A/bin/redshift-ms-a95802b-core2528f22
                [v015]=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/bin/redshift-ms-0.1.5)
for k in v016 v015; do cp ${BIN[$k]} $W/redshift-$k; BIN[$k]=$W/redshift-$k; done
{ hostname; lscpu | grep -E 'Model name|^CPU\(s\)'; df -h /scratch | tail -1; free -g | head -2
  for k in v016 v015; do echo "$k $(sha256sum ${BIN[$k]})"; done; } | tee $OUT/provenance.txt

# ---- stage + verify (names and sizes must equal the audited 2,211-file selection) ----
mkdir -p $L
ionice -c 3 rsync -a $SRC/ $L/
uv run --no-project python - $L $BYTES $W <<'PY'
import sys
from pathlib import Path
L, B, W = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
want = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(B).read().splitlines()}
got = {p.name: p for p in L.rglob('*.mgf')}
assert {k: v.stat().st_size for k, v in got.items()} == want, 'staged files differ from audit'
d = W / 'in'; d.mkdir()
for k, p in got.items(): (d / k).symlink_to(p)
print('verified', len(got), sum(want.values()))
PY

# ---- ablation ----
echo "config,binary,wall_s,max_rss_kb,rows" > $OUT/times.csv
run() { # name bin [extra...]
  local name=$1 b=$2; shift 2; local d=$W/run; rm -rf $d; mkdir -p $d/spill
  ( cd $d && RAYON_NUM_THREADS=80 /usr/bin/time -f "%e %M" -o time.txt \
      ${BIN[$b]} -p proteomics --low-mem-threshold 0 --spill-dir $d/spill --verbose "$@" $W/in -o out.csv \
      > stdout.log 2> stderr.log ) &
  local pid=$!
  # RSS trace of the process tree, 1 s resolution
  ( while kill -0 $pid 2>/dev/null; do
      echo "$(date +%s.%N) $(ps --no-headers -o rss -C redshift-$b | awk '{s+=$1}END{print s+0}')"; sleep 1; done ) > $OUT/rss_$name.txt &
  wait $pid; local rc=$?
  read wall rss < $d/time.txt
  echo "$name,$b,$wall,$rss,$(($(wc -l < $d/out.csv)-1))" | tee -a $OUT/times.csv
  cp $d/stderr.log $OUT/stderr_$name.log; cp $d/stdout.log $OUT/stdout_$name.log
  return $rc; }
run warmup        v016 --linkage single -e 0.05 --drop-unknown-charge
run v015_preset   v015
run A_e005_single_drop    v016 --linkage single   -e 0.05 --drop-unknown-charge
run B_e005_single_keep    v016 --linkage single   -e 0.05
run C_e03_single_drop     v016 --linkage single   -e 0.3  --drop-unknown-charge
run D_e03_single_keep     v016 --linkage single   -e 0.3
run F_e03_complete_drop   v016 --linkage complete -e 0.3  --drop-unknown-charge
run E_preset              v016
run E_preset_rep2         v016
touch $OUT/COMPLETE
