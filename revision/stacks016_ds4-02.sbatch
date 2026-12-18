#!/bin/bash
# Stack sampling (eu-stack via ptrace; perf events are not permitted to users here) of RedshiftMS 0.1.6,
# proteomics preset, full PXD000561 selection, low-mem hashed, 80 threads. Binary: same commits as the frozen
# 0.1.6 binary, profile "profiling" (release + line tables). One sample of all threads every SAMPLE_S seconds.
#SBATCH --job-name=stacks016
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=3:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/stacks016-%j.log
set -euo pipefail
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
L=/scratch/tbi/muhlir/oxidems_bench_data/PXD000561_mgf
OUT=$A/stacks016/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/stacks016_$SLURM_JOB_ID; mkdir -p $W/in; trap 'rm -rf $W' EXIT
BIN=$W/redshift-ms; cp ${PROFBIN:-/scr/kaldra/muhlir/cache/target-prof/profiling/redshift-ms} $BIN
sha256sum $BIN | tee $OUT/provenance.txt
[ "$(find $L -name '*.mgf' | wc -l)" -eq 2211 ] || { echo "FAIL input count"; exit 1; }
find $L -name '*.mgf' -exec ln -s {} $W/in/ \;
SAMPLE_S=${SAMPLE_S:-1}
sample() { # name [extra...]
  local name=$1; shift; local d=$W/run; rm -rf $d; mkdir -p $d/spill
  ( cd $d && exec env RAYON_NUM_THREADS=80 /usr/bin/time -f "%e %M" -o time.txt $BIN -p proteomics \
      --low-mem-threshold 0 --spill-dir $d/spill "$@" $W/in -o out.csv > stdout.log 2> stderr.log ) &
  local sub=$!; sleep 1
  local pid; pid=$(pgrep -n -f "^$BIN -p proteomics") || { echo "no pid"; return 1; }
  local t0; t0=$(date +%s.%N)
  ( while kill -0 $pid 2>/dev/null; do
      echo "### $(echo "$(date +%s.%N) - $t0" | bc)"; eu-stack ${EUSTACK_FLAGS:-} -p $pid 2>/dev/null || true; sleep $SAMPLE_S
    done ) | gzip > $OUT/stacks_$name.txt.gz
  wait $sub || true
  echo "$name $(cat $d/time.txt)" | tee -a $OUT/summary.txt
  cp $d/stdout.log $OUT/stdout_$name.log; cp $d/stderr.log $OUT/stderr_$name.log; }
sample E_preset
[ -n "${ONLY_E:-}" ] || sample C_e03_single --linkage single -e 0.3 --drop-unknown-charge
touch $OUT/COMPLETE
