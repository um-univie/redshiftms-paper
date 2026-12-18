#!/bin/bash
# CPU profiles (samply, user-space stacks) of RedshiftMS 0.1.6 on the full PXD000561 selection, low-mem hashed,
# 80 threads: old settings (eps 0.05, single, unknown charges dropped) and the 0.1.6 proteomics preset.
# Binary: same commits as the frozen 0.1.6 binary (CLI a95802b, core 2528f22 + docs), profile "profiling"
# (release + line tables, not stripped). Inputs: node-local copy staged and verified by prof016 (job 234155).
#SBATCH --job-name=samply016
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=4:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/samply016-%j.log
set -euo pipefail
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
L=/scratch/tbi/muhlir/oxidems_bench_data/PXD000561_mgf
OUT=$A/samply016/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/samply016_$SLURM_JOB_ID; mkdir -p $W/in; trap 'rm -rf $W' EXIT
BIN=$W/redshift-ms; cp ${PROFBIN:-/scr/kaldra/muhlir/cache/target-prof/profiling/redshift-ms} $BIN
sha256sum $BIN | tee $OUT/provenance.txt
[ "$(find $L -name '*.mgf' | wc -l)" -eq 2211 ] || { echo "FAIL input count"; exit 1; }
find $L -name '*.mgf' -exec ln -s {} $W/in/ \;
prof() { # name [extra...]
  local name=$1; shift; local d=$W/run; rm -rf $d; mkdir -p $d/spill
  ( cd $d && RAYON_NUM_THREADS=80 /usr/bin/time -f "%e %M" -o time.txt /scr/kaldra/muhlir/tools/bin/samply record -s -n \
      --unstable-presymbolicate -r 499 -o $OUT/$name.json.gz \
      $BIN -p proteomics --low-mem-threshold 0 --spill-dir $d/spill "$@" $W/in -o out.csv > stdout.log 2> stderr.log )
  echo "$name $(cat $d/time.txt) rows=$(($(wc -l < $d/out.csv)-1))" | tee -a $OUT/summary.txt
  cp $d/stdout.log $OUT/stdout_$name.log; cp $d/stderr.log $OUT/stderr_$name.log; }
prof A_old_settings --linkage single -e 0.05 --drop-unknown-charge
prof E_preset
touch $OUT/COMPLETE
