#!/bin/bash
# One diagnostic run (REDSHIFT_DEBUG_LINKAGE: per-group linkage timings) of the fast variant, preset, full PXD000561.
#SBATCH --job-name=dbgstage
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=1:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/dbgstage-%j.log
set -euo pipefail
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127; L=/scratch/tbi/muhlir/oxidems_bench_data/PXD000561_mgf
OUT=$A/dbgstage/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/dbgstage_$SLURM_JOB_ID; mkdir -p $W/in $W/spill; trap 'rm -rf $W' EXIT
cp $A/bin/variants/redshift-ms-a95802b-util-dbg $W/rs
find $L -name '*.mgf' -exec ln -s {} $W/in/ \;
cd $W && REDSHIFT_DEBUG_STAGES=1 RAYON_NUM_THREADS=80 /usr/bin/time -f "%e %M" -o $OUT/time.txt ./rs -p proteomics --low-mem-threshold 0 --spill-dir $W/spill $W/in -o out.csv > $OUT/stdout.log 2> $OUT/stderr.log
cat $OUT/time.txt
