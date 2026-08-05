#!/usr/bin/env bash
#SBATCH --job-name=oxi_sweeps
#SBATCH --partition=main
#SBATCH --nodelist=ds4-01
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=36:00:00
#SBATCH --output=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/sweeps_%j.out
#SBATCH --error=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/sweeps_%j.err
#
# Regenerate the two Falcon comparisons that are NOT timing runs, against
# upstream falcon 0.1.3 rather than the fork:
#
#   1. the epsilon sweep behind the purity-vs-N10 AUC figure
#      (PXD023047 and PXD021518, eps 0.02 .. 0.5)
#   2. the ALL_GNPS community-library sweep behind the metabolomics
#      purity-vs-completeness AUC comparison
#
# Both driver scripts now honour FALCON_ENV. PRIOR_RUN_DIR=none is essential:
# the eps sweep otherwise reuses a cached eps=0.1 result produced with the
# fork, which would silently mix versions inside one figure.
set -uo pipefail

BENCH=/scratch/tbi/muhlir/oxidems_bench_data/ms-cluster-benchmark
export MAMBA_ROOT_PREFIX="$BENCH/.micromamba"
MAMBA_EXE="$BENCH/.bin/micromamba"

export FALCON_ENV=falcon_013
export PRIOR_RUN_DIR=none

echo "== $(hostname) at $(date), job=$SLURM_JOB_ID, exclusive =="

"$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$FALCON_ENV" python -c "
import importlib.metadata as md
v = md.version('falcon-ms')
print('falcon-ms', v)
assert v == '0.1.3', f'expected 0.1.3, got {v}'
" || { echo "FATAL: falcon env is not upstream 0.1.3"; exit 1; }

# GNPS runs first deliberately. It costs ~1.5 h against ~12.4 h for the PXD
# sweep, and it carries the single strongest quality claim in the paper (the
# GNPS AUC result, where RedshiftMS clearly beats Falcon). Putting it first
# means that if the chain is cut short, the result that matters most is the
# one already in hand. Within the PXD sweep, PXD023047 (~11 min per epsilon)
# likewise precedes PXD021518 (~1 h 53 min per epsilon).
echo "===== 1/2: ALL_GNPS sweep (drives the metabolomics AUC claim) ====="
bash "$BENCH/run_gnps_falcon_sweep_ds4.sh"
echo "-- gnps sweep exit=$?"

echo "===== 2/2: PXD epsilon sweep (drives the AUC figure) ====="
bash "$BENCH/run_falcon_eps_sweep_ds4.sh"
echo "-- eps sweep exit=$?"

echo "-- result pointers --"
cat /scratch/tbi/muhlir/oxidems_bench_data/falcon_eps_sweep_latest.txt 2>/dev/null
cat /scratch/tbi/muhlir/oxidems_bench_data/gnps_falcon_sweep_latest.txt 2>/dev/null

echo "== complete $(date) =="
echo "OXI_SWEEPS_DONE"
