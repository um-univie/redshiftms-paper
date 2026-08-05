#!/usr/bin/env bash
#SBATCH --job-name=ms_cluster_bench_full
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=200G
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Optional SLURM template for reviewers who have cluster access -- most
# reviewers should just use bench/run_bench_full.sh directly on a
# workstation with enough RAM. Adjust --partition/--nodelist/--mem/--time
# for your own cluster; this assumes the repo is checked out somewhere
# reachable (with the same path) from both the submission host and the
# compute node, and that setup.sh has already been run there.
#
# 6h cap and 200G here reflect the sizing this comparison needed on our own
# cluster for the full 32-file/~2.6M-spectra PXD021518 run -- IC is the
# scaling wildcard (see bench/run_bench_full.sh's header comment), so budget
# generously and raise --time/--mem if this job hits either limit.
#
# Submit from the repo root: sbatch slurm/run_bench_full.sbatch
set -euo pipefail

echo "== job $SLURM_JOB_ID on $(hostname) =="
date

REPO_DIR="$SLURM_SUBMIT_DIR"
mkdir -p "$REPO_DIR/logs"

# bench/run_bench_full.sh already installs its own SIGTERM/INT trap to
# rescue partial IC output -- SLURM's SIGTERM on time-limit kill will hit
# that trap the same way an interactive Ctrl-C would.
exec "$REPO_DIR/bench/run_bench_full.sh"
