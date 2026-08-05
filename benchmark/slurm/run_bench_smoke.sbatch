#!/usr/bin/env bash
#SBATCH --job-name=ms_cluster_bench_smoke
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=00:45:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Optional SLURM template for reviewers who have cluster access -- most
# reviewers should just use bench/run_bench_smoke.sh directly on a
# workstation. Adjust --partition/--nodelist/--mem/--time and the paths
# below for your own cluster; this assumes the repo is checked out
# somewhere reachable (with the same path) from both the submission host
# and the compute node, and that setup.sh has already been run there.
#
# Submit from the repo root: sbatch slurm/run_bench_smoke.sbatch
set -euo pipefail

echo "== job $SLURM_JOB_ID on $(hostname) =="
date

# $SLURM_SUBMIT_DIR is the directory sbatch was invoked from -- expected to
# be the repo root.
REPO_DIR="$SLURM_SUBMIT_DIR"
mkdir -p "$REPO_DIR/logs"

exec "$REPO_DIR/bench/run_bench_smoke.sh"
