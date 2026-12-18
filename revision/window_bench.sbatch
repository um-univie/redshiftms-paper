#!/bin/bash
# Windowed-default benchmark (run_window_bench.py). Exclusive node: timing run.
#SBATCH --job-name=redshift-window-bench
#SBATCH --partition=main
#SBATCH --nodelist=ds2-03
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=0
#SBATCH --time=12:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/window-bench-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project python experiments/run_window_bench.py "$@"
