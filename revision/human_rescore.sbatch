#!/bin/bash
#SBATCH --job-name=redshift-human-rescore
#SBATCH --partition=main
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/human-rescore-%A_%a.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project --with pandas --with numpy python experiments/human_labels.py rescore "$SLURM_ARRAY_TASK_ID"
