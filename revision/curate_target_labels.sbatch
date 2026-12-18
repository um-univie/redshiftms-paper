#!/bin/bash
#SBATCH --job-name=redshift-target-curation
#SBATCH --partition=main
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:30:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/logs/target-curation-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/tmp
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project python experiments/curate_target_labels.py
