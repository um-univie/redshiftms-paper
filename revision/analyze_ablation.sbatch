#!/bin/bash
#SBATCH --job-name=redshift-ablation-analysis
#SBATCH --partition=main
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/logs/ablation-analysis-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/tmp
export MPLCONFIGDIR=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/mpl
export OPENBLAS_NUM_THREADS=1
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project --python /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/python experiments/analyze_ablation.py
