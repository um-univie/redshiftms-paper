#!/bin/bash
#SBATCH --job-name=redshift-target-rescore
#SBATCH --partition=main
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:45:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/logs/target-rescore-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/tmp
export MPLCONFIGDIR=/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/tmp/mpl
export OPENBLAS_NUM_THREADS=1
export RAYON_NUM_THREADS=4
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project --python /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/python python experiments/rescore_target_labels.py
