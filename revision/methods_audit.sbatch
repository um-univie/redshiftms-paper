#!/bin/bash
#SBATCH --job-name=redshift-methods-audit
#SBATCH --partition=main
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=00:45:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/logs/audit-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/tmp
export RAYON_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project python experiments/audit_search_methods.py
cd /scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/astral
../sources/astral_figures > ../logs/astral_figure_raw.log 2>&1
