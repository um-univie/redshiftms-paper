#!/bin/bash
#SBATCH --job-name=astral-link
#SBATCH --partition=main
#SBATCH --nodelist=ds2-03
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/astral_validation/logs/link-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv OMP_NUM_THREADS=4
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/astral_validation
uv run --no-project --with pyopenms==3.6.0 python features.py link /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/astral_validation/features /scr/kaldra/muhlir/projects_old/oxidems/oxidems/tests/Astral
