#!/bin/bash
# Array job: feature detection per Astral run (48), then `sbatch --dependency` the link stage.
#SBATCH --job-name=astral-feat
#SBATCH --partition=main
#SBATCH --nodelist=ds2-03
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-47%12
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/astral_validation/logs/feat-%A_%a.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv OMP_NUM_THREADS=2
T=/scr/kaldra/muhlir/projects_old/oxidems/oxidems/tests/Astral
MZ=/scr/kaldra/muhlir/data/mass_spec_data/MSV000093526_mzML
OUT=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/astral_validation/features
RUN=$(ls $T/*.mgf | sort | sed -n "$((SLURM_ARRAY_TASK_ID+1))p" | xargs basename | sed 's/\.mgf$//')
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/astral_validation
uv run --no-project --with pyopenms==3.6.0 python features.py detect $MZ/$RUN.mzML $OUT
