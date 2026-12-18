#!/bin/bash
#SBATCH --job-name=astral-score
#SBATCH --partition=main
#SBATCH --nodelist=ds2-03
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/astral_validation/logs/score-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/astral_validation
uv run --no-project --with pandas --with numpy python score.py /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/astral_validation \
  /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/results/revision_20261123/astral_validation /scr/kaldra/muhlir/data/mass_spec_data/ALL_GNPS.mgf /scr/kaldra/muhlir/data/mass_spec_data/MSV000093526/metadata/metadata_Astral_RP_pos.csv
