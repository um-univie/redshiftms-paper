#!/bin/bash
#SBATCH --job-name=acq-mode
#SBATCH --partition=main
#SBATCH --nodelist=ds2-03
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/acq-mode-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
D=/scr/kaldra/muhlir/data/mass_spec_data
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments
uv run --no-project python acquisition_mode_audit.py /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/acq_mode/acquisition_mode.csv \
  "PXD023047=$D/PXD023047_mgf/*.mgf" \
  "PXD021518=/scr/kaldra/muhlir/projects_old/oxidems/oxidems/tests/PXD021518/*.mgf" \
  "PXD000561=$D/PXD000561_mgf/**/*.mgf" \
  "PXD000865=$D/PXD000865_mgf/**/*.mgf" \
  "PXD004452=$D/PXD004452/**/*.mgf" \
  "MSV000093526=/scr/kaldra/muhlir/projects_old/oxidems/oxidems/tests/Astral/*.mgf"
touch /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/acq_mode/COMPLETE
