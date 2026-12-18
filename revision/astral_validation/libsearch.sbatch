#!/bin/bash
# libsearch.sbatch prep  |  sbatch --array=0-47 libsearch.sbatch search
#SBATCH --job-name=astral-lib
#SBATCH --partition=main
#SBATCH --nodelist=ds2-03
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/astral_validation/logs/lib-%x-%A_%a.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv NUMBA_CACHE_DIR=/scr/kaldra/muhlir/cache/numba
O=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/astral_validation/lib
T=/scr/kaldra/muhlir/projects_old/oxidems/oxidems/tests/Astral
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/astral_validation
R="uv run --no-project --with numba==0.62.1 --with numpy --with rdkit==2025.9.1 python"
if [ "$1" = prep ]; then $R libsearch.py prep /scr/kaldra/muhlir/data/mass_spec_data/ALL_GNPS.mgf $O
else F=$(ls $T/*.mgf | sort | sed -n "$((SLURM_ARRAY_TASK_ID+1))p"); $R libsearch.py search $O $F; fi
