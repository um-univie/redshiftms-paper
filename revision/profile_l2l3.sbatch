#!/bin/bash
#SBATCH --job-name=redshift-revision-l2l3
#SBATCH --partition=main
#SBATCH --nodelist=ds5-01
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=128
#SBATCH --mem=0
#SBATCH --time=02:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/profile-l2l3-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/tmp
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project --python /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/python experiments/run_profile_l2l3.py
uv run --no-project --with pandas --with numpy python experiments/summarize_profile_l2l3.py
