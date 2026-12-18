#!/bin/bash
#SBATCH --job-name=redshift-revision-haswell
#SBATCH --partition=main
#SBATCH --nodelist=ds2-03
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=0
#SBATCH --time=04:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/profile-haswell-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/tmp
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project --python /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/python experiments/run_profile_haswell.py
uv run --no-project --with pandas --with numpy python experiments/summarize_profile_haswell.py
