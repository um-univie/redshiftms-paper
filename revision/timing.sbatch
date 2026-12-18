#!/bin/bash
#SBATCH --job-name=redshift-revision-timing
#SBATCH --partition=main
#SBATCH --nodelist=ds5-01
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --cpus-per-task=128
#SBATCH --mem=0
#SBATCH --time=08:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/logs/timing-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/tmp
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project --python /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/python experiments/run_timing.py
