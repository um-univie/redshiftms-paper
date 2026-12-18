#!/bin/bash
#SBATCH --job-name=redshift-mtbls1311-audit
#SBATCH --partition=main
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109/logs/audit-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109/tmp
export OPENBLAS_NUM_THREADS=1
mkdir -p "$TMPDIR"
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project --python /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/python python experiments/audit_mtbls1311.py
