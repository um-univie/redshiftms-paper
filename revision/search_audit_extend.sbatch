#!/bin/bash
#SBATCH --job-name=redshift-search-headers
#SBATCH --partition=main
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/logs/search-headers-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/tmp
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project python experiments/extend_search_audit.py
