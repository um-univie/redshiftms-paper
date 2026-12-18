#!/bin/bash
#SBATCH --job-name=redshift-scaling-profile
#SBATCH --partition=main
#SBATCH --nodelist=ds2-03
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=0
#SBATCH --time=04:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/scaling-profile-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/tmp
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project python experiments/run_scaling_profile.py 1,2,4,8,12,24,48 2 inmem_dir,inmem,lowmem_dir
