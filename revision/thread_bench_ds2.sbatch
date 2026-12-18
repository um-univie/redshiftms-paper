#!/bin/bash
# Thread scaling old vs new 0.1.3 ingest/write (run_thread_bench.py). Exclusive timing node.
#SBATCH --job-name=thread-bench-ds2
#SBATCH --partition=main
#SBATCH --nodelist=ds2-03
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=0
#SBATCH --time=16:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/thread-bench-ds2-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project python experiments/run_thread_bench.py PXD021518 1,2,4,8,12,24,48 2 inmem_list,inmem_dir,lowmem_dir old=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/bin/redshift-ms-0.1.3-candidate,new=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/bin/redshift-ms-0.1.3-ingestfix
