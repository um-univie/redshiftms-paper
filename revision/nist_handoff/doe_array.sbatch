#!/usr/bin/env bash
# Example only: adapt partition, time, memory and array bounds to your scheduler.
#SBATCH --job-name=nist-redshift-doe
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --array=0-23%4
set -euo pipefail
: "${NIST_PACKAGE:?Export package directory before submission}"
: "${NIST_WORK:?Export prepared work directory before submission}"
: "${NIST_BINARY:?Export executable path before submission}"
: "${UV_CACHE_DIR:?Export a writable uv cache directory}"
# Array 0-2 = pilot, 0-23 = epsilon-hash, 0-256 = factorial, 0-71 = features.
# For custom designs, `doe.py plan --design custom --design-file F` prints the range.
# Supply an absolute --output path to sbatch, under your artifact directory.
printf -v nist_cell 'cell_%03d' "$SLURM_ARRAY_TASK_ID"
uv run --no-project python "$NIST_PACKAGE/doe.py" run \
  --work "$NIST_WORK" --binary "$NIST_BINARY" \
  --threads "$SLURM_CPUS_PER_TASK" --cell "$nist_cell" --resume
# Run `doe.py collect --work "$NIST_WORK"` separately after the array finishes.
