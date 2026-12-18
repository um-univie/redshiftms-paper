#!/bin/bash
#SBATCH --job-name=redshift-ablation
#SBATCH --partition=main
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/logs/ablation-%j.log
set -euo pipefail
export RAYON_NUM_THREADS=8
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/tmp
ROOT=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109
BIN=$ROOT/target/release/revision-harness
sha256sum "$BIN" > "$ROOT/logs/harness-sha256.txt"
"$BIN" /scr/kaldra/muhlir/data/mass_spec_data/PXD023047_mgf "$ROOT/ablation/PXD023047" proteomics
"$BIN" /scr/kaldra/muhlir/projects_old/oxidems/oxidems/tests/PXD021518 "$ROOT/audit/PXD021518" proteomics audit
"$BIN" /scr/kaldra/muhlir/projects_old/oxidems/oxidems/tests/Astral "$ROOT/audit/Astral" metabolomics audit
if command -v perf >/dev/null 2>&1; then
  perf stat -e cycles,instructions,L1-dcache-loads,L1-dcache-load-misses,LLC-loads,LLC-load-misses -- true > "$ROOT/logs/perf-probe.txt" 2>&1 || true
else
  printf '%s\n' 'BLOCKED: perf executable not installed on this compute node.' > "$ROOT/logs/perf-probe.txt"
fi
