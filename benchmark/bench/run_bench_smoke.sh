#!/usr/bin/env bash
# Quick sanity run: falcon, redshift-ms, and Incremental_Clustering on a
# 2-file subset of PXD021518. Not a SLURM job -- runs directly on whatever
# machine you invoke it on. Non-SLURM counterpart of the original
# sbatch_bench/run_bench.sbatch.
#
# Usage: bench/run_bench_smoke.sh [env_name]
# Requires: setup.sh has been run, and data/mgf/ has been populated via
# data/download_data.sh + data/convert_raw_to_mgf.sh.
set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IC_DIR="$REPO_DIR/vendor/Incremental_Clustering"
DATA_DIR="$REPO_DIR/data/mgf"
RESULTS_DEST="$REPO_DIR/results/smoke_$(date +%Y%m%d_%H%M%S)"
ENV_NAME="${1:-ms_cluster_eval}"

export MAMBA_ROOT_PREFIX="$REPO_DIR/.micromamba"
MAMBA_EXE="$REPO_DIR/.bin/micromamba"
command -v micromamba >/dev/null 2>&1 && MAMBA_EXE="$(command -v micromamba)"
CONDA_PREFIX="$MAMBA_ROOT_PREFIX/envs/$ENV_NAME"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}:$CONDA_PREFIX/lib"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK/input" "$WORK/mzml" "$WORK/out/falcon" "$WORK/out/redshift" "$WORK/out/ic"
mkdir -p "$RESULTS_DEST"

SUBSET_FILES=($(head -n 2 "$REPO_DIR/data/file_list.txt" | grep -v '^#'))
echo "== copying 2-file smoke subset into $WORK/input =="
for base in "${SUBSET_FILES[@]}"; do
    cp -v "$DATA_DIR/${base}.mgf" "$WORK/input/"
done
du -sh "$WORK/input"

# A "no clusters found" exit from one tool is a valid outcome, not a crash --
# it must not abort the other two steps or skip the results copy-back.
set +e

echo "== [1/3] falcon =="
( cd "$WORK/out/falcon" && \
  "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" python3 "$REPO_DIR/tools/mem_monitor.py" \
    falcon "$WORK"/input/*.mgf falcon_out \
    --export_representatives \
    --precursor_tol 20 ppm --fragment_tol 0.05 \
    --min_mz_range 0 --min_mz 0 --max_mz 30000 --eps 0.1 \
    > run.log 2>&1 )
echo "== falcon exit_code=$? =="

echo "== [2/3] redshift-ms =="
( cd "$WORK/out/redshift" && \
  "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" python3 "$REPO_DIR/tools/mem_monitor.py" \
    "$REPO_DIR/vendor/redshiftms/target/release/redshift-ms" "$WORK/input" --output redshift_out.csv --epsilon 0.1 \
    > run.log 2>&1 )
echo "== redshift-ms exit_code=$? =="

set -e
echo "== converting mgf -> mzML for Incremental_Clustering =="
for f in "$WORK/input"/*.mgf; do
    base=$(basename "$f" .mgf)
    "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" python3 "$REPO_DIR/tools/mgf_to_mzml.py" "$f" "$WORK/mzml/${base}.mzML"
done
set +e

echo "== [3/3] Incremental_Clustering =="
# incremental_clustering_sep_ver.py's internal falcon call writes
# falcon.csv/falcon.mgf relative to CWD and refuses to overwrite pre-existing
# ones -- it must run from a dedicated, job-local directory.
( cd "$WORK/out/ic" && \
  "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" python3 "$REPO_DIR/tools/mem_monitor.py" \
    python3 "$IC_DIR/bin/incremental_clustering_sep_ver.py" \
    --folder "$WORK/mzml" --checkpoint_dir "" \
    --output_dir "$WORK/out/ic" --tool_dir "$IC_DIR/bin" \
    --precursor_tol "20 ppm" --fragment_tol 0.05 \
    --min_mz_range 0 --min_mz 0 --max_mz 30000 --eps 0.1 \
    > "$WORK/out/ic/run.log" 2>&1 )
echo "== Incremental_Clustering exit_code=$? =="

set -e
cp -r "$WORK/out" "$RESULTS_DEST/"
echo "$(hostname) $(date)" > "$RESULTS_DEST/job_info.txt"

echo "== done. results at $RESULTS_DEST =="
