#!/usr/bin/env bash
# Full-dataset scaling run: all 32 raw-acquisition mgf files in PXD021518.
#
# falcon/redshift-ms are built to scale near-linearly and are cheap;
# Incremental_Clustering (IC) is the scaling wildcard -- at a 260MB/166k
# spectra smoke test it already used ~9.7GB RAM / 660s, and this is ~24x more
# data (~2.6M spectra), so expect a long run (plan for several hours) and
# substantial RAM (tens of GB). Each tool's output is copied back as soon as
# that tool finishes (not just at the end), and a SIGTERM/INT trap rescues
# IC's in-progress output if you Ctrl-C or kill the job mid-run -- otherwise
# an interruption during IC would lose everything, including the
# falcon/redshift-ms results that already succeeded.
#
# Non-SLURM counterpart of the original sbatch_bench/run_bench_full.sbatch --
# runs directly on whatever machine you invoke it on.
#
# Usage: bench/run_bench_full.sh [env_name]
# Requires: setup.sh has been run, and data/mgf/ has been fully populated via
# data/download_data.sh + data/convert_raw_to_mgf.sh (all 32 files).
set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IC_DIR="$REPO_DIR/vendor/Incremental_Clustering"
DATA_DIR="$REPO_DIR/data/mgf"
RESULTS_DEST="$REPO_DIR/results/full_$(date +%Y%m%d_%H%M%S)"
ENV_NAME="${1:-ms_cluster_eval}"

export MAMBA_ROOT_PREFIX="$REPO_DIR/.micromamba"
MAMBA_EXE="$REPO_DIR/.bin/micromamba"
command -v micromamba >/dev/null 2>&1 && MAMBA_EXE="$(command -v micromamba)"
CONDA_PREFIX="$MAMBA_ROOT_PREFIX/envs/$ENV_NAME"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}:$CONDA_PREFIX/lib"

WORK="$(mktemp -d)"
mkdir -p "$WORK/input" "$WORK/mzml" "$WORK/out/falcon" "$WORK/out/redshift" "$WORK/out/ic"
mkdir -p "$RESULTS_DEST"

echo "== copying full PXD021518 raw subset (32 files) into $WORK/input =="
while IFS= read -r base; do
    [[ "$base" =~ ^#.*$ || -z "$base" ]] && continue
    cp -v "$DATA_DIR/${base}.mgf" "$WORK/input/"
done < "$REPO_DIR/data/file_list.txt"
du -sh "$WORK/input"

# Rescue whatever IC has written so far if this script is interrupted
# (Ctrl-C or kill) partway through the IC step.
rescue_ic() {
    echo "== interrupted, rescuing partial IC output =="
    mkdir -p "$RESULTS_DEST/out"
    cp -r "$WORK/out/ic" "$RESULTS_DEST/out/ic_partial" 2>/dev/null || true
    echo "interrupted at $(date), partial IC output copied to ${RESULTS_DEST}/out/ic_partial" >> "$RESULTS_DEST/job_info.txt"
    rm -rf "$WORK"
    exit 143
}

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
mkdir -p "$RESULTS_DEST/out"
cp -r "$WORK/out/falcon" "$RESULTS_DEST/out/"
echo "== falcon results copied back =="

echo "== [2/3] redshift-ms =="
( cd "$WORK/out/redshift" && \
  "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" python3 "$REPO_DIR/tools/mem_monitor.py" \
    "$REPO_DIR/vendor/redshiftms/target/release/redshift-ms" "$WORK/input" --output redshift_out.csv --epsilon 0.1 \
    > run.log 2>&1 )
echo "== redshift-ms exit_code=$? =="
cp -r "$WORK/out/redshift" "$RESULTS_DEST/out/"
echo "== redshift-ms results copied back =="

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
# ones ("already exists, aborting") -- it must run from a dedicated,
# job-local directory, never a shared dir reused across runs.
trap rescue_ic TERM INT
( cd "$WORK/out/ic" && \
  "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" python3 "$REPO_DIR/tools/mem_monitor.py" \
    python3 "$IC_DIR/bin/incremental_clustering_sep_ver.py" \
    --folder "$WORK/mzml" --checkpoint_dir "" \
    --output_dir "$WORK/out/ic" --tool_dir "$IC_DIR/bin" \
    --precursor_tol "20 ppm" --fragment_tol 0.05 \
    --min_mz_range 0 --min_mz 0 --max_mz 30000 --eps 0.1 \
    > "$WORK/out/ic/run.log" 2>&1 )
echo "== Incremental_Clustering exit_code=$? =="
trap - TERM INT

set -e
cp -r "$WORK/out/ic" "$RESULTS_DEST/out/"
echo "$(hostname) $(date)" > "$RESULTS_DEST/job_info.txt"
rm -rf "$WORK"

echo "== done. results at $RESULTS_DEST =="
