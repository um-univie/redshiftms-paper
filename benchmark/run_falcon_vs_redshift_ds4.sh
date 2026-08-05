#!/usr/bin/env bash
set -uo pipefail

REPO_DIR=/scratch/tbi/muhlir/oxidems_bench_data/ms-cluster-benchmark
ENV_NAME=ms_cluster_eval
export MAMBA_ROOT_PREFIX="$REPO_DIR/.micromamba"
MAMBA_EXE="$REPO_DIR/.bin/micromamba"
CONDA_PREFIX="$MAMBA_ROOT_PREFIX/envs/$ENV_NAME"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}:$CONDA_PREFIX/lib"
REDSHIFT="/scratch/tbi/muhlir/oxidems_bench_data/src/redshiftms/target/release/redshift-ms"
DATA_ROOT="/scratch/tbi/muhlir/oxidems_bench_data"

RESULTS_DEST="$REPO_DIR/results/falcon_vs_redshift_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$RESULTS_DEST"

run_dataset() {
    local name="$1" input_dir="$2"
    local out="$RESULTS_DEST/$name"
    mkdir -p "$out/falcon" "$out/redshift" "$out/redshift_exact"

    echo "== [$name] falcon (default settings) =="
    ( cd "$out/falcon" && \
      /usr/bin/time -v "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" falcon \
        "$input_dir"/*.mgf falcon_out --export_representatives \
        > run.log 2> time.log )
    echo "== [$name] falcon exit_code=$? =="
    grep -E "Elapsed|Maximum resident" "$out/falcon/time.log"

    echo "== [$name] redshift-ms (proteomics preset, default eps/hash) =="
    ( cd "$out/redshift" && \
      /usr/bin/time -v "$REDSHIFT" -p proteomics "$input_dir" -o redshift_out.csv \
        > run.log 2> time.log )
    echo "== [$name] redshift-ms exit_code=$? =="
    grep -E "Elapsed|Maximum resident" "$out/redshift/time.log"

    echo "== [$name] redshift-ms (proteomics preset, --exact) =="
    ( cd "$out/redshift_exact" && \
      /usr/bin/time -v "$REDSHIFT" -p proteomics --exact "$input_dir" -o redshift_out_exact.csv \
        > run.log 2> time.log )
    echo "== [$name] redshift-ms exact exit_code=$? =="
    grep -E "Elapsed|Maximum resident" "$out/redshift_exact/time.log"
}

run_dataset "PXD023047" "$DATA_ROOT/PXD023047"
run_dataset "PXD021518" "$DATA_ROOT/PXD021518"

echo "DONE. Results in $RESULTS_DEST"
echo "$RESULTS_DEST" > /scratch/tbi/muhlir/oxidems_bench_data/falcon_vs_redshift_latest.txt
