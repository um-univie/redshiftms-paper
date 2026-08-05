#!/usr/bin/env bash
# Falcon vs redshift-ms comparison for main.tex Figure 1 / Results timing
# numbers, on PXD023047 and PXD021518 (already local, no download needed).
# Deliberately does NOT run Incremental_Clustering: main.tex's Results text
# only compares against Falcon ("we benchmarked our optimized clustering
# workflow against Falcon ... using its default settings"), and a full IC
# run costs several hours per bench/run_bench_full.sh's own header comment
# for no text this reproduces.
#
# Falcon is run with NO tolerance/eps overrides (true Falcon CLI defaults,
# matching "using its default settings" in main.tex). redshift-ms is run
# with the proteomics preset (matches the Arabidopsis proteomics data; same
# preset used elsewhere this session) at its own default eps/hash-size.
set -uo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENV_NAME=ms_cluster_eval
export MAMBA_ROOT_PREFIX="$REPO_DIR/.micromamba"
MAMBA_EXE="$REPO_DIR/.bin/micromamba"
CONDA_PREFIX="$MAMBA_ROOT_PREFIX/envs/$ENV_NAME"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}:$CONDA_PREFIX/lib"
REDSHIFT="/scratch/muhlir/projects/oxidems/redshiftms/target-cluster/release/redshift-ms"

RESULTS_DEST="$REPO_DIR/results/falcon_vs_redshift_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$RESULTS_DEST"

run_dataset() {
    local name="$1" input_dir="$2"
    local out="$RESULTS_DEST/$name"
    mkdir -p "$out/falcon" "$out/redshift"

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
    mkdir -p "$out/redshift_exact"
    ( cd "$out/redshift_exact" && \
      /usr/bin/time -v "$REDSHIFT" -p proteomics --exact "$input_dir" -o redshift_out_exact.csv \
        > run.log 2> time.log )
    echo "== [$name] redshift-ms exact exit_code=$? =="
    grep -E "Elapsed|Maximum resident" "$out/redshift_exact/time.log"
}

run_dataset "PXD023047" "/scratch/muhlir/projects/oxidems/oxidems_lib/tests/PXD023047"
run_dataset "PXD021518" "/scratch/muhlir/projects/oxidems/oxidems_lib/tests/PXD021518"

echo "DONE. Results in $RESULTS_DEST"
echo "$RESULTS_DEST" > /tmp/falcon_vs_redshift_latest.txt
