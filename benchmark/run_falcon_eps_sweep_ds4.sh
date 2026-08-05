#!/usr/bin/env bash
set -uo pipefail

REPO_DIR=/scratch/tbi/muhlir/oxidems_bench_data/ms-cluster-benchmark
# Override with FALCON_ENV=falcon_013 to benchmark upstream falcon 0.1.3.
# The default env installs the XianghuWang-287 fork, which must not be used
# for any number reported as "falcon" in the publication.
ENV_NAME="${FALCON_ENV:-ms_cluster_eval}"
export MAMBA_ROOT_PREFIX="$REPO_DIR/.micromamba"
MAMBA_EXE="$REPO_DIR/.bin/micromamba"
CONDA_PREFIX="$MAMBA_ROOT_PREFIX/envs/$ENV_NAME"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}:$CONDA_PREFIX/lib"
REDSHIFT="/scratch/tbi/muhlir/oxidems_bench_data/src/redshiftms/target/release/redshift-ms"
DATA_ROOT="/scratch/tbi/muhlir/oxidems_bench_data"

# eps=0.1 was already run in full (falcon_vs_redshift_20260803_134758) and
# copied back to kaldra -- reuse those results instead of re-running Falcon
# on PXD021518 a second time at the same eps (its single run there already
# took ~1h53m).
#
# That cached run used the forked falcon, so it MUST NOT be reused when
# sweeping upstream 0.1.3. Set PRIOR_RUN_DIR=none to force every eps to be
# run fresh in the currently selected environment.
PRIOR_RUN_DIR="${PRIOR_RUN_DIR:-$DATA_ROOT/ms-cluster-benchmark/results/falcon_vs_redshift_20260803_134758}"

RESULTS_DEST="$REPO_DIR/results/falcon_eps_sweep_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$RESULTS_DEST"
echo "Results going to $RESULTS_DEST"
echo "$RESULTS_DEST" > "$DATA_ROOT/falcon_eps_sweep_latest.txt"

EPS_VALUES="0.02 0.05 0.1 0.2 0.3 0.5"

run_one() {
    local name="$1" input_dir="$2" eps="$3"
    local out="$RESULTS_DEST/$name/eps_${eps}"

    if [[ "$eps" == "0.1" && -d "$PRIOR_RUN_DIR/$name" ]]; then
        echo "== [$name] eps=$eps: reusing prior full run from $PRIOR_RUN_DIR/$name =="
        mkdir -p "$out"
        cp -r "$PRIOR_RUN_DIR/$name/falcon" "$out/falcon"
        cp -r "$PRIOR_RUN_DIR/$name/redshift" "$out/redshift"
        cp -r "$PRIOR_RUN_DIR/$name/redshift_exact" "$out/redshift_exact"
        return
    fi

    mkdir -p "$out/falcon" "$out/redshift" "$out/redshift_exact"

    echo "== [$name] eps=$eps falcon =="
    ( cd "$out/falcon" && \
      /usr/bin/time -v "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" falcon \
        "$input_dir"/*.mgf falcon_out --export_representatives --eps "$eps" \
        > run.log 2> time.log )
    echo "== [$name] eps=$eps falcon exit_code=$? =="
    grep -E "Elapsed|Maximum resident" "$out/falcon/time.log"

    echo "== [$name] eps=$eps redshift-ms (hashed) =="
    ( cd "$out/redshift" && \
      /usr/bin/time -v "$REDSHIFT" -p proteomics --epsilon "$eps" "$input_dir" -o redshift_out.csv \
        > run.log 2> time.log )
    echo "== [$name] eps=$eps redshift-ms exit_code=$? =="
    grep -E "Elapsed|Maximum resident" "$out/redshift/time.log"

    echo "== [$name] eps=$eps redshift-ms (exact) =="
    ( cd "$out/redshift_exact" && \
      /usr/bin/time -v "$REDSHIFT" -p proteomics --exact --epsilon "$eps" "$input_dir" -o redshift_out_exact.csv \
        > run.log 2> time.log )
    echo "== [$name] eps=$eps redshift-ms exact exit_code=$? =="
    grep -E "Elapsed|Maximum resident" "$out/redshift_exact/time.log"
}

for eps in $EPS_VALUES; do
    run_one "PXD023047" "$DATA_ROOT/PXD023047" "$eps"
done
for eps in $EPS_VALUES; do
    run_one "PXD021518" "$DATA_ROOT/PXD021518" "$eps"
done

echo "DONE. Results in $RESULTS_DEST"
