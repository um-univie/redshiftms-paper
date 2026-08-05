#!/usr/bin/env bash
# Resumes run_gnps_falcon_sweep_ds4.sh: eps=0.02/0.05/0.1/0.2 already
# completed cleanly in RESULTS_DEST (see that run's log) before the parent
# job hit its walltime limit and got cancelled mid-way through eps=0.3
# falcon. Only runs the missing eps=0.3/0.5, into the SAME results dir, so
# the final dataset is complete and directly comparable.
set -uo pipefail

REPO_DIR=/scratch/tbi/muhlir/oxidems_bench_data/ms-cluster-benchmark
ENV_NAME=ms_cluster_eval
export MAMBA_ROOT_PREFIX="$REPO_DIR/.micromamba"
MAMBA_EXE="$REPO_DIR/.bin/micromamba"
CONDA_PREFIX="$MAMBA_ROOT_PREFIX/envs/$ENV_NAME"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}:$CONDA_PREFIX/lib"
REDSHIFT="/scratch/tbi/muhlir/oxidems_bench_data/src/redshiftms/target/release/redshift-ms"
GNPS_DIR="/scratch/tbi/muhlir/oxidems_bench_data/gnps_mgf"
GROUND_TRUTH="/scratch/tbi/muhlir/oxidems_bench_data/gnps_ground_truth.csv"

RESULTS_DEST="/scratch/tbi/muhlir/oxidems_bench_data/ms-cluster-benchmark/results/gnps_falcon_sweep_20260804_092124"
echo "Resuming into $RESULTS_DEST"

EPS_VALUES="0.3 0.5"

for eps in $EPS_VALUES; do
    out="$RESULTS_DEST/eps_${eps}"
    mkdir -p "$out/falcon" "$out/redshift" "$out/redshift_exact"

    echo "== eps=$eps falcon =="
    ( cd "$out/falcon" && \
      /usr/bin/time -v "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" falcon \
        "$GNPS_DIR"/*.mgf falcon_out --export_representatives --eps "$eps" \
        > run.log 2> time.log )
    echo "== eps=$eps falcon exit_code=$? =="
    grep -E "Elapsed|Maximum resident" "$out/falcon/time.log"
    python3 "$REPO_DIR/doe/evaluate_clustering.py" \
        -i "$out/falcon/falcon_out.csv" -d "$GROUND_TRUTH" --identity-column InChIKey \
        --out-summary "$out/falcon/purity_summary.csv" --out-identity "$out/falcon/completeness_summary.csv" \
        > "$out/falcon/metrics.log" 2>&1
    cat "$out/falcon/metrics.log"

    echo "== eps=$eps redshift-ms (hashed) =="
    ( cd "$out/redshift" && \
      /usr/bin/time -v "$REDSHIFT" -p metabolomics --epsilon "$eps" "$GNPS_DIR" -o redshift_out.csv \
        > run.log 2> time.log )
    echo "== eps=$eps redshift-ms exit_code=$? =="
    grep -E "Elapsed|Maximum resident" "$out/redshift/time.log"
    python3 "$REPO_DIR/doe/evaluate_clustering.py" \
        -i "$out/redshift/redshift_out.csv" -d "$GROUND_TRUTH" --identity-column InChIKey \
        --out-summary "$out/redshift/purity_summary.csv" --out-identity "$out/redshift/completeness_summary.csv" \
        > "$out/redshift/metrics.log" 2>&1
    cat "$out/redshift/metrics.log"

    echo "== eps=$eps redshift-ms (exact) =="
    ( cd "$out/redshift_exact" && \
      /usr/bin/time -v "$REDSHIFT" -p metabolomics --exact --epsilon "$eps" "$GNPS_DIR" -o redshift_out_exact.csv \
        > run.log 2> time.log )
    echo "== eps=$eps redshift-ms exact exit_code=$? =="
    grep -E "Elapsed|Maximum resident" "$out/redshift_exact/time.log"
    python3 "$REPO_DIR/doe/evaluate_clustering.py" \
        -i "$out/redshift_exact/redshift_out_exact.csv" -d "$GROUND_TRUTH" --identity-column InChIKey \
        --out-summary "$out/redshift_exact/purity_summary.csv" --out-identity "$out/redshift_exact/completeness_summary.csv" \
        > "$out/redshift_exact/metrics.log" 2>&1
    cat "$out/redshift_exact/metrics.log"
done

echo "RESUME_DONE. Results in $RESULTS_DEST"
