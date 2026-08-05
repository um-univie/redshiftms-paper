#!/usr/bin/env bash
#SBATCH --job-name=oxi_eps
#SBATCH --partition=main
#SBATCH --nodelist=ds4-01
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=72
#SBATCH --mem=400G
#SBATCH --time=24:00:00
#SBATCH --output=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/eps_%j.out
#SBATCH --error=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/eps_%j.err
#
# Epsilon sweep for the proteomics preset table.
#
# 6 epsilon values x 3 datasets = 18 clustering runs. Every factor except
# epsilon is pinned to the shipped proteomics preset, so all rows belong in
# one table. epsilon=0.05 and 0.3 are re-run rather than reused from the
# original screen, so the whole published table comes from one node, one
# binary and one evaluator.
#
# Quality metrics only -- no timing is read off this job, so it may share the
# node. It must still not overlap the Falcon timing benchmark, which is why
# that job is submitted with a dependency on this one.
#
# Disk: concurrency 3 (one run per dataset at a time), 24 rayon threads each.
set -uo pipefail

SHARED=/scr/kaldra/muhlir/projects/oxidems
REPRO="$SHARED/oxidems_lib/publication/reproduce"
MANIFESTS="$SHARED/dataset_manifests"
LOCAL=/scratch/tbi/muhlir/oxidems_bench_data
WORK=/scratch/tbi/muhlir/eps_fill
REDSHIFT="$LOCAL/src/redshiftms/target/release/redshift-ms"

BENCH="$LOCAL/ms-cluster-benchmark"
export MAMBA_ROOT_PREFIX="$BENCH/.micromamba"
MAMBA_EXE="$BENCH/.bin/micromamba"
ENV_NAME=ms_cluster_eval

CONCURRENCY=3
export RAYON_NUM_THREADS=24

echo "== epsilon sweep on $(hostname) at $(date) =="
"$REDSHIFT" --version || { echo "FATAL: redshift-ms not runnable"; exit 1; }

HARDLIMIT=$(ulimit -Hn); ulimit -n "$HARDLIMIT" 2>/dev/null || true
echo "ulimit -n $(ulimit -Sn)"

fail() { echo "FATAL: $*"; exit 1; }

for ds in PXD000561 PXD000865 PXD004452; do
    list="$LOCAL/input_lists/${ds}.txt"
    gt="$LOCAL/annotations/${ds}_doe_annotations.csv"
    [ -s "$list" ] || fail "input list missing/empty: $list"
    [ -s "$gt" ]   || fail "ground truth missing/empty: $gt"
    n=$(wc -l < "$list")
    echo "-- $ds: $n input files, ground truth $(stat -c%s "$gt") bytes"
    # every listed file must actually exist on this node
    miss=$(while read -r p; do [ -f "$p" ] || echo "$p"; done < "$list" | wc -l)
    [ "$miss" -eq 0 ] || fail "$ds: $miss listed input files missing on node"
done
echo "-- all inputs verified present on node --"

for ds in PXD000561 PXD000865 PXD004452; do
    OUT="$WORK/$ds"
    mkdir -p "$OUT"
    echo "===================== $ds ====================="

    python3 "$REPRO/generate_epsilon_grid.py" \
        --dataset "$ds" \
        --input-list "$LOCAL/input_lists/${ds}.txt" \
        --out-dir "$OUT" \
        --redshift-bin "$REDSHIFT" || fail "$ds grid generation failed"

    GRID="$OUT/${ds}_epsilon_grid.csv"
    N_ROWS=$(( $(wc -l < "$GRID") - 1 ))
    echo "-- $ds: running $N_ROWS epsilon points (concurrency $CONCURRENCY, $RAYON_NUM_THREADS threads/run)"

    # As-run path. The maintained version of this runner is doe/run_grid.py in
    # this repository; it takes the same flags except --n-rows, which it no
    # longer needs. Use that one for a fresh run.
    "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" python3 \
        "$MANIFESTS/run_all_local.py" \
        --grid-csv "$GRID" \
        --input-list "$LOCAL/input_lists/${ds}.txt" \
        --ground-truth "$LOCAL/annotations/${ds}_doe_annotations.csv" \
        --metrics-dir "$OUT/metrics" \
        --redshift-bin "$REDSHIFT" \
        --n-rows "$N_ROWS" \
        --concurrency "$CONCURRENCY"
    rc=$?
    echo "-- $ds runner exit=$rc, metrics written: $(ls "$OUT/metrics" 2>/dev/null | wc -l)/$N_ROWS"

    # copy results back to shared storage as we go, so a later failure does
    # not lose completed datasets
    DEST="$REPRO/results/eps_fill/$ds"
    mkdir -p "$DEST"
    rsync -a "$OUT/metrics/" "$DEST/metrics/" 2>/dev/null
    cp "$GRID" "$DEST/" 2>/dev/null
    echo "-- $ds results -> $DEST"
done

echo "== epsilon sweep complete $(date) =="
echo "OXI_EPS_DONE"
