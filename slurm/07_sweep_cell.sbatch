#!/usr/bin/env bash
#SBATCH --job-name=oxi_cell
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=200G
#SBATCH --time=08:00:00
#
# One cell of the Falcon-vs-RedshiftMS epsilon sweep: one dataset, one or more
# epsilon values, on whatever node SLURM gives us.
#
# These runs produce cluster assignments for the purity/AUC figure. They are
# NOT timing measurements -- the paper's timings come from the dedicated
# exclusive-node job -- so they do not need a reserved node and can run many
# at once across the cluster. Splitting the sweep this way turns ~12 h of
# serial work into roughly the cost of its slowest single cell.
#
# Required environment:
#   CELL_DATASET   PXD021518 | PXD023047
#   CELL_EPS       space-separated epsilon values
#   SWEEP_DEST     shared output directory (all cells write into one tree)
set -uo pipefail

: "${CELL_DATASET:?set CELL_DATASET}"
: "${CELL_EPS:?set CELL_EPS}"
: "${SWEEP_DEST:?set SWEEP_DEST}"

SHARED=/scr/kaldra/muhlir/projects/oxidems
SRC="$SHARED/../../data/mass_spec_data/${CELL_DATASET}_mgf"
[ -d "$SRC" ] || SRC="/scr/kaldra/muhlir/data/mass_spec_data/${CELL_DATASET}_mgf"
[ -d "$SRC" ] || SRC="/scr/kaldra/muhlir/data/mass_spec_data/${CELL_DATASET}"

# falcon_013 lives in the shared checkout, visible from every node
export MAMBA_ROOT_PREFIX="$SHARED/ms-cluster-benchmark/benchmark/.micromamba"
MAMBA_EXE="$SHARED/ms-cluster-benchmark/benchmark/.bin/micromamba"
FALCON_ENV=falcon_013
# The console script's shebang hardcodes the submit host's path to python,
# which does not exist on compute nodes, so exec of it fails with 126.
# Invoke the interpreter explicitly and pass the script as an argument.
FALCON_PY="$MAMBA_ROOT_PREFIX/envs/$FALCON_ENV/bin/python"
FALCON_BIN="$MAMBA_ROOT_PREFIX/envs/$FALCON_ENV/bin/falcon"

LOCAL="/scratch/tbi/muhlir/sweepcell_${CELL_DATASET}_${SLURM_JOB_ID}"
REDSHIFT="$LOCAL/redshift-ms"

fail() { echo "FATAL: $*"; exit 1; }

echo "== $(hostname) job=$SLURM_JOB_ID dataset=$CELL_DATASET eps='$CELL_EPS' =="
[ -d "$SRC" ] || fail "source data not found for $CELL_DATASET"

"$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$FALCON_ENV" python -c "
import importlib.metadata as md
v = md.version('falcon-ms')
print('falcon-ms', v)
assert v == '0.1.3', f'expected 0.1.3, got {v}'
" || fail "falcon env is not upstream 0.1.3"

mkdir -p "$LOCAL/mgf"
echo "-- staging $(du -sh "$SRC" | cut -f1) to node-local disk"
ionice -c 3 nice -n 19 rsync -a --bwlimit=200m "$SRC"/ "$LOCAL/mgf/" || fail "staging failed"
n_src=$(find "$SRC" -name '*.mgf' | wc -l)
n_dst=$(find "$LOCAL/mgf" -name '*.mgf' | wc -l)
echo "-- staged $n_dst/$n_src mgf files"
[ "$n_dst" -eq "$n_src" ] && [ "$n_dst" -gt 0 ] || fail "staged file count mismatch"

cp "$SHARED/redshiftms/target/release/redshift-ms" "$REDSHIFT" || fail "redshift-ms copy failed"
chmod +x "$REDSHIFT"
"$REDSHIFT" --version || fail "redshift-ms not runnable"

for eps in $CELL_EPS; do
    out="$SWEEP_DEST/$CELL_DATASET/eps_${eps}"
    mkdir -p "$out/falcon" "$out/redshift" "$out/redshift_exact"
    echo "===== $CELL_DATASET eps=$eps ====="

    ( cd "$out/falcon" && /usr/bin/time -v \
        "$FALCON_PY" "$FALCON_BIN" \
        "$LOCAL/mgf"/*.mgf falcon_out --export_representatives --eps "$eps" \
        > run.log 2> time.log )
    echo "-- falcon exit=$?"

    ( cd "$out/redshift" && /usr/bin/time -v \
        "$REDSHIFT" -p proteomics --epsilon "$eps" "$LOCAL/mgf" -o redshift_out.csv \
        > run.log 2> time.log )
    echo "-- redshift hashed exit=$?"

    ( cd "$out/redshift_exact" && /usr/bin/time -v \
        "$REDSHIFT" -p proteomics --exact --epsilon "$eps" "$LOCAL/mgf" -o redshift_out_exact.csv \
        > run.log 2> time.log )
    echo "-- redshift exact exit=$?"

    for t in falcon redshift redshift_exact; do
        f=$(ls "$out/$t"/*_out*.csv 2>/dev/null | head -1)
        if [ -s "$f" ]; then echo "   $t -> $(basename "$f") $(stat -c%s "$f") bytes"
        else echo "   !! $t produced no cluster output at eps=$eps"; fi
    done
done

rm -rf "$LOCAL"
echo "== cell complete $(date) =="
echo "OXI_CELL_DONE $CELL_DATASET"
