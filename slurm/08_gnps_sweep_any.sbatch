#!/usr/bin/env bash
#SBATCH --job-name=oxi_gnps
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=250G
#SBATCH --time=08:00:00
#
# ALL_GNPS epsilon sweep against upstream falcon 0.1.3.
# Cluster-quality output only, no timing is read off this job, so it runs on
# any free node rather than the reserved benchmarking node.
set -uo pipefail
SHARED=/scr/kaldra/muhlir/projects/oxidems
GNPS_SRC="$SHARED/dataset_manifests/metabolomics/gnps/mgf"
export MAMBA_ROOT_PREFIX="$SHARED/ms-cluster-benchmark/benchmark/.micromamba"
MAMBA_EXE="$SHARED/ms-cluster-benchmark/benchmark/.bin/micromamba"
FALCON_ENV=falcon_013
# The console script's shebang hardcodes the submit host's path to python,
# which does not exist on compute nodes, so exec of it fails with 126.
# Invoke the interpreter explicitly and pass the script as an argument.
FALCON_PY="$MAMBA_ROOT_PREFIX/envs/$FALCON_ENV/bin/python"
FALCON_BIN="$MAMBA_ROOT_PREFIX/envs/$FALCON_ENV/bin/falcon"
LOCAL="/scratch/tbi/muhlir/gnps_sweep_$SLURM_JOB_ID"
REDSHIFT="$LOCAL/redshift-ms"
DEST="${SWEEP_DEST:?set SWEEP_DEST}/ALL_GNPS"

fail() { echo "FATAL: $*"; exit 1; }
echo "== $(hostname) job=$SLURM_JOB_ID =="
[ -d "$GNPS_SRC" ] || fail "GNPS mgf dir not found: $GNPS_SRC"
"$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$FALCON_ENV" python -c "
import importlib.metadata as md
v=md.version('falcon-ms'); print('falcon-ms',v)
assert v=='0.1.3', f'expected 0.1.3, got {v}'" || fail "falcon env is not 0.1.3"

mkdir -p "$LOCAL/mgf"
ionice -c 3 nice -n 19 rsync -a --bwlimit=200m "$GNPS_SRC"/ "$LOCAL/mgf/" || fail "staging failed"
n_src=$(find "$GNPS_SRC" -name '*.mgf'|wc -l); n_dst=$(find "$LOCAL/mgf" -name '*.mgf'|wc -l)
echo "staged $n_dst/$n_src mgf files"
[ "$n_dst" -eq "$n_src" ] && [ "$n_dst" -gt 0 ] || fail "staged count mismatch"
cp "$SHARED/redshiftms/target/release/redshift-ms" "$REDSHIFT" && chmod +x "$REDSHIFT" || fail "binary copy failed"

for eps in 0.02 0.05 0.1 0.2 0.3 0.5; do
    out="$DEST/eps_${eps}"; mkdir -p "$out/falcon" "$out/redshift"
    echo "===== ALL_GNPS eps=$eps ====="
    ( cd "$out/falcon" && /usr/bin/time -v "$FALCON_PY" "$FALCON_BIN" "$LOCAL/mgf"/*.mgf falcon_out --export_representatives --eps "$eps" > run.log 2> time.log )
    echo "-- falcon exit=$?"
    ( cd "$out/redshift" && /usr/bin/time -v "$REDSHIFT" -p metabolomics --epsilon "$eps" \
        "$LOCAL/mgf" -o redshift_out.csv > run.log 2> time.log )
    echo "-- redshift exit=$?"
    for t in falcon redshift; do
        f=$(ls "$out/$t"/*_out*.csv 2>/dev/null|head -1)
        [ -s "$f" ] && echo "   $t -> $(stat -c%s "$f") bytes" || echo "   !! $t no output at eps=$eps"
    done
done
rm -rf "$LOCAL"
echo "OXI_GNPS_DONE"
