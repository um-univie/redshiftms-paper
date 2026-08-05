#!/usr/bin/env bash
#SBATCH --job-name=oxi_falcon
#SBATCH --partition=main
#SBATCH --nodelist=ds4-01
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=24:00:00
#SBATCH --output=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/falcon_%j.out
#SBATCH --error=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/falcon_%j.err
#
# Falcon vs RedshiftMS timing and memory, on an exclusively reserved node.
#
# Two things differ from the earlier ms-cluster-benchmark run:
#
#  1. falcon comes from the falcon_013 environment (upstream falcon-ms==0.1.3
#     from PyPI), NOT from ms_cluster_eval, which installs the third-party
#     fork github.com/XianghuWang-287/falcon@public-version reporting itself
#     as 0.1.dev136+g354efc8f5. Only the former is what the manuscript cites.
#
#  2. --exclusive, so the timings are not shared with anything else. Nothing
#     else may run on this node while this job does; that is the whole point.
set -uo pipefail

LOCAL=/scratch/tbi/muhlir/oxidems_bench_data
BENCH="$LOCAL/ms-cluster-benchmark"
REDSHIFT="$LOCAL/src/redshiftms/target/release/redshift-ms"
REPRO=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce

export MAMBA_ROOT_PREFIX="$BENCH/.micromamba"
MAMBA_EXE="$BENCH/.bin/micromamba"
FALCON_ENV=falcon_013

STAMP=$(date +%Y%m%d_%H%M%S)
OUTROOT="$LOCAL/falcon013_vs_redshift_$STAMP"
mkdir -p "$OUTROOT"

fail() { echo "FATAL: $*"; exit 1; }

echo "== $(hostname) at $(date), exclusive=$SLURM_JOB_ID =="
nproc; free -g | head -2

echo "== tool versions =="
"$REDSHIFT" --version || fail "redshift-ms not runnable"
"$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$FALCON_ENV" python -c "
import importlib.metadata as md
v = md.version('falcon-ms')
print('falcon-ms', v)
assert v == '0.1.3', f'expected falcon-ms 0.1.3, got {v}'
import json, pathlib
" || fail "falcon env is not upstream 0.1.3"

# Guard against the fork sneaking back in: a PyPI wheel install has no
# direct_url.json pointing at a git remote.
"$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$FALCON_ENV" python - <<'PY' || fail "falcon provenance check failed"
import glob, json, os, sys
hits = glob.glob(os.path.join(
    os.path.dirname(os.__file__), "site-packages", "falcon_ms-*.dist-info", "direct_url.json"))
for h in hits:
    info = json.load(open(h))
    print("direct_url:", info)
    if "git" in json.dumps(info):
        sys.exit("falcon installed from a git remote, not PyPI")
print("falcon provenance OK (no git direct_url)")
PY

run_dataset() {
    local name="$1" input_dir="$2"
    local out="$OUTROOT/$name"
    mkdir -p "$out/falcon" "$out/redshift" "$out/redshift_exact"
    local n; n=$(find "$input_dir" -name '*.mgf' | wc -l)
    [ "$n" -gt 0 ] || fail "[$name] no mgf files under $input_dir"
    echo "===== [$name] $n mgf files ====="

    echo "-- [$name] falcon 0.1.3 (default settings)"
    ( cd "$out/falcon" && \
      /usr/bin/time -v "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$FALCON_ENV" falcon \
        "$input_dir"/*.mgf falcon_out --export_representatives \
        > run.log 2> time.log )
    echo "-- [$name] falcon exit=$?"
    grep -E "Elapsed \(wall|Maximum resident" "$out/falcon/time.log"

    echo "-- [$name] redshift-ms (proteomics preset, hashed)"
    ( cd "$out/redshift" && \
      /usr/bin/time -v "$REDSHIFT" -p proteomics "$input_dir" -o redshift_out.csv \
        > run.log 2> time.log )
    echo "-- [$name] redshift-ms exit=$?"
    grep -E "Elapsed \(wall|Maximum resident" "$out/redshift/time.log"

    echo "-- [$name] redshift-ms (proteomics preset, --exact)"
    ( cd "$out/redshift_exact" && \
      /usr/bin/time -v "$REDSHIFT" -p proteomics --exact "$input_dir" -o redshift_out_exact.csv \
        > run.log 2> time.log )
    echo "-- [$name] redshift-ms exact exit=$?"
    grep -E "Elapsed \(wall|Maximum resident" "$out/redshift_exact/time.log"
}

run_dataset "PXD023047" "$LOCAL/PXD023047"
run_dataset "PXD021518" "$LOCAL/PXD021518"

mkdir -p "$REPRO/results/falcon013"
rsync -a --exclude='*_out*' "$OUTROOT/" "$REPRO/results/falcon013/$STAMP/" 2>/dev/null
echo "$OUTROOT" > "$LOCAL/falcon013_vs_redshift_latest.txt"

echo "== complete $(date), results in $OUTROOT =="
echo "OXI_FALCON_DONE"
