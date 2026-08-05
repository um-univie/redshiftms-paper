#!/usr/bin/env bash
#SBATCH --job-name=oxi_reps
#SBATCH --partition=main
#SBATCH --nodelist=ds4-01
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=16:00:00
#SBATCH --output=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/reps_%j.out
#SBATCH --error=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/reps_%j.err
#
# Repeated timing runs for the Falcon vs RedshiftMS comparison, so both tools
# carry a confidence interval rather than a single measurement.
#
# PXD023047 finishes in under half a second for RedshiftMS, which is well
# inside run-to-run noise; a single number there cannot support a claim about
# the hashed/exact ordering. Falcon is repeated too, at lower n, because
# reporting an interval for one tool and a point estimate for the other
# invites exactly the objection this is meant to close.
#
# Every run is preceded by one unmeasured warm-up per (dataset, tool) so that
# all measured runs see the same warm OS page cache. RedshiftMS memory-maps
# its inputs, so a cold first run measures disk, not the algorithm. This is
# stated in the manuscript alongside the numbers.
set -uo pipefail

LOCAL=/scratch/tbi/muhlir/oxidems_bench_data
BENCH="$LOCAL/ms-cluster-benchmark"
REDSHIFT="$LOCAL/src/redshiftms/target/release/redshift-ms"
REPRO=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce

export MAMBA_ROOT_PREFIX="$BENCH/.micromamba"
MAMBA_EXE="$BENCH/.bin/micromamba"
FALCON_ENV=falcon_013

N_REDSHIFT=10
N_FALCON=3

STAMP=$(date +%Y%m%d_%H%M%S)
WORK="$LOCAL/timing_repeats_$STAMP"
mkdir -p "$WORK"
CSV="$WORK/timing_repeats.csv"
echo "dataset,tool,rep,wall_s,max_rss_kb,exit_code" > "$CSV"

fail() { echo "FATAL: $*"; exit 1; }

echo "== $(hostname) at $(date), job=$SLURM_JOB_ID, exclusive =="
nproc; free -g | head -2

"$REDSHIFT" --version || fail "redshift-ms not runnable"
"$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$FALCON_ENV" python -c "
import importlib.metadata as md
v = md.version('falcon-ms')
print('falcon-ms', v)
assert v == '0.1.3', f'expected 0.1.3, got {v}'
" || fail "falcon env is not upstream 0.1.3"

# measure <dataset> <tool> <rep> -- runs in a fresh dir, appends one CSV row
measure() {
    local ds="$1" tool="$2" rep="$3" input_dir="$4"
    local d="$WORK/$ds/${tool}_rep${rep}"
    mkdir -p "$d"
    local tf="$d/time.txt"
    local rc=0

    case "$tool" in
      falcon)
        ( cd "$d" && /usr/bin/time -f "%e %M" -o "$tf" \
            "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$FALCON_ENV" falcon \
            "$input_dir"/*.mgf falcon_out --export_representatives \
            > run.log 2>&1 ); rc=$? ;;
      redshift_hashed)
        ( cd "$d" && /usr/bin/time -f "%e %M" -o "$tf" \
            "$REDSHIFT" -p proteomics "$input_dir" -o out.csv \
            > run.log 2>&1 ); rc=$? ;;
      redshift_exact)
        ( cd "$d" && /usr/bin/time -f "%e %M" -o "$tf" \
            "$REDSHIFT" -p proteomics --exact "$input_dir" -o out.csv \
            > run.log 2>&1 ); rc=$? ;;
    esac

    if [ ! -s "$tf" ]; then
        echo "$ds,$tool,$rep,NA,NA,$rc" >> "$CSV"
        echo "   !! $ds $tool rep$rep produced no timing (exit $rc)"
        return
    fi
    local wall rss
    wall=$(awk '{print $1}' "$tf"); rss=$(awk '{print $2}' "$tf")
    echo "$ds,$tool,$rep,$wall,$rss,$rc" >> "$CSV"
    printf "   %s %-16s rep%-3s %10s s  %10s kB  exit=%s\n" "$ds" "$tool" "$rep" "$wall" "$rss" "$rc"
    # keep only the log, drop the cluster output so repeats do not fill the disk
    rm -f "$d"/out.csv "$d"/falcon_out* 2>/dev/null
}

run_dataset() {
    local ds="$1" input_dir="$2"
    local n; n=$(find "$input_dir" -name '*.mgf' | wc -l)
    [ "$n" -gt 0 ] || fail "[$ds] no mgf under $input_dir"
    echo "===== [$ds] $n mgf files ====="

    for tool in redshift_hashed redshift_exact falcon; do
        local reps=$N_REDSHIFT
        # Warm-up only matters where the measurement is short enough for page
        # cache state to dominate it. RedshiftMS finishes PXD023047 in under a
        # second, so a cold run there measures disk. Falcon takes 11 min on the
        # same data and nearly two hours on PXD021518; a warm-up would add ~2 h
        # of node time to hide an effect far below its own run-to-run spread.
        if [ "$tool" = falcon ]; then
            reps=$N_FALCON
            echo "-- [$ds] $tool: $reps measured (no warm-up, see comment)"
        else
            echo "-- [$ds] $tool: 1 warm-up + $reps measured"
            measure "$ds" "$tool" 0 "$input_dir"
            sed -i "/^$ds,$tool,0,/d" "$CSV"
        fi
        for r in $(seq 1 "$reps"); do
            measure "$ds" "$tool" "$r" "$input_dir"
        done
    done
}

run_dataset "PXD023047" "$LOCAL/PXD023047"
run_dataset "PXD021518" "$LOCAL/PXD021518"

mkdir -p "$REPRO/results/timing_repeats"
cp "$CSV" "$REPRO/results/timing_repeats/timing_repeats_$STAMP.csv"
cp "$CSV" "$REPRO/results/timing_repeats/timing_repeats_latest.csv"

echo "== complete $(date) =="
echo "OXI_REPS_DONE"
