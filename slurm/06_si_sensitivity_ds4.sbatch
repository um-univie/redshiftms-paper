#!/usr/bin/env bash
#SBATCH --job-name=oxi_si
#SBATCH --partition=main
#SBATCH --nodelist=ds4-01
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=04:00:00
#SBATCH --output=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/si_%j.out
#SBATCH --error=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/si_%j.err
#
# Regenerate the two Supporting Information parameter-sensitivity tables on
# the same node as every other timing in the paper.
#
# Both tables were previously measured on a third machine (Intel Core
# i7-13700), which is why SI reports ~0.20 s for PXD023047 where the main
# text reports ~0.42 s on the Xeon Gold 6230 node: the difference is CPU
# clock, not a discrepancy in the software. Once the main text's timings all
# come from this node, that split becomes an unexplained inconsistency in the
# reader's eyes, so the SI measurements move here too.
#
# Each configuration is repeated, because a single sub-second measurement
# cannot distinguish configurations that differ by tens of milliseconds.
set -uo pipefail

LOCAL=/scratch/tbi/muhlir/oxidems_bench_data
REDSHIFT="$LOCAL/src/redshiftms/target/release/redshift-ms"
REPRO=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce
INPUT="$LOCAL/PXD023047"

N_REPS=5
STAMP=$(date +%Y%m%d_%H%M%S)
WORK="$LOCAL/si_sensitivity_$STAMP"
mkdir -p "$WORK"
CSV="$WORK/si_sensitivity.csv"
echo "table,epsilon,hash_size,rep,wall_s,max_rss_kb,spectra_clustered,exit_code" > "$CSV"

echo "== $(hostname) at $(date), job=$SLURM_JOB_ID, exclusive =="
"$REDSHIFT" --version || { echo "FATAL: redshift-ms not runnable"; exit 1; }
n=$(find "$INPUT" -name '*.mgf' | wc -l)
[ "$n" -gt 0 ] || { echo "FATAL: no mgf under $INPUT"; exit 1; }
echo "PXD023047: $n mgf files"

# run <table> <epsilon> <hash_size> <rep>
run_one() {
    local table="$1" eps="$2" hash="$3" rep="$4"
    local d="$WORK/${table}_eps${eps}_m${hash}_rep${rep}"
    mkdir -p "$d"
    ( cd "$d" && /usr/bin/time -f "%e %M" -o time.txt \
        "$REDSHIFT" -p proteomics --epsilon "$eps" --hash-size "$hash" \
        "$INPUT" -o out.csv > run.log 2>&1 )
    local rc=$?
    local wall rss clustered
    wall=$(awk '{print $1}' "$d/time.txt" 2>/dev/null)
    rss=$(awk '{print $2}' "$d/time.txt" 2>/dev/null)
    clustered=$(grep -aoE "clustered [0-9]+ spectra" "$d/run.log" 2>/dev/null | tail -1 | grep -oE "[0-9]+")
    echo "$table,$eps,$hash,$rep,${wall:-NA},${rss:-NA},${clustered:-NA},$rc" >> "$CSV"
    printf "  %-8s eps=%-5s m=%-5s rep%-2s %8s s %10s kB  clustered=%-9s exit=%s\n" \
        "$table" "$eps" "$hash" "$rep" "${wall:-NA}" "${rss:-NA}" "${clustered:-NA}" "$rc"
    rm -f "$d/out.csv"
}

echo "===== Table S1: epsilon sensitivity (hash size 800) ====="
run_one warmup 0.1 800 0            # unmeasured warm-up
sed -i '/^warmup,/d' "$CSV"
for eps in 0.02 0.05 0.10 0.20 0.30 0.50; do
    for r in $(seq 1 $N_REPS); do run_one S1 "$eps" 800 "$r"; done
done

echo "===== Table S2: hash-size sensitivity (epsilon 0.1) ====="
for hash in 256 512 800 1024; do
    for r in $(seq 1 $N_REPS); do run_one S2 0.10 "$hash" "$r"; done
done

mkdir -p "$REPRO/results/si_sensitivity"
cp "$CSV" "$REPRO/results/si_sensitivity/si_sensitivity_$STAMP.csv"
cp "$CSV" "$REPRO/results/si_sensitivity/si_sensitivity_latest.csv"

echo "== complete $(date) =="
echo "OXI_SI_DONE"
