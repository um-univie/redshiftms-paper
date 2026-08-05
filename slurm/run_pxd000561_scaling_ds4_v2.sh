#!/usr/bin/env bash
# Clean, isolated rerun of the PXD000561 scaling study (fig:speed_and_mem_scaling).
#
# Three real fixes over the previous version:
#  1. Actually isolated this time -- run strictly after any other benchmark
#     on this node has finished, never concurrently (the previous run's
#     wildly inconsistent "approx" mode memory readings, e.g. 70-105GB
#     across identical reps at 100%, are the signature of contamination
#     from a concurrent job, not a real algorithmic property).
#  2. Explicitly compares low-mem (--low-mem-threshold 0, forces the
#     streaming/spill-to-disk ingest path) against normal (--low-mem-threshold
#     set above the largest fraction's spectra count, forces the regular
#     in-memory path) for both approx and exact modes -- the previous run
#     never passed either flag, so it silently auto-triggered low-mem at
#     every fraction (default threshold 200k spectra, vastly below every
#     tested fraction's real count) without ever measuring the alternative.
#  3. Measures VmRSS/RssAnon/RssFile separately (measure_anon_rss.sh), not
#     just total RSS from /usr/bin/time -v. redshift-ms memory-maps raw
#     input files for parsing (memmap2::Mmap in mgf.rs/mzml.rs); a high
#     thread count each mmap'ing its own file concurrently legitimately
#     drives RssFile (and thus total RSS) up -- that's expected, not a bug.
#     What would NOT be expected is RssAnon (the algorithm's own heap/stack
#     allocations, independent of how many files happen to be mmap'd at the
#     sampling instant) varying wildly between identical repeated runs.
#     Recording all three separately lets that be checked directly instead
#     of assumed.
set -uo pipefail

SRC_LIST=/scratch/tbi/muhlir/oxidems_bench_data/pxd561_all_mgf.txt
WORK=/scratch/tbi/muhlir/oxidems_bench_data/tmp_pxd561_scaling_v2
REDSHIFT=/scratch/tbi/muhlir/oxidems_bench_data/src/redshiftms/target/release/redshift-ms
MEASURE=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/measure_anon_rss.sh
OUT_CSV=/scratch/tbi/muhlir/oxidems_bench_data/pxd000561_scaling_results_v2.csv

mkdir -p "$WORK"
echo "fraction,mode,lowmem,rep,wall_seconds,peak_vmrss_kb,peak_rss_anon_kb,peak_rss_file_kb,nproc,n_files,n_spectra_ingested" > "$OUT_CSV"

N_TOTAL=$(wc -l < "$SRC_LIST")
# Comfortably above the 100% fraction's spectra count (~25M) so it never
# auto-triggers -- forces genuine normal (non-streaming) ingest.
NORMAL_THRESHOLD=100000000

for FRAC in 20 40 60 80 100; do
  N=$(( N_TOTAL * FRAC / 100 ))
  SUBDIR="$WORK/frac_${FRAC}"
  rm -rf "$SUBDIR"
  mkdir -p "$SUBDIR"
  python3 -c "
import random
random.seed(42)
with open('$SRC_LIST') as fh:
    lines = [l.strip() for l in fh]
random.shuffle(lines)
with open('$WORK/frac_${FRAC}_files.txt', 'w') as out:
    out.write('\n'.join(lines[:$N]) + '\n')
"
  while IFS= read -r f; do
    ln -sf "$f" "$SUBDIR/$(basename "$f")"
  done < "$WORK/frac_${FRAC}_files.txt"
  N_LINKED=$(ls "$SUBDIR" | wc -l)
  echo "== fraction ${FRAC}%: ${N_LINKED} files linked =="

  for MODE in approx exact; do
    for LOWMEM in lowmem normal; do
      for REP in 1 2 3; do
        LOG="$WORK/frac${FRAC}_${MODE}_${LOWMEM}_rep${REP}.timelog"
        OUTCSV="$WORK/frac${FRAC}_${MODE}_${LOWMEM}_rep${REP}.csv"
        EXTRA=""
        if [[ "$MODE" == "exact" ]]; then
          EXTRA="$EXTRA --exact"
        fi
        if [[ "$LOWMEM" == "lowmem" ]]; then
          EXTRA="$EXTRA --low-mem-threshold 0"
        else
          EXTRA="$EXTRA --low-mem-threshold $NORMAL_THRESHOLD"
        fi
        echo "== running fraction=${FRAC}% mode=${MODE} lowmem=${LOWMEM} rep=${REP} =="
        PREFIX="$WORK/frac${FRAC}_${MODE}_${LOWMEM}_rep${REP}"
        bash "$MEASURE" "$PREFIX" -- \
            $REDSHIFT $EXTRA "$SUBDIR" -o "$OUTCSV" \
            > "${PREFIX}.stdout" 2> "$LOG"
        WALL_SEC=$(cat "${PREFIX}.wall")
        PEAK_VMRSS=$(cat "${PREFIX}.vmrss_kb")
        PEAK_ANON=$(cat "${PREFIX}.rssanon_kb")
        PEAK_FILE=$(cat "${PREFIX}.rssfile_kb")
        NPROC_SEEN=$(cat "${PREFIX}.nproc")
        N_INGESTED=$(grep -oP "Ingested \K[0-9]+" "${PREFIX}.stdout" 2>/dev/null | head -1)
        echo "${FRAC},${MODE},${LOWMEM},${REP},${WALL_SEC},${PEAK_VMRSS},${PEAK_ANON},${PEAK_FILE},${NPROC_SEEN},${N_LINKED},${N_INGESTED:-NA}" >> "$OUT_CSV"
        echo "   wall=${WALL_SEC}s vmrss=${PEAK_VMRSS}kB rssanon=${PEAK_ANON}kB rssfile=${PEAK_FILE}kB nproc=${NPROC_SEEN}"
      done
    done
  done
done

echo "SCALING_V2_DONE. Results in $OUT_CSV"
