#!/usr/bin/env bash
# Reruns only the low-mem series of the scaling study, with the
# large-partition-serialization fix (cluster_and_write_low_mem now
# processes partitions >= batch_size_threshold sequentially, same policy
# ClusterEngine::cluster() already used for slow_batches -- see
# experiment.rs cluster_and_write_low_mem). The "normal" series is
# untouched by this fix (different code path) so it's not rerun.
set -uo pipefail

SRC_LIST=/scratch/tbi/muhlir/oxidems_bench_data/pxd561_all_mgf.txt
WORK=/scratch/tbi/muhlir/oxidems_bench_data/tmp_pxd561_scaling_v2
REDSHIFT=/scratch/tbi/muhlir/oxidems_bench_data/src/redshiftms/target/release/redshift-ms
MEASURE=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/measure_anon_rss.sh
OUT_CSV=/scratch/tbi/muhlir/oxidems_bench_data/pxd000561_scaling_lowmem_fixed.csv

echo "fraction,mode,lowmem,rep,wall_seconds,peak_vmrss_kb,peak_rss_anon_kb,peak_rss_file_kb,nproc,n_files,n_spectra_ingested" > "$OUT_CSV"

for FRAC in 20 40 60 80 100; do
  SUBDIR="$WORK/frac_${FRAC}"
  N_LINKED=$(ls "$SUBDIR" | wc -l)
  echo "== fraction ${FRAC}%: ${N_LINKED} files (reusing existing subsample) =="

  for MODE in approx exact; do
    LOWMEM=lowmem
    for REP in 1 2 3; do
      PREFIX="$WORK/frac${FRAC}_${MODE}_${LOWMEM}_fixed_rep${REP}"
      LOG="${PREFIX}.timelog"
      OUTCSV="${PREFIX}.csv"
      EXTRA="--low-mem-threshold 0"
      if [[ "$MODE" == "exact" ]]; then
        EXTRA="$EXTRA --exact"
      fi
      echo "== running fraction=${FRAC}% mode=${MODE} lowmem=${LOWMEM} (fixed) rep=${REP} =="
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

echo "LOWMEM_FIXED_DONE. Results in $OUT_CSV"
