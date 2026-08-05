#!/usr/bin/env bash
# Optional SLURM convenience wrapper: stages spectrum files + ground truth +
# the redshift-ms binary onto one node's local disk, runs the full grid
# there (avoiding repeated network-storage I/O for the clustering step),
# then syncs results back to shared storage.
#
# The core pipeline (generate_grid.py / run_row.py / run_grid.py /
# analyze_grid.py) has no SLURM or node-local-path dependency at all -- it's
# plain Python + pandas. Skip this wrapper entirely and call run_grid.py
# directly for a single workstation, a CI runner, or a smaller dataset that
# doesn't need node-local staging.
#
# Usage:
#   submit_slurm_node_local.sh <DATASET> <NODE> <SPECTRUM_FILE_LIST> \
#     <GROUND_TRUTH_CSV> <REDSHIFT_BIN> <FACTORS_JSON> <PHASE> <CORES> \
#     [CONCURRENCY] [PARTITION] [LOCAL_SCRATCH_DIR] [SHARED_OUT_DIR]
#
# Optional env vars (set before invoking):
#   PRESET                     redshift-ms preset, e.g. proteomics (default) or metabolomics
#   IDENTITY_COLUMN             ground-truth identity column, e.g. PeptideSequence (default) or InChIKey
#   MERGE_LEUCINE_ISOLEUCINE     set to 1 to enable (only meaningful for peptide sequences)
#   TIME_LIMIT                 SLURM --time value (default 08:00:00) -- without this the
#                               cluster's default time limit applies, which can silently
#                               truncate a large grid mid-run (job gets TIMEOUT-killed, not
#                               a clean failure -- always check `sacct -j <jobid>` if a run's
#                               .out file stops without a DONE marker and squeue shows nothing)
set -euo pipefail
DATASET="$1"; NODE="$2"; SPECTRUM_LIST="$3"; GROUND_TRUTH="$4"
REDSHIFT_BIN="$5"; FACTORS_JSON="$6"; PHASE="$7"; CORES="$8"
CONCURRENCY="${9:-4}"
PARTITION="${10:-main}"
LOCAL_SCRATCH="${11:-/tmp}"
SHARED_OUT="${12:-$PWD/doe_${DATASET}_${PHASE}}"
TIME_LIMIT="${TIME_LIMIT:-08:00:00}"
PRESET="${PRESET:-proteomics}"
IDENTITY_COLUMN="${IDENTITY_COLUMN:-PeptideSequence}"
MERGE_FLAG=""
if [ "${MERGE_LEUCINE_ISOLEUCINE:-0}" = "1" ]; then
  MERGE_FLAG="--merge-leucine-isoleucine"
fi

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOCAL_BASE="${LOCAL_SCRATCH}/doe_local/${DATASET}_${PHASE}"

mkdir -p "$SHARED_OUT"
SBATCH_PATH="$SHARED_OUT/submit.sbatch"
cat > "$SBATCH_PATH" << EOF
#!/usr/bin/env bash
#SBATCH --job-name=doe_${DATASET}_${PHASE}
#SBATCH --partition=${PARTITION}
#SBATCH --nodelist=${NODE}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${CORES}
#SBATCH --time=${TIME_LIMIT}
#SBATCH --output=${SHARED_OUT}/slurm_%j.out
#SBATCH --error=${SHARED_OUT}/slurm_%j.err
set -euo pipefail

LOCAL_BASE="${LOCAL_BASE}"
mkdir -p "\$LOCAL_BASE/spectra" "\$LOCAL_BASE/results"

echo "-- staging spectrum files locally --"
xargs -a "${SPECTRUM_LIST}" -P ${CORES} -I{} cp {} "\$LOCAL_BASE/spectra/"
ls "\$LOCAL_BASE/spectra"/* > "\$LOCAL_BASE/local_input_list.txt"

echo "-- staging ground truth + binary locally --"
cp "${GROUND_TRUTH}" "\$LOCAL_BASE/ground_truth.csv"
cp "${REDSHIFT_BIN}" "\$LOCAL_BASE/redshift-ms"
chmod +x "\$LOCAL_BASE/redshift-ms"

echo "-- generating grid --"
python3 "${PIPELINE_DIR}/generate_grid.py" --factors "${FACTORS_JSON}" \\
  --dataset ${DATASET} --out-dir "\$LOCAL_BASE/results" --phase ${PHASE}

echo "-- running grid (concurrency=${CONCURRENCY}, preset=${PRESET}, identity-column=${IDENTITY_COLUMN}) --"
python3 "${PIPELINE_DIR}/run_grid.py" \\
  --grid-csv "\$LOCAL_BASE/results/${DATASET}_${PHASE}_grid.csv" \\
  --input-list "\$LOCAL_BASE/local_input_list.txt" \\
  --ground-truth "\$LOCAL_BASE/ground_truth.csv" \\
  --metrics-dir "\$LOCAL_BASE/results/metrics" \\
  --redshift-bin "\$LOCAL_BASE/redshift-ms" \\
  --preset ${PRESET} \\
  --identity-column ${IDENTITY_COLUMN} \\
  ${MERGE_FLAG} \\
  --concurrency ${CONCURRENCY}

echo "-- syncing results back to shared storage --"
rsync -a "\$LOCAL_BASE/results/" "${SHARED_OUT}/"
echo "DOE_${DATASET}_${PHASE}_DONE"
EOF

sbatch "$SBATCH_PATH"
