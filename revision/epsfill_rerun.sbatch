#!/bin/bash
# Re-create the historical six-epsilon human sweep (Table: proteomics preset) whose
# node-local cluster outputs (/scratch/tbi/muhlir/eps_fill) were not archived.
# Archived 0.1.2 CLI (20261109 build), archived grid rows and input lists, -p proteomics,
# exactly as doe_pipeline/run_row.py built the command. Array index = dataset*6 + row.
#SBATCH --job-name=redshift-epsfill
#SBATCH --partition=main
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --array=0-17
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/epsfill-%A_%a.log
set -euo pipefail
DS=(PXD000561 PXD000865 PXD004452); ds=${DS[$((SLURM_ARRAY_TASK_ID/6))]}; row=$((SLURM_ARRAY_TASK_ID%6))
BIN=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/target/release/redshift-ms
GRID=/scr/kaldra/muhlir/projects_old/oxidems/redshiftms-paper/data/eps_fill/$ds/${ds}_epsilon_grid.csv
LIST=/scr/kaldra/muhlir/projects_old/oxidems/dataset_manifests/${ds}_doe_sample_remote.txt
OUT=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/epsfill/$ds
LOCAL=/scratch/tbi/muhlir/epsfill_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p "$OUT" "$LOCAL/mgf"; trap 'rm -rf "$LOCAL"' EXIT
export RAYON_NUM_THREADS=16 TMPDIR=$LOCAL
# PXD004452 inputs moved from projects/ to projects_old/ after the DOE.
sed 's#/scr/kaldra/muhlir/projects/oxidems/#/scr/kaldra/muhlir/projects_old/oxidems/#' "$LIST" > "$LOCAL/list.txt"
n=$(wc -l < "$LOCAL/list.txt")
# Stage inputs on node-local disk and verify count and bytes before running.
while read -r f; do cp "$f" "$LOCAL/mgf/"; done < "$LOCAL/list.txt"
[ "$(ls "$LOCAL/mgf" | wc -l)" -eq "$n" ] || { echo "FAIL staging count"; exit 1; }
sb=$(xargs -a "$LOCAL/list.txt" -d '\n' stat -c %s | awk '{s+=$1}END{print s}'); db=$(find "$LOCAL/mgf" -type f -printf '%s\n' | awk '{s+=$1}END{print s}')
[ "$sb" -eq "$db" ] || { echo "FAIL staging bytes $sb $db"; exit 1; }
name=$(python3 -c "import csv,sys;r=[x for x in csv.DictReader(open('$GRID')) if int(x['run_id'])==$row][0];print(r['run_name'])")
args=$(python3 -c "import csv,sys;r=[x for x in csv.DictReader(open('$GRID')) if int(x['run_id'])==$row][0];print(r['cli_extra_args'])")
echo "$(hostname) $ds row=$row $name files=$n bytes=$db args: $args"
[ -e "$OUT/$name.csv" ] && { echo "FAIL output exists"; exit 1; }
sha256sum "$BIN"
/usr/bin/time -v "$BIN" "$LOCAL"/mgf/*.mgf -p proteomics -o "$LOCAL/$name.csv" $args > "$OUT/$name.log" 2>&1
cp "$LOCAL/$name.csv" "$OUT/$name.csv.tmp" && mv "$OUT/$name.csv.tmp" "$OUT/$name.csv"
grep -E 'Ingested|partitions:|Completed|Maximum resident|Elapsed' "$OUT/$name.log"
[ "$(ls "$OUT"/*_epsfill_*.csv 2>/dev/null | wc -l)" -eq 6 ] && echo done > "$OUT/COMPLETE" || true
