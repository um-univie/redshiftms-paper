#!/bin/bash
# EX10/EX11 on the full PXD000561 scaling selection (2,211 MGF, 24,992,690 spectra at 100 %).
# Archived revision-harness in audit mode, unchanged (sha256 recorded in 20261109/logs).
# Data are copied to node-local disk and verified before the run; the large per-peak
# dump the harness also writes is deleted after the summary needs only counts/partitions.
#SBATCH --job-name=redshift-pxd561-audit
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=200G
#SBATCH --time=06:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/pxd561-audit-%j.log
set -euo pipefail
ROOT=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
OLD=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109
SRC=/scr/kaldra/muhlir/data/mass_spec_data/PXD000561_mgf
LOCAL=/scratch/tbi/muhlir/pxd561_audit_${SLURM_JOB_ID}
OUT=$ROOT/audit/PXD000561
export RAYON_NUM_THREADS=16
mkdir -p "$LOCAL/mgf" "$LOCAL/out" "$OUT"
trap 'rm -rf "$LOCAL"' EXIT
hostname; df -h /scratch/tbi | tail -1
need=$(( $(du -sb "$SRC" | cut -f1) / 1000000000 + 60 ))
free=$(df -BG --output=avail /scratch/tbi | tail -1 | tr -dc 0-9)
[ "$free" -gt "$need" ] || { echo "FAIL: node-local disk ${free}G < ${need}G needed"; exit 1; }

# Flatten Archive_001..012 into one directory (basenames verified unique on 23 Nov).
find "$SRC" -name '*.mgf' -print0 | xargs -0 -P 8 -I{} cp {} "$LOCAL/mgf/"
n=$(ls "$LOCAL/mgf" | wc -l); src_bytes=$(find "$SRC" -name '*.mgf' -printf '%s\n' | awk '{s+=$1} END{print s}')
dst_bytes=$(find "$LOCAL/mgf" -name '*.mgf' -printf '%s\n' | awk '{s+=$1} END{print s}')
echo "staged files=$n bytes=$dst_bytes source_bytes=$src_bytes"
[ "$n" -eq 2211 ] && [ "$dst_bytes" -eq "$src_bytes" ] || { echo "FAIL: staging mismatch"; exit 1; }

sha256sum "$OLD/target/release/revision-harness" | tee "$OUT/harness-sha256.txt"
grep -q 284dad45d85a25f42c8d0b1330c585b20f7c4023cca1cf046a4e8b4d786c4704 "$OUT/harness-sha256.txt"
/usr/bin/time -v "$OLD/target/release/revision-harness" "$LOCAL/mgf" "$LOCAL/out" proteomics audit 2> "$OUT/harness-time.txt"
cat "$LOCAL/out/counts.txt"
grep -q '^parsed=24992690$' "$LOCAL/out/counts.txt" || echo "WARNING: parsed count differs from scaling study (24,992,690)"
cp "$LOCAL/out/counts.txt" "$LOCAL/out/partitions.csv" "$OUT/"
# Precursor table (id, charge, m/z, neutral mass, RT) is needed for the mass-gap analysis; gzip it.
gzip -c "$LOCAL/out/preprocessed.csv" > "$OUT/preprocessed.csv.gz"
ls -la "$LOCAL/out"

# Per-file manifest with hashes, from the verified local copy.
( cd "$LOCAL/mgf" && ls | sort | xargs -P 16 -n 20 sha256sum ) | sort -k2 > "$OUT/sha256.txt"
[ "$(wc -l < "$OUT/sha256.txt")" -eq 2211 ]
find "$LOCAL/mgf" -name '*.mgf' -printf '%f\t%s\n' | sort > "$OUT/bytes.tsv"
echo AUDIT_COMPLETE > "$OUT/COMPLETE"
