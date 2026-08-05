#!/usr/bin/env bash
set -uo pipefail

WORK=/scratch/tbi/muhlir/eps_reanalysis
mkdir -p "$WORK/src" "$WORK/data" "$WORK/results"

echo "== building redshift-ms =="
cp -r /scr/kaldra/muhlir/projects/oxidems/oxidems_lib "$WORK/src/oxidems_lib"
cp -r /scr/kaldra/muhlir/projects/oxidems/redshiftms "$WORK/src/redshiftms"
cd "$WORK/src/redshiftms"
cargo build --release 2>&1 | tail -20
REDSHIFT="$WORK/src/redshiftms/target/release/redshift-ms"
echo "redshift-ms built: $($REDSHIFT --version 2>&1 || echo FAILED)"

echo "== copying PXD000561 sample =="
mkdir -p "$WORK/data/PXD000561"
sed 's|/scratch/muhlir/data/mass_spec_data/PXD000561_mgf/||' /scr/kaldra/muhlir/projects/oxidems/dataset_manifests/PXD000561_doe_sample.txt > "$WORK/pxd561_relpaths.txt"
while IFS= read -r rel; do
  cp "/scr/kaldra/muhlir/data/mass_spec_data/PXD000561_mgf/$rel" "$WORK/data/PXD000561/$(basename "$rel")"
done < "$WORK/pxd561_relpaths.txt"
echo "PXD000561: $(ls "$WORK/data/PXD000561" | wc -l) files copied"

echo "== copying PXD000865 sample =="
mkdir -p "$WORK/data/PXD000865"
while IFS= read -r f; do
  cp "/scr/kaldra/muhlir/data/mass_spec_data/PXD000865_mgf/$(basename "$f")" "$WORK/data/PXD000865/"
done < /scr/kaldra/muhlir/projects/oxidems/dataset_manifests/PXD000865_doe_sample.txt
echo "PXD000865: $(ls "$WORK/data/PXD000865" | wc -l) files copied"

echo "== copying PXD004452 sample =="
mkdir -p "$WORK/data/PXD004452"
sed 's|/scr/kaldra/muhlir/projects/oxidems/pxd004452_doe_sample/||' /scr/kaldra/muhlir/projects/oxidems/dataset_manifests/PXD004452_doe_sample.txt > "$WORK/pxd4452_relpaths.txt"
while IFS= read -r rel; do
  cp "/scr/kaldra/muhlir/projects/oxidems/pxd004452_doe_sample/$rel" "$WORK/data/PXD004452/$(basename "$rel")"
done < "$WORK/pxd4452_relpaths.txt"
echo "PXD004452: $(ls "$WORK/data/PXD004452" | wc -l) files copied"

echo "== copying ground truth =="
cp /scr/kaldra/muhlir/projects/oxidems/dataset_manifests/PXD000561_doe_annotations.csv "$WORK/data/"
cp /scr/kaldra/muhlir/projects/oxidems/dataset_manifests/PXD000865_doe_annotations.csv "$WORK/data/"
cp /scr/kaldra/muhlir/projects/oxidems/dataset_manifests/PXD004452_doe_annotations.csv "$WORK/data/"

echo "== copying evaluate_clustering.py =="
cp /scr/kaldra/muhlir/projects/oxidems/evaluate_clustering_tmp.py "$WORK/evaluate_clustering.py"

echo "SETUP_DONE"
du -sh "$WORK/data"/*
