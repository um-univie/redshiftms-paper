#!/bin/bash
# RedshiftMS option grid on one dataset (quality only; wall times are informational, not benchmarks).
#   sbatch --nodelist=<node> grid.sbatch <DATASET> <CONFIGS> [EPSILONS]
# DATASET: PXD000561 PXD000865 PXD004452 (DOE file lists, curated human labels) or PXD021518 PXD023047
# (benchmark manifests, target_labels_v2). Inputs are staged to node-local disk and verified.
#SBATCH --job-name=rs-grid
#SBATCH --partition=main
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --time=3-00:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/grid-%j.log
set -euo pipefail
DS=$1; CONFIGS=$2; EPS=${3:-0.02,0.05,0.1,0.15,0.2,0.3,0.4,0.5}
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
BIN=${BIN:-$A/bin/redshift-ms-81e6762-core020d587}
E=/scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments
L=/scratch/tbi/muhlir/grid_${DS}_${SLURM_JOB_ID}; mkdir -p $L/mgf $L/tmp; trap 'rm -rf "$L"' EXIT
case $DS in
  PXD000561|PXD000865|PXD004452)
    sed 's#/scr/kaldra/muhlir/projects/oxidems/#/scr/kaldra/muhlir/projects_old/oxidems/#' \
      /scr/kaldra/muhlir/projects_old/oxidems/dataset_manifests/${DS}_doe_sample_remote.txt > $L/list.txt
    LAB=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/human_labels/${DS}_corrected.csv ;;
  *)
    python3 -c "import json;[print(x['path']) for x in json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json')) if x['dataset']=='$DS']" > $L/list.txt
    LAB=/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/target_labels_v2/$DS.csv ;;
esac
n=$(wc -l < $L/list.txt)
while read -r f; do cp "$f" $L/mgf/; done < $L/list.txt
[ "$(ls $L/mgf | wc -l)" -eq "$n" ] || { echo "FAIL staging count"; exit 1; }
sb=$(xargs -a $L/list.txt -d '\n' stat -c %s | awk '{s+=$1}END{print s}'); db=$(find $L/mgf -type f -printf '%s\n' | awk '{s+=$1}END{print s}')
[ "$sb" -eq "$db" ] || { echo "FAIL staging bytes $sb $db"; exit 1; }
# Total input spectra = MGF entries (BEGIN IONS), the clustering-rate denominator.
TOTAL=$(cat $L/mgf/*.mgf | grep -c '^BEGIN IONS')
echo "$(hostname) $DS files=$n bytes=$db spectra=$TOTAL configs=$CONFIGS"; sha256sum $BIN
export RAYON_NUM_THREADS=${SLURM_CPUS_PER_TASK:-16} TMPDIR=$L/tmp UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
G=${GRIDDIR:-$A/grid}; mkdir -p $G
uv run --no-project --with pandas --with numpy python $E/mitigation/run_grid.py $BIN $L/mgf $LAB $TOTAL \
  $G/${DS}_$(echo $CONFIGS | tr ',' '+' | cut -c1-60).csv $CONFIGS $EPS
