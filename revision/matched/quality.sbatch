#!/bin/bash
# Quality at matched settings: RedshiftMS 0.1.6 -p default (Falcon's configuration) with single linkage
# and with the link-cutting options, epsilon sweep, scored with experiments/reanalyze.score plus
# chaining diagnostics (matched/run_matched.py). Quality only; wall times are informational.
#   sbatch quality.sbatch <DATASET> [CONFIGS] [EPSILONS]
#SBATCH --job-name=matched-quality
#SBATCH --partition=main
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --time=3-00:00:00
#SBATCH --output=/scr/kaldra/muhlir/playground/slurm/matched/quality-%j.log
set -euo pipefail
DS=$1; CONFIGS=${2:-single,complete_graph,complete_exact,overlap0.5}; EPS=${3:-0.02,0.05,0.1,0.15,0.2,0.3,0.4,0.5}
A=/scr/kaldra/muhlir/artifacts/redshiftms-matched-20261212
BIN=${BIN:-/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/bin/redshift-ms-0.1.6-a74736a}
E=/scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments
L=/scratch/tbi/muhlir/matched_${DS}_${SLURM_JOB_ID}; mkdir -p $L/mgf $L/tmp; trap 'rm -rf "$L"' EXIT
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
sb=$(xargs -a $L/list.txt -d '\n' stat -c %s | awk '{s+=$1}END{print s}'); db=$(find $L/mgf -type f -printf '%s\n' | awk '{s+=$1}END{print s}')
[ "$(ls $L/mgf | wc -l)" -eq "$n" ] && [ "$sb" -eq "$db" ] || { echo "FAIL staging"; exit 1; }
TOTAL=$(cat $L/mgf/*.mgf | grep -c '^BEGIN IONS')
echo "$(hostname) $DS files=$n bytes=$db spectra=$TOTAL configs=$CONFIGS"; sha256sum $BIN
export RAYON_NUM_THREADS=${SLURM_CPUS_PER_TASK:-16} TMPDIR=$L/tmp UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
KEEP=""; [ "$DS" = PXD023047 ] && KEEP=$A/quality/assignments_$DS
uv run --no-project --with pandas --with numpy python $E/matched/run_matched.py $BIN default $L/mgf $LAB $TOTAL \
  $A/quality/${DS}_default.csv $CONFIGS $EPS $KEEP
