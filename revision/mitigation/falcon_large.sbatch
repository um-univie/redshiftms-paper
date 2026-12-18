#!/bin/bash
# Falcon 0.1.3 (upstream, defaults) on the large labelled human proteomics sets, for the RedshiftMS
# option study (quality only; no timing is read from these runs).
#   sbatch --nodelist=<node> falcon_large.sbatch <DATASET>     DATASET in PXD000561 PXD004452 PXD000865
#   (or PXD021518 PXD023047 from the benchmark manifest); EPS_LIST overrides the epsilons.
# Inputs: the preset-selection (DOE) file lists, staged to node-local disk and verified by count and
# bytes. Three epsilons run concurrently, 8 threads each, in node-local work directories; only
# falcon_out.csv and the logs are copied back.
#SBATCH --job-name=falcon-large
#SBATCH --partition=main
#SBATCH --cpus-per-task=24
#SBATCH --mem=200G
#SBATCH --time=7-00:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/falcon-%x-%j.log
set -euo pipefail
DS=$1
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
FALCON=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/falcon
OUT=$A/falcon/$DS; mkdir -p $OUT
L=/scratch/tbi/muhlir/falcon_${DS}_${SLURM_JOB_ID}; mkdir -p $L/mgf; trap 'rm -rf "$L"' EXIT
case $DS in
  PXD000561|PXD000865|PXD004452)
    sed 's#/scr/kaldra/muhlir/projects/oxidems/#/scr/kaldra/muhlir/projects_old/oxidems/#' \
      /scr/kaldra/muhlir/projects_old/oxidems/dataset_manifests/${DS}_doe_sample_remote.txt > $L/list.txt ;;
  *)  # benchmark manifests (PXD021518, PXD023047), as in grid.sbatch
    python3 -c "import json;[print(x['path']) for x in json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json')) if x['dataset']=='$DS']" > $L/list.txt ;;
esac
n=$(wc -l < $L/list.txt)
while read -r f; do cp "$f" $L/mgf/; done < $L/list.txt
[ "$(ls $L/mgf | wc -l)" -eq "$n" ] || { echo "FAIL staging count"; exit 1; }
sb=$(xargs -a $L/list.txt -d '\n' stat -c %s | awk '{s+=$1}END{print s}'); db=$(find $L/mgf -type f -printf '%s\n' | awk '{s+=$1}END{print s}')
[ "$sb" -eq "$db" ] || { echo "FAIL staging bytes $sb $db"; exit 1; }
echo "$(hostname) $DS files=$n bytes=$db"; sha256sum $FALCON
T=${FALCON_THREADS:-8}; export OMP_NUM_THREADS=$T NUMBA_NUM_THREADS=$T OPENBLAS_NUM_THREADS=$T MKL_NUM_THREADS=$T
for EPS in ${EPS_LIST:-0.1 0.2 0.3}; do
  ( W=$L/eps$EPS; mkdir -p $W; cd $W
    /usr/bin/time -v $FALCON $L/mgf/*.mgf falcon_out --eps $EPS > run.log 2> time.log
    echo "eps $EPS exit $?"; cp falcon_out.csv $OUT/falcon_eps$EPS.csv.tmp && mv $OUT/falcon_eps$EPS.csv.tmp $OUT/falcon_eps$EPS.csv
    cp run.log $OUT/falcon_eps$EPS.run.log; cp time.log $OUT/falcon_eps$EPS.time.log ) &
done
wait
grep -H -E "Elapsed|Maximum resident" $OUT/*.time.log
