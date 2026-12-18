#!/bin/bash
# Speed at matched settings: Falcon 0.1.3 defaults against RedshiftMS 0.1.6 with the same configuration
# (-p default: Falcon's preprocessing, 20 ppm, 0.05 Da, eps 0.1, 800-d hash, single linkage), plus the
# complete-linkage fix at the same settings and the proteomics preset, on one exclusive node, same day.
# Both tools write cluster assignments only (no representatives). Each tool runs on 1 CPU and on all
# CPUs of the node (taskset; thread variables set to match). Rep 0 is a warm-up and is reported too.
# Inputs are staged node-local per dataset and verified by file count and bytes.
#SBATCH --job-name=matched-timing
#SBATCH --partition=main
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --mem=0
#SBATCH --time=3-00:00:00
#SBATCH --output=/scr/kaldra/muhlir/playground/slurm/matched/timing-%j.log
set -euo pipefail
A=/scr/kaldra/muhlir/artifacts/redshiftms-matched-20261212
OUT=$A/timing/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/matched_timing_$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf "$W"' EXIT
FALCON=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/falcon
RS=$W/redshift-ms; cp ${RS_BIN:-/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/bin/redshift-ms-0.1.6-a74736a} $RS
NP=$(nproc)
{ hostname; lscpu | grep -E 'Model name|^CPU\(s\)|Thread|Socket'; free -g | head -2; sha256sum $RS; $RS --version;
  /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/python -c 'import falcon; print("falcon", falcon.__version__)'; } | tee $OUT/provenance.txt
echo "dataset,tool,threads,rep,wall_s,max_rss_kb" > $OUT/times.csv
stage() { # ds -> $W/data/<ds>
  local ds=$1 d=$W/data/$1; rm -rf $W/data; mkdir -p $d
  case $ds in
    PXD000561|PXD000865|PXD004452)
      sed 's#/scr/kaldra/muhlir/projects/oxidems/#/scr/kaldra/muhlir/projects_old/oxidems/#' \
        /scr/kaldra/muhlir/projects_old/oxidems/dataset_manifests/${ds}_doe_sample_remote.txt > $W/list.txt ;;
    *) python3 -c "import json;[print(x['path']) for x in json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json')) if x['dataset']=='$ds']" > $W/list.txt ;;
  esac
  while read -r f; do cp "$f" $d/; done < $W/list.txt
  local n=$(wc -l < $W/list.txt) sb=$(xargs -a $W/list.txt -d '\n' stat -c %s | awk '{s+=$1}END{print s}') db=$(find $d -type f -printf '%s\n' | awk '{s+=$1}END{print s}')
  [ "$(ls $d | wc -l)" -eq "$n" ] && [ "$sb" -eq "$db" ] || { echo "FAIL staging $ds"; exit 1; }
  echo "$ds files=$n bytes=$db spectra=$(cat $d/*.mgf | grep -c '^BEGIN IONS')" | tee -a $OUT/inputs.txt; }
run() { # ds tool threads rep cmd...
  local ds=$1 tool=$2 th=$3 rep=$4; shift 4; local d=$W/run/${ds}_${tool}_t${th}_r${rep}; mkdir -p $d
  ( cd $d && RAYON_NUM_THREADS=$th OMP_NUM_THREADS=$th NUMBA_NUM_THREADS=$th MKL_NUM_THREADS=$th OPENBLAS_NUM_THREADS=$th \
      /usr/bin/time -f "%e %M" -o $d/time.txt taskset -c 0-$((th-1)) "$@" > $d/run.log 2>&1 )
  read wall rss < $d/time.txt; echo "$ds,$tool,$th,$rep,$wall,$rss" | tee -a $OUT/times.csv
  if [ "$rep" = 1 ] || [ "$REPS" = 1 ]; then for f in $d/out.csv $d/falcon_out.csv; do [ -f $f ] && cp $f $OUT/${ds}_${tool}_t${th}.csv; done; fi
  rm -rf $d; }
for ds in PXD023047 PXD021518 PXD004452 PXD000865 PXD000561; do
  stage $ds; D=$W/data/$ds
  case $ds in PXD023047) REPS=3 ;; PXD021518) REPS=2 ;; *) REPS=1 ;; esac
  for th in $NP 1; do
    for rep in $(seq $([ $REPS = 1 ] && echo 1 || echo 0) $REPS); do
      run $ds rs_default $th $rep $RS -p default $D -o out.csv
      run $ds rs_default_complete $th $rep $RS -p default --linkage complete --linkage-similarity graph $D -o out.csv
      run $ds rs_proteomics $th $rep $RS -p proteomics $D -o out.csv
      run $ds falcon $th $rep $FALCON $D/*.mgf falcon_out
    done
  done
done
touch $OUT/COMPLETE
