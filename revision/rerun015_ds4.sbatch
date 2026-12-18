#!/bin/bash
# RedshiftMS 0.1.5 reruns of the paper's timing measurements on the paper's benchmark node
# (ds4-01, dual Xeon Gold 6230, 80 threads), exclusive, node-local inputs verified first.
#  1. Original comparison table: PXD023047 and PXD021518, hashed and --exact, directory input,
#     all threads; 1 warm-up + 10 measured runs (0.1.5) and 1 + 5 (archived 0.1.2, same day).
#     /usr/bin/time wall and max RSS, as in the paper (04_timing_repeats_ds4.sbatch).
#  2. Thread sweep, PXD023047 hashed, 1/2/4/8/16/40/80 threads, 1 warm-up + 5 runs.
#  3. PXD000561 scaling series: the paper's five seed-42 file fractions (regenerated from the
#     node's pxd561_all_mgf.txt; each fraction must ingest the paper's recorded spectrum count), hashed and
#     exact, low-memory and in-memory ingest, 3 repeats, VmRSS/RssAnon/RssFile sampled from
#     /proc as in run_pxd000561_scaling_ds4_v2.sh. Inputs are the node-local verified copy.
#SBATCH --job-name=rerun015-ds4
#SBATCH --chdir=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
#SBATCH --partition=main
#SBATCH --nodelist=ds4-01
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=24:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/rerun015-ds4-%j.log
set -euo pipefail
L=/scratch/tbi/muhlir/oxidems_bench_data
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
OUT=$A/rerun015_ds4/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/rerun015_$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
MEASURE=/scr/kaldra/muhlir/projects_old/oxidems/redshiftms-paper/slurm/measure_anon_rss.sh
declare -A BIN=([v015]=$A/bin/redshift-ms-0.1.5
                [v012]=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/target/release/redshift-ms)
for k in v015 v012; do cp ${BIN[$k]} $W/redshift-$k; BIN[$k]=$W/redshift-$k; done
{ hostname; lscpu | grep -E 'Model name|^CPU\(s\)'; for k in v015 v012; do echo "$k $(sha256sum ${BIN[$k]})"; ${BIN[$k]} --version; done; } > $OUT/provenance.txt

# ---- verify inputs and build the PXD000561 fractions ----
uv run --no-project python - "$L" "$OUT" "$W" <<'PY'
import json,sys,random
from pathlib import Path
L,out,W=map(Path,sys.argv[1:])
m=json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json'))
res={}
for ds in ['PXD023047','PXD021518']:
    want={Path(x['path']).name:x['bytes'] for x in m if x['dataset']==ds}
    got={p.name:p.stat().st_size for p in (L/ds).rglob('*.mgf')}
    assert got==want,(ds,len(got),len(want))
    res[ds]=dict(files=len(got),bytes=sum(got.values()))
want={l.split('\t')[0]:int(l.split('\t')[1]) for l in open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/audit/PXD000561/bytes.tsv').read().splitlines()}
local={p.name:p for p in (L/'PXD000561_mgf').rglob('*.mgf')}
assert {k:v.stat().st_size for k,v in local.items()}==want
lines=[l.strip() for l in open(L/'pxd561_all_mgf.txt')]
assert len(lines)==2211 and {Path(l).name for l in lines}==set(want)
for frac in [20,40,60,80,100]:
    random.seed(42); x=list(lines); random.shuffle(x); sel=x[:2211*frac//100]
    d=W/f'frac_{frac}'; d.mkdir()
    for l in sel: (d/Path(l).name).symlink_to(local[Path(l).name])
    (out/f'frac_{frac}_files.txt').write_text('\n'.join(Path(l).name for l in sel)+'\n')
    res[f'PXD000561_frac{frac}']=dict(files=len(sel),bytes=sum(want[Path(l).name] for l in sel))
(out/'inputs_verified.json').write_text(json.dumps(res,indent=1)); print(res)
PY

# ---- 1+2: comparison table and thread sweep ----
echo "dataset,binary,mode,threads,rep,wall_s,max_rss_kb" > $OUT/table_times.csv
run() { # ds bin mode threads rep
  local ds=$1 b=$2 mode=$3 th=$4 rep=$5 d=$W/run; rm -rf $d; mkdir -p $d
  local ex=(); [ $mode = exact ] && ex=(--exact)
  ( cd $d && RAYON_NUM_THREADS=$th /usr/bin/time -f "%e %M" -o $d/time.txt taskset -c 0-$((th-1)) \
      ${BIN[$b]} -p proteomics "${ex[@]}" $L/$ds -o out.csv > run.log 2>&1 )
  read wall rss < $d/time.txt; echo "$ds,$b,$mode,$th,$rep,$wall,$rss" | tee -a $OUT/table_times.csv
  [ $rep = 1 ] && cp $d/out.csv $OUT/table_${ds}_${b}_${mode}_t${th}.csv; true; }
for ds in PXD023047 PXD021518; do
  for mode in hashed exact; do
    for rep in $(seq 0 10); do run $ds v015 $mode 80 $rep; done
    for rep in $(seq 0 5); do run $ds v012 $mode 80 $rep; done
  done
done
for th in 1 2 4 8 16 40 80; do for rep in $(seq 0 5); do run PXD023047 v015 hashed $th $rep; done; done

# ---- 3: PXD000561 scaling series ----
echo "fraction,mode,lowmem,rep,wall_seconds,peak_vmrss_kb,peak_rss_anon_kb,peak_rss_file_kb,nproc,n_files,n_spectra_ingested" > $OUT/scaling_runs.csv
for FRAC in 20 40 60 80 100; do
  SUB=$W/frac_$FRAC; NF=$(ls $SUB | wc -l)
  for MODE in approx exact; do for LM in lowmem normal; do for REP in 1 2 3; do
    EX=(); [ $MODE = exact ] && EX+=(--exact)
    [ $LM = lowmem ] && EX+=(--low-mem-threshold 0 --spill-dir $W/spill) || EX+=(--low-mem-threshold 100000000)
    P=$W/s; rm -rf $W/spill $W/s.*; mkdir -p $W/spill
    bash $MEASURE $P -- ${BIN[v015]} "${EX[@]}" $SUB -o $W/s.csv > $P.stdout 2> $P.err
    NI=$(grep -oP "Ingested \K[0-9]+" $P.stdout | head -1)
    declare -A WANT=([20]=4821173 [40]=9936438 [60]=14914101 [80]=19944415 [100]=24992690)
    [ "${NI:-x}" = "${WANT[$FRAC]}" ] || { echo "FRACTION MISMATCH frac=$FRAC ingested=${NI:-NA} want=${WANT[$FRAC]}"; exit 1; }
    echo "$FRAC,$MODE,$LM,$REP,$(cat $P.wall),$(cat $P.vmrss_kb),$(cat $P.rssanon_kb),$(cat $P.rssfile_kb),$(cat $P.nproc),$NF,${NI:-NA}" | tee -a $OUT/scaling_runs.csv
    [ $FRAC = 100 ] && [ $REP = 1 ] && cp $W/s.csv $OUT/scaling_frac100_${MODE}_${LM}.csv; true
  done; done; done
done
touch $OUT/COMPLETE
