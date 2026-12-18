#!/bin/bash
# PXD000561 scaling series with RedshiftMS 0.1.6 (final, core 3db9017), same protocol as rerun015_ds4.sbatch
# section 3: the paper's five seed-42 file fractions (file lists recorded on ds4-01 in job 230062, each
# fraction must ingest the paper's spectrum count), default preset, hashed and exact, low-memory and
# in-memory ingest, 3 repeats, VmRSS/RssAnon/RssFile via measure_anon_rss.sh. ds4-02 (ds4-01 hardware;
# ds4-01 drained), exclusive, node-local verified inputs.
#SBATCH --job-name=scaling016
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=24:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/scaling016-%j.log
set -euo pipefail
L=/scratch/tbi/muhlir/oxidems_bench_data
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
LISTS=$A/rerun016_ds4/230062
OUT=$A/scaling016/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/scaling016_$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT
MEASURE=/scr/kaldra/muhlir/projects_old/oxidems/redshiftms-paper/slurm/measure_anon_rss.sh
BIN=$W/redshift-ms; cp ${BIN_SRC:-/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/bin/redshift-ms-a95802b-core3db9017} $BIN
{ hostname; lscpu | grep -E 'Model name|^CPU\(s\)'; sha256sum $BIN; $BIN --version; } | tee $OUT/provenance.txt
python3 - $L $LISTS $W $OUT <<'PY'
import json, sys
from pathlib import Path
L, lists, W, out = map(Path, sys.argv[1:])
want = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/audit/PXD000561/bytes.tsv').read().splitlines()}
local = {p.name: p for p in (L / 'PXD000561_mgf').rglob('*.mgf')}
assert {k: v.stat().st_size for k, v in local.items()} == want
res = {}
for frac in [20, 40, 60, 80, 100]:
    names = (lists / f'frac_{frac}_files.txt').read_text().split()
    assert len(names) == 2211 * frac // 100 and len(set(names)) == len(names)
    d = W / f'frac_{frac}'; d.mkdir()
    for n in names: (d / n).symlink_to(local[n])
    (out / f'frac_{frac}_files.txt').write_text('\n'.join(names) + '\n')
    res[frac] = dict(files=len(names), bytes=sum(want[n] for n in names))
(out / 'inputs_verified.json').write_text(json.dumps(res, indent=1)); print(res)
PY
declare -A WANT=([20]=4821173 [40]=9936438 [60]=14914101 [80]=19944415 [100]=24992690)
echo "fraction,mode,lowmem,rep,wall_seconds,peak_vmrss_kb,peak_rss_anon_kb,peak_rss_file_kb,nproc,n_files,n_spectra_ingested" > $OUT/scaling_runs.csv
# warm-up (page cache), not recorded
mkdir -p $W/spill; $BIN --low-mem-threshold 0 --spill-dir $W/spill $W/frac_100 -o $W/warm.csv > /dev/null 2>&1; rm -rf $W/spill $W/warm.csv
for FRAC in 20 40 60 80 100; do
  SUB=$W/frac_$FRAC; NF=$(ls $SUB | wc -l)
  for MODE in approx exact; do for LM in lowmem normal; do for REP in 1 2 3; do
    EX=(); [ $MODE = exact ] && EX+=(--exact)
    [ $LM = lowmem ] && EX+=(--low-mem-threshold 0 --spill-dir $W/spill) || EX+=(--low-mem-threshold 100000000)
    P=$W/s; rm -rf $W/spill $W/s.*; mkdir -p $W/spill
    bash $MEASURE $P -- $BIN "${EX[@]}" $SUB -o $W/s.csv > $P.stdout 2> $P.err
    NI=$(grep -oP "Ingested \K[0-9]+" $P.stdout | head -1)
    [ "${NI:-x}" = "${WANT[$FRAC]}" ] || { echo "FRACTION MISMATCH frac=$FRAC ingested=${NI:-NA} want=${WANT[$FRAC]}"; exit 1; }
    echo "$FRAC,$MODE,$LM,$REP,$(cat $P.wall),$(cat $P.vmrss_kb),$(cat $P.rssanon_kb),$(cat $P.rssfile_kb),$(cat $P.nproc),$NF,${NI:-NA}" | tee -a $OUT/scaling_runs.csv
    [ $FRAC = 100 ] && [ $REP = 1 ] && cp $W/s.csv $OUT/scaling_frac100_${MODE}_${LM}.csv; true
  done; done; done
done
touch $OUT/COMPLETE
