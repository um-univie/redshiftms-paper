#!/usr/bin/env bash
set -uo pipefail

WORK=/scratch/tbi/muhlir/eps_reanalysis
REDSHIFT="$WORK/src/redshiftms/target/release/redshift-ms"
EVAL="$WORK/evaluate_clustering.py"

EPS_VALUES="0.01 0.02 0.03 0.05 0.08 0.1 0.15 0.2 0.3"

echo "dataset,epsilon,weighted_purity,weighted_completeness,n_clusters" > "$WORK/results/summary.csv"

for ds in PXD000561 PXD000865 PXD004452; do
    for eps in $EPS_VALUES; do
        out="$WORK/results/${ds}_eps${eps}.csv"
        echo "== $ds eps=$eps =="
        "$REDSHIFT" "$WORK/data/$ds"/*.mgf -p proteomics --epsilon "$eps" -o "$out" > "$out.log" 2>&1
        python3 "$EVAL" -i "$out" -d "$WORK/data/${ds}_doe_annotations.csv" \
            --identity-column PeptideSequence --merge-leucine-isoleucine \
            --out-summary "$out.purity.csv" --out-identity "$out.completeness.csv" \
            --metrics-out "$out.metrics.csv" --tag "dataset=$ds" --tag "epsilon=$eps" \
            >> "$out.log" 2>&1
        if [ -f "$out.metrics.csv" ]; then
            tail -n +2 "$out.metrics.csv" | while IFS=, read -r rest; do
                :
            done
            python3 -c "
import csv
with open('$out.metrics.csv') as f:
    row = next(csv.DictReader(f))
    print(f\"$ds,$eps,{row['weighted_purity']},{row['weighted_completeness']},{row['n_clusters']}\")
" >> "$WORK/results/summary.csv"
        else
            echo "$ds,$eps,FAILED,FAILED,FAILED" >> "$WORK/results/summary.csv"
        fi
        echo "   done: $(tail -1 "$WORK/results/summary.csv")"
    done
done

echo "SWEEP_DONE"
cat "$WORK/results/summary.csv"
