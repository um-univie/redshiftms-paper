#!/usr/bin/env bash
# Regenerates data/si_purity/PXD023047_si_purity.csv, the input to SI table S4
# (MS-DB purity/completeness vs. epsilon on PXD023047).
#
# The table shipped in data/ was produced by this chain; run this only to
# reproduce it from raw data. Building the table itself needs nothing but the
# shipped CSV:
#
#     python3 scripts/build_si_purity_table.py
#
# Inputs
#   $SPECTRA   directory of the 18 PXD023047 .mgf files (PRIDE PXD023047)
#   $ANNOT     ground-truth CSV with USI,PeptideSequence,MS-GF:QValue at 1% FDR.
#              Produce it from the matching .mzid files with
#              scripts/extract_mzid_annotations.py.
#   $REDSHIFT  a built redshift-ms binary
#
# Clustering each epsilon takes well under a second on the reference node
# (SI table S1), so the sweep's wall time is dominated by scoring the six
# clusterings with evaluate_clustering.py, not by redshift-ms itself.
# (An earlier version of this header quoted ~11 min per epsilon and ~70 min
# for the sweep; those are Falcon's numbers on this dataset, not ours.)
set -uo pipefail

SPECTRA="${SPECTRA:?set SPECTRA to the PXD023047 mgf directory}"
ANNOT="${ANNOT:?set ANNOT to the MS-GF+ annotation CSV}"
REDSHIFT="${REDSHIFT:-redshift-ms}"
WORK="${WORK:-$(pwd)/doe/results/pxd023047_si_purity}"
OUT="${OUT:-$(pwd)/data/si_purity/PXD023047_si_purity.csv}"

EPS_VALUES="${EPS_VALUES:-0.02 0.05 0.1 0.2 0.3 0.5}"

mkdir -p "$WORK" "$(dirname "$OUT")" || exit 1
rows=()

for eps in $EPS_VALUES; do
    out="$WORK/redshift_out_eps${eps}.csv"
    echo "== PXD023047 eps=$eps: clustering =="
    # Hashed path at the default hash size (800), proteomics preset -- the
    # configuration the SI reports. --exact would score a different table.
    "$REDSHIFT" -p proteomics --epsilon "$eps" "$SPECTRA" -o "$out" \
        > "$out.log" 2>&1 || { echo "   clustering FAILED, see $out.log"; continue; }

    echo "== PXD023047 eps=$eps: scoring =="
    python3 doe/evaluate_clustering.py \
        -i "$out" -d "$ANNOT" \
        --identity-column PeptideSequence \
        --min-identity-support 2 \
        --merge-leucine-isoleucine \
        --out-summary "$out.purity.csv" \
        --out-identity "$out.completeness.csv" \
        --metrics-out "$out.metrics.csv" \
        --tag "epsilon=$eps" \
        >> "$out.log" 2>&1 || { echo "   scoring FAILED, see $out.log"; continue; }
    rows+=("$out.metrics.csv")
done

if [ ${#rows[@]} -eq 0 ]; then
    echo "no epsilon completed; not overwriting $OUT"
    exit 1
fi

python3 - "$OUT" "${rows[@]}" <<'PY'
import csv, sys
out, paths = sys.argv[1], sys.argv[2:]
rows = []
for p in paths:
    with open(p) as f:
        rows.append(next(csv.DictReader(f)))
cols = ["epsilon", "weighted_purity", "simple_purity", "weighted_completeness",
        "simple_completeness", "n_clusters", "n_annotated_matched",
        "n_annotated_total", "n_spectra_clustered"]
rows.sort(key=lambda r: float(r["epsilon"]))
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
print(f"wrote {out} ({len(rows)} epsilon values)")
PY

echo "PXD023047_SI_PURITY_DONE"
