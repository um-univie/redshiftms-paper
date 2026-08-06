"""
Build the Supporting Information MS-DB purity/completeness table (S4,
PXD023047) from the metrics written by doe/evaluate_clustering.py.

The two metrics are weighted differently and are not interchangeable:

  weighted purity        per cluster, weighted by the cluster's annotated
                         spectrum count -- the fraction of a cluster's
                         annotated spectra carrying its dominant peptide.

  weighted completeness  per ground-truth peptide, weighted by that peptide's
                         total annotated spectrum count -- the fraction of
                         ALL of a peptide's annotated spectra that ended up
                         in the single largest cluster containing it. The
                         denominator is the peptide's full count in the
                         ground truth, so spectra left as noise count against
                         it.

Because of that denominator, completeness can never exceed the fraction of
the annotated corpus that was clustered at all (n_annotated_matched /
n_annotated_total). A row that violates this carries the uncorrected metric
and is refused rather than typeset -- the same convention
build_epsilon_table.py enforces for the main-text epsilon table.

Usage:
  python3 build_si_purity_table.py [--csv data/si_purity/PXD023047_si_purity.csv]
                                   [--out-dir tables]
"""
import argparse
import csv
import os
import sys

from _paths import data_path, table_path


def load(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            rows.append(
                {
                    "epsilon": float(r["epsilon"]),
                    "purity": float(r["weighted_purity"]),
                    "completeness": float(r["weighted_completeness"]),
                    "n_clusters": int(r["n_clusters"]),
                    "matched": int(r["n_annotated_matched"]),
                    "total": int(r["n_annotated_total"]),
                }
            )
    return sorted(rows, key=lambda r: r["epsilon"])


def check_convention(rows):
    bad = []
    for r in rows:
        coverage = r["matched"] / r["total"] if r["total"] else 0.0
        if r["completeness"] > coverage + 1e-6:
            bad.append((r, coverage))
    for r, coverage in bad:
        print(
            f"!! eps={r['epsilon']:g}: completeness={r['completeness']:.4f} exceeds "
            f"coverage={coverage:.4f} ({r['matched']}/{r['total']}) -- this is the "
            "uncorrected metric, not the per-identity one"
        )
    return not bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default=None,
                    help="metrics CSV (default: data/si_purity/PXD023047_si_purity.csv)")
    ap.add_argument("--out-dir", default=None)
    args = ap.parse_args()

    csv_path = args.csv or data_path("si_purity/PXD023047_si_purity.csv")
    rows = load(csv_path)
    if not rows:
        raise SystemExit(f"no rows in {csv_path}")
    print(f"loaded {len(rows)} epsilon values from {csv_path}")
    if not check_convention(rows):
        raise SystemExit("refusing to emit a table mixing scoring conventions")

    out = (
        os.path.join(args.out_dir, "si_table_S4_body.tex")
        if args.out_dir
        else table_path("si_table_S4_body.tex")
    )
    with open(out, "w") as f:
        for r in rows:
            f.write(
                f"{r['epsilon']:.2f} & {r['purity']:.4f} & {r['completeness']:.4f} & "
                f"{r['n_clusters']:,} & {r['matched']:,} / {r['total']:,} \\\\\n".replace(
                    ",", "{,}"
                )
            )
    print(f"wrote {out}")

    span = rows[-1]["completeness"] - rows[0]["completeness"]
    print(
        f"completeness {rows[0]['completeness']:.4f} -> {rows[-1]['completeness']:.4f} "
        f"(span {span:+.4f}); purity {rows[0]['purity']:.4f} -> {rows[-1]['purity']:.4f}"
    )
    print("prose in si.tex must match these; it quotes the span and the 0.02->0.1 delta")
    early = next((r for r in rows if r["epsilon"] == 0.10), None)
    if early:
        print(f"0.02->0.10 completeness delta: {early['completeness'] - rows[0]['completeness']:+.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
