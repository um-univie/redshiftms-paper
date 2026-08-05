"""
Turn the epsilon sweep metrics into the manuscript's proteomics epsilon table.

Reads results/eps_fill/<accession>/metrics/*.csv (one row per run, written by
evaluate_clustering.py) and emits both a tidy CSV and the LaTeX tabular body.

Refuses to mix scoring conventions: every row must carry a corpus-corrected
weighted_completeness. A run whose completeness is high while
n_annotated_matched/n_annotated_total is tiny is the uncorrected metric leaking
back in, and is reported rather than silently averaged in.

Usage:
  python3 build_epsilon_table.py [--results-dir results/eps_fill] [--out-dir .]
"""
import argparse
import csv
import glob
import os

DATASETS = [
    ("PXD000561", "Human tissue atlas", "kimDraftMapHumanProteome2014"),
    ("PXD000865", "Human body map", "wilhelmMassspectrometrybasedDraftHuman2014"),
    ("PXD004452", "HeLa deep proteome", "bekkerjensenOptimizedShotgunStrategy2017"),
]


def load(results_dir):
    rows = []
    for acc, _, _ in DATASETS:
        for f in sorted(glob.glob(os.path.join(results_dir, acc, "metrics", "*.csv"))):
            for r in csv.DictReader(open(f)):
                if r.get("FAILED"):
                    print(f"  !! failed run skipped: {r.get('run_name')} ({f})")
                    continue
                try:
                    rec = {
                        "accession": acc,
                        "run_name": r["run_name"],
                        "epsilon": float(r["epsilon"]),
                        "purity": float(r["weighted_purity"]),
                        "completeness": float(r["weighted_completeness"]),
                        "matched": int(r["n_annotated_matched"]),
                        "total": int(r["n_annotated_total"]),
                        "n_clusters": int(r["n_clusters"]),
                    }
                except (KeyError, ValueError) as e:
                    print(f"  !! unreadable row in {f}: {e}")
                    continue
                rec["coverage"] = rec["matched"] / rec["total"] if rec["total"] else 0.0
                rec["score"] = (
                    rec["completeness"] / (1.0 - rec["purity"])
                    if rec["purity"] < 1.0 else float("inf")
                )
                rows.append(rec)
    return rows


def check_convention(rows):
    """Corrected completeness can never exceed the fraction of the annotated
    corpus that was clustered at all. A row that violates this is carrying the
    pre-fix metric."""
    bad = [r for r in rows if r["completeness"] > r["coverage"] + 1e-6]
    if bad:
        print("\n!! these rows look like UNCORRECTED completeness (completeness > coverage):")
        for r in bad:
            print(f"   {r['accession']} eps={r['epsilon']} "
                  f"completeness={r['completeness']:.4f} coverage={r['coverage']:.4f} "
                  f"({r['matched']}/{r['total']}) [{r['run_name']}]")
        print("   Do not put these in the same table as corrected rows.\n")
    return not bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", default="results/eps_fill")
    ap.add_argument("--out-dir", default=".")
    args = ap.parse_args()

    rows = load(args.results_dir)
    if not rows:
        raise SystemExit(f"no metrics found under {args.results_dir}")
    print(f"loaded {len(rows)} runs")
    clean = check_convention(rows)

    tidy = os.path.join(args.out_dir, "epsilon_sweep_results.csv")
    with open(tidy, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: (r["accession"], r["epsilon"])))
    print(f"wrote {tidy}")

    # best epsilon per dataset by the error-rate score
    best = {}
    for acc, _, _ in DATASETS:
        sub = [r for r in rows if r["accession"] == acc]
        if sub:
            best[acc] = max(sub, key=lambda r: r["score"])["epsilon"]
    print("\nbest epsilon by error-rate score:")
    for acc, e in best.items():
        print(f"  {acc}: {e}")
    if len(set(best.values())) == 1:
        print(f"  -> interior optimum agrees across all datasets: eps={list(best.values())[0]}")
    else:
        print("  -> datasets DISAGREE; the table must not claim a single shared optimum")

    tex = os.path.join(args.out_dir, "epsilon_table_body.tex")
    with open(tex, "w") as f:
        for acc, label, cite in DATASETS:
            sub = sorted((r for r in rows if r["accession"] == acc),
                         key=lambda r: r["epsilon"])
            for r in sub:
                chosen = " (chosen)" if r["epsilon"] == best.get(acc) else ""
                bold_open, bold_close = ("\\textbf{", "}") if chosen else ("", "")
                f.write(
                    f"{label} & {acc} \\cite{{{cite}}} & "
                    f"{r['epsilon']:g}{chosen} & "
                    f"{r['purity']:.3f} & {r['completeness']:.3f} & "
                    f"{bold_open}{r['score']:.1f}{bold_close} \\\\\n"
                )
            f.write("\\midrule\n")
    print(f"wrote {tex}")
    if not clean:
        raise SystemExit("refusing to declare success: mixed completeness conventions above")


if __name__ == "__main__":
    main()
