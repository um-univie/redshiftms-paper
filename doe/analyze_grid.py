"""
Main-effects, top-N, and best-tradeoff analysis over a DOE grid's metrics/
directory. Works for any grid produced by generate_grid.py + run_grid.py --
factor columns are auto-detected from the grid CSV rather than hardcoded, so
one script covers the initial screen and any follow-up refinement round.

score = weighted_purity * weighted_completeness. No separate coverage term
is needed: weighted_completeness's denominator is already each peptide's full
ground-truth-annotated spectrum count (see evaluate_clustering.py), so a
parameter setting that excludes most of the corpus from clustering already
shows up as low completeness, not as a blind spot.
"""
import argparse
import glob
import os

import pandas as pd


def load_metrics(metrics_dir):
    rows = []
    for f in glob.glob(os.path.join(metrics_dir, "*.csv")):
        df = pd.read_csv(f)
        rows.append(df.iloc[0])
    full = pd.DataFrame(rows).reset_index(drop=True)
    full["FAILED"] = full["FAILED"].fillna(False).astype(bool) if "FAILED" in full.columns else False
    ok = full[~full["FAILED"]].copy()
    ok["weighted_purity"] = pd.to_numeric(ok["weighted_purity"], errors="coerce")
    ok["weighted_completeness"] = pd.to_numeric(ok["weighted_completeness"], errors="coerce")
    ok["score"] = ok["weighted_purity"] * ok["weighted_completeness"]
    return full, ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grid-csv", required=True, help="used only to detect factor columns")
    ap.add_argument("--metrics-dir", required=True)
    ap.add_argument("--top-n", type=int, default=5)
    ap.add_argument("--purity-floor", type=float, default=0.9,
                     help="purity floor for the best-tradeoff ranking")
    args = ap.parse_args()

    grid_cols = pd.read_csv(args.grid_csv, nrows=0).columns.tolist()
    non_factor_cols = {"run_id", "run_name", "phase", "out_csv", "cli_extra_args"}
    factors = [c for c in grid_cols if c not in non_factor_cols]

    full, ok = load_metrics(args.metrics_dir)
    print(f"{len(ok)} usable runs (of {len(full)} attempted)\n")

    print("=" * 100)
    print("MAIN EFFECTS: mean weighted_purity / weighted_completeness / score at each factor's levels")
    print("=" * 100)
    for factor in factors:
        if factor not in ok.columns or ok[factor].nunique() < 2:
            continue
        print(f"\n--- {factor} ---")
        grp = ok.groupby(factor).agg(
            purity=("weighted_purity", "mean"),
            completeness=("weighted_completeness", "mean"),
            score=("score", "mean"),
            n=("score", "count"),
        )
        for level, row in grp.iterrows():
            print(f"  {factor}={level}: purity={row['purity']:.4f} completeness={row['completeness']:.4f} "
                  f"score={row['score']:.4f} (n={int(row['n'])})")

    cols = [c for c in factors if c in ok.columns] + \
           ["weighted_purity", "weighted_completeness", "score", "n_clusters"]

    print()
    print("=" * 100)
    print(f"TOP {args.top_n} RUNS BY WEIGHTED COMPLETENESS AT PURITY >= 0.95")
    print("=" * 100)
    good = ok[ok["weighted_purity"] >= 0.95].sort_values("weighted_completeness", ascending=False)
    print(f"({len(good)} of {len(ok)} runs qualify)")
    print(good[cols].head(args.top_n).to_string(index=False))

    print()
    print("=" * 100)
    print(f"OVERALL BEST TRADEOFF (score = purity * completeness, purity >= {args.purity_floor})")
    print("=" * 100)
    cand = ok[ok["weighted_purity"] >= args.purity_floor].sort_values("score", ascending=False)
    print(cand[cols].head(args.top_n).to_string(index=False))


if __name__ == "__main__":
    main()
