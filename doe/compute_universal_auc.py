"""
Phase 3 of the universal (cross-domain) preset search: computes the proper
trapezoidal purity-vs-completeness AUC from the Phase 2 fine epsilon sweep
(see factors/universal_epsilon_auc_sweep.json), per benchmark, per
min_mz_range candidate, and picks the min_mz_range value that maximizes the
worst-case AUC across all benchmarks supplied.

Also prints the resulting epsilon-response table (purity, completeness at
each tested epsilon) for the winning min_mz_range, per benchmark -- this is
the actual artifact a researcher uses to pick their own purity/completeness
operating point by choosing epsilon, rather than a single baked-in value.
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
    return ok


def trapezoid_auc(purities, completenesses):
    pts = sorted(zip(purities, completenesses))
    auc = 0.0
    for (p0, c0), (p1, c1) in zip(pts, pts[1:]):
        auc += (p1 - p0) * (c0 + c1) / 2.0
    return auc, pts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--benchmark", action="append", required=True, help="name=metrics_dir, repeatable")
    args = ap.parse_args()

    benchmarks = {}
    for spec in args.benchmark:
        name, metrics_dir = spec.split("=", 1)
        benchmarks[name] = load_metrics(metrics_dir)

    print("=" * 100)
    print("AUC PER BENCHMARK, PER min_mz_range CANDIDATE")
    print("=" * 100)
    auc_table = {}
    for name, df in benchmarks.items():
        auc_table[name] = {}
        for mz in sorted(df["min_mz_range"].unique()):
            sub = df[df["min_mz_range"] == mz]
            auc, _ = trapezoid_auc(sub["weighted_purity"], sub["weighted_completeness"])
            auc_table[name][mz] = auc
        print(f"  {name}: " + ", ".join(f"min_mz_range={mz}: AUC={a:.4f}" for mz, a in auc_table[name].items()))

    mz_values = sorted(set.intersection(*(set(d.keys()) for d in auc_table.values())))
    worst_case = {mz: min(auc_table[name][mz] for name in benchmarks) for mz in mz_values}
    winner = max(worst_case, key=worst_case.get)

    print()
    print(f"Worst-case AUC by min_mz_range: {worst_case}")
    print(f"Winning min_mz_range = {winner}")

    print()
    print("=" * 100)
    print(f"EPSILON-RESPONSE CURVE at min_mz_range={winner} (the final recommended universal setting)")
    print("=" * 100)
    for name, df in benchmarks.items():
        sub = df[df["min_mz_range"] == winner].sort_values("epsilon")
        print(f"\n--- {name} (AUC={auc_table[name][winner]:.4f}) ---")
        print(sub[["epsilon", "weighted_purity", "weighted_completeness", "n_clusters"]].to_string(index=False))


if __name__ == "__main__":
    main()
