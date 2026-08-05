"""
Phase 1 of the universal (cross-domain) preset search: mines the ALREADY-
COMPUTED 8-factor 2-level screens (each varying the 7 "auxiliary" factors --
everything except epsilon -- crossed with epsilon in {0.05, 0.3}) for a crude
2-point proxy of the purity-vs-completeness AUC as epsilon varies, per
auxiliary-factor combination, per benchmark. No new clustering runs.

Why: epsilon is the dominant factor and is meant to stay a free, user-facing
dial (trade completeness for purity) rather than a single baked-in preset
value. The other 7 factors should instead be picked to make the *whole*
purity-vs-completeness curve as favorable as possible as epsilon varies --
i.e. maximize the area under that curve (AUC), not any single point on it.
This script ranks auxiliary-factor combinations by worst-case (regret-
minimizing) crude AUC across every benchmark supplied, to shortlist a small
number of promising candidates worth a proper fine-epsilon-sweep follow-up
(see run_epsilon_auc_sweep.py).

crude_auc here is just the trapezoidal area under the 2 (purity,
completeness) points already available (epsilon=0.05 and epsilon=0.3) --
a rough proxy only, since it's built from 2 points, not the fine sweep the
follow-up phase will run.
"""
import argparse
import glob
import json
import os

import pandas as pd

AUX_FACTORS = ["fragment_tolerance", "precursor_tolerance", "transform",
               "top_n_peaks", "min_peaks", "min_relative_intensity"]
# min_mz_range is deliberately excluded from the combination key: the
# proteomics and metabolomics screens tested it at different, non-overlapping
# level pairs (100/250 vs 50/100), informed by domain-specific priors, so a
# combination key that includes it can only ever compare the single value
# (100) both screens happened to share. We already have independent,
# unambiguous evidence for its direction (confirmed inert across 100-250 for
# proteomics; dominant/monotonic, lower-is-better across 50-100 for
# metabolomics) -- it's handled as its own wider axis in the Phase 2 fine
# sweep instead of being locked in here. Rows are averaged over whatever
# min_mz_range levels each benchmark tested.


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


def crude_auc(purities, completenesses):
    pts = sorted(zip(purities, completenesses))
    auc = 0.0
    for (p0, c0), (p1, c1) in zip(pts, pts[1:]):
        auc += (p1 - p0) * (c0 + c1) / 2.0
    return auc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--benchmark", action="append", required=True,
                     help="name=metrics_dir, repeatable, one per benchmark")
    ap.add_argument("--top-n", type=int, default=5)
    ap.add_argument("--out-json", help="write the shortlisted auxiliary combinations as JSON")
    args = ap.parse_args()

    benchmarks = {}
    for spec in args.benchmark:
        name, metrics_dir = spec.split("=", 1)
        benchmarks[name] = load_metrics(metrics_dir)
        print(f"{name}: {len(benchmarks[name])} usable rows")

    # Group each benchmark's rows by auxiliary-factor combination (excluding
    # min_mz_range, see AUX_FACTORS note), average over whatever min_mz_range
    # levels that benchmark tested at each epsilon, then take the crude AUC
    # of the resulting per-epsilon (purity, completeness) points.
    per_benchmark_auc = {}
    for name, df in benchmarks.items():
        aux_key = list(zip(*[df[c].astype(str) for c in AUX_FACTORS]))
        df = df.assign(_aux_key=aux_key)
        auc_by_combo = {}
        for combo, sub in df.groupby("_aux_key"):
            per_epsilon = sub.groupby("epsilon").agg(
                weighted_purity=("weighted_purity", "mean"),
                weighted_completeness=("weighted_completeness", "mean"),
            )
            if len(per_epsilon) < 2:
                continue
            auc_by_combo[combo] = crude_auc(per_epsilon["weighted_purity"], per_epsilon["weighted_completeness"])
        per_benchmark_auc[name] = auc_by_combo
        print(f"{name}: {len(auc_by_combo)} auxiliary combinations scored")

    # Only keep combinations present in every benchmark (should be all 128,
    # since every benchmark ran the same factorial grid).
    common_combos = set.intersection(*(set(d.keys()) for d in per_benchmark_auc.values()))
    print(f"{len(common_combos)} auxiliary combinations common to all {len(benchmarks)} benchmarks")

    rows = []
    for combo in common_combos:
        aucs = {name: per_benchmark_auc[name][combo] for name in benchmarks}
        rows.append({
            **dict(zip(AUX_FACTORS, combo)),
            **{f"auc_{name}": v for name, v in aucs.items()},
            "worst_case_auc": min(aucs.values()),
            "mean_auc": sum(aucs.values()) / len(aucs),
        })
    result = pd.DataFrame(rows).sort_values("worst_case_auc", ascending=False)

    print()
    print("=" * 100)
    print(f"TOP {args.top_n} AUXILIARY COMBINATIONS BY WORST-CASE CRUDE AUC ACROSS ALL BENCHMARKS")
    print("=" * 100)
    cols = AUX_FACTORS + [f"auc_{n}" for n in benchmarks] + ["worst_case_auc", "mean_auc"]
    print(result[cols].head(args.top_n).to_string(index=False))

    if args.out_json:
        shortlist = result.head(args.top_n)[AUX_FACTORS].to_dict(orient="records")
        with open(args.out_json, "w") as f:
            json.dump(shortlist, f, indent=2)
        print(f"\nWrote shortlist to {args.out_json}")


if __name__ == "__main__":
    main()
