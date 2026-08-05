"""
Regenerates figures/master_csv_proteomics_final_comparison.png (main.tex
Figure fig:dataset_overview) from the Falcon-vs-redshift-ms epsilon sweep
(../../ms-cluster-benchmark/benchmark/run_falcon_eps_sweep_ds4.sh) on
PXD021518 (the larger of the two proteomics benchmark datasets -- PXD023047
is no longer shown here), scored against two independent ground truths:

  - MS-RT proxy (rt_proxy_ground_truth_<dataset>.csv, built by
    build_ms_rt_proxy.py from the raw MGFs -- covers every ingested
    spectrum, tool-independent).
  - MS-DB (tests/<dataset>/overall_spectrum_annotations.csv, MS-GF+ PSMs
    at 1% FDR against the matching reference proteome -- covers only the
    annotated subset of spectra).

Layout: 1 row (PXD021518) x 3 columns:
  (A) Cumulative cluster size distribution at the canonical eps=0.1
      operating point (clusters ranked largest to smallest).
  (B) MS-RT proxy purity vs. N10 across the epsilon sweep.
  (C) MS-DB (peptide) purity vs. N10 across the epsilon sweep.
for Falcon, RedshiftMS (hashed), and RedshiftMS (exact).

Each of (B)/(C)'s legend reports AUC(N10, purity) -- trapezoidal area under
the curve, x=purity, y=N10 -- but CLIPPED to the purity range all three
tools were actually tested in (the intersection of their purity domains),
not each tool's own full tested range. This matters: an uncorrected AUC
credits whichever tool's tested epsilon values happen to reach furthest
into low-purity/high-N10 (or high-completeness) territory, even if that's
purely because its epsilon grid was pushed slightly further in that
direction -- not because its purity/N10 tradeoff is actually better at any
point the other tool was also tested at. On PXD021518, RedshiftMS's
eps=0.5 point reaches N10=289 at purity=0.82, well past Falcon's tested
range (max N10=180 at purity=0.93); crediting RedshiftMS for that
unmatched region previously made its raw AUC look larger even though, at
every EPSILON value both tools were tested at, Falcon's purity is equal or
higher. Clipping to the shared purity domain removes this artifact and
answers the real question: within the region we can actually compare,
whose curve is better? (Verified by hand against the raw per-eps values in
this script's own printed table before committing to this fix.) Printed
as a plain-text table at the end of this script's output. If RedshiftMS
(hashed and/or exact) has a higher clipped AUC than Falcon on a panel,
that tool's legend entry is marked with a dagger and the panel gets a
"beats Falcon" annotation.

N10 uses the exact definition in
oxidems_lib::clustering::cluster::experiment::SpectralExperiment::calculate_n10_value:
the size of the cluster at which, ranking clusters largest to smallest, the
cumulative clustered-spectra count first reaches 10% of that tool's own
total ingested spectra. Falcon's output marks unclustered spectra with
cluster=-1 (dropped before scoring, but counted in its own total);
redshift-ms simply omits them (its total comes from the
"total_spectra_parsed" header line), so both tools' N10/purity are computed
relative to their own effective input size, not a shared external one.

MS-RT proxy purity reimplements
SpectralExperiment::calculate_cluster_purity/average_weighted_cluster_purity
directly from each cluster's own (identifier, precursor_mz, retention_time)
columns -- NOT a merge against build_ms_rt_proxy.py's global ground-truth
labels. This distinction matters: a cluster spanning multiple source files
(e.g. the same peptide correctly grouped across 18 replicate injections) has
no single ground-truth label shared across those files, so a plain
identity-merge purity would incorrectly penalize exactly the multi-file
clustering the method is meant to reward. The real per-cluster algorithm
instead unions spectra within each *contributing file* independently (single
linkage on precursor m/z and retention time, tolerances per the
Experimental Section: 0.01 Da / 65 s for proteomics), takes the largest
RT-cohesive sub-component per file, and sums those maxima across all files
present in the cluster; purity is that sum divided by the cluster size.
MS-DB (peptide-identity) purity has no such multi-file caveat -- the same
peptide sequence in two different files really is the same ground-truth
identity -- so it keeps the standard identity-merge computation.
"""
import argparse
import glob
import os
import re
import subprocess

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from _paths import env_dir, figure_path

TRAPZ = getattr(np, "trapezoid", None) or np.trapz


def auc_n10_vs_purity_clipped(purity_values, n10_values, lo, hi):
    """Trapezoidal AUC(N10, purity) restricted to [lo, hi] on the purity
    axis -- lo/hi should be the intersection of every compared tool's own
    tested purity range, so no tool is credited for area outside a region
    every tool was actually evaluated in. Interpolates the curve's value at
    the clip boundaries if they fall strictly inside the tool's own range."""
    x = np.array(purity_values)
    y = np.array(n10_values)
    order = np.argsort(x)
    x, y = x[order], y[order]
    if hi <= lo:
        return 0.0
    mask = (x >= lo) & (x <= hi)
    xin, yin = x[mask], y[mask]
    if len(xin) == 0 or xin[0] > lo:
        y_lo = np.interp(lo, x, y)
        xin = np.concatenate([[lo], xin])
        yin = np.concatenate([[y_lo], yin])
    if xin[-1] < hi:
        y_hi = np.interp(hi, x, y)
        xin = np.concatenate([xin, [hi]])
        yin = np.concatenate([yin, [y_hi]])
    return float(TRAPZ(yin, xin))


MSRT_MZ_TOL = 0.01
MSRT_RT_TOL = 65.0

TOOLS = ["falcon", "redshift", "redshift_exact"]
TOOL_LABELS = {
    "falcon": "Falcon",
    "redshift": "RedshiftMS (hashed)",
    "redshift_exact": "RedshiftMS (exact)",
}
TOOL_COLORS = {
    "falcon": "#2a78d6",
    "redshift": "#eb6834",
    "redshift_exact": "#1baf7a",
}
TOOL_CSV_NAME = {
    "falcon": "falcon_out.csv",
    "redshift": "redshift_out.csv",
    "redshift_exact": "redshift_out_exact.csv",
}
DATASETS = ["PXD021518"]
EPS_VALUES = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5]
CANONICAL_EPS = 0.1


def read_cluster_csv(path):
    header_total = None
    with open(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            m = re.match(r"#\s*total_spectra_parsed\s*=\s*(\d+)", line)
            if m:
                header_total = int(m.group(1))
    df = pd.read_csv(path, comment="#")
    return df, header_total


def clustered_and_total(tool, path):
    df, header_total = read_cluster_csv(path)
    if tool == "falcon":
        total = len(df)
        clustered = df[df["cluster"] != -1]
    else:
        total = header_total
        clustered = df
    return clustered, total


def n10_value(cluster_sizes, total):
    threshold = (total * 10) // 100
    cumulative = 0
    for size in sorted(cluster_sizes, reverse=True):
        cumulative += size
        if cumulative >= threshold:
            return size
    return 0


def weighted_purity_msdb(clustered_df, ground_truth_df, identity_col, merge_leucine_isoleucine=False):
    merged = pd.merge(clustered_df, ground_truth_df, left_on="identifier", right_on="USI", how="inner")
    if merged.empty:
        return float("nan")
    if merge_leucine_isoleucine:
        merged = merged.copy()
        merged[identity_col] = merged[identity_col].str.replace("I", "L")
    grouped = merged.groupby("cluster")
    sizes = grouped.size()
    purity = grouped[identity_col].apply(lambda s: s.value_counts().max() / len(s))
    return float((purity * sizes).sum() / sizes.sum())


def largest_rt_cohesive_component(mz_values, rt_values, mz_tol, rt_tol):
    """Largest single-linkage component under (|dmz|<=mz_tol AND |drt|<=rt_tol),
    mirroring SpectralExperiment::calculate_cluster_purity's inner union-find."""
    n = len(mz_values)
    if n <= 1:
        return n
    order = sorted(range(n), key=lambda i: mz_values[i])
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a in range(n):
        i = order[a]
        mzi, rti = mz_values[i], rt_values[i]
        for b in range(a + 1, n):
            j = order[b]
            if mz_values[j] - mzi > mz_tol:
                break
            if abs(rti - rt_values[j]) <= rt_tol:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[ri] = rj

    sizes = {}
    for idx in range(n):
        r = find(idx)
        sizes[r] = sizes.get(r, 0) + 1
    return max(sizes.values())


def ms_rt_cluster_purity(cluster_df, mz_tol=MSRT_MZ_TOL, rt_tol=MSRT_RT_TOL):
    file_names = cluster_df["identifier"].str.split(":").str[2]
    total = len(cluster_df)
    sum_max = 0
    for _fname, grp in cluster_df.groupby(file_names):
        sum_max += largest_rt_cohesive_component(
            grp["precursor_mz"].values, grp["retention_time"].values, mz_tol, rt_tol
        )
    return sum_max / total


MSRT_BINARY = os.path.join(os.path.dirname(__file__), "..", "target", "release", "examples", "msrt_purity_from_csv")


def weighted_purity_msrt_fast(csv_path, mz_tol=MSRT_MZ_TOL, rt_tol=MSRT_RT_TOL):
    """Calls the compiled msrt_purity_from_csv Rust tool (examples/msrt_purity_from_csv.rs)
    instead of the pure-Python largest_rt_cohesive_component/ms_rt_cluster_purity path
    below -- ~2500x faster (0.5s vs ~20-25min on PXD021518's ~1.2M clustered spectra),
    verified to match the Python implementation to 6 significant figures on real data.
    Falls back to the slow Python path if the binary hasn't been built
    (`cargo build --release --example msrt_purity_from_csv` from oxidems_lib/)."""
    if not os.path.exists(MSRT_BINARY):
        return None
    result = subprocess.run(
        [MSRT_BINARY, csv_path, str(mz_tol), str(rt_tol)],
        capture_output=True, text=True, check=True,
    )
    m = re.search(r"weighted_purity=([\d.]+)", result.stdout)
    return float(m.group(1)) if m else None


def weighted_purity_msrt(clustered_df, mz_tol=MSRT_MZ_TOL, rt_tol=MSRT_RT_TOL):
    """Slow pure-Python reference implementation -- kept for cases without a
    file path (e.g. an already-filtered/merged in-memory dataframe) and as
    the correctness reference weighted_purity_msrt_fast was verified against.
    Prefer weighted_purity_msrt_fast(csv_path) when a file path is available."""
    total_product = 0.0
    total_weight = 0
    for _cid, grp in clustered_df.groupby("cluster"):
        p = ms_rt_cluster_purity(grp, mz_tol, rt_tol)
        total_product += len(grp) * p
        total_weight += len(grp)
    if total_weight == 0:
        return float("nan")
    return total_product / total_weight


def load_db_ground_truths(tests_dir):
    return {
        ds: pd.read_csv(os.path.join(tests_dir, ds, "overall_spectrum_annotations.csv"))
        for ds in DATASETS
    }


def find_latest_sweep_dir(results_root):
    candidates = sorted(glob.glob(os.path.join(results_root, "falcon_eps_sweep_*")))
    if not candidates:
        raise FileNotFoundError(f"No falcon_eps_sweep_* directory found under {results_root}")
    return candidates[-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--results-dir",
        default=None,
        help="Path to a falcon_eps_sweep_<timestamp> directory (default: the "
        "latest one under $MSCB_RESULTS)",
    )
    ap.add_argument(
        "--tests-dir",
        default=None,
        help="Directory holding one subdirectory per accession, each with an "
        "overall_spectrum_annotations.csv (default: $REDSHIFT_SPECTRA_DIR)",
    )
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    results_dir = args.results_dir or find_latest_sweep_dir(
        env_dir("MSCB_RESULTS", "the ms-cluster-benchmark benchmark/results directory")
    )
    tests_dir = args.tests_dir or env_dir(
        "REDSHIFT_SPECTRA_DIR", "the parent directory of your raw MGF/mzML datasets"
    )
    out_path = args.out or figure_path("master_csv_proteomics_final_comparison.png")
    print(f"Reading sweep results from {results_dir}")
    print(f"Epsilon range tested: {EPS_VALUES}")

    db_gt = load_db_ground_truths(tests_dir)

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))

    for dataset in DATASETS:
        ax_dist, ax_rt, ax_db = axes

        points = {tool: {"eps": [], "n10": [], "purity_rt": [], "purity_db": [], "total": [], "completeness": []} for tool in TOOLS}

        for eps in EPS_VALUES:
            for tool in TOOLS:
                csv_path = os.path.join(
                    results_dir, dataset, f"eps_{eps}", tool, TOOL_CSV_NAME[tool]
                )
                if not os.path.exists(csv_path):
                    print(f"  [skip] missing {csv_path}")
                    continue
                clustered, total = clustered_and_total(tool, csv_path)
                sizes = clustered["cluster"].value_counts().values
                n10 = n10_value(sizes, total)
                purity_rt = weighted_purity_msrt_fast(csv_path)
                if purity_rt is None:
                    print(f"  [warn] {MSRT_BINARY} not found, falling back to slow Python path")
                    purity_rt = weighted_purity_msrt(clustered)
                purity_db = weighted_purity_msdb(
                    clustered, db_gt[dataset], "PeptideSequence", merge_leucine_isoleucine=True
                )
                points[tool]["eps"].append(eps)
                points[tool]["n10"].append(n10)
                points[tool]["purity_rt"].append(purity_rt)
                points[tool]["purity_db"].append(purity_db)
                points[tool]["total"].append(total)
                points[tool]["completeness"].append(len(clustered) / total)

                if eps == CANONICAL_EPS:
                    order = pd.Series(sizes).sort_values(ascending=False).values
                    cumulative = order.cumsum() / total
                    ax_dist.plot(
                        range(1, len(cumulative) + 1),
                        cumulative,
                        color=TOOL_COLORS[tool],
                        label=TOOL_LABELS[tool],
                        linewidth=2,
                    )

        print(f"\n% Raw per-eps values -- {dataset}")
        for tool in TOOLS:
            p = points[tool]
            print(f"  {tool}: eps={p['eps']}")
            print(f"    purity_rt={[round(v,4) for v in p['purity_rt']]}")
            print(f"    purity_db={[round(v,4) for v in p['purity_db']]}")
            print(f"    n10={p['n10']}")

        for tool in TOOLS:
            p = points[tool]
            eps_order = sorted(range(len(p["eps"])), key=lambda i: p["eps"][i])
            n10_in_eps_order = [p["n10"][i] for i in eps_order]
            for a, b in zip(n10_in_eps_order, n10_in_eps_order[1:]):
                if b < a:
                    print(
                        f"  [WARNING] {dataset}/{tool}: N10 decreased with increasing "
                        f"epsilon ({n10_in_eps_order}) -- a higher epsilon should never "
                        f"produce a smaller N10 (looser threshold can only merge "
                        f"clusters, never split them). Investigate before trusting this figure."
                    )
                    break

        auc_rt = {}
        auc_db = {}
        for tool in TOOLS:
            p = points[tool]
            order = sorted(range(len(p["eps"])), key=lambda i: p["purity_rt"][i])
            ax_rt.plot(
                [p["purity_rt"][i] for i in order],
                [p["n10"][i] for i in order],
                marker="o",
                color=TOOL_COLORS[tool],
                linewidth=2,
            )
            order_db = sorted(range(len(p["eps"])), key=lambda i: p["purity_db"][i])
            ax_db.plot(
                [p["purity_db"][i] for i in order_db],
                [p["n10"][i] for i in order_db],
                marker="o",
                color=TOOL_COLORS[tool],
                linewidth=2,
            )

        # Clip to the purity range every tool was tested in (intersection),
        # not each tool's own full range -- see module docstring.
        rt_lo = max(min(points[t]["purity_rt"]) for t in TOOLS)
        rt_hi = min(max(points[t]["purity_rt"]) for t in TOOLS)
        db_lo = max(min(points[t]["purity_db"]) for t in TOOLS)
        db_hi = min(max(points[t]["purity_db"]) for t in TOOLS)
        print(f"\n% Purity domain overlap (all 3 tools) -- {dataset}")
        print(f"  MS-RT: [{rt_lo:.4f}, {rt_hi:.4f}]")
        print(f"  MS-DB: [{db_lo:.4f}, {db_hi:.4f}]")

        for tool in TOOLS:
            p = points[tool]
            auc_rt[tool] = auc_n10_vs_purity_clipped(p["purity_rt"], p["n10"], rt_lo, rt_hi)
            auc_db[tool] = auc_n10_vs_purity_clipped(p["purity_db"], p["n10"], db_lo, db_hi)

        print(f"\n% AUC(N10, purity), clipped to shared domain -- {dataset}")
        print("panel | tool | AUC | beats_falcon")
        for panel_name, auc_dict in (("MS-RT", auc_rt), ("MS-DB", auc_db)):
            falcon_auc = auc_dict["falcon"]
            for tool in TOOLS:
                beats = tool != "falcon" and auc_dict[tool] > falcon_auc
                print(f"{panel_name} | {TOOL_LABELS[tool]} | {auc_dict[tool]:.4f} | {beats}")

        for ax, auc_dict in ((ax_rt, auc_rt), (ax_db, auc_db)):
            falcon_auc = auc_dict["falcon"]
            beats_falcon = any(tool != "falcon" and auc_dict[tool] > falcon_auc for tool in TOOLS)
            for tool in TOOLS:
                dagger = " †" if (tool != "falcon" and auc_dict[tool] > falcon_auc) else ""
                ax.get_lines()[TOOLS.index(tool)].set_label(
                    f"{TOOL_LABELS[tool]} (AUC={auc_dict[tool]:.4f}){dagger}"
                )
            if beats_falcon:
                ax.text(
                    0.02, 0.02, "† beats Falcon in AUC",
                    transform=ax.transAxes, fontsize=7, color="#1baf7a",
                    verticalalignment="bottom",
                )
            else:
                ax.text(
                    0.02, 0.02, "AUC clipped to shared purity range",
                    transform=ax.transAxes, fontsize=7, color="#555555",
                    verticalalignment="bottom",
                )

        ax_dist.set_xlabel("Cluster Rank (largest to smallest)")
        ax_dist.set_ylabel("Cumulative Fraction of Spectra")
        ax_dist.set_title(f"{dataset}: Cluster Size Distribution (eps={CANONICAL_EPS})")
        ax_dist.set_xscale("log")

        ax_rt.set_xlabel("MS-RT Proxy Purity")
        ax_rt.set_ylabel("N10")
        ax_rt.set_title(f"{dataset}: MS-RT Proxy Purity vs. N10")

        ax_db.set_xlabel("MS-DB Purity")
        ax_db.set_ylabel("N10")
        ax_db.set_title(f"{dataset}: MS-DB Purity vs. N10")

        for ax in (ax_dist, ax_rt, ax_db):
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.legend(frameon=True, fontsize=8)

    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
