"""
Regenerates figures/performance_metrics.png (main.tex Figure
fig:speed_and_mem_scaling) and the redshift_performance_gb table values from
pxd000561_scaling_results_v2.csv (produced by run_pxd000561_scaling_ds4_v2.sh).

Four series: {approx, exact} x {lowmem, normal}. lowmem forces the
streaming/spill-to-disk ingest path (--low-mem-threshold 0); normal forces
regular in-memory ingest (--low-mem-threshold set above the largest
fraction's spectra count). The previous version of this script/data never
distinguished the two -- every run silently auto-triggered low-mem ingest
(default threshold 200k spectra, far below every tested fraction), so the
old "approx"/"exact" comparison was actually always lowmem vs lowmem.

The published figure/table plot total peak memory (VmRSS) -- that's the
real "how much memory does this need to run" number, and a high thread
count each mmap'ing its own input file concurrently legitimately drives it
up (nothing wrong with that). RssAnon (the algorithm's own heap/stack
allocations, excluding file-backed/shared pages) is reported alongside as a
diagnostic: if VmRSS varies a lot between identical repeated runs but
RssAnon stays tight, the variance is in how many files happened to be
mmap'd at the sampling instant (OS/scheduling noise, environmental); if
RssAnon itself varies a lot, that's the algorithm's own allocation being
inconsistent, a real thing to chase.

The published table (tab:redshift_performance_gb) uses the lowmem series,
since that matches the tool's actual default behavior at this data scale.

The 95% CI bands come from 3 repeated runs per (fraction, mode, lowmem)
point on a fixed, deterministically-sampled (seed=42) file subset per
fraction -- i.e. they capture timing/RSS measurement noise, not
dataset-composition variance.
"""
import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

from _paths import data_path, figure_path, require_file


def ci95(values):
    values = np.asarray(values, dtype=float)
    n = len(values)
    mean = values.mean()
    if n < 2:
        return mean, mean, mean
    sem = values.std(ddof=1) / np.sqrt(n)
    half = sem * stats.t.ppf(0.975, n - 1)
    return mean, mean - half, mean + half


def cv_pct(values):
    """Coefficient of variation, as a percent -- how much a repeated
    measurement swings relative to its own mean, independent of scale."""
    values = np.asarray(values, dtype=float)
    if len(values) < 2 or values.mean() == 0:
        return 0.0
    return 100.0 * values.std(ddof=1) / values.mean()


def main():
    csv_path = sys.argv[1] if len(sys.argv) > 1 else data_path("pxd000561_scaling_results.csv")
    df = pd.read_csv(require_file(csv_path, "the PXD000561 scaling results CSV"))
    df["vmrss_gb"] = df["peak_vmrss_kb"] / (1024 * 1024)
    df["rssanon_gb"] = df["peak_rss_anon_kb"] / (1024 * 1024)
    df["rssfile_gb"] = df["peak_rss_file_kb"] / (1024 * 1024)

    fractions = sorted(df["fraction"].unique())
    series = [
        ("approx", "lowmem", "Exact=False, low-mem", "#2563EB", "-"),
        ("approx", "normal", "Exact=False, normal", "#93C5FD", "--"),
        ("exact", "lowmem", "Exact=True, low-mem", "#DC2626", "-"),
        ("exact", "normal", "Exact=True, normal", "#FCA5A5", "--"),
    ]

    fig, (ax_time, ax_mem) = plt.subplots(1, 2, figsize=(13, 5))

    print("\n% Table redshift_performance_gb (mean of 3 reps, low-mem series, VmRSS)")
    print("Data Subset | Time_False(s) | Mem_False(GB) | Time_True(s) | Mem_True(GB)")
    table_rows = {}

    for mode, lowmem, label, color, linestyle in series:
        time_means, time_lo, time_hi = [], [], []
        mem_means, mem_lo, mem_hi = [], [], []
        for frac in fractions:
            sub = df[(df["fraction"] == frac) & (df["mode"] == mode) & (df["lowmem"] == lowmem)]
            if sub.empty:
                time_means.append(np.nan); time_lo.append(np.nan); time_hi.append(np.nan)
                mem_means.append(np.nan); mem_lo.append(np.nan); mem_hi.append(np.nan)
                continue
            tm, tlo, thi = ci95(sub["wall_seconds"])
            mm, mlo, mhi = ci95(sub["vmrss_gb"])
            time_means.append(tm); time_lo.append(tlo); time_hi.append(thi)
            mem_means.append(mm); mem_lo.append(mlo); mem_hi.append(mhi)
            if lowmem == "lowmem":
                table_rows.setdefault(frac, {})[mode] = (tm, mm)

        ax_time.plot(fractions, time_means, marker="o", color=color, linestyle=linestyle, label=label)
        ax_time.fill_between(fractions, time_lo, time_hi, color=color, alpha=0.15)

        ax_mem.plot(fractions, mem_means, marker="o", color=color, linestyle=linestyle, label=label)
        ax_mem.fill_between(fractions, mem_lo, mem_hi, color=color, alpha=0.15)

    for frac in fractions:
        if "approx" not in table_rows.get(frac, {}) or "exact" not in table_rows.get(frac, {}):
            continue
        f_t, f_m = table_rows[frac]["approx"]
        t_t, t_m = table_rows[frac]["exact"]
        print(f"{frac}.0%  | {f_t:.2f}  | {f_m:.2f}  | {t_t:.2f}  | {t_m:.2f}")

    print("\n% Run-to-run consistency check: coefficient of variation (%) across the 3 reps")
    print("% VmRSS CV high + RssAnon CV low  -> variance is in file-cache/scheduling noise (expected)")
    print("% RssAnon CV also high            -> the algorithm's own allocation is inconsistent (a real bug)")
    print("Data Subset | Mode | Lowmem | nproc | VmRSS_CV%% | RssAnon_CV%% | RssFile_CV%%")
    for frac in fractions:
        for mode, lowmem, *_ in series:
            sub = df[(df["fraction"] == frac) & (df["mode"] == mode) & (df["lowmem"] == lowmem)]
            if sub.empty:
                continue
            nprocs = sub["nproc"].unique()
            nproc_str = str(nprocs[0]) if len(nprocs) == 1 else f"varies:{list(nprocs)}"
            print(f"{frac}.0%  | {mode}  | {lowmem}  | {nproc_str}  | "
                  f"{cv_pct(sub['vmrss_gb']):.1f}  | {cv_pct(sub['rssanon_gb']):.1f}  | "
                  f"{cv_pct(sub['rssfile_gb']):.1f}")

    ax_time.set_xlabel("Dataset Fraction (%)")
    ax_time.set_ylabel("Wall Time (s)")
    ax_time.set_title("Runtime Scaling")
    ax_time.legend(frameon=True, fontsize=8)
    ax_time.spines["top"].set_visible(False)
    ax_time.spines["right"].set_visible(False)

    ax_mem.set_xlabel("Dataset Fraction (%)")
    ax_mem.set_ylabel("Peak Memory, VmRSS (GB)")
    ax_mem.set_title("Memory Scaling")
    ax_mem.legend(frameon=True, fontsize=8)
    ax_mem.spines["top"].set_visible(False)
    ax_mem.spines["right"].set_visible(False)

    plt.suptitle("PXD000561 Subsample Scaling (Exact vs. Approximate, Low-mem vs. Normal)")
    plt.tight_layout()
    out_path = figure_path("performance_metrics.png")
    plt.savefig(out_path, dpi=300)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
