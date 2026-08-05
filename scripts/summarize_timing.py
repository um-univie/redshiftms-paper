"""
Summarise the repeated timing runs into mean, standard deviation and a 95%
confidence interval per (dataset, tool), plus the speedup of each RedshiftMS
mode over Falcon with a propagated interval.

The CI uses Student's t, not the normal approximation: n is 3 for Falcon and
10 for RedshiftMS, small enough that the difference matters.

Usage:
  python3 summarize_timing.py [--csv results/timing_repeats/timing_repeats_latest.csv]
"""
import argparse
import csv
import math
import statistics
from collections import defaultdict

# two-sided 95% critical values of Student's t, by degrees of freedom
T95 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365,
       8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179, 14: 2.145,
       19: 2.093, 29: 2.045}


def t95(df):
    if df in T95:
        return T95[df]
    keys = sorted(T95)
    return T95[min(keys, key=lambda k: abs(k - df))]


def ci95(vals):
    n = len(vals)
    m = statistics.fmean(vals)
    if n < 2:
        return m, 0.0, 0.0
    sd = statistics.stdev(vals)
    half = t95(n - 1) * sd / math.sqrt(n)
    return m, sd, half


def fmt_time(s):
    if s < 60:
        return f"{s:.2f} s"
    m, sec = divmod(s, 60)
    if m < 60:
        return f"{int(m)} min {sec:.1f} s"
    h, m = divmod(int(m), 60)
    return f"{h} h {m} min {sec:.1f} s"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default="results/timing_repeats/timing_repeats_latest.csv")
    args = ap.parse_args()

    walls = defaultdict(list)
    rss = defaultdict(list)
    for r in csv.DictReader(open(args.csv)):
        if r["wall_s"] == "NA" or r["exit_code"] != "0":
            print(f"!! excluded failed run: {r['dataset']} {r['tool']} rep{r['rep']} exit={r['exit_code']}")
            continue
        key = (r["dataset"], r["tool"])
        walls[key].append(float(r["wall_s"]))
        rss[key].append(int(r["max_rss_kb"]))

    print(f"\n{'dataset':<12}{'tool':<18}{'n':>3}{'mean':>14}{'sd':>10}{'95% CI half':>14}{'peak RSS GB':>14}")
    summary = {}
    for key in sorted(walls):
        w = walls[key]
        m, sd, half = ci95(w)
        rg = statistics.fmean(rss[key]) / 1024 / 1024
        summary[key] = (m, sd, half, len(w))
        print(f"{key[0]:<12}{key[1]:<18}{len(w):>3}{fmt_time(m):>14}{sd:>10.3f}{half:>14.3f}{rg:>14.2f}")

    print("\nspeedup over falcon (ratio of means, CI propagated in relative terms):")
    for ds in sorted({k[0] for k in summary}):
        f = summary.get((ds, "falcon"))
        if not f:
            continue
        fm, _, fh, _ = f
        for tool in ("redshift_hashed", "redshift_exact"):
            r = summary.get((ds, tool))
            if not r:
                continue
            rm, _, rh, _ = r
            ratio = fm / rm
            rel = math.hypot(fh / fm, rh / rm)
            print(f"  {ds:<12}{tool:<18}{ratio:>10.0f}x  +/- {ratio*rel:>8.0f}")

    print("\ndoes hashed differ from exact? (95% CIs overlapping means no)")
    for ds in sorted({k[0] for k in summary}):
        h = summary.get((ds, "redshift_hashed"))
        e = summary.get((ds, "redshift_exact"))
        if not (h and e):
            continue
        overlap = not (h[0] + h[2] < e[0] - e[2] or e[0] + e[2] < h[0] - h[2])
        verdict = "NO -- intervals overlap, report them as indistinguishable" if overlap else "yes -- intervals are disjoint"
        print(f"  {ds}: hashed {h[0]:.2f}+/-{h[2]:.2f} s, exact {e[0]:.2f}+/-{e[2]:.2f} s -> {verdict}")


if __name__ == "__main__":
    main()
