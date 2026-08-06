"""
Build the Supporting Information sensitivity tables (S1, epsilon; S2, hash
size) from the repeated measurements produced by 06_si_sensitivity_ds4.sbatch.

Both tables report sub-second wall times, so each cell is a mean over repeats
with its 95% confidence interval rather than a single measurement. Where the
intervals of neighbouring configurations overlap, the accompanying prose must
not claim a difference between them; `--check` prints which pairs overlap.

Usage:
  python3 build_si_tables.py [--csv results/si_sensitivity/si_sensitivity_latest.csv]
"""
import argparse

from _paths import table_path
import csv
import math
import statistics
from collections import defaultdict

T95 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447,
       7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228}


def ci95(vals):
    n = len(vals)
    m = statistics.fmean(vals)
    if n < 2:
        return m, 0.0
    sd = statistics.stdev(vals)
    return m, T95.get(n - 1, 2.228) * sd / math.sqrt(n)


def load(path):
    groups = defaultdict(lambda: {"wall": [], "rss": [], "clustered": []})
    for r in csv.DictReader(open(path)):
        if r["exit_code"] != "0" or r["wall_s"] == "NA":
            print(f"!! excluded: {r['table']} eps={r['epsilon']} m={r['hash_size']} "
                  f"rep{r['rep']} exit={r['exit_code']}")
            continue
        key = (r["table"], r["epsilon"], r["hash_size"])
        groups[key]["wall"].append(float(r["wall_s"]))
        groups[key]["rss"].append(int(r["max_rss_kb"]))
        if r["spectra_clustered"] != "NA":
            groups[key]["clustered"].append(int(r["spectra_clustered"]))
    return groups


def emit(groups, table, keycol, out):
    rows = sorted((k for k in groups if k[0] == table),
                  key=lambda k: float(k[1] if keycol == "epsilon" else k[2]))
    lines = []
    for k in rows:
        g = groups[k]
        w, wh = ci95(g["wall"])
        # /usr/bin/time %M is in KiB, so this is MiB -- the SI tables are
        # labelled MiB to match, not MB.
        rss_mib = statistics.fmean(g["rss"]) / 1024
        clustered = g["clustered"]
        # the clustered count is deterministic; flag it loudly if it is not
        if clustered and len(set(clustered)) > 1:
            print(f"!! {table} {k[1:]} clustered count varies across repeats: "
                  f"{sorted(set(clustered))} -- clustering is meant to be deterministic")
        c = clustered[0] if clustered else "n/a"
        label = k[1] if keycol == "epsilon" else k[2]
        lines.append(f"{label} & {w:.3f} $\\pm$ {wh:.3f} & {rss_mib:.0f} & "
                     f"{c:,} \\\\".replace(",", "{,}"))
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"wrote {out} ({len(lines)} rows)")
    return rows


def overlaps(groups, rows):
    print("  overlapping wall-time intervals (do not claim a difference):")
    found = False
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            a, ah = ci95(groups[rows[i]]["wall"])
            b, bh = ci95(groups[rows[j]]["wall"])
            if not (a + ah < b - bh or b + bh < a - ah):
                print(f"    {rows[i][1:]} vs {rows[j][1:]}: "
                      f"{a:.3f}±{ah:.3f} vs {b:.3f}±{bh:.3f}")
                found = True
    if not found:
        print("    none -- every configuration is separable")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default="results/si_sensitivity/si_sensitivity_latest.csv")
    args = ap.parse_args()

    groups = load(args.csv)
    if not groups:
        raise SystemExit(f"no usable rows in {args.csv}")

    print("\n--- Table S1: epsilon sensitivity ---")
    r1 = emit(groups, "S1", "epsilon", table_path("si_table_S1_body.tex"))
    overlaps(groups, r1)

    print("\n--- Table S2: hash-size sensitivity ---")
    r2 = emit(groups, "S2", "hash_size", table_path("si_table_S2_body.tex"))
    overlaps(groups, r2)


if __name__ == "__main__":
    main()
