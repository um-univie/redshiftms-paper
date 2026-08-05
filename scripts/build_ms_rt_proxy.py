"""
Builds an MS-RT proxy ground-truth CSV (USI, rt_group_id) from a folder of
MGF files, so it can be scored with the same generic
evaluate_clustering.py used for MS-DB ground truth, against ANY tool's
cluster output (Falcon, redshift-ms, ...) -- not tied to any one tool's
internal representation.

Method (matches main.tex's Experimental Section and
oxidems_lib's SpectralExperiment::calculate_cluster_purity): within each
source file independently, union spectra whose precursor m/z and retention
time both fall within tolerance of one another (single-linkage), then label
each resulting connected component as one "rt_group".

Usage:
  python3 build_ms_rt_proxy.py <mgf_dir> --mz-tol 0.01 --rt-tol 65.0 \
      --usi-file-basename-from-mgf -o rt_proxy_ground_truth.csv
"""
import argparse
import glob
import os

import pandas as pd


def parse_mgf(path):
    """Yields (scan, precursor_mz, rt) tuples for one MGF file."""
    scan = mz = rt = None
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith("SCANS="):
                scan = int(line.strip().split("=", 1)[1])
            elif line.startswith("PEPMASS="):
                mz = float(line.strip().split("=", 1)[1].split()[0])
            elif line.startswith("RTINSECONDS="):
                rt = float(line.strip().split("=", 1)[1])
            elif line.startswith("END IONS"):
                if scan is not None and mz is not None and rt is not None:
                    yield scan, mz, rt
                scan = mz = rt = None


class UnionFind:
    def __init__(self, n):
        self.parent = list(range(n))

    def find(self, i):
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def union(self, i, j):
        ri, rj = self.find(i), self.find(j)
        if ri != rj:
            self.parent[ri] = rj


def build_rt_groups(records, mz_tol, rt_tol):
    """records: list of (scan, mz, rt), sorted by mz. Returns scan -> group_id."""
    records = sorted(records, key=lambda r: r[1])
    n = len(records)
    uf = UnionFind(n)
    for i in range(n):
        for j in range(i + 1, n):
            if records[j][1] - records[i][1] > mz_tol:
                break
            if abs(records[i][2] - records[j][2]) <= rt_tol:
                uf.union(i, j)
    group_of_scan = {}
    for idx, (scan, _mz, _rt) in enumerate(records):
        group_of_scan[scan] = uf.find(idx)
    return group_of_scan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mgf_dir")
    ap.add_argument("--mz-tol", type=float, default=0.01, help="Da")
    ap.add_argument("--rt-tol", type=float, default=65.0, help="seconds")
    ap.add_argument("-o", "--output", default="rt_proxy_ground_truth.csv")
    args = ap.parse_args()

    rows = []
    mgf_files = sorted(glob.glob(os.path.join(args.mgf_dir, "*.mgf")))
    for path in mgf_files:
        basename = os.path.splitext(os.path.basename(path))[0]
        records = list(parse_mgf(path))
        group_of_scan = build_rt_groups(records, args.mz_tol, args.rt_tol)
        for scan, group_id in group_of_scan.items():
            usi = f"mzspec:USI000000:{basename}:scan:{scan}"
            rows.append({"USI": usi, "rt_group_id": f"{basename}__{group_id}"})
        print(f"{basename}: {len(records)} spectra -> {len(set(group_of_scan.values()))} rt_groups")

    df = pd.DataFrame(rows)
    df.to_csv(args.output, index=False)
    print(f"Wrote {len(df)} rows to {args.output}")


if __name__ == "__main__":
    main()
