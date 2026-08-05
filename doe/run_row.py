"""
Runs a single DOE grid row: invokes redshift-ms with that row's CLI args,
then scores the result with evaluate_clustering.py.

Includes a staleness guard: cross-checks the freshly-written metrics file's
n_clusters against redshift-ms's own log-reported cluster count. Without
this, a metrics-writing step that exits 0 without actually (re)writing the
file (observed in practice under concurrent load on shared/network storage)
silently leaves a stale, unrelated result in place, indistinguishable from a
genuine success -- any mismatch here overwrites the metrics file with an
explicit FAILED row instead.
"""
import argparse
import csv
import os
import re
import subprocess
import sys
import time

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def log_reported_clusters(log_path):
    m = re.search(r"clustered \d+ spectra across (\d+) clusters", open(log_path).read())
    return int(m.group(1)) if m else None


def metrics_n_clusters(metrics_out):
    with open(metrics_out) as f:
        row = next(csv.DictReader(f))
    return int(row["n_clusters"])


def write_failure(metrics_out, row, elapsed, **extra):
    fail_row = {k: row[k] for k in row}
    fail_row["elapsed_s"] = elapsed
    fail_row["FAILED"] = True
    fail_row.update(extra)
    pd.DataFrame([fail_row]).to_csv(metrics_out, index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grid-csv", required=True)
    ap.add_argument("--row-id", type=int, required=True, help="run_id to execute")
    ap.add_argument("--input-list", required=True, help="file with one spectrum-file path per line")
    ap.add_argument("--ground-truth", required=True, help="CSV with USI,PeptideSequence ground-truth annotations")
    ap.add_argument("--metrics-dir", required=True)
    ap.add_argument("--redshift-bin", required=True)
    ap.add_argument("--preset", default="proteomics")
    ap.add_argument("--identity-column", default="PeptideSequence",
                     help="ground-truth identity column to score against, e.g. PeptideSequence or InChIKey")
    ap.add_argument("--merge-leucine-isoleucine", action="store_true",
                     help="pass through to evaluate_clustering.py -- only meaningful for peptide sequences")
    args = ap.parse_args()

    os.makedirs(args.metrics_dir, exist_ok=True)

    with open(args.grid_csv) as f:
        rows = list(csv.DictReader(f))
    row = next(r for r in rows if int(r["run_id"]) == args.row_id)

    with open(args.input_list) as f:
        input_files = [l.strip() for l in f if l.strip()]

    out_csv = row["out_csv"]
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    log_path = out_csv.replace(".csv", ".log")
    metrics_out = os.path.join(args.metrics_dir, f"{row['run_name']}.csv")

    cmd = [args.redshift_bin] + input_files + ["-p", args.preset, "-o", out_csv] + row["cli_extra_args"].split()

    t0 = time.time()
    with open(log_path, "w") as logf:
        ret = subprocess.run(cmd, stdout=logf, stderr=subprocess.STDOUT)
    elapsed = time.time() - t0

    if ret.returncode != 0 or not os.path.exists(out_csv):
        write_failure(metrics_out, row, elapsed, returncode=ret.returncode)
        print(f"[FAILED] run_id={args.row_id} returncode={ret.returncode}, see {log_path}", file=sys.stderr)
        return

    tags = [f"{k}={row[k]}" for k in row] + [f"elapsed_s={elapsed:.2f}"]
    eval_cmd = [
        sys.executable, os.path.join(HERE, "evaluate_clustering.py"),
        "-i", out_csv, "-d", args.ground_truth,
        "--out-summary", out_csv.replace(".csv", "_purity.csv"),
        "--out-identity", out_csv.replace(".csv", "_completeness.csv"),
        "--identity-column", args.identity_column,
        "--metrics-out", metrics_out,
    ]
    if args.merge_leucine_isoleucine:
        eval_cmd.append("--merge-leucine-isoleucine")
    for t in tags:
        eval_cmd += ["--tag", t]

    ret2 = subprocess.run(eval_cmd)
    if ret2.returncode != 0:
        write_failure(metrics_out, row, elapsed, eval_returncode=ret2.returncode)
        print(f"[EVAL FAILED] run_id={args.row_id}, cluster output kept at {out_csv}", file=sys.stderr)
        return

    log_n = log_reported_clusters(log_path)
    try:
        metrics_n = metrics_n_clusters(metrics_out)
    except Exception as e:
        write_failure(metrics_out, row, elapsed, stale_metrics=f"metrics_out unreadable after eval: {e}")
        print(f"[STALE METRICS] run_id={args.row_id}: metrics_out unreadable: {e}", file=sys.stderr)
        return

    if log_n is not None and metrics_n != log_n:
        reason = f"log reports {log_n} clusters, metrics_out has {metrics_n} (stale/no-op write)"
        write_failure(metrics_out, row, elapsed, stale_metrics=reason)
        print(f"[STALE METRICS] run_id={args.row_id}: {reason}", file=sys.stderr)


if __name__ == "__main__":
    main()
