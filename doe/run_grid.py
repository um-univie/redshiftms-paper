"""
Runs every row of a DOE grid CSV in parallel via run_row.py subprocesses,
writing progress to stdout and a metrics CSV per row (metrics-dir).
"""
import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def run_row(grid_csv, row_id, run_name, input_list, ground_truth, metrics_dir, redshift_bin, preset,
            identity_column, merge_leucine_isoleucine):
    cmd = [
        sys.executable, os.path.join(HERE, "run_row.py"),
        "--grid-csv", grid_csv,
        "--row-id", str(row_id),
        "--input-list", input_list,
        "--ground-truth", ground_truth,
        "--metrics-dir", metrics_dir,
        "--redshift-bin", redshift_bin,
        "--preset", preset,
        "--identity-column", identity_column,
    ]
    if merge_leucine_isoleucine:
        cmd.append("--merge-leucine-isoleucine")
    t0 = time.time()
    ret = subprocess.run(cmd, capture_output=True, text=True)
    elapsed = time.time() - t0

    metrics_path = os.path.join(metrics_dir, f"{run_name}.csv")
    if ret.returncode != 0:
        return row_id, False, f"run_row.py itself crashed, rc={ret.returncode}: {ret.stderr[-500:]}"
    if not os.path.exists(metrics_path):
        return row_id, False, "run_row.py exited 0 but wrote no metrics file"
    content = open(metrics_path).read()
    ok = ",True," not in content and not content.rstrip().endswith(",True")
    return row_id, ok, "" if ok else f"failed, see {metrics_path} (elapsed {elapsed:.1f}s)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grid-csv", required=True)
    ap.add_argument("--input-list", required=True)
    ap.add_argument("--ground-truth", required=True)
    ap.add_argument("--metrics-dir", required=True)
    ap.add_argument("--redshift-bin", required=True)
    ap.add_argument("--preset", default="proteomics")
    ap.add_argument("--identity-column", default="PeptideSequence",
                     help="ground-truth identity column to score against, e.g. PeptideSequence or InChIKey")
    ap.add_argument("--merge-leucine-isoleucine", action="store_true",
                     help="pass through to evaluate_clustering.py -- only meaningful for peptide sequences")
    ap.add_argument("--concurrency", type=int, default=4)
    args = ap.parse_args()

    grid = pd.read_csv(args.grid_csv)
    n_rows = len(grid)
    run_names = dict(zip(grid["run_id"], grid["run_name"]))

    n_done = n_ok = n_fail = 0
    with ThreadPoolExecutor(max_workers=args.concurrency) as ex:
        futs = {
            ex.submit(run_row, args.grid_csv, int(i), run_names[i], args.input_list, args.ground_truth,
                      args.metrics_dir, args.redshift_bin, args.preset,
                      args.identity_column, args.merge_leucine_isoleucine): i
            for i in grid["run_id"]
        }
        for fut in as_completed(futs):
            row_id, ok, detail = fut.result()
            n_done += 1
            if ok:
                n_ok += 1
            else:
                n_fail += 1
                print(f"[FAIL] row {row_id}: {detail}", file=sys.stderr, flush=True)
            if n_done % 10 == 0 or n_done == n_rows:
                print(f"progress: {n_done}/{n_rows} done ({n_ok} ok, {n_fail} fail)", flush=True)

    print(f"GRID_DONE ok={n_ok} fail={n_fail}")


if __name__ == "__main__":
    main()
