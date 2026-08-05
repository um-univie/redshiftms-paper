"""
Generic DOE grid generator for redshift-ms parameter screening/refinement.

Takes a JSON factors file describing which CLI flags to vary and at what
levels (see factors/*.json for examples), and emits a full-factorial grid CSV
-- one row per level combination, consumed by run_row.py / run_grid.py.

Factors file format:
{
  "factors": [
    {"name": "epsilon", "flag": "--epsilon", "levels": [0.05, 0.3], "format": "{}"},
    {"name": "transform", "flag": "--transform", "levels": ["none", "sqrt"], "format": "{}"}
  ],
  "fixed_args": ["--min-peaks", "3"]
}

Usage:
  python3 generate_grid.py --factors factors/proteomics_screen.json \
      --dataset PXD000561 --out-dir results/PXD000561_screen --phase screen
"""
import argparse
import csv
import itertools
import json
import os


def load_factors(path):
    with open(path) as f:
        spec = json.load(f)
    return spec["factors"], spec.get("fixed_args", [])


def build_grid(factors, fixed_args, dataset, phase, results_dir):
    level_lists = [f["levels"] for f in factors]
    rows = []
    for run_id, combo in enumerate(itertools.product(*level_lists)):
        factor_values = {}
        cli_parts = []
        for factor, val in zip(factors, combo):
            factor_values[factor["name"]] = val
            cli_parts.append(factor["flag"])
            cli_parts.append(factor.get("format", "{}").format(val))
        cli_parts.extend(fixed_args)

        run_name = f"{dataset}_{phase}_{run_id:03d}"
        out_csv = os.path.join(results_dir, f"{run_name}.csv")
        row = {"run_id": run_id, "run_name": run_name, "phase": phase, "out_csv": out_csv}
        row.update(factor_values)
        row["cli_extra_args"] = " ".join(cli_parts)
        rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--factors", required=True, help="path to a factors JSON file")
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--phase", default="screen", help="short label stored in the grid's phase column and run names")
    args = ap.parse_args()

    factors, fixed_args = load_factors(args.factors)

    os.makedirs(args.out_dir, exist_ok=True)
    results_dir = os.path.join(args.out_dir, "cluster_results")
    os.makedirs(results_dir, exist_ok=True)

    rows = build_grid(factors, fixed_args, args.dataset, args.phase, results_dir)

    grid_path = os.path.join(args.out_dir, f"{args.dataset}_{args.phase}_grid.csv")
    fieldnames = ["run_id", "run_name", "phase", "out_csv"] + [f["name"] for f in factors] + ["cli_extra_args"]
    with open(grid_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow(r)

    print(f"Wrote {len(rows)} runs to {grid_path}")


if __name__ == "__main__":
    main()
