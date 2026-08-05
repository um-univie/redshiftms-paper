"""
Epsilon sweep grid for the proteomics preset (Table: Proteomics epsilon sweep).

Every factor except epsilon is pinned to the shipped proteomics preset, so the
resulting rows differ in epsilon alone and can be placed in one table. The
factor levels here are the winning levels of the 8-factor screen produced by
doe/generate_grid.py.

Output schema is identical to that screening grid, so the same runners
(doe/run_row.py for one point, doe/run_grid.py for a whole grid) and the same
evaluator (doe/evaluate_clustering.py) apply unchanged.

Usage:
  python3 generate_epsilon_grid.py --dataset PXD000561 \
      --input-list <file with one mgf path per line> --out-dir <dir>
"""
import argparse
import csv
import os

# Shipped proteomics preset, every factor but epsilon.
PRESET = {
    "fragment_tolerance": (0.05, "--fragment-tolerance", "{}da"),
    "precursor_tolerance": (20, "--precursor-tolerance", "{}ppm"),
    "transform": ("none", "--transform", "{}"),
    "top_n_peaks": (50, "--top-n-peaks", "{}"),
    "min_peaks": (3, "--min-peaks", "{}"),
    "min_mz_range": (100, "--min-mz-range", "{}"),
    "min_relative_intensity": (0.01, "--min-relative-intensity", "{}"),
}

# 0.05 and 0.3 are re-run rather than reused from the screen, so that every row
# of the published table comes from one machine, one binary and one evaluator.
EPSILONS = [0.01, 0.02, 0.05, 0.1, 0.2, 0.3]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--input-list", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--redshift-bin", required=True)
    args = ap.parse_args()

    results_dir = os.path.join(args.out_dir, "cluster_results")
    os.makedirs(results_dir, exist_ok=True)

    rows = []
    for run_id, eps in enumerate(EPSILONS):
        cli = ["--epsilon", str(eps)]
        factors = {"epsilon": eps}
        for name, (val, flag, fmt) in PRESET.items():
            factors[name] = val
            cli += [flag, fmt.format(val)]

        run_name = f"{args.dataset}_epsfill_{run_id:03d}"
        row = {
            "run_id": run_id,
            "run_name": run_name,
            "phase": "epsfill",
            "out_csv": os.path.join(results_dir, f"{run_name}.csv"),
        }
        row.update(factors)
        row["cli_extra_args"] = " ".join(cli)
        rows.append(row)

    grid_path = os.path.join(args.out_dir, f"{args.dataset}_epsilon_grid.csv")
    with open(grid_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {len(rows)} rows to {grid_path}")


if __name__ == "__main__":
    main()
