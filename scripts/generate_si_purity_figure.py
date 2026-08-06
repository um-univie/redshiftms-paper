"""
Regenerates figures/si/pxd023047_purity_completeness_eps.pdf (SI figure S1),
weighted purity and completeness vs. epsilon on PXD023047 scored against the
MS-GF+ 1% FDR ground truth.

Input is data/si_purity/PXD023047_si_purity.csv, which ships with the
repository -- unlike the other figure scripts this one needs no raw spectra,
no compiled Rust binary, and no environment variables. Reproduce the CSV
itself from raw data with doe/run_pxd023047_si_purity.sh.

The same CSV feeds SI table S4 via build_si_purity_table.py, so figure and
table cannot disagree.

Usage:
  python3 scripts/generate_si_purity_figure.py [--csv PATH] [--out PATH]
"""
import argparse
import csv

import matplotlib.pyplot as plt

from _paths import data_path, figure_path, require_file

PURITY_COLOR = "#2a5d9f"
COMPLETENESS_COLOR = "#c1442a"

# Total spectra ingested from the 18 PXD023047 files, for the title. The
# figure is specific to this dataset, so this is a constant, not an input.
N_SPECTRA = 163_927


def load(path):
    rows = []
    for r in csv.DictReader(open(path)):
        rows.append(
            {
                "eps": float(r["epsilon"]),
                "purity": float(r["weighted_purity"]),
                "completeness": float(r["weighted_completeness"]),
            }
        )
    rows.sort(key=lambda r: r["eps"])
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default=None,
                    help="default: data/si_purity/PXD023047_si_purity.csv")
    ap.add_argument("--out", default=None,
                    help="default: figures/si/pxd023047_purity_completeness_eps.pdf")
    args = ap.parse_args()

    csv_path = require_file(
        args.csv or data_path("si_purity/PXD023047_si_purity.csv"),
        "the PXD023047 SI purity sweep (produce it with doe/run_pxd023047_si_purity.sh)",
    )
    out_path = args.out or figure_path("si/pxd023047_purity_completeness_eps.pdf")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rows = load(csv_path)
    if not rows:
        raise SystemExit(f"{csv_path} contained no rows")

    eps = [r["eps"] for r in rows]
    purity = [r["purity"] for r in rows]
    completeness = [r["completeness"] for r in rows]

    print("epsilon | weighted purity | weighted completeness")
    for r in rows:
        print(f"{r['eps']:>7.2f} | {r['purity']:.4f}          | {r['completeness']:.4f}")

    fig, ax_p = plt.subplots(figsize=(7.5, 5))

    ax_p.plot(eps, purity, marker="o", color=PURITY_COLOR, label="purity")
    ax_p.set_xlabel("epsilon")
    ax_p.set_ylabel("weighted purity (MS-DB, PeptideSequence)", color=PURITY_COLOR)
    ax_p.tick_params(axis="y", labelcolor=PURITY_COLOR)
    # Purity never leaves the top 3% of its range on this dataset; an axis
    # anchored at 0 would render the whole curve as a flat line.
    ax_p.set_ylim(0.970, 1.000)

    ax_c = ax_p.twinx()
    ax_c.plot(eps, completeness, marker="s", linestyle="--", color=COMPLETENESS_COLOR,
              label="completeness")
    ax_c.set_ylabel("weighted completeness (MS-DB)", color=COMPLETENESS_COLOR)
    ax_c.tick_params(axis="y", labelcolor=COMPLETENESS_COLOR)
    ax_c.set_ylim(0.0, 1.0)

    ax_p.set_title(
        f"PXD023047: purity/completeness vs. epsilon\n"
        f"(MS-GF+ 1% FDR ground truth, {N_SPECTRA:,} spectra)"
    )

    fig.tight_layout()
    fig.savefig(out_path)
    # The SI includes the PDF; the PNG is for quick viewing and for anyone
    # rebuilding the manuscript with a graphicx setup that prefers raster.
    png_path = out_path.with_suffix(".png")
    fig.savefig(png_path, dpi=300)
    print(f"\nWrote {out_path}\nWrote {png_path}")


if __name__ == "__main__":
    main()
