"""
Regenerates figures/astral_purity_completeness.png (main.tex Figure
fig:astral_purity), replacing the previous N10-based plot.

Runs the compiled examples/astral_figures Rust binary (the tuned
metabolomics preset via SpectralExperiment::metabolomics(), MS-RT proxy
purity/completeness via SpectralExperiment::average_weighted_cluster_purity)
across the same epsilon sweep used elsewhere in this paper, and parses its
stdout directly -- the binary is the single source of truth, this script
only plots what it printed.

Why this replaces the old N10 plot: N10 is only defined once cumulative
clustered spectra cross 10% of the total, which doesn't happen until
eps>=0.3 on this dataset (completeness stays under 10% below that) --
so N10 was 0 for 4 of 6 tested epsilon values and didn't communicate
anything. Purity and completeness are both bounded [0,1] and directly
show the real tradeoff at every tested epsilon.
"""
import os
import re
import subprocess
import sys

import matplotlib.pyplot as plt

from _paths import env_dir, figure_path, require_file

LINE_RE = re.compile(
    r"eps=([\d.]+): weighted_purity=([\d.]+) n10=(\d+) n_clusters=(\d+) "
    r"n_clustered=(\d+) completeness=([\d.]+) total_spectra=(\d+)"
)


def run_and_parse(binary_path):
    # The binary reads "tests/Astral" relative to its own cwd, which must be
    # oxidems_lib's root (one level up from this script's publication/ dir).
    proc = subprocess.run(
        [os.path.abspath(binary_path)], capture_output=True, text=True, check=True, cwd=".."
    )
    rows = []
    for line in proc.stdout.splitlines():
        m = LINE_RE.match(line)
        if m:
            rows.append(
                {
                    "eps": float(m.group(1)),
                    "purity": float(m.group(2)),
                    "n10": int(m.group(3)),
                    "n_clusters": int(m.group(4)),
                    "n_clustered": int(m.group(5)),
                    "completeness": float(m.group(6)),
                    "total_spectra": int(m.group(7)),
                }
            )
    return rows


def main():
    if len(sys.argv) > 1:
        binary = require_file(sys.argv[1], "the compiled astral_figures binary")
    else:
        oxidems = env_dir("OXIDEMS_REPO", "your oxidems_lib checkout")
        binary = require_file(
            oxidems / "target/release/examples/astral_figures",
            "the compiled astral_figures binary; build it with "
            "`cargo build --release --example astral_figures` in OXIDEMS_REPO",
        )
    out_path = sys.argv[2] if len(sys.argv) > 2 else figure_path("astral_purity_completeness.png")

    rows = run_and_parse(binary)
    if not rows:
        sys.exit("No eps= lines parsed from astral_figures stdout -- did the binary run/print correctly?")
    rows.sort(key=lambda r: r["eps"])

    eps = [r["eps"] for r in rows]
    purity = [r["purity"] for r in rows]
    completeness = [r["completeness"] for r in rows]
    # completeness earned per unit of clustering error (1-purity) -- see
    # main.tex's proteomics/metabolomics preset derivations for why the plain
    # purity*completeness product is misleading near a high purity ceiling.
    err_score = [c / (1.0 - p) for p, c in zip(purity, completeness)]

    print("epsilon | purity | completeness | n_clusters | n_clustered | error_rate_score")
    for r, s in zip(rows, err_score):
        print(f"{r['eps']:.2f}    | {r['purity']:.4f} | {r['completeness']:.4f}      | {r['n_clusters']:6d}    | {r['n_clustered']} | {s:.3f}")

    best_idx = err_score.index(max(err_score))
    print(f"\nerror-rate-score optimum: eps={eps[best_idx]}")

    fig, (ax_p, ax_c, ax_s) = plt.subplots(1, 3, figsize=(16, 5))

    ax_p.plot(eps, purity, marker="o", color="#2a78d6")
    ax_p.set_xlabel("Epsilon")
    ax_p.set_ylabel("MS-RT Proxy Purity")
    ax_p.set_title("Clustering Purity")
    ax_p.set_ylim(0.0, 1.05)

    ax_c.plot(eps, completeness, marker="o", color="#eb6834")
    ax_c.set_xlabel("Epsilon")
    ax_c.set_ylabel("Completeness")
    ax_c.set_title("Clustering Completeness")
    ax_c.set_ylim(0.0, max(completeness) * 1.2)

    ax_s.plot(eps, err_score, marker="o", color="#1baf7a")
    ax_s.axvline(eps[best_idx], color="#1baf7a", alpha=0.3, linestyle="--")
    ax_s.set_xlabel("Epsilon")
    ax_s.set_ylabel(r"Completeness / (1 $-$ Purity)")
    ax_s.set_title(f"Error-Rate Score (optimum: eps={eps[best_idx]})")
    ax_s.set_ylim(0.0, max(err_score) * 1.2)

    for ax in (ax_p, ax_c, ax_s):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.suptitle("Astral Metabolomics: Purity, Completeness, and Error-Rate Score Across Epsilon")
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
