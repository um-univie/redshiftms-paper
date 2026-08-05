"""
Regenerates figures/rubisco_true_eic.png from real data.

Pipeline (all steps reproducible from files already in the repo / dataset):
  1. Cluster PXD021518 with redshift-ms (proteomics preset, default eps/hash).
  2. Take the largest resulting cluster.
  3. Match its member scans against the MS-GF+ 1% FDR ground truth
     (tests/PXD021518/overall_spectrum_annotations.csv, built by
     extract_mzid_annotations.py) to find which members are DLAVEGNEIIR.
  4. Pull RTINSECONDS + PEPMASS intensity for every member straight out of
     the source MGF files to build the pseudo-EIC.

The point of the figure: MS-GF+ (independent database search) and
redshift-ms (clustering) agree on this cluster's identity, but the MS-RT
proxy purity metric -- which only credits a cluster's largest single-linkage
component under a 65-second retention-time window -- doesn't "see" identity,
only RT proximity, so it can under-score a cluster that both other methods
agree is correct. The wide RT spread itself is most plausibly LC column
overload (this is the most abundant protein in plant tissue, easily enough
loaded to broaden/tail the peak this much), not any MS instrument effect.

Usage:
  redshift-ms -p proteomics <PXD021518 dir> -o clusters.csv
  python3 generate_rubisco_eic.py clusters.csv <PXD021518 dir>
"""
import sys
import os
import re
import glob
import pandas as pd
import matplotlib.pyplot as plt

from _paths import figure_path, require_file, spectra_dir

RT_TOL = 65.0  # s -- proteomics RT-cohesion tolerance (metabolomics uses 30.0s)
X_MIN = 3200.0  # s -- plot lower x limit; the cluster elutes late, so the
                # earlier part of the run is empty whitespace


def load_cluster_csv(path):
    return pd.read_csv(path, comment="#")


def find_biggest_cluster(clusters):
    counts = clusters["cluster"].value_counts()
    return counts.index[0], clusters[clusters["cluster"] == counts.index[0]].copy()


def parse_identifier(usi):
    # mzspec:USI000000:<file_basename>:scan:<scan_number>
    m = re.match(r"mzspec:[^:]+:(.+):scan:(\d+)", usi)
    return m.group(1), int(m.group(2))


def extract_rt_intensity(pxd_dir, wanted):
    """wanted: dict file_basename -> set(scan_numbers). Returns dict (file, scan) -> (rt, intensity)."""
    out = {}
    for fname, scans in wanted.items():
        mgf_path = os.path.join(pxd_dir, fname + ".mgf")
        if not os.path.exists(mgf_path):
            candidates = glob.glob(os.path.join(pxd_dir, fname + "*.mgf"))
            if not candidates:
                print(f"warning: no MGF found for {fname}", file=sys.stderr)
                continue
            mgf_path = candidates[0]

        scan = None
        rt = None
        intensity = None
        with open(mgf_path, "r", errors="replace") as fh:
            for line in fh:
                if line.startswith("SCANS="):
                    scan = int(line.strip().split("=", 1)[1])
                elif line.startswith("RTINSECONDS="):
                    rt = float(line.strip().split("=", 1)[1])
                elif line.startswith("PEPMASS="):
                    parts = line.strip().split("=", 1)[1].split()
                    intensity = float(parts[1]) if len(parts) > 1 else None
                elif line.startswith("END IONS"):
                    if scan is not None and scan in scans:
                        out[(fname, scan)] = (rt, intensity)
                    scan = rt = intensity = None
    return out


def main():
    clusters_csv = require_file(
        sys.argv[1] if len(sys.argv) > 1 else "clusters.csv",
        "the redshift-ms cluster assignments CSV (see the README)",
    )
    pxd_dir = sys.argv[2] if len(sys.argv) > 2 else spectra_dir("PXD021518")
    gt_csv = require_file(
        os.path.join(pxd_dir, "overall_spectrum_annotations.csv"),
        "the MS-GF+ 1% FDR ground truth for PXD021518",
    )

    clusters = load_cluster_csv(clusters_csv)
    cluster_id, members = find_biggest_cluster(clusters)
    print(f"Largest cluster: id={cluster_id}, size={len(members)}")

    gt = pd.read_csv(gt_csv)
    merged = members.merge(gt, left_on="identifier", right_on="USI", how="left")
    is_target = merged["PeptideSequence"] == "DLAVEGNEIIR"
    print(f"DLAVEGNEIIR-assigned members: {is_target.sum()} / {len(merged)}")

    parsed = merged["identifier"].apply(parse_identifier)
    merged["file_basename"] = [p[0] for p in parsed]
    merged["scan"] = [p[1] for p in parsed]

    wanted = {}
    for fname, scan in zip(merged["file_basename"], merged["scan"]):
        wanted.setdefault(fname, set()).add(scan)

    rt_int = extract_rt_intensity(pxd_dir, wanted)

    rows = []
    for _, row in merged.iterrows():
        key = (row["file_basename"], row["scan"])
        if key not in rt_int:
            continue
        rt, intensity = rt_int[key]
        if rt is None or intensity is None:
            continue
        rows.append({
            "rt": rt,
            "intensity": intensity,
            "is_target": bool(row["PeptideSequence"] == "DLAVEGNEIIR") if pd.notna(row["PeptideSequence"]) else False,
        })

    df = pd.DataFrame(rows).sort_values("rt")
    print(f"Plotted points: {len(df)} (target={df['is_target'].sum()}, other={(~df['is_target']).sum()})")
    print(f"RT range: {df['rt'].min():.1f} - {df['rt'].max():.1f} s; "
          f"quantiles 1%/5%/50% = {df['rt'].quantile(0.01):.1f}/"
          f"{df['rt'].quantile(0.05):.1f}/{df['rt'].quantile(0.5):.1f} s")
    n_below = int((df["rt"] < X_MIN).sum())
    print(f"Points below X_MIN={X_MIN:.0f}s: {n_below} "
          f"(target={int(((df['rt'] < X_MIN) & df['is_target']).sum())})")

    # Largest RT-cohesive component (single-linkage on |dRT|<=RT_TOL) among
    # the DLAVEGNEIIR-confirmed members -- this is what MS-RT proxy purity
    # actually credits. Members outside it are >RT_TOL from every other
    # confirmed member, i.e. what the 65s-window definition alone treats as
    # a separate elution event, regardless of true (MS-GF+-confirmed) identity.
    target_rt = df.loc[df["is_target"], "rt"].sort_values().tolist()
    if target_rt:
        parent = list(range(len(target_rt)))

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        for i in range(len(target_rt)):
            for j in range(i + 1, len(target_rt)):
                if target_rt[j] - target_rt[i] > RT_TOL:
                    break
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[ri] = rj
        sizes = {}
        for i in range(len(target_rt)):
            r = find(i)
            sizes[r] = sizes.get(r, 0) + 1
        largest = max(sizes.values())
        print(f"Largest RT-cohesive (<={RT_TOL:.0f}s) component among confirmed "
              f"DLAVEGNEIIR members: {largest} / {len(target_rt)} "
              f"-- MS-RT proxy purity credits only this fraction, even though "
              f"MS-GF+ confirms all {len(target_rt)} as the same peptide")

    fig, ax = plt.subplots(figsize=(8, 5))
    other = df[~df["is_target"]]
    target = df[df["is_target"]]
    ax.vlines(other["rt"], 0, other["intensity"], color="#94A3B8", linewidth=1, label="Other identification / unidentified")
    ax.vlines(target["rt"], 0, target["intensity"], color="#DC2626", linewidth=1, label="DLAVEGNEIIR (RuBisCO, MS-GF+ confirmed)")
    ax.set_xlim(X_MIN, df["rt"].max() * 1.01)
    ax.set_xlabel("Retention Time (s)")
    ax.set_ylabel("Precursor Intensity")
    ax.set_title("Pseudo-EIC: Largest PXD021518 Cluster (MS2 Triggers)")
    ax.legend(loc="upper right", frameon=True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    plt.tight_layout()
    out_path = figure_path("rubisco_true_eic.png")
    plt.savefig(out_path, dpi=300)
    print(f"Wrote {out_path}")

    print(f"\ncluster_id={cluster_id} cluster_size={len(members)} "
          f"n_dlaveigneiir={int(is_target.sum())} purity={is_target.sum()/len(members):.4f}")


if __name__ == "__main__":
    main()
