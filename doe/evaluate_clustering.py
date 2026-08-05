import argparse
import os
import sys

import pandas as pd


def calculate_cluster_purity(cluster_df, identity_col):
    if len(cluster_df) == 0:
        return 0.0
    max_identity_count = cluster_df[identity_col].value_counts().max()
    return max_identity_count / len(cluster_df)


def calculate_identity_completeness(max_cluster_count, total_annotated_count):
    # Symmetric to purity, but grouped by ground-truth identity (peptide
    # sequence, InChIKey, ...) instead of by cluster: of ALL of this
    # identity's annotated spectra (not just the ones that made it into some
    # cluster), what fraction ended up in the single largest cluster
    # containing that identity? Spectra DBSCAN dropped as noise (never
    # clustered at all) count against this denominator too -- otherwise a run
    # that clusters almost nothing, but clusters the few easy near-duplicate
    # survivors together, scores a perfect completeness while having
    # fragmented that identity into "one small cluster + mostly noise".
    if total_annotated_count == 0:
        return 0.0
    return max_cluster_count / total_annotated_count


def evaluate(cluster_csv_path, database_csv_path, out_summary_path, out_identity_path,
             identity_col="PeptideSequence", min_identity_support=2, merge_leucine_isoleucine=False):
    if not os.path.exists(cluster_csv_path):
        sys.exit(f"Error: Cluster file not found -> {cluster_csv_path}")
    cluster_results = pd.read_csv(cluster_csv_path, comment='#')

    if not os.path.exists(database_csv_path):
        sys.exit(f"Error: Database file not found -> {database_csv_path}")
    database_results = pd.read_csv(database_csv_path)

    merged = pd.merge(
        cluster_results, database_results,
        left_on='identifier', right_on='USI', how='inner'
    )
    if merged.empty:
        sys.exit("[-] Warning: merged dataset is empty; USIs did not match.")

    # Leucine/isoleucine are indistinguishable by mass spectrometry -- only
    # meaningful for peptide-sequence identity, not e.g. InChIKey.
    if merge_leucine_isoleucine:
        merged[identity_col] = merged[identity_col].str.replace('I', 'L')
        database_results[identity_col] = database_results[identity_col].str.replace('I', 'L')

    # --- Purity (per cluster) ---
    grouped_c = merged.groupby('cluster')
    summary_df = pd.DataFrame({
        'annotated_spectra_count': grouped_c.size(),
        'purity': grouped_c.apply(lambda df: calculate_cluster_purity(df, identity_col), include_groups=False),
    }).reset_index()
    total_annotated = summary_df['annotated_spectra_count'].sum()
    weighted_purity = (summary_df['purity'] * summary_df['annotated_spectra_count']).sum() / total_annotated
    simple_purity = summary_df['purity'].mean()

    # --- Completeness (per ground-truth identity, min_identity_support+ spectra only) ---
    # Denominator is the identity's TOTAL annotated spectra count in the ground-truth
    # database, not just the subset that made it into some cluster -- an identity with
    # zero clustered spectra (100% dropped as DBSCAN noise) must show completeness=0,
    # not vanish from the calculation entirely.
    full_identity_counts = database_results.groupby(identity_col).size()
    supported_identities = full_identity_counts[full_identity_counts >= min_identity_support].index

    max_cluster_per_identity = merged.groupby(identity_col)['cluster'].apply(lambda s: s.value_counts().max())

    if len(supported_identities) > 0:
        id_summary = full_identity_counts.loc[supported_identities].rename('spectra_count').reset_index()
        id_summary['max_cluster_count'] = id_summary[identity_col].map(max_cluster_per_identity).fillna(0)
        id_summary['completeness'] = id_summary.apply(
            lambda r: calculate_identity_completeness(r['max_cluster_count'], r['spectra_count']), axis=1
        )
        total_supported = id_summary['spectra_count'].sum()
        weighted_completeness = (id_summary['completeness'] * id_summary['spectra_count']).sum() / total_supported
        simple_completeness = id_summary['completeness'].mean()
        id_summary.to_csv(out_identity_path, index=False)
    else:
        weighted_completeness = float('nan')
        simple_completeness = float('nan')

    summary_df.to_csv(out_summary_path, index=False)

    n_total_spectra_in_clusters = cluster_results['identifier'].nunique()
    n_annotated_total = database_results['USI'].nunique()
    n_annotated_matched = merged['USI'].nunique()

    print(f"weighted_purity={weighted_purity:.4f} simple_purity={simple_purity:.4f} "
          f"weighted_completeness={weighted_completeness:.4f} simple_completeness={simple_completeness:.4f} "
          f"n_clusters={cluster_results['cluster'].nunique()} n_annotated_matched={n_annotated_matched} "
          f"n_annotated_total={n_annotated_total} n_spectra_clustered={n_total_spectra_in_clusters}")

    return {
        'weighted_purity': weighted_purity,
        'simple_purity': simple_purity,
        'weighted_completeness': weighted_completeness,
        'simple_completeness': simple_completeness,
        'n_clusters': cluster_results['cluster'].nunique(),
        'n_annotated_matched': n_annotated_matched,
        'n_annotated_total': n_annotated_total,
        'n_spectra_clustered': n_total_spectra_in_clusters,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-i", "--input", required=True)
    ap.add_argument("-d", "--database", required=True)
    ap.add_argument("--out-summary", default="cluster_purity_metrics.csv")
    ap.add_argument("--out-identity", "--out-peptide", dest="out_identity", default="identity_completeness_metrics.csv")
    ap.add_argument("--identity-column", default="PeptideSequence",
                     help="ground-truth identity column to group by, e.g. PeptideSequence or InChIKey")
    ap.add_argument("--min-identity-support", "--min-peptide-support", dest="min_identity_support", type=int, default=2)
    ap.add_argument("--merge-leucine-isoleucine", action="store_true",
                     help="treat I and L as equivalent (mass-spec can't distinguish them) -- only meaningful for peptide sequences")
    ap.add_argument("--metrics-out", help="write a single-row CSV with metrics + any --tag columns")
    ap.add_argument("--tag", action="append", default=[], help="key=value, repeatable, added as extra columns in --metrics-out")
    args = ap.parse_args()
    metrics = evaluate(args.input, args.database, args.out_summary, args.out_identity,
                        args.identity_column, args.min_identity_support, args.merge_leucine_isoleucine)

    if args.metrics_out:
        row = {}
        for t in args.tag:
            k, v = t.split("=", 1)
            row[k] = v
        row.update(metrics)
        pd.DataFrame([row]).to_csv(args.metrics_out, index=False)


if __name__ == "__main__":
    main()
