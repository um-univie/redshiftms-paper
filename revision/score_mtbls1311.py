"""Score frozen runs on a reference-mapped subset; not the held-out evaluator.

No settings or labels are selected using the observed scores. Unknown identities
are never counted as correct, incorrect, or a shared background identity.
"""
import csv
import hashlib
import json
import os
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path('/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-labels-20261110')
PREP = Path('/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109/prepared')


def read(path):
    with path.open() as f:
        return list(csv.DictReader(line for line in f if not line.startswith('#')))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ratio(n, d):
    return n/d if d else None


def score(assignments, labels, raw_count):
    assert len(assignments) == len({r['identifier'] for r in assignments})
    assert len(labels) == len({r['identifier'] for r in labels})
    truth = {r['identifier']: tuple(r[k] for k in ['identity', 'charge', 'adduct', 'condition_group']) for r in labels}
    totals = Counter(truth.values())
    clustered = [r for r in assignments if int(r['cluster']) >= 0]
    clusters = defaultdict(Counter)
    full_sizes = Counter(r['cluster'] for r in clustered)
    for r in clustered:
        if r['identifier'] in truth:
            clusters[r['cluster']][truth[r['identifier']]] += 1
    labelled_clustered = sum(sum(c.values()) for c in clusters.values())
    majority = sum(max(c.values()) for c in clusters.values())
    pairs = lambda n: n*(n-1)//2
    total_pairs = sum(pairs(sum(c.values())) for c in clusters.values())
    correct_pairs = sum(pairs(n) for c in clusters.values() for n in c.values())
    eligible = {key:n for key,n in totals.items() if n >= 2}
    best = defaultdict(int)
    for c in clusters.values():
        for key,n in c.items():
            best[key] = max(best[key], n)
    completeness_num = sum(best[key] for key in eligible)
    completeness_den = sum(eligible.values())
    # This CLI exports clustered spectra only. CSV membership cannot establish
    # preprocessing retention; that count comes separately from the run logs.
    return dict(raw_nonempty_ms2=raw_count, output_rows=len(assignments), clustered=len(clustered),
                labelled=len(labels),
                labelled_clustered=labelled_clustered, compound_ions=len(totals),
                repeated_compound_ions=len(eligible), raw_label_fraction=ratio(len(labels),raw_count),
                raw_clustering_rate=ratio(len(clustered),raw_count),
                labelled_clustering_rate=ratio(labelled_clustered,len(labels)),
                purity=ratio(majority,labelled_clustered), purity_numerator=majority,
                identity_completeness=ratio(completeness_num,completeness_den),
                completeness_numerator=completeness_num, completeness_denominator=completeness_den,
                pair_error=ratio(total_pairs-correct_pairs,total_pairs),
                erroneous_pairs=total_pairs-correct_pairs, labelled_within_cluster_pairs=total_pairs,
                clusters_with_labels=len(clusters),
                clusters_with_multiple_labels=sum(sum(c.values()) >= 2 for c in clusters.values()),
                clusters_with_multiple_identities=sum(len(c) > 1 for c in clusters.values()),
                unlabelled_spectra_in_labelled_clusters=sum(full_sizes[k]-sum(c.values()) for k,c in clusters.items()),
                total_unlabelled_clustered=len(clustered)-labelled_clustered)


def check():
    def label(i, identity):
        return dict(identifier=str(i), identity=identity, charge='1', adduct='H', condition_group='test')
    labels = [label(1,'A'), label(2,'A'), label(3,'B'), label(4,'B'), label(5,'C')]
    assignments = [dict(identifier=str(i), cluster=c) for i,c in [(1,'0'),(2,'0'),(3,'0'),(4,'1'),(5,'-1'),(6,'0')]]
    s = score(assignments, labels, 7)
    assert s['purity'] == 3/4 and s['identity_completeness'] == 3/4
    assert s['pair_error'] == 2/3 and s['labelled_clustering_rate'] == 4/5
    assert s['raw_clustering_rate'] == 5/7 and s['unlabelled_spectra_in_labelled_clusters'] == 1
    assert score([],labels,7)['pair_error'] is None
    try:
        score(assignments,labels+labels[:1],7)
    except AssertionError:
        pass
    else:
        raise AssertionError('duplicate annotation accepted')


def main():
    check()
    assert os.environ.get('SLURM_JOB_ID'), 'Submit a scheduled compute job'
    out = ROOT/'scores'
    out.mkdir(exist_ok=False)
    ann = ROOT/'annotations'
    policy = json.loads((ann/'frozen_annotation_policy.json').read_text())
    assert policy['primary_rt_window_seconds'] == 10 and policy['primary_ppm'] == 15
    assert policy['independence_status'].startswith('unconfirmed')
    scanmap = read(PREP/'spectrum_map.csv')
    assert sha(PREP/'spectrum_map.csv') == policy['scan_map_sha256']
    raw = Counter(r['polarity'] for r in scanmap)
    sources = [Path(__file__), ann/'frozen_annotation_policy.json', PREP/'spectrum_map.csv']
    results, per_run = [], []
    for mode in ['positive','negative']:
        path = PREP/f'{mode}_clusters.csv'
        sources.append(path)
        assignments = read(path)
        assert {r['identifier'] for r in assignments} <= {r['identifier'] for r in scanmap if r['polarity'] == mode}
        for window in [5,10,20]:
            path = ann/f'labels_rt{window}s.csv'
            sources.append(path)
            labels = [r for r in read(path) if r['polarity'] == mode]
            assert {r['identifier'] for r in labels} <= {r['identifier'] for r in scanmap if r['polarity'] == mode}
            results.append(dict(polarity=mode, rt_window_seconds=window, **score(assignments,labels,raw[mode])))
            for filename in sorted({r['source_file'] for r in labels}):
                selected = [r for r in labels if r['source_file'] == filename]
                ids = {r['identifier'] for r in scanmap if r['source_file'] == filename}
                per_run.append(dict(polarity=mode, rt_window_seconds=window, source_file=filename,
                    **score([r for r in assignments if r['identifier'] in ids], selected, len(ids))))
    for name,rows in [('metrics',results),('per_run_metrics',per_run)]:
        (out/f'{name}.json').write_text(json.dumps(rows,indent=2)+'\n')
        with (out/f'{name}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    manifest = dict(slurm_job_id=os.environ['SLURM_JOB_ID'], sources=[dict(path=str(p),sha256=sha(p)) for p in dict.fromkeys(sources)],
        scope='Conditional reference-mapped subset; no whole-corpus identity or held-out claim.',
        primary_rt_seconds=10, sensitivity_rt_seconds=[5,20], tests='Synthetic mixed cluster, unlabelled member, noise, singleton identity, zero-pair and duplicate-label checks passed.')
    (out/'execution.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(results,indent=2))


if __name__ == '__main__':
    main()
