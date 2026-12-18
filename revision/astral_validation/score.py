"""Score Astral clusterings against library-derived compound labels and MS1 chromatographic features.

Labels (see libsearch.py, features.py) are joined to cluster outputs by (run, scan).
Compound-level metrics use the InChIKey first block. Identity completeness and pair error use the ion
(compound plus precursor m/z rounded to 0.01) as the identity, because different adducts of one compound
should not be clustered together.
Feature-level metrics use consensus (cross-run) features; within-run feature purity counts, per cluster and
run, the largest group of members assigned to one run-level feature.
Purity: dominant-label count / labelled clustered spectra. Pair error: fraction of within-cluster labelled
pairs with different labels. Identity completeness: per identity with >= 2 labelled inputs, the largest
number of its spectra in one cluster, summed and divided by all labelled inputs of those identities
(unclustered and filtered spectra stay in the denominator). Clustering rate: clustered / 3,341,154.
Audit: blank-injection fraction per cluster (solvent and extraction blanks per the deposit metadata, sample type
not SAMPLE) and compound composition with GNPS library names.
usage: score.py ARTIFACT_DIR OUT_DIR ALL_GNPS.mgf METADATA.csv
"""
import sys, re
from pathlib import Path
import numpy as np
import pandas as pd

A, OUT = Path(sys.argv[1]), Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
TOTAL = 3341154  # spectra parsed by the clustering tools (paper denominator); the MGFs hold 3,341,161 entries, 7 empty
MGF_ENTRIES = 3341161
lab = pd.concat(pd.read_csv(p) for p in sorted((A / 'lib/labels').glob('*.csv')))
# Library labels (thresholds fixed before scoring): primary cosine >= 0.7 with >= 4 matched peaks, strict >= 6;
# a query whose best different-compound score lies within 0.05 is ambiguous and unlabelled.
hit = lab.status.eq('hit') & (lab.score >= 0.7) & ~(lab.second.fillna(0) >= lab.score - 0.05)
lab['compound'] = lab.label.where(hit & (lab.matched >= 4))
lab['compound_strict'] = lab.label.where(hit & (lab.matched >= 6))
lab['status'] = np.where(lab.compound.notna(), 'labelled', np.where(lab.status.eq('hit') & (lab.score >= 0.7) & (lab.matched >= 4), 'ambiguous', lab.status))
feat = pd.read_csv(A / 'features/scan_features.csv')
truth = feat[['run', 'scan', 'precursor_mz', 'feature', 'consensus', 'status']].merge(
    lab[['run', 'scan', 'compound', 'compound_strict', 'status', 'library_id']].rename(columns={'status': 'lib_status'}), on=['run', 'scan'], how='outer', validate='one_to_one')
assert len(truth) == MGF_ENTRIES, len(truth)
truth['ion'] = np.where(truth.compound.notna(), truth.compound.astype(str) + '|' + truth.precursor_mz.round(2).astype(str), None)
truth['consensus'] = truth.consensus.astype('Int64').astype(str).replace('<NA>', None)
summary = dict(spectra=TOTAL, library_labelled=int(truth.compound.notna().sum()), library_labelled_strict=int(truth.compound_strict.notna().sum()), library_ambiguous=int((truth.lib_status == 'ambiguous').sum()),
               compounds=int(truth.compound.nunique()), ions=int(truth.ion.nunique()),
               feature_assigned=int(truth.feature.notna().sum()), feature_ambiguous=int((truth.status == 'ambiguous').sum()),
               consensus_assigned=int(truth.consensus.notna().sum()), consensus_features=int(truth.consensus.nunique()))
pd.Series(summary).to_json(OUT / 'label_summary.json', indent=1); print(summary, flush=True)
meta = pd.read_csv(sys.argv[4]); meta = meta[meta.ATTRIBUTE_MSmethod.str.strip() == 'DDA_top40']
BLANK = set(meta.loc[meta.ATTRIBUTE_SampleType.str.strip() != 'SAMPLE', 'filename'].str.replace('.mzML', '', regex=False))
assert len(meta) == 48 and len(BLANK) == 12, (len(meta), sorted(BLANK))
ID = re.compile(r'(?:mzspec:[^:]*:)?([^:/]+?)(?:\.mgf)?:(?:scan:|index:)?(\d+)$')


def load(p):
    c = pd.read_csv(p, comment='#')
    c = c[c.cluster >= 0] if 'cluster' in c else c
    m = c.identifier.astype(str).str.extract(ID); c['run'] = m[0]; c['scan'] = m[1].astype(int)
    assert c.run.notna().all(), p
    return c[['run', 'scan', 'cluster']]


def metrics(j, col, idcol, denom):
    s = j[j[col].notna()]
    if len(s) == 0: return dict(purity=np.nan, pair_error=np.nan, completeness=np.nan, labelled_clustered=0)
    g = s.groupby(['cluster', col]).size()
    dom = g.groupby(level=0).max().sum()
    pairs_total = (s.groupby('cluster').size().pipe(lambda x: x * (x - 1) / 2)).sum()
    pairs_same = (g * (g - 1) / 2).sum()
    gi = s.groupby([idcol, 'cluster']).size().groupby(level=0).max()
    ok = denom[denom >= 2]
    comp = gi.reindex(ok.index, fill_value=0).sum() / ok.sum()
    return dict(purity=dom / len(s), pair_error=1 - pairs_same / pairs_total if pairs_total else np.nan,
                completeness=comp, labelled_clustered=len(s))


ion_denom = truth.groupby('ion').size(); cons_denom = truth.groupby('consensus').size()
rows, audits, blank_all = [], [], {}
AUDIT = {('redshift015', 0.5), ('falcon_matched', 0.5), ('falcon_msrt', 0.3)}
for d in sorted((A / 'clusterings').iterdir()):
    p = d / ('clusters.csv' if (d / 'clusters.csv').exists() else 'falcon_out.csv')
    if not p.exists(): continue
    tool, eps = d.name.rsplit('_eps', 1)
    c = load(p); n = len(c)
    j = c.merge(truth, on=['run', 'scan'], how='left', validate='one_to_one')
    r = dict(tool=tool, epsilon=float(eps), clusters=c.cluster.nunique(), clustered=n, clustering_rate=n / TOTAL)
    for k, v in metrics(j, 'compound', 'ion', ion_denom).items(): r['compound_' + k] = v
    r['ion_pair_error'] = metrics(j, 'ion', 'ion', ion_denom)['pair_error']
    st = metrics(j, 'compound_strict', 'ion', ion_denom); r['strict_compound_purity'] = st['purity']; r['strict_compound_pair_error'] = st['pair_error']; r['strict_labelled_clustered'] = st['labelled_clustered']
    for k, v in metrics(j, 'consensus', 'consensus', cons_denom).items(): r['feature_' + k] = v
    f = j[j.feature.notna()]
    gr = f.groupby(['cluster', 'run', 'feature']).size().groupby(level=[0, 1]).max().sum()
    r['feature_within_run_purity'] = gr / len(f) if len(f) else np.nan
    rows.append(r); print(r, flush=True)
    if (tool, float(eps)) in AUDIT: blank_all[(tool, float(eps))] = c.run.isin(BLANK).mean()
    if (tool, float(eps)) in {('redshift015', 0.5), ('falcon_matched', 0.5), ('falcon_msrt', 0.3)}:
        top = c.cluster.value_counts().head(20).index
        for rank, cl in enumerate(top, 1):
            m = j[j.cluster == cl]; lc = m.compound.dropna(); cf = m.consensus.dropna()
            audits.append(dict(tool=tool, epsilon=float(eps), rank=rank, cluster=cl, size=len(m), runs=m.run.nunique(),
                               precursor_mz_median=m.precursor_mz.median(), precursor_spread_ppm=(m.precursor_mz.max() - m.precursor_mz.min()) / m.precursor_mz.median() * 1e6,
                               labelled=len(lc), compounds=lc.nunique(), dominant_compound=lc.mode().iat[0] if len(lc) else '', dominant_library_id=m.loc[m.compound == lc.mode().iat[0], 'library_id'].iat[0] if len(lc) else '',
                               dominant_compound_fraction=lc.value_counts(normalize=True).iat[0] if len(lc) else np.nan,
                               feature_assigned=len(cf), consensus_features=cf.nunique(),
                               dominant_feature_fraction=cf.value_counts(normalize=True).iat[0] if len(cf) else np.nan,
                               blank_fraction=m.run.isin(BLANK).mean(),
                               composition=';'.join(f'{k}:{v}:{m.loc[m.compound == k, "library_id"].iat[0]}' for k, v in lc.value_counts().items())))
pd.DataFrame(rows).sort_values(['tool', 'epsilon']).to_csv(OUT / 'astral_label_quality.csv', index=False)
au = pd.DataFrame(audits)
au['blank_fraction_all_clustered'] = au.apply(lambda r: blank_all[(r.tool, r.epsilon)], axis=1)
if True:  # resolve library spectrum ids to GNPS compound names
    want = {x.split(':')[2] for c in au.composition for x in c.split(';') if x}; names = {}; cur = {}
    for line in open(sys.argv[3], errors='replace'):
        if line.startswith('BEGIN'): cur = {}
        elif line.startswith('NAME='): cur['n'] = line[5:].strip()
        elif line.startswith('SPECTRUMID=') and line[11:].strip() in want: names[line[11:].strip()] = cur.get('n', '')
    au['composition'] = au.composition.map(lambda c: ';'.join(f'{x}:{names.get(x.split(":")[2], "")}' for x in c.split(';') if x))
au.to_csv(OUT / 'astral_top20_audit.csv', index=False)
