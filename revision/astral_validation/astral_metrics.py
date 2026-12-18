"""Shared Astral label table and clustering metrics (compound, ion, MS1 feature), restricted to a run subset.

truth(A, runs): one row per MS/MS entry of the given runs, with library compound labels (primary and
strict thresholds, see score.py) and run-level / consensus feature labels.
score(c, t, total): metrics of one clustering (columns run, scan, cluster; clustered spectra only).
"""
from pathlib import Path
import re
import numpy as np
import pandas as pd

ID = re.compile(r'(?:mzspec:[^:]*:)?([^:/]+?)(?:\.mgf)?:(?:scan:|index:)?(\d+)$')


def truth(A, runs):
    A = Path(A); runs = set(runs)
    lab = pd.concat(pd.read_csv(p) for p in sorted((A / 'lib/labels').glob('*.csv')) if p.stem in runs)
    hit = lab.status.eq('hit') & (lab.score >= 0.7) & ~(lab.second.fillna(0) >= lab.score - 0.05)
    lab['compound'] = lab.label.where(hit & (lab.matched >= 4))
    lab['compound_strict'] = lab.label.where(hit & (lab.matched >= 6))
    feat = pd.read_csv(A / 'features/scan_features.csv'); feat = feat[feat.run.isin(runs)]
    t = feat[['run', 'scan', 'precursor_mz', 'feature', 'consensus']].merge(
        lab[['run', 'scan', 'compound', 'compound_strict']], on=['run', 'scan'], how='outer', validate='one_to_one')
    t['ion'] = np.where(t.compound.notna(), t.compound.astype(str) + '|' + t.precursor_mz.round(2).astype(str), None)
    return t


def load(p):
    c = pd.read_csv(p, comment='#')
    c = c[c.cluster >= 0]
    m = c.identifier.astype(str).str.extract(ID); c['run'] = m[0]; c['scan'] = m[1].astype(int)
    assert c.run.notna().all(), p
    return c[['run', 'scan', 'cluster']]


def _m(j, col, idcol, denom):
    s = j[j[col].notna()]
    if len(s) == 0: return np.nan, np.nan, np.nan
    g = s.groupby(['cluster', col]).size()
    n = s.groupby('cluster').size(); pt = (n * (n - 1) / 2).sum(); ps = (g * (g - 1) / 2).sum()
    gi = s.groupby([idcol, 'cluster']).size().groupby(level=0).max()
    ok = denom[denom >= 2]
    return g.groupby(level=0).max().sum() / len(s), (1 - ps / pt) if pt else np.nan, gi.reindex(ok.index, fill_value=0).sum() / ok.sum()


def score(c, t, total):
    j = c.merge(t, on=['run', 'scan'], how='left', validate='one_to_one')
    ion_d = t.groupby('ion').size()
    pur, pe, comp = _m(j, 'compound', 'ion', ion_d)
    spur, spe, _ = _m(j, 'compound_strict', 'ion', ion_d)
    _, ipe, _ = _m(j, 'ion', 'ion', ion_d)
    f = j[j.feature.notna()]
    wr = f.groupby(['cluster', 'run', 'feature']).size().groupby(level=[0, 1]).max().sum() / len(f) if len(f) else np.nan
    return dict(clustered=len(c), clusters=c.cluster.nunique(), clustering_rate=len(c) / total, compound_purity=pur,
                compound_pair_error=pe, ion_completeness=comp, ion_pair_error=ipe, strict_compound_purity=spur,
                strict_compound_pair_error=spe, feature_within_run_purity=wr,
                labelled_clustered=int(j.compound.notna().sum()))
