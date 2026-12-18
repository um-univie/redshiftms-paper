"""Diagnose whether cross-run consensus features can serve as an identity reference (EX07b).

For library-labelled spectra (primary thresholds, as in score.py) assigned to a run-level feature, report how
ions spread over runs, run-level features and consensus features, and how their retention times vary across
runs (per-run systematic offset vs per-ion spread).
usage: feature_diag.py ARTIFACT_DIR OUT_DIR  ->  OUT_DIR/feature_reference_diagnostics.json
"""
import sys, json
from pathlib import Path
import pandas as pd

A, OUT = Path(sys.argv[1]), Path(sys.argv[2])
f = pd.read_csv(A / 'features/scan_features.csv')
lab = pd.concat(pd.read_csv(p) for p in sorted((A / 'lib/labels').glob('*.csv')))
lab = lab[lab.status.eq('hit') & (lab.score >= 0.7) & (lab.matched >= 4) & ~(lab.second.fillna(0) >= lab.score - 0.05)]
j = f.merge(lab[['run', 'scan', 'label']], on=['run', 'scan'])
j = j[j.status == 'assigned'].copy(); j['ion'] = j.label + '|' + j.precursor_mz.round(2).astype(str)
g = j.groupby('ion')
dom = g.consensus.agg(lambda s: s.value_counts(normalize=True).iat[0])
r = j.groupby(['ion', 'run']).rt.median().reset_index(); n = r.groupby('ion').size(); multi = r.ion.map(n) >= 5
r['d'] = r.rt - r.groupby('ion').rt.transform('median')
rng = r.groupby('ion').rt.agg(lambda s: s.max() - s.min())[n >= 5]
off = r[multi].groupby('run').d.median()
d = dict(labelled_assigned_spectra=len(j), ions=int(g.ngroups),
         runs_per_ion_median=float(g.run.nunique().median()), consensus_per_ion_median=float(g.consensus.nunique().median()),
         run_features_per_ion_median=float(g.feature.nunique().median()),
         dominant_consensus_fraction_weighted=float((dom * g.size()).sum() / g.size().sum()),
         ions_in_5plus_runs=int((n >= 5).sum()),
         rt_range_across_runs_s=dict(median=float(rng.median()), p75=float(rng.quantile(.75)), p90=float(rng.quantile(.9))),
         per_run_offset_s=dict(median=float(off.median()), max_abs=float(off.abs().max())))
(OUT / 'feature_reference_diagnostics.json').write_text(json.dumps(d, indent=1)); print(d)
