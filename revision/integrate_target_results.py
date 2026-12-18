"""Integrate checked target-label corrections into active manuscript tables."""
from pathlib import Path
import json,shutil
import pandas as pd

REPO=Path(__file__).resolve().parent.parent
ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111')
OUT=ROOT/'target_rescoring'
record=REPO/'experiments/methods_metric_edits.json';changes=json.loads(record.read_text())
def edit(file,old,new,fix):
 p=REPO/file;s=p.read_text();assert s.count(old)==1,(file,old[:80],s.count(old));p.write_text(s.replace(old,new));changes.append(dict(file=file,old=old,new=new,fix=fix))
def paragraph(file,start,new,fix):
 s=(REPO/file).read_text();i=s.index(start);old=s[i:s.index('\n\n',i)];edit(file,old,new,fix)
def tablebody(file,label,new,fix):
 s=(REPO/file).read_text();i=s.index(label);a=s.index('\\midrule\n',i)+len('\\midrule\n');b=s.index('\\bottomrule',a);edit(file,s[a:b],new+'\n',fix)

metrics=pd.read_csv(OUT/'sweep_quality.csv');new=metrics[metrics.label_policy=='target_unambiguous']
hashq=pd.read_csv(OUT/'hashing_quality.csv');hashq=hashq[(hashq.label_policy=='target_unambiguous')&(hashq.epsilon==.05)]
q={m:hashq[(hashq['mode']==m)&(hashq.dimension==(26000 if m=='unhashed' else 800))].iloc[0] for m in ['signed','unsigned','unhashed']}
paragraph('revision_experiments.tex','Using MS-GF+ peptide annotations',f'''After the target-evidence and ambiguity correction, signed hashing at dimension
800 achieved purity {q['signed'].purity:.5f} and identity completeness
{q['signed'].identity_completeness:.5f}; unsigned hashing achieved {q['unsigned'].purity:.5f} and {q['unsigned'].identity_completeness:.5f};
the collision-free control achieved {q['unhashed'].purity:.5f} and {q['unhashed'].identity_completeness:.5f}.
The fixed clustering assignments and cosine-error analysis are unchanged.
These annotation-quality differences are specific to this corpus and do not
establish a universal quality advantage for signed hashing.''','M08: update ablation endpoints from corrected labels')
body='\n'.join(f"{m} & {26000 if m=='unhashed' else 800} & {q[m].purity:.5f} & {q[m].identity_completeness:.5f} \\\\" for m in ['signed','unhashed','unsigned'])
tablebody('revision_experiments_si.tex',r'\label{si:rev:hashing}',body,'M08: update ablation quality table')
edit('revision_experiments_si.tex','figures/revision_hashing_ablation.pdf','figures/revision_hashing_target_labels.pdf','M08: corrected ablation figure')
floors=pd.read_csv(OUT/'matched_purity_floors.csv');floor=floors[floors.purity_floor==.99]
f={(ds,tool):floor[(floor.dataset==ds)&(floor.tool==tool)].iloc[0] for ds in ['PXD021518','PXD023047'] for tool in ['falcon','redshift','redshift_exact']}
a,b,c,d=[f[k] for k in [('PXD021518','falcon'),('PXD021518','redshift'),('PXD023047','falcon'),('PXD023047','redshift')]]
paragraph('revision_experiments.tex','The archived Falcon/RedshiftMS sweeps',fr'''The archived Falcon/RedshiftMS sweeps were rescored using corrected target-supported
peptide labels, excluding competing target sequences and annotations outside the
selected acquisition files. At an observed purity floor of 0.99 on PXD021518,
Falcon's best qualifying tested point clusters {a.clustering_rate*100:.2f}\% of inputs
(purity {a.purity:.5f}), versus {b.clustering_rate*100:.2f}\% for hashed RedshiftMS
(purity {b.purity:.5f}). On PXD023047 the corresponding rates are
{c.clustering_rate*100:.2f}\% and {d.clustering_rate*100:.2f}\%.
These are comparisons under a common purity constraint on a finite grid,
not measurements at identical achieved purity. Pair error is reported separately;
N10 is not used as evidence of correctness. GNPS curves still have no shared
purity interval, so no matched-purity AUC ratio is inferred.''','M08: corrected common-purity-floor comparison')
body='\n'.join(f"{ds} / {label} & {f[(ds,tool)].epsilon:.2f} & {f[(ds,tool)].purity:.5f} & {f[(ds,tool)].clustering_rate:.4f} \\\\" for ds in ['PXD021518','PXD023047'] for tool,label in [('falcon','F'),('redshift','R-hash'),('redshift_exact','R-CLI exact')])
tablebody('revision_experiments_si.tex',r'\label{si:rev:matched}',body,'M08: corrected matched-floor table')
edit('revision_experiments_si.tex','MS-GF+ labels with I/L equivalence.','target-supported MS-GF+ labels with I/L equivalence, excluding competing target\nsequences and annotations outside the selected input runs.','M08: specify corrected labels in SI quality comparison')
edit('revision_experiments.tex','The unrounded table inputs confirm an 18.8103-fold error-fraction increase','The historical human-label table inputs yield an 18.8103-fold disagreement-fraction increase','M08: distinguish historical human score analysis from corrected Arabidopsis results')
edit('revision_experiments.tex','not confidence intervals or independent validation of the selected preset.','not confidence intervals or independent validation of the selected preset. The\nhuman target-evidence and ambiguity audit remains pending.','M08: explicitly retain human validation gap')
edit('revision_experiments_si.tex','For the score sensitivity analysis, each configuration\'s purity was independently','For the historical human-label score sensitivity analysis (target/ambiguity\ncorrection pending), each configuration\'s purity was independently','M08: identify provisional labels in sensitivity analysis')
counts={r['dataset']:r for r in json.loads((OUT/'label_counts.json').read_text())};count=counts['PXD023047']
paragraph('si.tex','To complement the main text\'s MS-RT-proxy validation',fr'''The revised PXD023047 sequence-label analysis uses all 18 selected files and
163,927 input spectra. MS-GF+ PSMs pass q-value 0.01, must have target protein
evidence, and must not conflict with another I/L-distinct target sequence among
all passing PSMs. Labels are restricted to the original chosen sequence under
I/L equivalence. This leaves {count['target_unambiguous_scans']:,} annotated spectra across
{count['peptide_sequences']:,} peptide sequences, replacing the historical 75,602-label table.
The existing six-epsilon clustering outputs are rescored without rerunning
clustering or selecting new settings. The label policy and excluded-run audit
are detailed in Section~\ref{{si:rev:methods}}.''','M08: corrected SI annotation counts and provenance')
paragraph('si.tex','Purity is computed per cluster and weighted',r'''Purity uses the dominant annotated-identity count in each cluster divided by
all annotated clustered spectra. Identity completeness sums each eligible
identity's largest recovered-cluster count and divides by the full input label
count for identities with at least two annotations. Filtered and unclustered
labels remain in that denominator. Annotated coverage instead divides all
clustered labels by all input labels, including singleton identities; its
denominator therefore differs from that of identity completeness. Fragmented
identities receive completeness credit only for their largest cluster.''','M01/M08: correct singleton-denominator distinction and remove unsupported upper-bound claim')
edit('si.tex','figures/si/pxd023047_purity_completeness_eps.pdf','figures/revision_si_target_quality.pdf','M08: corrected SI quality figure')
paragraph('si.tex',r'\caption{Weighted purity and completeness vs.',r'''\caption{PXD023047 annotated spectrum purity and identity completeness after
target-evidence and ambiguity filtering. Each point uses an existing clustering
assignment at the indicated epsilon; raw input remains 163,927 spectra.
These annotation-based measures differ from Astral raw-input clustering rate.}
\label{si:fig:pxd023047-eps}
\end{figure}''','M08: corrected SI figure caption')
paragraph('si.tex','Numerically (Table~',r'''Table~\ref{si:tab:purity} reports the corrected metrics and explicit annotation
coverage at every tested epsilon. Purity and identity completeness describe
the retained label set; they do not establish the identities of unlabelled
cluster members.''','M08: remove old numeric/metric comparison from SI prose')
s=(REPO/'si.tex').read_text();i=s.index(r'\caption{Purity/completeness vs.');end=s.index(r'\end{table}',i)+len(r'\end{table}');old=s[i:end]
si=new[(new.dataset=='PXD023047')&(new.tool=='redshift')].sort_values('epsilon')
body='\n'.join(f"{r.epsilon:.2f} & {r.purity:.5f} & {r.identity_completeness:.5f} & {int(r.clusters):,} & {int(r.annotated_clustered):,} / {count['target_unambiguous_scans']:,} \\\\" for r in si.itertuples())
replacement=r'''\caption{Corrected PXD023047 peptide-label quality. Identity completeness uses
input identities with at least two labels. The final column reports clustered
labels over all input labels, with a separate denominator.}
\label{si:tab:purity}
\small
\setlength{\tabcolsep}{4pt}
\begin{tabular}{rrrrr}
\toprule
Epsilon & Purity & Identity completeness & Clusters & Annotated coverage \\
\midrule
'''+body+r'''
\bottomrule
\end{tabular}
\end{table}'''
edit('si.tex',old,replacement,'M08: regenerate SI table from checked corrected score rows')
case=json.loads((OUT/'rubisco_summary.json').read_text())
paragraph('main.tex','To show what the MS-RT proxy validation metric measures',fr'''We revisited the largest PXD021518 cluster at $\epsilon=0.05$ using the corrected
peptide labels. It contains {case['spectra']:,} spectra across {case['runs']} acquisition runs;
{case['target_supported_scans']:,} have target-supported annotations equivalent to DLAVEGNEIIR under
I/L merging, a peptide associated with the RuBisCO large subunit
\autocite{{uniprot_rubisco_O03042}}. The remaining members are not established as
that peptide by this analysis. Figure~\ref{{fig:pseudo_eic}} separates acquisition
runs rather than pooling their retention times.''','M08: revalidate case-study annotation counts and avoid claiming every member is correct')
paragraph('main.tex',"The peptide's MS2 triggers span",fr'''The largest within-run retention-time span in this cluster is
{case['max_within_run_rt_span']:.1f}~s. The MS-RT proxy measures connected mass/RT components
within runs; it does not directly identify chemical species, and transitive
components can span more than 65~s. The observed extent alone does not establish
chromatographic overload or explain the identity of unlabelled members.
Independent feature or compound evidence would be required to distinguish these
possibilities.''','M03/M08: replace pooled-time chromatographic inference with measured within-run extent')
edit('main.tex','figures/rubisco_true_eic.png','figures/revision_rubisco_by_run.pdf','M08/M09: run-separated case-study figure')
s=(REPO/'main.tex').read_text();line=next(x for x in s.splitlines() if '\\caption{Pseudo-extracted ion chromatogram' in x)
edit('main.tex',line,r'''    \caption{Retention times within the largest PXD021518 cluster, with each
acquisition run shown separately. Red points have target-supported, unambiguous
peptide labels equivalent to DLAVEGNEIIR under I/L merging; gray points are other
or unlabelled spectra. This is a scan-RT display, not an extracted-ion chromatogram.}''','M08/M09: accurate case-study plot description')
# State the correction in the main Methods, alongside the historical extraction.
edit('main.tex','This limitation must be\nresolved before treating every retained label as an independently confirmed\nidentity.','For the revised Arabidopsis analyses, we exclude decoy-only assignments and\nscans with competing I/L-distinct target sequences among all q-filtered PSMs,\nretain only the original chosen sequence under I/L equivalence, and restrict\nlabels to the selected acquisition files. Human tuning-label correction remains\npending; target support is not a guarantee of chemical correctness.','M08: describe the implemented correction rather than leaving the resolved issue pending')
# Compact checked outputs; original result tables remain available as history.
dest=REPO/'experiments/results/methods_metrics'
for p in OUT.glob('*'):
 if p.suffix in ['.csv','.json']:shutil.copy2(p,dest/p.name)
record.write_text(json.dumps(changes,indent=2)+'\n')
print('Integrated corrected target-label metrics, coverage tables and case study.')
