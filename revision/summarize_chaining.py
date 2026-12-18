"""EX10/EX11 completion: add full PXD000561 to the partition/input audit and quantify
precursor-mass gap structure (R2: averagine/mass-defect gaps vs. chaining).

For each corpus and charge, neutral masses are sorted exactly as the archived partitioner
sorts them. A chain link exists when consecutive masses lie within 20 ppm. We report:
- how often consecutive spectra fall within 20 ppm (link density),
- the gap distribution between consecutive distinct masses,
- the fraction of the occupied 1-Da range carrying any spectrum by mass-defect position,
- partition length statistics, already measured by the harness.
This is descriptive and uses only the archived harness outputs.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
NEW=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
OLD=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109')
OUT=NEW/'chaining';OUT.mkdir(exist_ok=True)
corpora=[('PXD023047',OLD/'ablation/PXD023047'),('PXD021518',OLD/'audit/PXD021518'),('Astral',OLD/'audit/Astral'),('PXD000561',NEW/'audit/PXD000561')]
assert (NEW/'audit/PXD000561/COMPLETE').exists()

# 1. Input/partition audit row for PXD000561, same columns as partition_and_input_audit.csv.
p=NEW/'audit/PXD000561';d=pd.read_csv(p/'partitions.csv');counts=dict(l.split('=',1) for l in (p/'counts.txt').read_text().splitlines())
b=pd.read_csv(p/'bytes.tsv',sep='\t',names=['file','bytes'])
assert int(d.n.sum())==int(counts['retained'])
assert int(counts['parsed'])-sum(int(v) for k,v in counts.items() if k.startswith('filter_'))==int(counts['retained'])
row=dict(dataset='PXD000561',files=len(b),input_bytes=int(b.bytes.sum()),parsed=int(counts['parsed']),retained=int(counts['retained']),unknown_charge_filtered=int(counts.get('filter_unknown_charge',0)),partitions_including_singletons=len(d),nontrivial_partitions=int((d.n>1).sum()),nontrivial_spectra=int(d.loc[d.n>1,'n'].sum()),max_partition=int(d.n.max()),partitions_above30000=int((d.n>30000).sum()),max_mass_span_da=d.span_da.max(),max_span_tolerance_units=d.span_tolerance_units.max(),partitions_spanning_over100Da=int((d.span_da>100).sum()))
prior=pd.read_csv(OLD/'partition_and_input_audit.csv')
audit=pd.concat([prior,pd.DataFrame([row])],ignore_index=True);audit.to_csv(OUT/'partition_and_input_audit_with_pxd000561.csv',index=False)
filters={k:int(v) for k,v in counts.items() if k.startswith('filter_')}
(OUT/'pxd000561_counts.json').write_text(json.dumps(dict(**row,filters=filters,gib=row['input_bytes']/1024**3),indent=2))

# 2. Gap structure.
rows=[];defect_rows=[]
for name,path in corpora:
    f=path/'preprocessed.csv'
    if not f.exists():f=path/'preprocessed.csv.gz'
    m=pd.read_csv(f,usecols=['charge','mass'])
    parts=pd.read_csv(path/'partitions.csv')
    for z,g in m.groupby('charge'):
        x=np.sort(g.mass.to_numpy());
        if len(x)<2:continue
        gaps=np.diff(x);tol=x[1:]*20e-6
        linked=gaps<=tol
        distinct=gaps[gaps>tol]
        pz=parts[parts.charge==z]
        rows.append(dict(dataset=name,charge=int(z),spectra=len(x),mass_min=x[0],mass_max=x[-1],linked_fraction=linked.mean(),
            gap_median_da=float(np.median(distinct)) if len(distinct) else np.nan,gap_p90_da=float(np.percentile(distinct,90)) if len(distinct) else np.nan,
            gaps_over_0p1da=int((gaps>0.1).sum()),gaps_over_0p5da=int((gaps>0.5).sum()),
            partitions=len(pz),max_partition_span_da=float(pz.span_da.max()),p99_partition_span_da=float(pz.span_da.quantile(.99)),
            max_partition_n=int(pz.n.max())))
        # Mass-defect occupancy: fraction of 0.01-Da defect bins in each nominal mass that hold a spectrum.
        defect=x-np.floor(x);occupied=np.unique(np.floor(defect*100)).size
        defect_rows.append(dict(dataset=name,charge=int(z),defect_bins_occupied_of_100=int(occupied),defect_p01=float(np.percentile(defect,1)),defect_p50=float(np.percentile(defect,50)),defect_p99=float(np.percentile(defect,99))))
    print('done',name,flush=True)
gap=pd.DataFrame(rows);gap.to_csv(OUT/'mass_gap_by_charge.csv',index=False)
pd.DataFrame(defect_rows).to_csv(OUT/'mass_defect_by_charge.csv',index=False)
print(audit.to_string(index=False));print(gap.to_string(index=False))

import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,axes=plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
for name,path in corpora:
    f=path/'preprocessed.csv'
    if not f.exists():f=path/'preprocessed.csv.gz'
    m=pd.read_csv(f,usecols=['charge','mass']);m=m[m.charge==2] if name!='Astral' else m[m.charge==1]
    defect=(m.mass-np.floor(m.mass)).to_numpy();axes[0].hist(m.mass/1,bins=400,histtype='step',density=True,label=name)
    axes[1].hist2d(m.mass,defect,bins=[200,100],cmap='Greys') if name=='PXD000561' else None
axes[0].set(xlabel='Neutral precursor mass (Da)',ylabel='Density',title='Charge 2 (Astral: charge 1)');axes[0].legend(fontsize=9)
axes[1].set(xlabel='Neutral precursor mass (Da)',ylabel='Mass defect (Da)',title='PXD000561, charge 2')
for a in axes:a.tick_params(labelsize=10)
fig.savefig(OUT/'mass_defect.pdf');fig.savefig(OUT/'mass_defect.png',dpi=200)
