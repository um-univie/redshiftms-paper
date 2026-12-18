"""Infer DDA vs DIA from the MGF inputs themselves.

DIA MS2 scans are acquired over a fixed set of isolation windows, so their precursor values repeat
(tens of distinct centres per run). DDA selects individual precursors, so nearly every MS2 precursor
m/z (to 4 decimals) is distinct. Reports per file: MS2 count, distinct PEPMASS values, their ratio,
and the fraction of spectra with a CHARGE line. Usage: acquisition_mode_audit.py OUT.csv DATASET=GLOB ...
"""
import csv, glob, sys, random
rows = []
for spec in sys.argv[2:]:
    ds, pat = spec.split('=', 1)
    files = sorted(glob.glob(pat, recursive=True))
    random.Random(0).shuffle(files)
    for f in sorted(files[:40]):
        n = charged = 0; pm = set()
        with open(f, errors='replace') as fh:
            for line in fh:
                if line.startswith('BEGIN IONS'): n += 1
                elif line.startswith('PEPMASS='): pm.add(round(float(line[8:].split()[0]), 4))
                elif line.startswith('CHARGE='): charged += 1
        rows.append(dict(dataset=ds, file=f.rsplit('/', 1)[-1], ms2=n, distinct_precursor=len(pm),
                         distinct_ratio=len(pm) / max(n, 1), charge_fraction=charged / max(n, 1)))
        print(rows[-1], flush=True)
with open(sys.argv[1], 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
