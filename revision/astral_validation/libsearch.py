"""Compound labels for Astral MS/MS spectra by spectral library search (GNPS-style, strict).

Library: ALL_GNPS.mgf, positive-mode MS/MS entries with a parsable structure (InChI or SMILES); compound
identity = first 14 characters of the InChIKey (2D connectivity; stereoisomers merged).
Preprocessing (library and queries alike): drop peaks within 17 Da of the precursor, keep the 6 most intense
peaks in every 50 Da window, square-root intensities, unit-normalise; at least 6 peaks required.
Match: library precursor within 0.02 Da of the query precursor; greedy cosine with 0.02 Da fragment
tolerance. The search records the best hit (cosine >= 0.6, >= 3 matched peaks) and the best score of any
different compound (`second`). score.py labels a query when score >= 0.7, matched >= 4 (primary; >= 6 as a
strict sensitivity check) and second < score - 0.05. Thresholds were fixed before any clustering was scored.

Stage `prep`: library -> lib.npz.  Stage `search QUERY.mgf ...`: one CSV per run (run, scan, label, score,
matched, status, library_id).
usage: libsearch.py prep ALL_GNPS.mgf OUTDIR | libsearch.py search OUTDIR RUN.mgf
"""
import sys, csv
from pathlib import Path
import numpy as np
import numba as nb

PREC_TOL, FRAG_TOL, MIN_COS, MIN_MATCH, MIN_PEAKS = 0.02, 0.02, 0.6, 3, 6  # search floor; score.py applies the final threshold


@nb.njit(cache=True)
def window_top6(mz, it):
    # keep a peak if fewer than 6 more intense peaks lie within +-50 Da (mz sorted ascending)
    n = len(mz); sel = np.zeros(n, np.bool_); lo = 0; hi = 0
    for i in range(n):
        while mz[lo] < mz[i] - 50.0: lo += 1
        while hi < n and mz[hi] <= mz[i] + 50.0: hi += 1
        c = 0
        for j in range(lo, hi):
            if it[j] > it[i]: c += 1
        sel[i] = c < 6
    return sel


def prep_peaks(prec, mz, it):
    keep = (np.abs(mz - prec) > 17.0) & (it > 0)
    mz, it = mz[keep], it[keep]
    if len(mz) == 0: return None
    o = np.argsort(mz); mz, it = mz[o].astype(np.float64), it[o].astype(np.float64)
    sel = window_top6(mz, it)
    mz, it = mz[sel], np.sqrt(it[sel])
    if len(mz) < MIN_PEAKS: return None
    o = np.argsort(mz); it = it[o]
    return mz[o].astype(np.float64), (it / np.linalg.norm(it)).astype(np.float64)


def read_mgf(path, want_meta):
    meta, mz, it = {}, [], []
    with open(path, errors='replace') as fh:
        for line in fh:
            c = line[:1]
            if c.isdigit():
                p = line.split()
                if len(p) >= 2: mz.append(float(p[0])); it.append(float(p[1]))
            elif line.startswith('BEGIN IONS'):
                meta, mz, it = {}, [], []
            elif line.startswith('END IONS'):
                yield meta, np.asarray(mz), np.asarray(it)
            else:
                k, _, v = line.rstrip('\n').partition('=')
                if k in want_meta: meta[k] = v


def prep(lib, outdir):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog('rdApp.*')
    keys, kidx, precs, ids, offs, allmz, allit = {}, [], [], [], [0], [], []
    n = bad = 0
    for meta, mz, it in read_mgf(lib, {'PEPMASS', 'IONMODE', 'MSLEVEL', 'INCHI', 'SMILES', 'SPECTRUMID'}):
        n += 1
        if meta.get('IONMODE', '').lower() != 'positive' or meta.get('MSLEVEL', '2') != '2': continue
        try: prec = float(meta.get('PEPMASS', '0').split()[0])
        except ValueError: continue
        if prec <= 0: continue
        mol = None
        inchi, smi = meta.get('INCHI', ''), meta.get('SMILES', '')
        if inchi.startswith('InChI='): mol = Chem.MolFromInchi(inchi)
        if mol is None and smi not in ('', 'N/A', ' '): mol = Chem.MolFromSmiles(smi)
        if mol is None: bad += 1; continue
        k14 = Chem.MolToInchiKey(mol)[:14]
        pp = prep_peaks(prec, mz, it)
        if pp is None or not k14: continue
        kidx.append(keys.setdefault(k14, len(keys))); precs.append(prec); ids.append(meta.get('SPECTRUMID', ''))
        allmz.append(pp[0]); allit.append(pp[1]); offs.append(offs[-1] + len(pp[0]))
    o = np.argsort(precs)
    precs = np.asarray(precs)[o]; kidx = np.asarray(kidx)[o]; ids = np.asarray(ids)[o]
    allmz = [allmz[i] for i in o]; allit = [allit[i] for i in o]
    offs = np.concatenate([[0], np.cumsum([len(x) for x in allmz])])
    np.savez(Path(outdir) / 'lib.npz', prec=precs, key=kidx, ids=ids, off=offs, mz=np.concatenate(allmz), it=np.concatenate(allit),
             keys=np.asarray(sorted(keys, key=keys.get)))
    print('library entries read', n, 'kept', len(precs), 'compounds', len(keys), 'unparsable structures', bad, flush=True)


@nb.njit(cache=True)
def cosine(qm, qi, lm, li, tol):
    # greedy assignment of peak pairs within tol, highest product first
    na, nb_ = len(qm), len(lm)
    pa = np.empty(na * 8, np.int64); pb = np.empty(na * 8, np.int64); sc = np.empty(na * 8, np.float64); n = 0
    j0 = 0
    for i in range(na):
        while j0 < nb_ and lm[j0] < qm[i] - tol: j0 += 1
        j = j0
        while j < nb_ and lm[j] <= qm[i] + tol:
            if n < len(pa): pa[n] = i; pb[n] = j; sc[n] = qi[i] * li[j]; n += 1
            j += 1
    order = np.argsort(-sc[:n]); ua = np.zeros(na, np.bool_); ub = np.zeros(nb_, np.bool_)
    s = 0.0; m = 0
    for k in order:
        a, b = pa[k], pb[k]
        if not ua[a] and not ub[b]:
            ua[a] = True; ub[b] = True; s += sc[k]; m += 1
    return s, m


@nb.njit(cache=True)
def search_one(prec, qm, qi, lprec, lkey, loff, lmz, lit):
    lo = np.searchsorted(lprec, prec - PREC_TOL); hi = np.searchsorted(lprec, prec + PREC_TOL, side='right')
    best = -1.0; bestm = 0; bestk = -1; besti = -1; second = -1.0
    for j in range(lo, hi):
        s, m = cosine(qm, qi, lmz[loff[j]:loff[j + 1]], lit[loff[j]:loff[j + 1]], FRAG_TOL)
        if s < MIN_COS or m < MIN_MATCH: continue
        if s > best:
            if bestk >= 0 and lkey[j] != bestk and best > second: second = best
            best, bestm, bestk, besti = s, m, lkey[j], j
        elif lkey[j] != bestk and s > second:
            second = s
    return best, bestm, bestk, besti, second


def search(outdir, mgf):
    with np.load(Path(outdir) / 'lib.npz') as z:  # materialise once; NpzFile re-reads the zip on every key access
        L = {k: z[k] for k in z.files}
    run = Path(mgf).stem; rows = []
    for meta, mz, it in read_mgf(mgf, {'SCANS', 'PEPMASS'}):
        scan = int(meta['SCANS']); prec = float(meta['PEPMASS'].split()[0])
        pp = prep_peaks(prec, mz, it) if len(mz) else None
        if pp is None: rows.append((run, scan, '', '', '', '', 'too_few_peaks', '')); continue
        b, m, k, i, s2 = search_one(prec, pp[0], pp[1], L['prec'], L['key'], L['off'], L['mz'], L['it'])
        if k < 0: rows.append((run, scan, '', '', '', '', 'no_hit', '')); continue
        rows.append((run, scan, L['keys'][k], f'{b:.4f}', m, f'{s2:.4f}' if s2 > 0 else '', 'hit', L['ids'][i]))
    out = Path(outdir) / 'labels'; out.mkdir(exist_ok=True)
    with open(out / f'{run}.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['run', 'scan', 'label', 'score', 'matched', 'second', 'status', 'library_id']); w.writerows(rows)
    st = {}
    for r in rows: st[r[6]] = st.get(r[6], 0) + 1
    print(run, len(rows), st, flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'prep': prep(sys.argv[2], sys.argv[3])
    else: search(sys.argv[2], sys.argv[3])
