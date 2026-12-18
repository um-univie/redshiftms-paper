"""EX03 follow-up: attribute Falcon's work to its sub-steps and measure the recall of its
neighbour graph. Upstream Falcon 0.1.3 is unchanged; only wrappers are added.

Mode `profile` (run under the LD_PRELOAD counter library): perf marks at sub-step
boundaries. Per precursor bucket the sequence is
  load_preprocess  pickle load + process_spectrum for every spectrum of the bucket
  vectorize        hashed vectors (spectrum.to_vector_parallel)
  ivf_train        index construction + k-means (IVF) or nothing (flat, <100 spectra)
  ivf_add          add_with_ids
  ann_search       index.search, k = n_neighbors_ann
  mz_filter        precursor-tolerance intersection and CSR fill
and globally read_bucket (_prepare_spectra), csr_assemble, dbscan, mz_refine (the
fastcluster/joblib per-cluster post-processing), other.

Mode `recall` (no counters): additionally record, per bucket, the work Falcon did and the
exact set of valid edges in Falcon's own vector space: same charge, |delta m/z| within the
precursor tolerance (Falcon's own rule), cosine distance <= eps. Edges crossing bucket
boundaries are counted per charge from all vectors. Writes buckets.csv and recall.json.
"""
import ctypes, functools, importlib.metadata, json, math, os, sys, time
from pathlib import Path
import numpy as np
from falcon import falcon
from falcon.cluster import cluster
assert importlib.metadata.version('falcon-ms') == '0.1.3'

MODE = os.environ.get('FALCON_FINE_MODE', 'profile')
OUT = Path(os.environ.get('FALCON_FINE_OUT', '.'))
try:
    _mark = ctypes.CDLL(None).revision_perf_mark
    _mark.argtypes = [ctypes.c_char_p]
except AttributeError:
    _mark = None


def mark(stage):
    if _mark is not None:
        _mark(stage.encode())


def after(stage, f):
    @functools.wraps(f)
    def g(*a, **k):
        try:
            return f(*a, **k)
        finally:
            mark(stage)
    return g


class IndexProxy:
    """Delegates to a faiss index; marks train/add/search."""
    def __init__(self, idx, kind):
        object.__setattr__(self, '_i', idx)
        object.__setattr__(self, 'kind', kind)

    def __getattr__(self, k):
        return getattr(self._i, k)

    def __setattr__(self, k, v):
        setattr(self._i, k, v)

    def train(self, x):
        r = self._i.train(x); mark('ivf_train'); return r

    def add_with_ids(self, x, ids):
        r = self._i.add_with_ids(x, ids); mark('ivf_add'); return r

    def search(self, x, k):
        r = self._i.search(x, k)
        mark('ann_search')
        if MODE == 'recall':
            STATE['last_search'] = r
        return r


class FaissShim:
    def __init__(self, faiss):
        self._f = faiss

    def __getattr__(self, k):
        return getattr(self._f, k)

    def IndexIVFFlat(self, *a):
        return IndexProxy(self._f.IndexIVFFlat(*a), 'ivf')

    def IndexIDMap(self, *a):
        return IndexProxy(self._f.IndexIDMap(*a), 'flat')


STATE = dict(buckets=[], charge_vectors=[], charge_mzs=[], eps=None, tol=None)


def wrap_vectorize(vec):
    @functools.wraps(vec)
    def g(spectra):
        mark('load_preprocess')
        v = vec(spectra)
        mark('vectorize')
        if MODE == 'recall':
            STATE['pending'] = v
        return v
    return g


orig_dist = cluster._dist_mz_interval


def dist_mz_interval(index, vectors, precursor_mzs, rts, batch_size, n_neighbors,
                     n_neighbors_ann, tol, tol_mode, rt_tol, distances, indices, indptr,
                     indptr_i):
    orig_dist(index, vectors, precursor_mzs, rts, batch_size, n_neighbors, n_neighbors_ann,
              tol, tol_mode, rt_tol, distances, indices, indptr, indptr_i)
    if MODE != 'recall':
        return
    assert tol_mode == 'ppm' and rt_tol is None
    n, dim = vectors.shape
    eps = STATE['eps']
    mz = np.asarray(precursor_mzs, dtype=np.float64)
    assert np.all(np.diff(mz) >= -1e-4)  # Falcon sorts by int(mz * 1e4)
    # Falcon's own rule (_get_neighbors_idx): |mz_i - mz_j| / mz_j * 1e6 < tol.
    tolmask = np.abs(mz[:, None] - mz[None, :]) / mz[None, :] * 1e6 < tol
    np.fill_diagonal(tolmask, False)
    tolpairs = int(tolmask.sum())
    sims = vectors @ vectors.T
    vi, vj = np.nonzero(tolmask & ((1 - sims) <= eps))
    valid = set(zip(vi.tolist(), vj.tolist()))
    kept = set(); kept_all = 0
    for i in range(n):
        a, b = indptr[indptr_i + i], indptr[indptr_i + i + 1]
        cols = indices[a:b] - indptr_i; d = distances[a:b]; kept_all += b - a
        kept.update((i, int(j)) for j, dd in zip(cols, d) if dd <= eps and j != i)
    und_valid = {tuple(sorted(e)) for e in valid}
    und_kept = {tuple(sorted(e)) for e in kept}
    kind = index.kind
    nlist = index.nlist if kind == 'ivf' else 0
    nprobe = index.nprobe if kind == 'ivf' else 0
    STATE['buckets'].append(dict(
        charge=STATE['charge'], n=n, dim=dim, index=kind, nlist=nlist, nprobe=nprobe,
        mz_min=float(mz[0]), mz_max=float(mz[-1]),
        within_tol_ordered_pairs=int(tolpairs),
        query_dot_products=int(n * n) if kind == 'flat' else int(n * (nlist + nprobe * n / nlist)),
        ann_returned=int(n * min(n_neighbors_ann, n)), kept_neighbors=int(kept_all),
        valid_directed=len(valid), found_directed=len(valid & kept),
        valid_undirected=len(und_valid), found_undirected=len(und_valid & und_kept),
        kept_not_valid=len(kept - valid)))
    STATE['charge_vectors'].append(vectors.copy()); STATE['charge_mzs'].append(mz.copy())


def cross_bucket(tol):
    """Valid undirected pairs per charge over all vectors, ignoring buckets."""
    v = np.concatenate(STATE['charge_vectors']); mz = np.concatenate(STATE['charge_mzs'])
    o = np.argsort(mz, kind='stable'); v = v[o]; mz = mz[o]
    hi = np.searchsorted(mz, mz * (1 + 1.01 * tol / 1e6), side='right')
    total = 0; tolpairs = 0
    for i in range(len(mz)):
        if hi[i] > i + 1:
            j = np.arange(i + 1, hi[i]); ok = np.abs(mz[j] - mz[i]) / mz[j] * 1e6 < tol
            j = j[ok]; tolpairs += len(j)
            if len(j): total += int(((1 - v[j] @ v[i]) <= STATE['eps']).sum())
    return total, int(tolpairs)


orig_cpd = cluster.compute_pairwise_distances


def compute_pairwise_distances(n_spectra, bucket_filenames, process_spectrum, vectorize,
                               tol, tol_mode, *rest):
    mark('other')
    if MODE == 'recall':
        STATE['charge'] = int(Path(bucket_filenames[0]).name.split('_')[0])
        STATE['charge_vectors'] = []; STATE['charge_mzs'] = []; STATE['tol'] = tol
    r = orig_cpd(n_spectra, bucket_filenames, process_spectrum, wrap_vectorize(vectorize),
                 tol, tol_mode, *rest)
    mark('csr_assemble')
    if MODE == 'recall' and STATE['charge_vectors']:
        total, tolpairs = cross_bucket(tol)
        within = sum(b['valid_undirected'] for b in STATE['buckets'] if b['charge'] == STATE['charge'])
        STATE.setdefault('charges', []).append(dict(
            charge=STATE['charge'], valid_undirected_global=total, valid_undirected_within_buckets=within,
            within_tol_undirected_global=tolpairs))
    return r


if __name__ == '__main__':
    cfg_eps = None
    cluster.faiss = FaissShim(cluster.faiss)
    cluster._dist_mz_interval = dist_mz_interval
    cluster.compute_pairwise_distances = compute_pairwise_distances
    cluster.dbscan_inner = after('dbscan', cluster.dbscan_inner)
    cluster._get_cluster_group_idx = after('dbscan', cluster._get_cluster_group_idx)
    orig_prep = falcon._prepare_spectra

    def prep():
        mark('other'); r = orig_prep(); mark('read_bucket'); return r
    falcon._prepare_spectra = prep
    orig_gc = cluster.generate_clusters

    def gc(dist, eps, *a):
        STATE['eps'] = eps
        mark('other'); r = orig_gc(dist, eps, *a); mark('mz_refine'); return r
    cluster.generate_clusters = gc
    # eps is needed during distance computation in recall mode: read it from argv
    # the same way Falcon does (default 0.1).
    from falcon.config import config
    orig_parse = config.parse

    def parse(args_str=None):
        orig_parse(args_str); STATE['eps'] = config.eps
    config.parse = parse
    t = time.perf_counter()
    code = falcon.main()
    mark('other')
    if MODE == 'recall':
        import pandas as pd
        b = pd.DataFrame(STATE['buckets']); b.to_csv(OUT / 'buckets.csv', index=False)
        s = dict(eps=STATE['eps'], tol_ppm=STATE['tol'], buckets=len(b), spectra=int(b.n.sum()),
                 within_tol_ordered_pairs=int(b.within_tol_ordered_pairs.sum()),
                 query_dot_products=int(b.query_dot_products.sum()),
                 ann_returned=int(b.ann_returned.sum()), kept_neighbors=int(b.kept_neighbors.sum()),
                 valid_directed=int(b.valid_directed.sum()), found_directed=int(b.found_directed.sum()),
                 valid_undirected=int(b.valid_undirected.sum()), found_undirected=int(b.found_undirected.sum()),
                 charges=STATE.get('charges', []), seconds=time.perf_counter() - t)
        g = sum(c['valid_undirected_global'] for c in s['charges'])
        s['recall_directed_within_buckets'] = s['found_directed'] / s['valid_directed']
        s['recall_undirected_global'] = s['found_undirected'] / g
        s['valid_undirected_lost_at_bucket_edges'] = g - s['valid_undirected']
        (OUT / 'recall.json').write_text(json.dumps(s, indent=2))
        print(json.dumps(s, indent=2))
    raise SystemExit(code)
