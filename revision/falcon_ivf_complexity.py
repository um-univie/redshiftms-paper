"""Validate the runtime complexity of Falcon 0.1.3's per-bucket nearest-neighbour search.

Falcon (cluster.py, _build_query_ann_index) per precursor bucket of n spectra:
  n < 100:  IndexFlatIP, brute force: every query against every vector.
  else:     IndexIVFFlat with n_list = 2**floor(log2(n/39)), n_probe = min(ceil(n_list/8), 32),
            index.train(all vectors), add, search(k = n_neighbors_ann = 128).
faiss 1.8.0 IVF defaults (verified): cp.niter = 10, max_points_per_centroid = 256. Since
256 * n_list > n for Falcon's n_list, k-means trains on all n vectors (no subsampling).

Dot products (d = 800 each), balanced lists assumed:
  train  10 * n * n_list        (assignment step per iteration)
  add     n * n_list            (coarse assignment)
  search  n * n_list + n * n_probe * n / n_list
With n/78 < n_list <= n/39: n < 19,968 (n_list <= 256, n_probe = n_list/8) gives
  total = 12 n n_list + n^2/8 in (0.279, 0.433] n^2;
n >= 19,968 (n_probe = 32) gives total = 12 n n_list + O(n) in (0.154, 0.308] n^2 + O(n).
Exhaustive symmetric all-pairs is n^2/2. So the search is Theta(n^2) at every size.

This script (a) measures train/add/search wall time against n on synthetic hashed-spectrum
vectors with Falcon's exact settings and fits log-log slopes, (b) counts exact recall of
qualifying pairs (cosine >= 1 - eps) among the returned top-k, against brute force.
usage: python falcon_ivf_complexity.py OUT.csv n1,n2,... [threads]
"""
import math, sys, time
import numpy as np
import faiss

out, ns = sys.argv[1], [int(x) for x in sys.argv[2].split(',')]
threads = int(sys.argv[3]) if len(sys.argv) > 3 else 1
faiss.omp_set_num_threads(threads)
D, K, EPS = 800, 128, 0.1   # Falcon defaults: hash_len 800, n_neighbors_ann 128, eps 0.1
rng = np.random.default_rng(1)


def vectors(n):
    """Zipf-sized clusters of perturbed sparse signed vectors + 30 % singletons, shuffled."""
    x = np.zeros((n, D), np.float32); row = 0; rank = 1
    n_cl = n - int(0.3 * n)
    def centre():
        idx = rng.integers(0, D, 50); val = rng.exponential(1, 50) * rng.choice([-1, 1], 50); return idx, val
    while row < n_cl:
        s = min(max(2, int(round(n / 20 / rank ** 1.1))), n_cl - row); idx, val = centre(); rank += 1
        for _ in range(s):
            keep = rng.random(50) > 0.08
            np.add.at(x[row], idx[keep], (val * np.exp(0.12 * rng.standard_normal(50)))[keep])
            np.add.at(x[row], rng.integers(0, D, 4), 0.3 * rng.exponential(1, 4) * rng.choice([-1, 1], 4)); row += 1
    while row < n:
        idx, val = centre(); np.add.at(x[row], idx, val); row += 1
    x /= np.linalg.norm(x, axis=1, keepdims=True); return x[rng.permutation(n)]


rows = []
for n in ns:
    v = vectors(n)
    if n < 100:
        n_list, n_probe = 0, 0
        index = faiss.IndexIDMap(faiss.IndexFlatIP(D))
    else:
        n_list = 2 ** math.floor(math.log2(n / 39)); n_probe = min(math.ceil(n_list / 8), 32)
        index = faiss.IndexIVFFlat(faiss.IndexFlatIP(D), D, n_list, faiss.METRIC_INNER_PRODUCT); index.nprobe = n_probe
    t = time.perf_counter(); index.train(v); t_train = time.perf_counter() - t
    t = time.perf_counter(); index.add_with_ids(v, np.arange(n)); t_add = time.perf_counter() - t
    t = time.perf_counter(); sims, ids = index.search(v, min(K, n)); t_search = time.perf_counter() - t
    # exact qualifying pairs (directed, excluding self) by blocked brute force
    valid = found = 0
    for b in range(0, n, 2048):
        s = v[b:b + 2048] @ v.T
        q = s >= 1 - EPS; q[np.arange(len(s)), np.arange(b, b + len(s))] = False
        valid += int(q.sum())
        hit = np.take_along_axis(q, np.clip(ids[b:b + 2048], 0, n - 1), axis=1) & (ids[b:b + 2048] >= 0)
        found += int(hit.sum())
    dots = n * n if n < 100 else 10 * n * n_list + n * n_list + n * n_list + n * n_probe * n / n_list
    rows.append(dict(n=n, threads=threads, n_list=n_list, n_probe=n_probe, train_s=t_train, add_s=t_add, search_s=t_search,
                     total_s=t_train + t_add + t_search, model_dot_products=dots, model_over_half_n2=dots / (n * n / 2),
                     valid_directed=valid, found_directed=found, recall=found / valid if valid else np.nan))
    print(rows[-1], flush=True)
import pandas as pd
d = pd.DataFrame(rows); d.to_csv(out, index=False)
big = d[d.n >= 2000]
for c in ['train_s', 'search_s', 'total_s', 'model_dot_products']:
    slope = np.polyfit(np.log(big.n), np.log(big[c]), 1)[0]
    print(f'log-log slope {c}: {slope:.3f}')
