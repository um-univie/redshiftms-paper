"""Busy thread-seconds per pipeline stage from eu-stack samples (prof016b_ds4-02.sbatch).

Each busy thread sample is assigned to the first stage (in BUCKETS order) whose pattern matches any of its frames;
thread-seconds = busy samples / samples * wall time. usage: bucket_stacks.py <wall_s> stacks.txt.gz [...]
(several files of the same configuration are pooled; wall_s is their mean wall time)
"""
import gzip, re, subprocess, sys
from collections import Counter

BUCKETS = [
    ('remove spill dir', r'remove_dir_all|unlinkat'),
    ('hasher setup (SpectrumHasher::new)', r'SpectrumHasher>::new|settings_copy'),
    ('thread spawn', r'create_thread|pthread_create'),
    ('complete linkage', r'complete_linkage|graph_similarities|nn_chain'),
    ('windowed/dense edges', r'windowed_mass_edges|windowed_dense|matmul|gemm'),
    ('IVF/kmeans', r'k_cluster_ivf|kmeans|ivf'),
    ('refine/dbscan', r'collect_and_refine|dbscan|finish_clusters|EdgeLists'),
    ('hash vectorize', r'SpectrumHasher|vectorize|hash_spectrum'),
    ('parse MGF', r'parse_block_slice|parse_float|fast_float|io::mgf|MgfParser'),
    ('preprocess', r'::operate|operate_single|spectrum::Peak|workflow'),
    ('spill write/read', r'append_to_shard|spill|Shard'),
    ('write output', r'write_fmt|fmt::write|write_clusters|BufWriter'),
    ('alloc/free', r'^(mi_|_mi_|malloc|free)'),
]
WAIT = re.compile(r'^syscall$|wait_until_cold|LockLatch|futex|__lll_lock_wait|pthread_cond_wait|nanosleep|epoll_wait|poll|'
                  r'rayon_core::sleep|park|sched_yield|clock_nanosleep|wait4|waitpid')
fr = re.compile(r'^#\d+\s+0x[0-9a-f]+\s+(.*)$')
wall = float(sys.argv[1]); files = sys.argv[2:]
raw, nsamp = [], 0
for p in files:
    cur = None
    with gzip.open(p, 'rt', errors='replace') as f:
        for line in f:
            if line.startswith('### '): nsamp += 1; continue
            if line.startswith('TID '):
                if cur: raw.append(cur)
                cur = []; continue
            m = fr.match(line)
            if m and cur is not None: cur.append(m.group(1).split(' - ')[0].strip())
    if cur: raw.append(cur)
names = sorted({f for s in raw for f in s if f.startswith(('_ZN', '_R'))})
dm = dict(zip(names, subprocess.run(['c++filt'], input='\n'.join(names), capture_output=True, text=True).stdout.splitlines()))
c = Counter(); other = Counter()
for s in raw:
    s = [dm.get(f, f) for f in s]
    if any(WAIT.search(f) for f in s[:4]): continue
    for name, pat in BUCKETS:
        if any(re.search(pat, f) for f in s): c[name] += 1; break
    else:
        c['other'] += 1; other[re.sub(r'::h[0-9a-f]{16}$', '', s[0])[:90]] += 1
per = wall * len(files) / nsamp / len(files)  # seconds per sample of one run
tot = sum(c.values())
print(f'# {len(files)} file(s), {nsamp} samples, busy thread-samples {tot}, thread-s per sample {per:.3f}')
for name, _ in BUCKETS + [('other', '')]:
    if c[name]: print(f'{name:38s} {c[name] * per / 1:8.2f} thread-s  {100 * c[name] / tot:5.1f}%')
if '--other' in sys.argv[0:]: pass
print('# top "other":', '; '.join(f'{n} ({k})' for n, k in other.most_common(6)))
