"""Aggregate eu-stack samples (stacks016_ds4-02.sbatch) into per-function shares of busy thread samples.

A thread sample is busy unless its top frames are a futex/park/sleep/poll wait. Inclusive share: fraction of
busy samples whose stack contains the function; self: fraction with it as the first non-libc frame.
usage: analyze_stacks.py stacks_X.txt.gz [t_from t_to] [--top N]
"""
import gzip, re, subprocess, sys
from collections import Counter

args = [a for a in sys.argv[1:] if not a.startswith('--')]
top_n = int(sys.argv[sys.argv.index('--top') + 1]) if '--top' in sys.argv else 30
path = args[0]
t_from, t_to = (float(args[1]), float(args[2])) if len(args) >= 3 else (0, 1e18)
if '--top' in sys.argv: args = args[:3]

WAIT = re.compile(r'^syscall$|wait_until_cold|LockLatch|futex|__lll_lock_wait|pthread_cond_wait|nanosleep|epoll_wait|poll|syscall_cancel|'
                  r'rayon_core::sleep|crossbeam_epoch|park|sched_yield|__GI___clock_nanosleep|std::thread::park')
LIBC = re.compile(r'^(__|_int_|malloc|free|cfree|memcpy|memmove|memset|realloc|calloc|__memcpy|__memset|'
                  r'clone3?|start_thread)')
frame_re = re.compile(r'^#\d+\s+0x[0-9a-f]+\s+(.*)$')

mangled = set()
samples = []  # (t, [frames])
t = None
cur = None
with gzip.open(path, 'rt', errors='replace') as f:
    for line in f:
        line = line.rstrip('\n')
        if line.startswith('### '):
            t = float(line[4:] or 0)
            continue
        if line.startswith('TID '):
            if cur is not None: samples.append(cur)
            cur = (t, [])
            continue
        m = frame_re.match(line)
        if m and cur is not None:
            fn = m.group(1).split(' - ')[0].strip()
            cur[1].append(fn)
            if fn.startswith('_ZN') or fn.startswith('_R'): mangled.add(fn)
if cur is not None: samples.append(cur)

demangle = {}
if mangled:
    names = sorted(mangled)
    out = subprocess.run(['c++filt'], input='\n'.join(names), capture_output=True, text=True).stdout.splitlines()
    for a, b in zip(names, out):
        demangle[a] = re.sub(r'::h[0-9a-f]{16}$', '', b)


def clean(fn):
    fn = demangle.get(fn, fn)
    fn = re.sub(r'<[^<>]*>', '<>', fn)  # collapse one generic level for readability
    return fn[:110]


busy = idle = 0
inc, self_ = Counter(), Counter()
for ts, frames in samples:
    if ts is None or not (t_from <= ts < t_to) or not frames: continue
    head = [demangle.get(f, f) for f in frames[:4]]
    if any(WAIT.search(h) for h in head):
        idle += 1; continue
    busy += 1
    names = [clean(f) for f in frames]
    for n in set(names): inc[n] += 1
    first = next((n for n in names if not LIBC.match(n)), names[0])
    self_[first] += 1

nsamp = len({ts for ts, _ in samples if ts is not None and t_from <= ts < t_to})
print(f'{path}: window [{t_from}, {t_to}) samples={nsamp} busy_thread_samples={busy} idle={idle} '
      f'(mean busy threads {busy / max(nsamp, 1):.1f})')
print('\n-- self (first non-libc frame)')
for n, c in self_.most_common(top_n): print(f'{100 * c / max(busy, 1):6.1f}%  {n}')
print('\n-- inclusive')
for n, c in inc.most_common(top_n * 2):
    if n.startswith(('std::', 'core::', 'rayon', 'clone', 'start_thread', '_start', '__libc')): continue
    print(f'{100 * c / max(busy, 1):6.1f}%  {n}')
