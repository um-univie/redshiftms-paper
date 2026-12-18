"""Instrument upstream Falcon at existing phase boundaries, without algorithm changes."""
import ctypes
import functools
import importlib.metadata
import sys
import time
from falcon import falcon
assert importlib.metadata.version('falcon-ms') == '0.1.3'

def mark(stage):
    try:
        f=ctypes.CDLL(None).revision_perf_mark
    except AttributeError:
        return
    f.argtypes=[ctypes.c_char_p];f(stage.encode())

def instrument(obj, name, stage):
    original = getattr(obj, name)
    @functools.wraps(original)
    def timed(*args, **kwargs):
        mark("other")
        start = time.perf_counter()
        try:
            return original(*args, **kwargs)
        finally:
            mark(stage)
            print(f'REVISION_STAGE {stage} {time.perf_counter()-start:.9f}', file=sys.stderr, flush=True)
    setattr(obj, name, timed)

if __name__ == '__main__':
    instrument(falcon, '_prepare_spectra', 'read_bucket')
    instrument(falcon.cluster, 'compute_pairwise_distances', 'preprocess_neighbors_distance')
    instrument(falcon.cluster, 'generate_clusters', 'clustering')
    code=falcon.main()
    mark("other")
    raise SystemExit(code)
