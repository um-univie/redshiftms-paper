"""Read-only perf_event_open availability probe; records why counters cannot run."""
import ctypes,json,os,platform
from pathlib import Path
libc=ctypes.CDLL(None,use_errno=True)
# Linux x86-64 syscall number; fail closed on other architectures.
assert platform.machine()=='x86_64'
class Attr(ctypes.Structure):
    _fields_=[('type',ctypes.c_uint32),('size',ctypes.c_uint32),('config',ctypes.c_uint64),('sample_period',ctypes.c_uint64),('sample_type',ctypes.c_uint64),('read_format',ctypes.c_uint64),('flags',ctypes.c_uint64),('reserved',ctypes.c_ubyte*80)]
results=[]
for name,typ,config in [('cycles',0,0),('instructions',0,1),('L1D_read_misses',3,1<<16),('LLC_read_misses',3,2|(1<<16))]:
    a=Attr();a.type=typ;a.size=ctypes.sizeof(a);a.config=config;a.flags=(1<<5)|(1<<6)
    fd=libc.syscall(298,ctypes.byref(a),0,-1,-1,0)
    errno=ctypes.get_errno()
    if fd>=0:os.close(fd)
    results.append(dict(event=name,available=fd>=0,error=None if fd>=0 else os.strerror(errno)))
print(json.dumps(dict(host=platform.node(),perf_event_paranoid=Path('/proc/sys/kernel/perf_event_paranoid').read_text().strip(),events=results),indent=2))
