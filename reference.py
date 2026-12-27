"""Explicit opt-in to a user-built comparison library. No native download."""
import numpy as np
from repair import predict
import os,ctypes,sys
from pathlib import Path
from functools import lru_cache

@lru_cache(None)
def load(bridge):
    extra=os.getenv('VCBENCH_BIN')
    handle=os.add_dll_directory(extra) if extra and os.name=='nt' else None
    dll=ctypes.CDLL(str(Path(bridge).resolve()))
    dll.fill.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int,ctypes.POINTER(ctypes.c_double)]
    dll.fill.restype=ctypes.c_int
    return handle,dll

def checked(a,m,kind):
    p=np.ascontiguousarray(a,dtype=np.float32).copy()
    if p.shape!=(*m.shape,3) or m.dtype!=bool:raise ValueError('Expected a boolean gap mask and an XYZ grid')
    p[m]=-1
    if kind!='native':return predict(p,m,kind).astype(np.float32),None
    if len(sys.argv)!=3:raise ValueError('Specify data directory and local compiled bridge path')
    _,dll=load(sys.argv[2])
    ms=ctypes.c_double()
    if dll.fill(p.ctypes.data,*m.shape,ctypes.byref(ms))!=int(m.sum()):raise ValueError('Unfilled')
    np.testing.assert_array_equal(p[~m],a[~m])
    return p[m],ms.value
