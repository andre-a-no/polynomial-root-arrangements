"""Contract simultaneous normalized-root intervals with exact integer kernels."""
import ctypes
from functools import lru_cache
from pathlib import Path
import tempfile,subprocess
ROOT=Path(__file__).resolve().parent
@lru_cache(None)
def kernel(name):
    tmp=tempfile.TemporaryDirectory();libfile=Path(tmp.name)/'lib.so'
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',ROOT/(name+'.cpp'),'-o',libfile],check=True)
    lib=ctypes.CDLL(str(libfile));f=getattr(lib,name)
    ptr=ctypes.POINTER(ctypes.c_int);f.argtypes=[ctypes.c_char_p,ptr,ptr,ctypes.c_int];f.restype=ctypes.c_int
    return tmp,lib,f
def contract(w,lo,hi,mode):
    import native63,windows62
    for _ in range(2):
        if not native63.propagate(w,lo,hi,5,1):return False
        for name,rounds in mode:
            if not kernel(name)[2](w.encode(),windows62.ptr(lo),windows62.ptr(hi),rounds):return False
    return True
