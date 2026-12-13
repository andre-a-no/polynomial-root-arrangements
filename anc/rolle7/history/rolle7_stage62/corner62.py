"""Exact extrema of primitive differences on each box of ratios."""
from base62 import *
import windows62 as windows
from functools import lru_cache
from contextlib import contextmanager
import ctypes,subprocess
@lru_cache(maxsize=1)
def native():
    directory=tempfile.TemporaryDirectory();lib=Path(directory.name)/'corners.so'
    subprocess.run(['g++','-std=c++17','-DROLLE62_EXACT','-O3','-fPIC','-shared',ROOT/'windows62.cpp','-o',lib],check=True)
    obj=ctypes.CDLL(str(lib));func=obj.windows62;ptr=ctypes.POINTER(ctypes.c_int)
    func.argtypes=[ctypes.c_char_p,ptr,ptr,ptr,ctypes.c_int];func.restype=ctypes.c_int
    return directory,obj,func
@contextmanager
def corners():
    original=windows.native;windows.native=native
    try:yield
    finally:windows.native=original
def search(w,*args):
    with corners():return windows.search(w,*args)
def replay(w,p):
    with corners():return windows.replay(w,p)
