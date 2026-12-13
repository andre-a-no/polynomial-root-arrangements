from base63 import *
import cone63,base61,base62
from contextlib import contextmanager
from functools import lru_cache
import subprocess
@lru_cache(maxsize=1)
def binary():
    folder=tempfile.TemporaryDirectory();exe=Path(folder.name)/'bridge'
    subprocess.run(['g++','-std=c++17','-O3','-DEXTEND_GEOMETRY','-I',base61.ROOT,ROOT/'chart63.cpp',ROOT/'bridge63.cpp',base62.ROOT/'rank62.cpp','-o',exe],check=True)
    return folder,exe
@contextmanager
def enhanced():
    original=cone63.binary;cone63.binary=binary
    try:yield
    finally:cone63.binary=original
def test(w,mode,n):
    with enhanced():return cone63.test(w,mode,n)
def replay(w,p):
    with enhanced():return cone63.replay(w,p)
