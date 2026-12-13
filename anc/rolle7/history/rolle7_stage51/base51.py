from pathlib import Path
import sys,gzip,json,zipfile,tempfile,hashlib
P=Path(__file__).resolve().parent
DIGEST='8b8f9ab5167ec133ffe31ce08acf42a327dde0bdbb3696ef4f44f3da4302bde0'
if (P/'stage50.zip').is_file():
    z=P/'stage50.zip'
    assert hashlib.sha256(z.read_bytes()).hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(z)as ar:ar.extractall(_cache.name)
    S50=Path(_cache.name)/'rolle7_stage50'
else:S50=P.parent/'rolle7_stage50'
sys.path.insert(0,str(S50))
import base50
S49=base50.OLD
from order50 import shape,both
def base():return gzip.decompress((S50/'results/unresolved_canonical.txt.gz').read_bytes()).decode().splitlines()
def key(w,mirror=False):
    a=shape(w);b=shape(w[::-1]);return (*((max if mirror else min)(a,b)),(b>a if mirror else b<a))
def lines(path):
    with gzip.open(path,'rt')as f:return f.read().splitlines()

sys.path.insert(0,str(P))
