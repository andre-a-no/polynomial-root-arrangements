from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv
P=Path(__file__).resolve().parent
DIGEST='5a00254a2aaf5c9bfa96e949ab72538d61e9b174c0f67e49c4cff6da3a8ca6a0'
if (P/'stage54.zip').is_file():
    with (P/'stage54.zip').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(P/'stage54.zip') as ar:ar.extractall(_cache.name)
    S54=Path(_cache.name)/'rolle7_stage54'
else:S54=P.parent/'rolle7_stage54'
sys.path.insert(0,str(S54))
import base54
from base54 import S53,S52,S51,S50,S49,lines,key,signature
sys.path.insert(0,str(P))
W=P.parent/'work55'
def words():return lines(S54/'results/unresolved_canonical.txt.gz')
def ordered(salt):
    return sorted(words(),key=lambda w:(not base54.open_first(w),hashlib.sha256((salt+w).encode()).digest()))
