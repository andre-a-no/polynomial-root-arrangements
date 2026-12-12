from pathlib import Path
import hashlib,zipfile,tempfile,sys,json,gzip
P=Path(__file__).resolve().parent
DIGEST='b0b5f7de7eb1175dc2511c084539396a008555d207fe7203707190c2e95e3915'
if (P/'stage53.zip').exists():
    archive=P/'stage53.zip'
    with archive.open('rb')as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(archive)as z:z.extractall(_cache.name)
    S53=Path(_cache.name)/'rolle7_stage53'
else:S53=P.parent/'rolle7_stage53'
sys.path.insert(0,str(S53))
import base53
from base53 import S52,S51,S50,S49,lines,open_first,key,signature
sys.path.insert(0,str(P))
W=P.parent/'work54'
def words():return lines(S53/'results/unresolved_canonical.txt.gz')
def ordered(salt):
    return sorted(words(),key=lambda w:(not open_first(w),hashlib.sha256((salt+w).encode()).digest()))
