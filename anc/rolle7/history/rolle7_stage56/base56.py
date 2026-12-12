from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv,math
P=Path(__file__).resolve().parent
DIGEST='76138b2d2732a5d8e2fe9087dd21fbbc465ca879ed40c1cc0379f8c0607985bc'
if (P/'stage55.zip').is_file():
    with (P/'stage55.zip').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(P/'stage55.zip')as ar:ar.extractall(_cache.name)
    S55=Path(_cache.name)/'rolle7_stage55'
else:S55=P.parent/'rolle7_stage55'
sys.path.insert(0,str(S55))
from base55 import S54,S53,S52,S51,S50,S49,lines,signature
sys.path.insert(0,str(P));W=P.parent/'work56'
def words():return lines(S55/'results/unresolved_canonical.txt.gz')
def writegz(path,content):path.write_bytes(gzip.compress(content.encode(),mtime=0))
