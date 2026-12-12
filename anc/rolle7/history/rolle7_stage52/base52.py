from pathlib import Path
import tempfile,hashlib,zipfile,sys,gzip,json
P=Path(__file__).resolve().parent
DIGEST='3617f436d5c6fb8552a0dbac37ca538c5f7bc3069cdb3c865522e84408938144'
if (P/'stage51.zip').is_file():
    z=P/'stage51.zip'
    assert hashlib.sha256(z.read_bytes()).hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(z)as a:a.extractall(_cache.name)
    S51=Path(_cache.name)/'rolle7_stage51'
else:S51=P.parent/'rolle7_stage51'
sys.path.insert(0,str(S51))
import base51
from base51 import lines,key,S49,S50
def words():return lines(S51/'results/unresolved_canonical.txt.gz')
sys.path.insert(0,str(P))
