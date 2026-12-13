from pathlib import Path
import tempfile,hashlib,zipfile,sys,gzip,json,csv
P=Path(__file__).resolve().parent
DIGEST='f1342e489ba3b94f446373b5f851f4ef356cd7bf5a821cf8d5bd73fa9ff60041'
if (P/'stage52.zip').is_file():
    z=P/'stage52.zip'
    with z.open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(z) as ar:ar.extractall(_cache.name)
    S52=Path(_cache.name)/'rolle7_stage52'
else:S52=P.parent/'rolle7_stage52'
sys.path.insert(0,str(S52))
import base52
from base52 import lines,S49,S50,S51,key
from cover49 import signature
sys.path.insert(0,str(P))
def words():return lines(S52/'results/unresolved_canonical.txt.gz')
def open_first(w):
    return any(signature(z)[0] in OPEN for z in [w,w[::-1]])
with (S52/'results/derivative_families.tsv').open() as f:
    OPEN={r['tail'] for r in csv.DictReader(f,delimiter='\t') if r['status52']=='unresolved'}
def ordered():
    return sorted(words(),key=lambda w:(not open_first(w),hashlib.sha256(('53'+w).encode()).digest()))
