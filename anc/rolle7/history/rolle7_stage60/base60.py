from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv
ROOT=Path(__file__).resolve().parent
DIGEST='8c326c3d71d3c17f7033f98a0e99bb20d18ce9d20a255b224a02f79384903f1c'
if (ROOT/'stage59.zip').is_file():
    with (ROOT/'stage59.zip').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(ROOT/'stage59.zip') as ar:ar.extractall(_cache.name)
    SOURCE=PARENT=Path(_cache.name)/'rolle7_stage59'
else:
    SOURCE=ROOT.parent/'rolle7_stage59'
    PARENT=ROOT.parent/'w59/release/rolle7_stage59'
sys.path.insert(0,str(SOURCE))
from base59 import lines,signature,positives,datafile
WORK=ROOT.parent/'w60'
def dataset():
    known=positives()
    base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    assert len(known)==104792 and len(base)==2451 and all(w<w[::-1] for w in base)
    assert known.isdisjoint(base) and known=={w[::-1] for w in known}
    return known,base
def families():
    with (PARENT/'results/derivative_families.tsv').open() as f:return list(csv.DictReader(f,delimiter='\t'))
