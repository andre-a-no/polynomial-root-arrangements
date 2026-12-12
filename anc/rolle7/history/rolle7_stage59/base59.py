from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv
ROOT=Path(__file__).resolve().parent
DIGEST='d52055597e24271f290efd9c85912dfcb15e4521ae4b9c66b4dd075de7a6fb34'
if (ROOT/'stage58.zip').is_file():
    with (ROOT/'stage58.zip').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(ROOT/'stage58.zip') as ar:ar.extractall(_cache.name)
    SOURCE=PARENT=Path(_cache.name)/'rolle7_stage58'
else:
    SOURCE=ROOT.parent/'rolle7_stage58'
    PARENT=ROOT.parent/'w58/release/rolle7_stage58'
sys.path.insert(0,str(SOURCE))
from base58 import lines,signature,positives,datafile
WORK=ROOT.parent/'w59'
def dataset():
    known=positives()
    base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    assert len(known)==104792 and len(base)==2568 and all(w<w[::-1] for w in base)
    assert known.isdisjoint(base) and known=={w[::-1] for w in known}
    return known,base
def families():
    with (PARENT/'results/derivative_families.tsv').open() as f:return list(csv.DictReader(f,delimiter='\t'))
