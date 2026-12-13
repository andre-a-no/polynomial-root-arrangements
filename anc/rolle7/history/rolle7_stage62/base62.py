"""Read the previous stage with verified provenance."""
from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv
ROOT=Path(__file__).resolve().parent
DIGEST='e3593c9b2c643d41287b5c26bf267ff9cc05f887c9cc29b9d8e3a1ac58d910b8'
if (ROOT/'stage61.zip').is_file():
    with (ROOT/'stage61.zip').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(ROOT/'stage61.zip') as ar:ar.extractall(_cache.name)
    SOURCE=PARENT=Path(_cache.name)/'rolle7_stage61'
else:
    SOURCE=ROOT.parent/'rolle7_stage61'
    PARENT=ROOT.parent/'w61/release/rolle7_stage61'
sys.path.insert(0,str(SOURCE))
from base61 import lines,signature,positives,datafile
WORK=ROOT.parent/'w62'
def dataset():
    known=positives();base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    assert len(known)==104792 and len(base)==2272 and all(w<w[::-1] for w in base)
    assert known.isdisjoint(base) and known=={w[::-1] for w in known}
    return known,base
def families():
    with (PARENT/'results/derivative_families.tsv').open() as f:return list(csv.DictReader(f,delimiter='\t'))
