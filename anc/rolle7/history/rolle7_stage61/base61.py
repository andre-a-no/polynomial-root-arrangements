"""Read the previous stage with verified provenance."""
from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv
ROOT=Path(__file__).resolve().parent
DIGEST='de61f8a3b15a3f5492a6e4639abab551ee5893336ce602a3abba4b48619d5f63'
if (ROOT/'stage60.zip').is_file():
    with (ROOT/'stage60.zip').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(ROOT/'stage60.zip') as ar:ar.extractall(_cache.name)
    SOURCE=PARENT=Path(_cache.name)/'rolle7_stage60'
else:
    SOURCE=ROOT.parent/'rolle7_stage60'
    PARENT=ROOT.parent/'w60/release/rolle7_stage60'
sys.path.insert(0,str(SOURCE))
from base60 import lines,signature,positives,datafile
WORK=ROOT.parent/'w61'
def dataset():
    known=positives();base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    assert len(known)==104792 and len(base)==2371 and all(w<w[::-1] for w in base)
    assert known.isdisjoint(base) and known=={w[::-1] for w in known}
    return known,base
def families():
    with (PARENT/'results/derivative_families.tsv').open() as f:return list(csv.DictReader(f,delimiter='\t'))
