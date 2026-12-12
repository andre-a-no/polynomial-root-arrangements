"""Read the previous stage with verified provenance."""
from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv
ROOT=Path(__file__).resolve().parent
DIGEST='e1f4a785cff8534302c3f7d4702b01a7226f1e74b4444aabbc192cad13646d64'
if (ROOT/'stage63.zip').is_file():
    with (ROOT/'stage63.zip').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(ROOT/'stage63.zip') as ar:ar.extractall(_cache.name)
    SOURCE=PARENT=Path(_cache.name)/'rolle7_stage63'
else:
    SOURCE=ROOT.parent/'rolle7_stage63'
    PARENT=ROOT.parent/'w63/release/rolle7_stage63'
sys.path.insert(0,str(SOURCE))
from base63 import lines,signature,positives,datafile
WORK=ROOT.parent/'w64'
def dataset():
    known=positives();base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    assert len(known)==104792 and len(base)==1947 and all(w<w[::-1] for w in base)
    assert known.isdisjoint(base) and known=={w[::-1] for w in known}
    return known,base
def families():
    with (PARENT/'results/derivative_families.tsv').open() as f:return list(csv.DictReader(f,delimiter='\t'))
