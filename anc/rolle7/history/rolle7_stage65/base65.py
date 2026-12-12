"""Read the previous stage with verified provenance."""
from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv
ROOT=Path(__file__).resolve().parent
DIGEST='84d6f09d840460e4a4adb635954f78f792b79166f60fb091b8faaad0a248eaec'
if (ROOT/'stage64.zip').is_file():
    with (ROOT/'stage64.zip').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(ROOT/'stage64.zip') as ar:ar.extractall(_cache.name)
    SOURCE=PARENT=Path(_cache.name)/'rolle7_stage64'
else:
    SOURCE=ROOT.parent/'rolle7_stage64'
    PARENT=ROOT.parent/'w64/release/rolle7_stage64'
sys.path.insert(0,str(SOURCE))
from base64_stage import lines,signature,positives,datafile
WORK=ROOT.parent/'w65'
def dataset():
    known=positives();base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    assert len(known)==104792 and len(base)==1734 and all(w<w[::-1] for w in base)
    assert known.isdisjoint(base) and known=={w[::-1] for w in known}
    return known,base
def families():
    with (PARENT/'results/derivative_families.tsv').open() as f:return list(csv.DictReader(f,delimiter='\t'))
