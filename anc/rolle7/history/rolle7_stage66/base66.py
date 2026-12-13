"""Read the previous stage with verified provenance."""
from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv
ROOT=Path(__file__).resolve().parent
DIGEST='49f7411d718cfe01f5f5744f21b6723878f77229c154cafd42aa5adefddcccad'
if (ROOT/'stage65.zip').is_file():
    with (ROOT/'stage65.zip').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(ROOT/'stage65.zip') as ar:ar.extractall(_cache.name)
    SOURCE=PARENT=Path(_cache.name)/'rolle7_stage65'
else:
    SOURCE=ROOT.parent/'rolle7_stage65'
    PARENT=ROOT.parent/'w65/release/rolle7_stage65'
sys.path.insert(0,str(SOURCE))
from base65 import lines,signature,positives,datafile
WORK=ROOT.parent/'w66'
def dataset():
    known=positives();base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    assert len(known)==104792 and len(base)==1711 and all(w<w[::-1] for w in base)
    assert known.isdisjoint(base) and known=={w[::-1] for w in known}
    return known,base
def families():
    with (PARENT/'results/derivative_families.tsv').open() as f:return list(csv.DictReader(f,delimiter='\t'))
