"""Read the authenticated stage-66 archive and its exact remainder."""
from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv,os
ROOT=Path(__file__).resolve().parent
DIGEST='a8e4341c628825bc7524334d01cf6b849bdde9d32a352c93cae4fef92eb33c6c'
if (ROOT/'stage66.zip').is_file():
    with (ROOT/'stage66.zip').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(ROOT/'stage66.zip') as ar:ar.extractall(_cache.name)
    PARENT=Path(_cache.name)/'rolle7_stage66'
else:
    PARENT=ROOT.parent/'w67/cache/rolle7_stage66'
sys.path.insert(0,str(PARENT))
from base66 import lines,signature,positives,datafile
def dataset():
    known=positives();base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    assert len(known)==104792 and len(base)==1687 and all(w<w[::-1] for w in base)
    assert known.isdisjoint(base) and known=={w[::-1] for w in known}
    return known,base
def families():
    with (PARENT/'results/derivative_families.tsv').open() as f:return list(csv.DictReader(f,delimiter='\t'))
