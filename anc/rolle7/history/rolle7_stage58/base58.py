from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv,os
ROOT=Path(__file__).resolve().parent
PARENT=ROOT.parent/'rolle7_stage57'
SOURCE=PARENT;DIGEST='52f431aa864f966afbafda05694ca2681fe67e2bb3b00cd651c0b52c03398c6e'
if (ROOT/'stage57.zip').is_file():
    with (ROOT/'stage57.zip').open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(ROOT/'stage57.zip') as ar:ar.extractall(_cache.name)
    SOURCE=PARENT=Path(_cache.name)/'rolle7_stage57'
elif not (PARENT/'summary.json').is_file():PARENT=ROOT.parent/'w57'/'release_src'/'rolle7_stage57'
sys.path.insert(0,str(SOURCE))
from path57 import positives
from base57 import lines,signature
WORK=ROOT.parent/'w58'
def pending():return lines(PARENT/'results/unresolved_canonical.txt.gz')
def dataset():
    known=positives();ws=set(pending())
    assert len(known)==104792 and len(ws)==2651
    assert not known & (ws|{w[::-1] for w in ws})
    return known,ws
def datafile(known,ws):
    return '\n'.join([f'{len(known)} {len(ws)}',*sorted(known),*sorted(ws)])+'\n'
