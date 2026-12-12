from pathlib import Path
import tempfile,hashlib,zipfile,sys,json,gzip,csv,os
ROOT=Path(__file__).resolve().parent
PARENT=ROOT.parent/'rolle7_stage56'
if (ROOT/'stage56.zip').is_file():
    with (ROOT/'stage56.zip').open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==(ROOT/'parent.sha256').read_text().strip()
    _cache=tempfile.TemporaryDirectory()
    with zipfile.ZipFile(ROOT/'stage56.zip') as ar:ar.extractall(_cache.name)
    PARENT=Path(_cache.name)/'rolle7_stage56'
sys.path.insert(0,str(PARENT))
import base56
from base56 import S55,lines,signature
WORK=ROOT.parent/'w57'
def pending():return lines(PARENT/'results/unresolved_canonical.txt.gz')
