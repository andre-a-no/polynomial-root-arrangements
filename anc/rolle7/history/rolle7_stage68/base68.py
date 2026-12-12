"""Authenticated stage-67 input."""
from pathlib import Path
import tempfile,hashlib,zipfile,sys
ROOT=Path(__file__).resolve().parent
PARENT_SHA256='d18cb698857d9918ee447cccb7f7f467c79601a39ca384bc2a79e36bf9f977f7'
def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
archive=ROOT/'stage67.zip'
if digest(archive)!=PARENT_SHA256:raise ValueError('stage-67 archive checksum mismatch')
_cache=tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as z:z.extractall(_cache.name)
PARENT=Path(_cache.name)/'rolle7_stage67'
sys.path.insert(0,str(PARENT))
from base67 import positives,signature,lines
