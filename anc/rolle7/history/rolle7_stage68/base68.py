"""Authenticated stage-67 input."""
from pathlib import Path
import tempfile,hashlib,zipfile,sys
ROOT=Path(__file__).resolve().parent
PARENT_SHA256='88d75d07476a3cfd8ecbdb9c3fe5bf7a58eea0b362db39e83f5ceaab08e0e515'
def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
archive=ROOT/'stage67.zip'
if digest(archive)!=PARENT_SHA256:raise ValueError('stage-67 archive checksum mismatch')
_cache=tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as z:z.extractall(_cache.name)
PARENT=Path(_cache.name)/'rolle7_stage67'
sys.path.insert(0,str(PARENT))
from base67 import positives,signature,lines
