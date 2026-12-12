"""Access the archived input to stage 75 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "10e867a93fc10aebefaa5f42f2739fef48cf136bacce9fada9c63c830242cb33"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

archive = ROOT / "stage74.zip"
if digest(archive) != PARENT_HASH:
    raise ValueError("Stage-74 archive checksum mismatch")
_cache = tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as source:
    source.extractall(_cache.name)
PARENT = Path(_cache.name) / "rolle7_stage74"
sys.path.insert(0, str(PARENT))
from base74 import positives, lines, signature
