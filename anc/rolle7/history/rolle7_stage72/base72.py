"""Access the archived input to stage 72 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "cde5c403751968ab1a80551fae7141f30c1304c38225d1f3ad878835286eb98c"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

archive = ROOT / "stage71.zip"
if digest(archive) != PARENT_HASH:
    raise ValueError("Stage-71 archive checksum mismatch")
_cache = tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as source:
    source.extractall(_cache.name)
PARENT = Path(_cache.name) / "rolle7_stage71"
sys.path.insert(0, str(PARENT))
from base71 import positives, lines, signature
