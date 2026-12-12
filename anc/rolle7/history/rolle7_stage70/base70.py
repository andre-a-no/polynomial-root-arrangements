"""Access the archived input to stage 70 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "ad2a972a176286fd2c14bf9cdbcf643e189321831c46fe708d2a7a93ca0fc41d"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

archive = ROOT / "stage69.zip"
if digest(archive) != PARENT_HASH:
    raise ValueError("Stage-69 archive checksum mismatch")
_cache = tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as source:
    source.extractall(_cache.name)
PARENT = Path(_cache.name) / "rolle7_stage69"
sys.path.insert(0, str(PARENT))
from base69 import positives, lines, signature
