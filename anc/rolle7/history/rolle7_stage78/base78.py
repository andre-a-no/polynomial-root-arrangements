"""Access the archived input to stage 78 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "f4a4e95ecd44bba0f9f54aa8dbd0573b1b71ec040c08ad8d1788d77dada902d9"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

archive = ROOT / "stage77.zip"
if digest(archive) != PARENT_HASH:
    raise ValueError("Stage-77 archive checksum mismatch")
_cache = tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as source:
    source.extractall(_cache.name)
PARENT = Path(_cache.name) / "rolle7_stage77"
sys.path.insert(0, str(PARENT))
from base77 import positives, lines, signature
