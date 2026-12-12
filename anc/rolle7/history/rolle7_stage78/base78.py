"""Access the archived input to stage 78 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "ad206cf395a6c2e2097460889bcaf5a8be828993cbda0f5a32ba60b0a3b4ace8"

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
