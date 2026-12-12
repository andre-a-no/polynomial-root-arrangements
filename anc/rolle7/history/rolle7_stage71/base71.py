"""Access the archived input to stage 71 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "37cf0c46e56a13fb0bf278d892a13cc828158a9ba0a855559c456c6ee4e7e765"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

archive = ROOT / "stage70.zip"
if digest(archive) != PARENT_HASH:
    raise ValueError("Stage-70 archive checksum mismatch")
_cache = tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as source:
    source.extractall(_cache.name)
PARENT = Path(_cache.name) / "rolle7_stage70"
sys.path.insert(0, str(PARENT))
from base70 import positives, lines, signature
