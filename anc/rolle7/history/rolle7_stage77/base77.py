"""Access the archived input to stage 77 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "aa4224ba39e5d66052b8d210e4c2f5532b1d17004f944aa218c4e6d7e2bc6321"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

archive = ROOT / "stage76.zip"
if digest(archive) != PARENT_HASH:
    raise ValueError("Stage-76 archive checksum mismatch")
_cache = tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as source:
    source.extractall(_cache.name)
PARENT = Path(_cache.name) / "rolle7_stage76"
sys.path.insert(0, str(PARENT))
from base76 import positives, lines, signature
