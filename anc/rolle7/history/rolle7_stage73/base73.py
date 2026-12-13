"""Access the archived input to stage 73 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "e3ab827b627252fc64c3c461b3eb2a9c115824bfdb21afacdae1b22d5be611b9"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

archive = ROOT / "stage72.zip"
if digest(archive) != PARENT_HASH:
    raise ValueError("Stage-72 archive checksum mismatch")
_cache = tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as source:
    source.extractall(_cache.name)
PARENT = Path(_cache.name) / "rolle7_stage72"
sys.path.insert(0, str(PARENT))
from base72 import positives, lines, signature
