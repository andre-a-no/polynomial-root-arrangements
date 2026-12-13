"""Access the archived input to stage 76 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "ed1b7e37762d316fdee90cb4b1a8bc1b919c16cc3e9a2709d83be2d9edfb2b57"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

archive = ROOT / "stage75.zip"
if digest(archive) != PARENT_HASH:
    raise ValueError("Stage-75 archive checksum mismatch")
_cache = tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as source:
    source.extractall(_cache.name)
PARENT = Path(_cache.name) / "rolle7_stage75"
sys.path.insert(0, str(PARENT))
from base75 import positives, lines, signature
