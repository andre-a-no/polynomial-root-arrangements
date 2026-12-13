"""Access the archived input to stage 77 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "fa938cc583818cbd0a036a7570c5a720cea627ff7b0dd16a8f868c5b4ba4695f"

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
