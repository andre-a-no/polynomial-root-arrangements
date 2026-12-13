"""Access the archived input to stage 71 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "d9045db01e5f593d3879cca14e742ba7ed909599955c440c74a2d2843c93e043"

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
