"""Access the archived input to stage 74 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "51ad517e70eb9ddc33efb1f6a05677adc3d1e3808248dd580f869fcd6885c707"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

archive = ROOT / "stage73.zip"
if digest(archive) != PARENT_HASH:
    raise ValueError("Stage-73 archive checksum mismatch")
_cache = tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as source:
    source.extractall(_cache.name)
PARENT = Path(_cache.name) / "rolle7_stage73"
sys.path.insert(0, str(PARENT))
from base73 import positives, lines, signature
