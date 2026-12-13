"""Access the archived input to stage 72 and its exact verification routines."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "34f3002ef391aef0d18991ecc169e255bf7ed75b36b58d58f69cf8750e1825c0"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

archive = ROOT / "stage71.zip"
if digest(archive) != PARENT_HASH:
    raise ValueError("Stage-71 archive checksum mismatch")
_cache = tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as source:
    source.extractall(_cache.name)
PARENT = Path(_cache.name) / "rolle7_stage71"
sys.path.insert(0, str(PARENT))
from base71 import positives, lines, signature
