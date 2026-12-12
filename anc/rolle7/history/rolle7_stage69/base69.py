"""Load the verified stage-68 checkpoint distributed with this release."""
import hashlib
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT_HASH = "b4336bc4f3b4da837aa233d4d7c86f51be1051ececfae43d8f1d7c97e400e317"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

archive = ROOT / "stage68.zip"
if digest(archive) != PARENT_HASH:
    raise ValueError("Stage-68 archive checksum mismatch")

_cache = tempfile.TemporaryDirectory()
with zipfile.ZipFile(archive) as source:
    source.extractall(_cache.name)
PARENT = Path(_cache.name) / "rolle7_stage68"
sys.path.insert(0, str(PARENT))
from base68 import positives, lines, signature
