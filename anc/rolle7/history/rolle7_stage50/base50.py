from pathlib import Path
import gzip,sys,json,zipfile,io
P=Path(__file__).resolve().parent
import tempfile,hashlib
_parent_zip=P/'stage49.zip'
if hashlib.sha256(_parent_zip.read_bytes()).hexdigest()!='e66510815776b4ffdec067879be30a8db6c9e5abc446daa6e01e221e6d0d9753':
    raise ValueError("Parent checkpoint digest mismatch")
_cache=tempfile.TemporaryDirectory()
with zipfile.ZipFile(_parent_zip) as archive:archive.extractall(_cache.name)
OLD=Path(_cache.name)/'rolle7_stage49'
sys.path.insert(0,str(OLD))
from cover49 import domains,signature
from verify49 import parent_data
def base():return gzip.decompress((OLD/'results/unresolved_canonical.txt.gz').read_bytes()).decode().split()
def inputs():
    inh=parent_data(OLD/'stage48.zip')[-1]
    with gzip.open(OLD/'results/support_bounds.jsonl.gz','rt') as f:bounds={w:dict(r) for w,r in map(json.loads,f)}
    return inh,bounds
