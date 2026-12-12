from pathlib import Path
import gzip,sys,json,zipfile,io
P=Path(__file__).resolve().parent
import tempfile,hashlib
_parent_zip=P/'stage49.zip'
if hashlib.sha256(_parent_zip.read_bytes()).hexdigest()!='1b8cd3cd54f8761158ea37354bf74edfdc4bf6a1a10ab935d45afe7f92654d43':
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
