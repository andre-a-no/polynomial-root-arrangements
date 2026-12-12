"""Select exactly certified realizations inside the five-nearby-critical-roots region."""
import gzip, io, json, zipfile
from pathlib import Path
from controls import verify
from localrun import run

def select(stage46, limit=120):
    rows = []
    with zipfile.ZipFile(stage46) as current:
        with zipfile.ZipFile(io.BytesIO(current.read('rolle7_stage46/stage45.zip'))) as older:
            for name in ['inputs/witnesses.jsonl.gz','results/new_witnesses.jsonl.gz']:
                rows.extend(map(json.loads,gzip.decompress(older.read('rolle7_stage45/'+name)).splitlines()))
        rows.extend(map(json.loads,current.read('rolle7_stage46/results/positive.jsonl').splitlines()))
    good={}
    for item in rows:
        w=item['word']
        for left in [w,w[::-1]]:
            if not left.endswith('6543210'):continue
            cert=item['certificate'];b=cert['boundaries']
            if w!=left:b=[-x for x in reversed(b)]
            idx=[i for i,c in enumerate(left) if c=='1']
            if 16*(b[idx[4]+1]-b[idx[0]])>b[idx[5]]-b[idx[0]+1]:continue
            verify(w,cert); good[left]=item
            if len(good)>=limit:return good
    return good

if __name__=='__main__':
    import sys,tempfile
    s=select(Path(sys.argv[1]))
    with tempfile.TemporaryDirectory() as t:
        temp=Path(t)
        assert run(sorted(s),temp,32,0,True,4)==[]
        import subprocess
        from concurrent.futures import ThreadPoolExecutor
        root=Path(__file__).resolve().parent
        binary=temp/'independent_cluster'
        subprocess.run(['g++','-std=c++17','-O3',root/'independent_cluster.cpp','-o',binary],check=True)
        def compare(inp):
            out=inp.with_suffix('.control')
            subprocess.run([binary,inp,'32',out,'independent'],check=True)
            assert not out.stat().st_size
        with ThreadPoolExecutor(4) as pool:list(pool.map(compare,temp.glob('*.in')))
    print(len(s),'known realizations inside the cluster chart retained by both checkers')
