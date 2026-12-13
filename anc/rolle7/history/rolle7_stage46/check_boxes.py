"""Reconstruct witness boxes from the archived rational isolating intervals."""
import gzip,hashlib,importlib.util,json,subprocess,sys,tempfile,zipfile
from pathlib import Path
R=Path(__file__).resolve().parent
def run():
    with tempfile.TemporaryDirectory() as td, zipfile.ZipFile(R/'stage45.zip') as archive:
        tmp=Path(td)
        for name in ['seed_points.py','controls.py','restore44.py','witness_paths.py']:
            (tmp/name).write_bytes(archive.read('rolle7_stage45/'+name))
        sys.path.insert(0,str(tmp))
        import witness_paths
        old=[]
        for name in ['inputs/witnesses.jsonl.gz','results/new_witnesses.jsonl.gz']:
            old.extend(map(json.loads,gzip.decompress(archive.read('rolle7_stage45/'+name)).splitlines()))
        new=list(map(json.loads,(R/'results/positive.jsonl').read_text().splitlines()))
        binary=tmp/'control'
        subprocess.run(['g++','-O2','-std=c++17','-fsanitize=undefined','-fno-sanitize-recover=all',R/'control46.cpp','-o',binary],check=True)
        for name,rows in [('previous',old),('new',new)]:
            p=tmp/(name+'.boxes')
            with p.open('w') as f:
                for r in rows:f.write(' '.join(map(str,witness_paths.box(r['word'],r['certificate'])))+'\n')
            if name=='previous':assert hashlib.sha256(p.read_bytes()).hexdigest()==(R/'results/old_boxes.sha256').read_text().strip()
            else:assert p.read_bytes()==(R/'results/new_boxes.txt').read_bytes()
            subprocess.run([binary,p],check=True)
if __name__=='__main__':run()
