from base57 import *
from path57 import positives
from tempfile import TemporaryDirectory
import subprocess
def create_ledger(known,unknown):
    assert not known&unknown
    qs=[r['tail'] for r in csv.DictReader((PARENT/'results/derivative_families.tsv').open(),delimiter='\t')]
    with TemporaryDirectory()as sub:
        d=Path(sub);exe=d/'search';subprocess.run(['g++','-std=c++17','-O3',ROOT/'pathpair57.cpp','-o',exe],check=True)
        for f,items in [('known',known),('unknown',unknown),('catalog',qs)]:(d/f).write_text('\n'.join(sorted(items))+'\n')
        subprocess.run([exe,d/'known',d/'unknown',d/'catalog',d/'out'],check=True)
        return (d/'out').read_text()
def run():
    k=positives();ws=set(pending());test=sorted({min(w,w[::-1]) for w in k},key=lambda w:hashlib.sha256(('pair-control57'+w).encode()).digest())[:256]
    test=set(test)|{w[::-1] for w in test};uu=ws|{w[::-1] for w in ws}
    raw=create_ledger(k-test,uu|test);bad={l.split()[0] for l in raw.splitlines()};assert not bad&test
    d=WORK/'paired';d.mkdir(exist_ok=True);(d/'control.txt').write_text(raw);print(len(bad),'exclusions, 256 surviving positive controls',flush=True)
    raw=create_ledger(k,uu);(d/'ledger.txt').write_text(raw);print(len(raw.splitlines()),flush=True)
if __name__=='__main__':run()
