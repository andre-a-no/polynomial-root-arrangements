"""Withhold witnessed polynomials, search only the hidden cases, and test for false exclusions."""
from base58 import *
from shapes58 import make as make_shapes
from integrated58 import make as make_integrals
from mixedtables import finite
from drop58 import make_drop
import subprocess
from concurrent.futures import ThreadPoolExecutor
def check(d=None):
    k,base=dataset();known=sorted({min(w,w[::-1]) for w in k},key=lambda w:hashlib.sha256(('stage58control'+w).encode()).digest())[:256]
    hide=set(known)|{w[::-1] for w in known};data=datafile(k-hide,base|set(known))+'\n'.join(known)+'\n'
    with tempfile.TemporaryDirectory()as sub:
        tmp=Path(sub);w=tmp if d is None else d
        if d is None:
            for src,name in [('shapes','shape'),('partition','partition3'),('pins','pins'),('factors','factors'),('translate','translate'),('mixed','mixed')]:
                subprocess.run(['g++','-std=c++17','-O3',ROOT/(src+'.cpp'),'-o',tmp/name],check=True)
            import itertools
            modes=[''.join(map(str,p)) for m in range(1,8) for p in itertools.product(range(1,9-m),repeat=m) if sum(p)<=7]
            (tmp/'modes_all').write_text('\n'.join(modes)+'\n');make_shapes(tmp);make_integrals(tmp);make_drop(tmp)
            catalog=json.loads((tmp/'shapes.json').read_text());result=[]
            for l in (tmp/'shape_data').read_text().splitlines():
                name,k0,*rest=l.split();z,g=catalog[name]
                flags=sum(1<<j for j in range(4) if finite(tuple(z),g,j))
                result.append(' '.join([name,k0,str(flags),*rest]))
            (tmp/'mixed.dat').write_text('\n'.join(result)+'\n')
        jobs=[('degree_drop',[w/'shape',w/'drop.dat','435','0','1','350','58152','control']),('shape',[w/'shape',w/'shape_data','435','0','1','350','58152','control']),('free_marks',[w/'partition3',w/'modes_all','100','0','1','350','58152','control']),('integral',[w/'shape',w/'integrals.dat','300','0','1','350','58152','control']),('pinned',[w/'pins','0','1','58152','350','control']),('mixed',[w/'mixed',w/'mixed.dat','50','0','1','350','58152','control']),('factor',[w/'factors','control']),('translation',[w/'translate','control'])]
        def run(job):
            name,cmd=job;s=subprocess.check_output(cmd,input=data,text=True);assert not s,(name,s[:400]);return name
        with ThreadPoolExecutor(4)as e:checked=list(e.map(run,jobs))
    return {'held_out_canonical':len(known),'false_exclusions':0,'procedures':checked}
if __name__=='__main__':print(json.dumps(check(WORK if '--working' in sys.argv else None)))
