"""Withhold known realizations and check whether any search would exclude one."""
from base57 import *
from path57 import positives
from derpath57 import reach
import subprocess
def check():
    known=positives();possible=set(pending())
    targets=sorted({min(w,w[::-1]) for w in known},key=lambda w:hashlib.sha256(('double-graph-controls57'+w).encode()).digest())[:256]
    hidden=set(targets)|{w[::-1] for w in targets};known=known-hidden;possible.update(targets)
    data='\n'.join([f'{len(known)} {len(possible)}',*sorted(known),*sorted(possible),*targets])+'\n'
    full=possible|{w[::-1] for w in possible}
    with tempfile.TemporaryDirectory() as d:
        for name in ['pathpower57','pathdouble57']:
            exe=Path(d)/name;subprocess.run(['g++','-O2','-std=c++17',ROOT/(name+'.cpp'),'-o',exe],check=True)
            out=subprocess.check_output([exe,'control'],input=data,text=True);assert not out,out
    assert all(not reach(w,m,g,known,full) for w in targets for m in (4,5,6) for g in (-1,1))
    return {'held_out_canonical':len(targets),'false_exclusions':0}
if __name__=='__main__':print(json.dumps(check()))
