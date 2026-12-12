"""Accounting by all 2706 oriented degree-six derivative words."""
import csv
from collections import Counter
from pathlib import Path

def count(words):
    c=Counter()
    for w in words:
        t=''.join(str(int(x)-1) for x in w if x!='0')
        c[t]+=1;c[t[::-1]]+=1
    return c

def status(k,u):
    return 'extends' if k else ('unresolved' if u else 'does_not_extend')

def ledger(basefile,known,stage43,stage44,new_positive,remaining):
    with open(basefile) as f:old=list(csv.DictReader(f,delimiter='\t'))
    ks,u43,u44,add,u45=map(count,[known,stage43,stage44,new_positive,remaining])
    assert len({r['tail'] for r in old})==len(old)==2706
    universe={r['tail'] for r in old}
    for c in [ks,u43,u44,add,u45]:assert set(c)<=universe
    out=[]
    for r in old:
        t=r['tail'];assert ks[t]==int(r['certified_realizations']) and u43[t]==int(r['unresolved']) and r['status']==status(ks[t],u43[t])
        out.append((t,ks[t]+add[t],u45[t],status(ks[t]+add[t],u45[t]),status(ks[t],u44[t]),r['status']))
    header='tail\tcertified_oriented\tunknown_oriented\tstatus45\tstatus44\tstatus43\n'
    text=header+''.join('\t'.join(map(str,row))+'\n' for row in out)
    return text,{k:dict(Counter(row[col] for row in out)) for k,col in [('stage43',5),('stage44',4),('stage45',3)]}
