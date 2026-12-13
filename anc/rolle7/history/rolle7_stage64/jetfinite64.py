"""Finite exits forced by zero jets at a fixed anchor, also after deflating pinned roots."""
from functools import lru_cache
from jetcheck59 import check_signs
import check59
from finite64 import signs,mask
def uniform(on,bits):
    for j,row in enumerate(on):
        zero=[v==(0,0) for v in row];pin=(bits>>j)&1
        if all(zero[:3+pin]):return True
        for d in range(1,6):
            if zero[d] and zero[d+1] and (d+2-pin>=3 or row[0] in ((1,1),(-1,-1))):return True
    return False
def replay(w,p,known,full):
    typ,z,g,a=p
    if typ=='freejets':
        assert g==1 and len(z)==7;sectors,on=check_signs(tuple(z));assert uniform(on,0)
    else:
        assert typ=='freefinite' and mask(tuple(z),g)&1;sectors,on=signs(tuple(z))
    old=check59.tables
    def tab(kind,poly,sg):
        assert kind==typ and poly==tuple(z) and sg==g
        return len(z) if typ=='freejets' else len(z)-1,'finite',sectors,on
    check59.tables=tab
    try:return check59.replay(w,p,known,full)
    finally:check59.tables=old
