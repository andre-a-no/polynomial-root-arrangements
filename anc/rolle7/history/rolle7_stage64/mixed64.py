"""Deformation with two distinct anchors, at least one pinned to a root of a derivative."""
from base64_stage import *
from functools import lru_cache
import check59,direction63
@lru_cache(maxsize=16384)
def details(poly):
    k,mode,inside,on=direction63.shape(tuple(poly),-1)
    assert k==7 and mode=='drop'
    return [[v for zone in inside for v in zone[d]]+[zone[d][0] for zone in on] for d in range(7)]
def replay(w,p,known,full):
    kind,z,g,anchors=p
    assert kind=='pinned' and len(z)==8 and z[-1]>0 and g==-1
    old=check59.details;check59.details=lambda coeff:details(tuple(coeff))
    try:return check59.replay_mixed(w,z,g,anchors,known,full)
    finally:check59.details=old
