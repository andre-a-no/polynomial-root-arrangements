"""The interval proof is invariant under the choice of the rational bracket denominator."""
from base60 import *
import moments60,root57,marked57
from contextlib import contextmanager
@contextmanager
def grid(q):
    assert q in (256,512,1024,2048)
    modules=[moments60,root57,marked57];saved=[a.Q for a in modules]
    def clear():
        for f in [root57.val,moments60.power_sum,moments60.shifted,moments60.envelope]:f.cache_clear()
    clear()
    for a in modules:a.Q=q
    try:
        with moments60.enhanced():yield
    finally:
        for a,b in zip(modules,saved):a.Q=b
        clear()

def verify(w,proof):
    q,p=proof
    with grid(q):return marked57.replay(w,p)
