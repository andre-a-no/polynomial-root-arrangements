"""Combine supporting planes for derivative roots with the joint root-coefficient model."""
from contextlib import contextmanager
import taylor66,support66,root57
@contextmanager
def enhanced():
    original=taylor66.model
    def model(w,l,h,use,q):
        data=original(w,l,h,use,q)
        return root57.Data(w,data.rows+support66.localrows(w,l,h))
    taylor66.model=model
    try:yield
    finally:taylor66.model=original
def search(w,q=1024,depth=5,rounds=6,sub=3):
    with enhanced():return taylor66.search(w,q,depth,rounds,sub)
def replay(w,p):
    with enhanced():return taylor66.replay(w,p)
