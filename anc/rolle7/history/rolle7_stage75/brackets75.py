"""Combine certified root brackets with the dyadic ratio tests."""
import numpy as np
from base75 import PARENT
import root57,rank62,marked57,native63
def initial_box(word, history):
    with rank62.enhanced(2048):
        low, high = root57.initial(word)
        for k,steps in enumerate(history):
            model=marked57.model57(word,low,high,bool(k))
            for i,sg,v,p in steps:
                assert type(i) is int and 0<=i<28 and sg in (-1,1) and type(v) is int
                c=root57.var(i);c[i]=sg
                assert v<=2048*model.exact(c,p)//root57.UNIT
            marked57.upd(low,high,steps)
        assert all(x<=y for x,y in zip(low,high))
        d=native63.distances(word,low,high)
        assert rank62.propagate(word,d,4)
        return native63.ranges(d)
