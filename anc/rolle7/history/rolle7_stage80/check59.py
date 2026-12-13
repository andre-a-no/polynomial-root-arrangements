"""Reconstruct necessary transitions and exhaust the finite graph using integer sign tests."""

from collections import deque
from bisect import bisect_right
from functools import lru_cache
import operator
def par(n):return 1 if n%2==0 else -1
@lru_cache(12000)
def info(w):
    at=[[i for i,v in enumerate(w) if v==str(d)] for d in range(7)]
    pre=[[sum(j<i for j in a) for a in at] for i in range(29)]
    return at,pre
