"""Verify dyadic root-ratio exclusions, including both branches of every interval split."""
from base75 import PARENT
import numpy as np
import native63, rank62, root57
from cells73 import signature, barrier, linear_barrier, features

def initial(word):
    dist = native63.distances(word, *root57.initial(word))
    assert rank62.propagate(word, dist, 4)
    return native63.ranges(dist)

def apply(low, high, key, side, value):
    if side == 1:
        low[key] = max(low[key], value)
    else:
        assert side == -1
        high[key] = min(high[key], value)

def visit(word, low, high, tree):
    if not native63.propagate(word, low, high, 8, 1):
        assert tree == []
        return 1
    key, value, left, right = tree
    assert len(key) == 3 and 0 <= key[0] < key[1] < key[2] < 28
    key = tuple(key)
    assert int(low[key]) < value < int(high[key])
    le, he = low.copy(), high.copy()
    he[key] = value
    low[key] = value
    return 1 + visit(word, le, he, left) + visit(word, low, high, right)

def check(word, record, box=None, fine=False, moment=False, mirror=False):
    seeds, tree = record
    oriented = word[::-1] if mirror else word
    low, high = initial(oriented) if box is None else box
    count = 0
    for key, side, end, proofs in seeds:
        assert len(key) == 3 and 0 <= key[0] < key[1] < key[2] < 28
        assert type(end) is int and 0 <= end <= 16 and side in (1, -1)
        a, b, c = (signature(word, i) for i in key)
        cells = list(range(end) if side == 1 else range(end, 16))
        assert len(cells) == len(proofs)
        for cell, proof in zip(cells, proofs):
            if proof[0] == 'L':
                assert linear_barrier(a, b, c, cell, 16, tuple(proof[1:]))
            else:
                assert tuple(proof) in features() and barrier(a, b, c, cell, 16, tuple(proof))
            count += 1
        if mirror:
            key=tuple(27-n for n in reversed(key));side=-side;end=16-end
        apply(low, high, tuple(key), side, end * 64)
    if moment:
        from moment75 import walk
        return count, walk(word,low,high,tree)
    if fine:
        from fine75 import walk
        return count, walk(word,2*low,2*high,tree)
    return count, visit(oriented, low, high, tree)
