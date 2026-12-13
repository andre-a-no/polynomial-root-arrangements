"""Reconcile the published Stage44 ledger against the exact Stage43 archive."""
import argparse
import gzip
import hashlib
from pathlib import Path
import zipfile

STAGE43_SHA = "301da41c8d7971461b1219f7cb98dcaead181c4ae7dd3914185f91e21ac7c6c4"
TAIL_A = "012031402315204103210"
TAIL_B = "010213042135024130210"
MASKS = """
20041 30041 38041 38061 380c1 3c041 3c061 3c0c1 3c0e1 3c3e1
3e3e1 60041 601e1 70041 78041 7c041 7c061 7c0c1 7c0e1 7c3e1
7e3e1 e0041 e0061 f0041 f8041 f8061 fc041 fc061 fc0c1 fc3e1 fe3e1
""".split()
FIRST = ["0102103210432510463251430210","0102103210432510463521043210","0102103210432514036210543210"]

def signature(w):
    right = 7
    tail = []
    mask = 0
    for c in w:
        if c == "0":
            right -= 1
        else:
            if right % 2 == 0:
                mask |= 1 << len(tail)
            tail.append(str(int(c) - 1))
    return "".join(tail), mask

def restore_word(tail,mask):
    return "0"+"".join(str(int(c)+1)+("0" if i<20 and ((mask>>i)^(mask>>(i+1)))&1 else "") for i,c in enumerate(tail))+"0"

def stage44(baseline):
    rows = gzip.decompress(baseline).decode().splitlines()
    assert hashlib.sha256(baseline).hexdigest() == STAGE43_SHA
    assert rows == sorted(set(rows)) and len(rows) == 75043
    assert all(w < w[::-1] for w in rows)
    group = set()
    for w in rows:
        for oriented in (w, w[::-1]):
            t,m = signature(oriented)
            if t==TAIL_A and not (m>>11)&1 and (m>>15)&1:
                group.add(w)
    individual = {min(w,w[::-1]) for w in [*FIRST,*(restore_word(TAIL_B,int(h,16)) for h in MASKS)]}
    already_absent = individual.difference(rows)
    assert already_absent == {"0102132041532046130524130210", "0102132041532046130524132010"}
    assert len(group)==192 and len(individual)==34 and not group&individual
    individual -= already_absent
    excluded=group|individual
    return [w for w in rows if w not in excluded], sorted(excluded)

def compressed(rows):
    return gzip.compress(''.join(row+'\n' for row in rows).encode(),mtime=0)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archive",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    with zipfile.ZipFile(args.archive) as z:
        name,=[n for n in z.namelist() if n.endswith("/stage43/unresolved_canonical.txt.gz")]
        raw=z.read(name)
    words,exclusions=stage44(raw)
    assert len(words)==74819
    args.out.mkdir(exist_ok=True,parents=True)
    (args.out/"stage43.txt.gz").write_bytes(raw)
    (args.out/"stage44.txt.gz").write_bytes(compressed(words))
    (args.out/"stage44_excluded.txt.gz").write_bytes(compressed(exclusions))
    print(len(words),len(exclusions))
