"""Reconstruct stage-63 arithmetic certificates."""
def check_one(case):
    w,m,p=case
    if m=='N':
        from native63 import replay
    elif m=='T':
        from tangent63 import replay
    elif m=='C':
        from cone63 import replay
    elif m=='B':
        from bridge63 import replay
    elif m=='S':
        from slice63 import replay
    else:
        from audit62 import check_one as prior
        return prior(case)
    return replay(w,p)
