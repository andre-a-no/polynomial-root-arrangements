"""Dispatch exact, method-specific verification of an individual certificate."""
def check_one(case):
    w,method,data=case
    if method=='R':
        from rank62 import replay
    elif method=='W':
        from windows62 import replay
    elif method=='E':
        from corner62 import replay
    elif method=='G':
        from audit61 import check_one as prior
        return prior(case)
    else:
        raise ValueError(f'Unsupported stage-62 method {method!r}')
    return replay(w,data)
