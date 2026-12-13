from audit63 import check_one as prior
def check_one(row):
    w,m,proof=row
    if m=='J':
        from combo64 import replay
        return replay(w,proof)
    if m=='V':
        from reflect64 import replay
        return replay(w,proof)
    if m=='H':
        from blossom64 import replay
        return replay(w,proof)
    return prior(row)
