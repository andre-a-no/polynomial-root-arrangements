"""Check exact multiaffine integrals against rational polynomials."""
from base62 import *
from corner62 import corners
from control62 import run
if __name__=='__main__':
    with corners():print(json.dumps(run(16)),flush=True)
