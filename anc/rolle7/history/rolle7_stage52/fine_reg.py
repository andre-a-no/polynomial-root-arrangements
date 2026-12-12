from scan52 import *
from prev_restore44 import signature
import csv
with (S51/'results/derivative_families.tsv').open()as f:fam={r['tail'] for r in csv.DictReader(f,delimiter='\t') if r['status51']=='unresolved'}
known=hits('region',False)|hits('fine_a',False)
ws=sorted(set(words())-known,key=lambda w:(not any(signature(z)[0] in fam for z in [w,w[::-1]]),hashlib.sha256(('fine52'+w).encode()).digest()))[:600]
scan('fine_reg',ws,True,P/'grid',63,10500,4,True,64)
