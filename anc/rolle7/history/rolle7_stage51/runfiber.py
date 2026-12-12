from extra import *
from prev_restore44 import signature
import csv,hashlib
if __name__=='__main__':
    A=claims('reflect',True)|claims('fresh',False)
    with (S50/'results/derivative_families.tsv').open() as f:
        fam={r['tail'] for r in csv.DictReader(f,delimiter='\t') if r['status50']=='unresolved'}
    def priority(w):
        return (all(signature(z)[0] not in fam for z in [w,w[::-1]]),hashlib.sha256(w.encode()).digest())
    ws=sorted(set(base())-A,key=priority)
    go('fiber',ws[:1250],False,'fiber_chart',9000,48,5)
