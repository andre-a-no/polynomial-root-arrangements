from launch import inherited,ROOT
from critical_cuts import run,load_bounds
import csv
from prev_restore44 import signature
if __name__=='__main__':
    parent=ROOT.parent/'input49/rolle7_stage48';reg,old,db=inherited(parent);bound=load_bounds(ROOT/'lp')
    with (parent/'results/derivative_families.tsv').open() as f:
        unknown={r['tail'] for r in csv.DictReader(f,delimiter='\t') if r['status48']=='unresolved'}
    todo=[w for w in (ROOT/'base.txt').read_text().split() if signature(w)[0] in unknown]
    (ROOT/'families.txt').write_text(''.join(w+'\n' for w in todo))
    got=run(todo,reg,old,db,bound,ROOT/'families',ROOT/'family49',56,1400,4,False,batch_size=1)
    run(todo,reg,old,db,bound,ROOT/'families_checked',ROOT/'average_check49',56,0,4,False,set(got),batch_size=1)
