from launch import inherited,ROOT
from critical_cuts import run,load_bounds,signature
from pathlib import Path
from collections import Counter
import time
def main():
    words=(ROOT/'base.txt').read_text().split();done=set((ROOT/'reverse/accepted.txt').read_text().split())
    tails=Counter(signature(w[::-1])[0] for w in words if w not in done)
    todo=sorted((w for w in words if w not in done),key=lambda w:(-tails[signature(w[::-1])[0]],w))[:2100]
    (ROOT/'average.txt').write_text(''.join(w+'\n' for w in todo))
    while not (ROOT/'lp/done').exists():time.sleep(2)
    reg,old,db=inherited(ROOT.parent/'input49/rolle7_stage48');bound=load_bounds(ROOT/'lp')
    got=run(todo,reg,old,db,bound,ROOT/'average',ROOT/'average49',55,1800,5,True)
    run(todo,reg,old,db,bound,ROOT/'average_checked',ROOT/'average_check49',55,0,5,True,set(got))
if __name__=='__main__':main()
