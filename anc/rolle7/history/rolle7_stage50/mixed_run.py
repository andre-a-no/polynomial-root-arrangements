from base50 import *
from critical_cuts import run,load_bounds
import time
while not (P/'layers.done').exists():time.sleep(2)
rows=(P/'mixed.targets').read_text().split();inh,_=inputs();b=load_bounds(P/'layers')
got=run(rows,*inh,b,P/'mixed',P/'mixed50',57,2600,5,False,batch_size=8)
run(rows,*inh,b,P/'mixed_checked',P/'mixed_check50',57,0,5,False,set(got),batch_size=8)
