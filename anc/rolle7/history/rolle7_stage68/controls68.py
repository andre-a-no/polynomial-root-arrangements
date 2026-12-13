"""Withhold known witness pairs, then replay each distinct certificate pattern."""
import json
from base68 import ROOT,PARENT,positives,lines
from verify68 import readjson,window,graph
from graphcontrol64 import adapt
from control59 import select
def run():
    base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'));known=positives()
    held=window(select(known,base));assert len(held)==512
    pool=window(base)|held;training=known-held
    examples={}
    for part in readjson(ROOT/'results/plan.json'):
        if part['kind']!='graph':continue
        for w,(p,count) in part['certificates'].items():
            if p[0]=='reverse':w=w[::-1];p=p[1]
            examples.setdefault(json.dumps(p),(w,p))
    total=0;words=set()
    for _key,(w,p) in sorted(examples.items()):
        for v in sorted(held):
            slots=adapt(v,w,'finite2',p[-1])
            if slots is None:continue
            q=p[:-1]+[slots]
            assert not graph(v,q,training,pool),(v,q)
            total+=1;words.add(v)
    return dict(held_out_pairs=len(held)//2,orientations_tested=len(words),pattern_count=len(examples),checks=total,false_exclusions=0)
if __name__=='__main__':print(json.dumps(run()),flush=True)
