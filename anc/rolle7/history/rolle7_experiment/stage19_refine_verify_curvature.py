"""Independent exact replay of curvature-identity direct leaves.

This module does not import the curvature search implementation. Root
enclosures come from the independent Taylor-shift implementation; elementary
symmetric functions are enumerated over subsets, rather than the search DP.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import copy,json,hashlib
from pathlib import Path
from verify_stage15_independent import enclosure
from stage19_code_strict_verify import verify as verify_old, validate_contract, require

KIND='critical_curvature_direct'
FORMS=('power','e4','e3')

def multiply(x,y):
    products=[a*b for a in x for b in y]
    return min(products),max(products)

def elementary(values,k):
    total=[0,0]
    for indices in combinations(range(len(values)),k):
        interval=(1,1)
        for i in indices:interval=multiply(interval,values[i])
        total[0]+=interval[0];total[1]+=interval[1]
    return tuple(total)

def exact_lower(record,box,form):
    lo,hi=box;N=record['grid'];l=(0,*lo,N);u=(0,*hi,N)
    used=[0]*6;markers=[]
    for symbol in record['tail']:
        j=int(symbol);markers.append((j,used[j]));used[j]+=1
    p,n=record['positive_marker'],record['negative_marker']
    require(markers[n]==(2,0) and markers[p]==(0,2) and n<p,'unsupported curvature marker pair')
    a=(enclosure(l,2,0)[0],enclosure(u,2,0)[1])
    positions={marker:i for i,marker in enumerate(markers)}
    values=[]
    for i in (0,1,3,4,5):
        left,right=a[0]-u[i],a[1]-l[i]
        if n>positions[0,i]:left=max(left,0)
        else:right=min(right,0)
        require(left<=right,'curvature clipping contradicts marker domain')
        values.append((left,right))
    span=(max(0,l[2]-a[1]),u[2]-a[0])
    require(span[0]<=span[1],'empty critical span')
    e=[elementary(values,k) for k in range(6)]
    powers=[(span[0]**k,span[1]**k) for k in range(6)]
    # Integral x^k (1-x) gives 1/((k+1)(k+2)); scaled by 420.
    weights=[Fraction(420,(k+1)*(k+2)) for k in range(6)]
    require(all(w.denominator==1 for w in weights),'nonintegral beta weights')
    weights=[w.numerator for w in weights]
    terms=[(weights[0],e[5]),(weights[3],multiply(powers[3],e[2])),(weights[4],multiply(powers[4],e[1])),(weights[5],powers[5])]
    require(form in FORMS,'invalid curvature form')
    if form=='power':terms.extend([(weights[1],multiply(powers[1],e[4])),(weights[2],multiply(powers[2],e[3]))])
    elif form=='e4':terms.append((weights[1]+weights[2],multiply(powers[1],e[4])))
    else:terms.append((weights[1]+weights[2],multiply(powers[2],e[3])))
    return sum(c*interval[0] for c,interval in terms)

def verify(record,require_complete=False):
    require(__debug__,'curvature replay requires assertions enabled')
    require(type(record) is dict,'record must be dictionary')
    reduced=copy.deepcopy(record);special=[];remaining=[];counts=Counter();nodes=0
    # Map new leaves to open. Build the entire exact open-box inventory before
    # running the old strict contract and mathematical replay.
    def walk(node,lo,hi,depth):
        nonlocal nodes
        nodes+=1
        require(type(node) is dict,'tree node must be dictionary')
        lo=tuple(max(lo[:j+1]) for j in range(4));hi=tuple(min(hi[j:]) for j in range(4))
        if node.get('kind')==KIND:
            require(set(node)=={'kind','form','lower'},'extra/missing curvature leaf fields')
            require(type(node['form']) is str and node['form'] in FORMS,'invalid curvature form')
            require(type(node['lower']) is int and node['lower']>=0,'curvature lower must be nonnegative integer')
            special.append((copy.deepcopy(node),(lo,hi),depth))
            node.clear();node['kind']='open'
        if 'kind' in node:
            counts[node['kind']]+=1
            if node['kind']=='open':remaining.append({'box':(lo,hi),'depth':depth,'reason':{'kind':'open'}})
            return
        require(set(node)=={'axis','left','right'},'malformed split')
        axis=node['axis'];require(type(axis) is int and 0<=axis<4,'invalid axis')
        mid=(lo[axis]+hi[axis])//2;left=list(hi);right=list(lo);left[axis]=mid;right[axis]=mid
        walk(node['left'],lo,tuple(left),depth+1);walk(node['right'],tuple(right),hi,depth+1)
    N=record.get('grid');require(type(N) is int and N>0,'invalid grid')
    walk(reduced['tree'],(0,)*4,(N,)*4,0)
    # Validate the original completeness/remaining-box schema separately.
    # This mapping is used for schema validation ONLY, never mathematical replay.
    schema_record=copy.deepcopy(record)
    pending=[schema_record['tree']]
    while pending:
        node=pending.pop()
        if node.get('kind')==KIND:node.clear();node['kind']='critical_bridge_direct'
        elif 'kind' not in node:pending.extend((node['left'],node['right']))
    schema_record.pop('statistics',None)
    validate_contract(schema_record,require_complete=require_complete)
    reduced.update(remaining_boxes=remaining,complete=not remaining,statistics=dict(counts,nodes=nodes))
    checked=verify_old(reduced,require_complete=False)
    for node,box,depth in special:
        lower=exact_lower(record,box,node['form'])
        # Interval grouping can change strength in either direction. Replay
        # confirms the advertised nonnegative lower bound independently.
        require(lower>=node['lower']>=0,'curvature bound not independently confirmed')
    final_count=counts['open']-len(special)
    require(type(record['complete']) is bool and record['complete']==(final_count==0),'incorrect final complete flag')
    require(not require_complete or record['complete'],'complete curvature certificate required')
    freeze=lambda rows:sorted((tuple(r['box'][0]),tuple(r['box'][1]),r['depth'],json.dumps(r['reason'],sort_keys=True)) for r in rows)
    special_boxes={(box[0],box[1],depth) for node,box,depth in special}
    final_remaining=[row for row in remaining if (row['box'][0],row['box'][1],row['depth']) not in special_boxes]
    require(len(final_remaining)==final_count and freeze(record['remaining_boxes'])==freeze(final_remaining),'final remaining boxes mismatch')
    final_counts=dict(counts);final_counts['open']=final_count
    if special:final_counts[KIND]=len(special)
    if 'statistics' in record:
        stats=record['statistics'];require(type(stats) is dict,'statistics must be dictionary')
        require(type(stats.get('nodes')) is int and stats['nodes']==nodes,'incorrect final node count')
        for kind,value in final_counts.items():require(type(stats.get(kind,0)) is int and stats.get(kind,0)==value,'incorrect final leaf count')
    return dict(counts=final_counts,nodes=nodes,open=final_count,complete=record['complete'],strict_contract=True,curvature_leaves=len(special))

def verify_file(path,require_complete=False):
    from stage19_code_strict_verify import _unique_object
    path=Path(path);raw=path.read_bytes();record=json.loads(raw,object_pairs_hook=_unique_object)
    return dict(file=str(path),sha256=hashlib.sha256(raw).hexdigest(),**verify(record,require_complete))

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('files',nargs='+');p.add_argument('--require-complete',action='store_true');args=p.parse_args()
    for file in args.files:print(json.dumps(verify_file(file,args.require_complete),sort_keys=True),flush=True)
