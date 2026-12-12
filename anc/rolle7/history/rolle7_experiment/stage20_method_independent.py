"""Independent exact bound for the implicit-sensitivity centered bridge.

No search sensitivity module is imported. Root enclosures use Taylor-shift
counts; omitted-factor derivatives are sums over subsets; beta weights use
independent rational expansion. Bounds use a different scaling convention.
"""
from fractions import Fraction as F
from itertools import combinations
from verify_stage15_independent import enclosure
from verify_stage18_tree import integrate

def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def times(a,c):return (a[0]*c,a[1]*c) if c>=0 else (a[1]*c,a[0]*c)
def sum_products(values,k):
    result=(0,0)
    for chosen in combinations(values,k):
        product=(1,1)
        for v in chosen:product=mul(product,v)
        result=add(result,product)
    return result

def bounds(l,u,j,k):return enclosure(l,j,k)[0],enclosure(u,j,k)[1]
def diffs(marker,l,u):return [(marker[0]-b,marker[1]-a) for a,b in zip(l,u)]

def jacobian(l,u,a,distances,j):
    D=(30,30)
    for k in (1,2,3):
        t=bounds(l,u,2,k);D=mul(D,(a[0]-t[1],a[1]-t[0]))
    if D[1]>=0:return F(0),F(1)
    A=times(sum_products([v for i,v in enumerate(distances) if i!=j],3),2)
    possible=[F(v,d) for v in A for d in D]
    left,right=max(F(0),min(possible)),min(F(1),max(possible))
    return (left,right) if left<=right else (F(0),F(1))

def bound(record,box):
    tail=record['tail'];used=[0]*6;markers=[]
    for symbol in tail:
        order=int(symbol);markers.append((order,used[order]));used[order]+=1
    assert used==[6,5,4,3,2,1]
    p,n=record['positive_marker'],record['negative_marker']
    assert markers[n]==(2,0) and markers[p]==(0,2) and n<p
    lo,hi=box;N=record['grid'];l=(0,*lo,N);u=(0,*hi,N)
    a=bounds(l,u,2,0);b=(l[2],u[2]);da=diffs(a,l,u);db=diffs(b,l,u)
    indices=(0,1,3,4,5);xa=[da[i] for i in indices];xb=[db[i] for i in indices]
    c=tuple(x+y for x,y in zip(l,u));ca=bounds(c,c,2,0);cb=(c[2],c[2])
    dc=diffs(ca,c,c);ec=diffs(cb,c,c)
    score=-integrate([dc[i] for i in indices],[ec[i] for i in indices],1)[0]
    if score>0:return score
    C={};A=B=(0,0)
    for k,j in enumerate(indices):
        x=xa[:k]+xa[k+1:];y=xb[:k]+xb[k+1:]
        C[j]=integrate(x,y,1);A=add(A,integrate(x,y,2));B=add(B,integrate(x,y,1,1))
    for j in range(1,5):
        aj=jacobian(l,u,a,da,j);bj=(1,1) if j==2 else (0,0)
        D=add(times(C.get(j,(0,0)),-1),add(mul(A,aj),mul(B,bj)))
        score+=16*(u[j]-l[j])*max(map(abs,D))
    return score

KIND='critical_sensitive_centered'

def verify(record,require_complete=False):
    from collections import Counter
    from copy import deepcopy
    import json
    from stage19_code_strict_verify import require,validate_contract,verify as old_verify
    require(__debug__,'exact verification requires assertions enabled')
    require(type(record) is dict,'record must be dictionary')
    schema=deepcopy(record);pending=[schema.get('tree')]
    while pending:
        node=pending.pop();require(type(node) is dict,'tree node must be dictionary')
        if node.get('kind')==KIND:
            require(set(node)=={'kind'},'unexpected sensitivity leaf fields')
            node['kind']='critical_bridge_centered'
        elif 'kind' not in node:
            require(set(node)=={'axis','left','right'},'malformed split node')
            pending.extend((node['left'],node['right']))
    schema.pop('statistics',None);validate_contract(schema,require_complete)
    reduced=deepcopy(record);special=[];actual_open=[];mapped_open=[];counts=Counter();nodes=0
    def walk(node,lo,hi,depth):
        nonlocal nodes
        nodes+=1
        lo=tuple(max(lo[:j+1]) for j in range(4));hi=tuple(min(hi[j:]) for j in range(4))
        if 'kind' in node:
            kind=node['kind'];counts[kind]+=1
            if kind==KIND:
                special.append((lo,hi));node.clear();node['kind']='open'
            if kind in ('open',KIND):
                row={'box':(lo,hi),'depth':depth,'reason':{'kind':'open'}}
                mapped_open.append(row)
                if kind=='open':actual_open.append(row)
            return
        j=node['axis'];mid=(lo[j]+hi[j])//2
        left=list(hi);left[j]=mid;right=list(lo);right[j]=mid
        walk(node['left'],lo,tuple(left),depth+1);walk(node['right'],tuple(right),hi,depth+1)
    N=record['grid'];walk(reduced['tree'],(0,)*4,(N,)*4,0)
    mapped_counts=Counter(counts);mapped_counts['open']+=mapped_counts.pop(KIND,0)
    reduced.update(remaining_boxes=mapped_open,complete=not mapped_open,statistics=dict(mapped_counts,nodes=nodes))
    old_verify(reduced,require_complete=False)
    for box in special:require(bound(record,box)<=0,'sensitivity upper bound remains positive')
    freeze=lambda rows:sorted((tuple(r['box'][0]),tuple(r['box'][1]),r['depth'],json.dumps(r['reason'],sort_keys=True)) for r in rows)
    require(freeze(actual_open)==freeze(record['remaining_boxes']),'remaining boxes mismatch')
    require(record['complete']==(not actual_open),'complete flag mismatch')
    require(not require_complete or record['complete'],'complete certificate required')
    if 'statistics' in record:
        stats=record['statistics'];require(type(stats) is dict,'statistics must be dictionary')
        require(type(stats.get('nodes')) is int and stats['nodes']==nodes,'node count mismatch')
        for kind,value in counts.items():require(type(stats.get(kind,0)) is int and stats.get(kind,0)==value,'leaf count mismatch')
    return {'counts':dict(counts),'nodes':nodes,'open':len(actual_open),'complete':record['complete'],
            'strict_contract':True,'sensitivity_leaves':len(special)}

def verify_file(path,require_complete=False):
    import json,hashlib
    from pathlib import Path
    from stage19_code_strict_verify import _unique_object
    path=Path(path);raw=path.read_bytes();rec=json.loads(raw,object_pairs_hook=_unique_object)
    return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(rec,require_complete)}
