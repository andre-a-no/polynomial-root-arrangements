"""Independent universal derivative-root sensitivity and strict legacy replay.

No search-bound implementation is imported. Interval numerator derivatives
are subset sums; root brackets and integration use independent Taylor shifts
and coefficient expansion. The centered score uses a different scale.
"""
from fractions import Fraction as F
from itertools import combinations
from math import factorial
from stage19_code_strict_verify import require
from stage21_general_independent import layout,validate_pattern_pair,bound as general_bound
from verify_stage15_independent import enclosure
from verify_stage18_tree import integrate
DIRECT='universal_pattern_direct'
CENTERED='universal_pattern_centered'
SENSITIVE='general_sensitive_centered'
KINDS={DIRECT,CENTERED,SENSITIVE}

def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def times(a,c):return (a[0]*c,a[1]*c) if c>=0 else (a[1]*c,a[0]*c)
def bounds(l,u,node):return enclosure(l,*node)[0],enclosure(u,*node)[1]
def differences(a,l,u):return [(a[0]-y,a[1]-x) for x,y in zip(l,u)]

def prepare(record):
    r=dict(record);nodes=layout(r['tail']);p=r['positive_marker'];n=r['negative_marker']
    if nodes[p][0]>0 and nodes[n][0]==0:marker,sign=p,1
    elif nodes[n][0]>0 and nodes[p][0]==0:marker,sign=n,-1
    else:raise ValueError('exactly one primary endpoint must be critical')
    r.setdefault('marker',marker);r.setdefault('target_sign',sign)
    validate_pattern_pair(r,p,n);return r

def pairs(record):
    validate_pattern_pair(record,record.get('positive_marker'),record.get('negative_marker'))
    marker=record['marker'];sign=record['target_sign'];nodes=layout(record['tail'])
    return tuple((marker,i) if sign==1 else (i,marker) for i,node in enumerate(nodes)
                 if node[0]==0 and node[1]%2==(1 if sign==1 else 0))

def sensitivity(l,u,node,j):
    d,k=node
    if d==0:return (F(int(j==k)),)*2
    if d==5:return F(1,6),F(1,6)
    require(1<=d<=4 and 0<=k<6-d,'invalid derivative marker')
    a=bounds(l,u,node);dist=differences(a,l,u)
    denominator=(factorial(6)//factorial(6-d),)*2
    for ordinal in range(6-d):
        if ordinal==k:continue
        b=bounds(l,u,(d,ordinal));denominator=mul(denominator,(a[0]-b[1],a[1]-b[0]))
    expected=(-1)**(5-d-k)
    if denominator[0]<=0<=denominator[1] or (expected==1 and denominator[1]<0) or (expected==-1 and denominator[0]>0):return F(0),F(1)
    numerator=(0,0)
    for subset in combinations([i for i in range(6) if i!=j],5-d):
        value=(1,1)
        for i in subset:value=mul(value,dist[i])
        numerator=add(numerator,value)
    numerator=times(numerator,factorial(d))
    endpoints=[F(x,y) for x in numerator for y in denominator]
    a,b=max(F(0),min(endpoints)),min(F(1),max(endpoints))
    return (a,b) if a<=b else (F(0),F(1))

def sensitive_bound(record,box,p,n):
    nodes=layout(record['tail'])
    if nodes[p][0]==0:bp,ap,sign=p,n,-1
    else:bp,ap,sign=n,p,1
    ai=nodes[ap];k=nodes[bp][1];N=record['grid'];lo,hi=box;l=(0,*lo,N);u=(0,*hi,N)
    da=differences(bounds(l,u,ai),l,u);db=differences((l[k],u[k]),l,u)
    indices=[i for i in range(6) if i!=k]
    c=tuple(x+y for x,y in zip(l,u));ca=differences(bounds(c,c,ai),c,c);cb=differences((c[k],c[k]),c,c)
    total=times(integrate([ca[i] for i in indices],[cb[i] for i in indices],1),sign)[1]
    if total>0:return total
    A=B=(0,0);partial={}
    for j in indices:
        rest=[i for i in indices if i!=j];xa=[da[i] for i in rest];xb=[db[i] for i in rest]
        partial[j]=integrate(xa,xb,1);A=add(A,integrate(xa,xb,2));B=add(B,integrate(xa,xb,1,1))
    for j in range(1,5):
        aj=sensitivity(l,u,ai,j);bj=(1,1) if k==j else (0,0)
        gradient=add(times(partial.get(j,(0,0)),-1),add(mul(A,aj),mul(B,bj)))
        total+=16*(u[j]-l[j])*max(map(abs,gradient))
    return total

def bound(record,box,kind=SENSITIVE,p=None,n=None):
    require(kind in KINDS,'unknown universal leaf kind')
    p=record['positive_marker'] if p is None else p;n=record['negative_marker'] if n is None else n
    validate_pattern_pair(record,record.get('positive_marker'),record.get('negative_marker'))
    validate_pattern_pair(record,p,n)
    N=record['grid'];require(type(N) is int and N>0,'grid must be a positive plain integer')
    if kind==SENSITIVE:return sensitive_bound(record,box,p,n)
    return general_bound(dict(record,positive_marker=p,negative_marker=n),box,kind==CENTERED)

def legacy_verifier(kinds):
    from stage23_method_independent import KINDS as COMBINED
    from stage22_mean_independent import KINDS as MEAN
    from stage22_method_independent import KIND as REFLECTED
    from stage20_method_independent import KIND as IMPLICIT
    from stage21_general_independent import KINDS as GENERAL
    if kinds&COMBINED:
        require(not(kinds&(MEAN|GENERAL|{REFLECTED})),'incompatible combined legacy leaves')
        from stage23_method_independent import verify
        return 'combined_critical',verify
    if IMPLICIT in kinds:
        require(not(kinds&(MEAN|GENERAL|{REFLECTED})),'incompatible implicit legacy leaves')
        from stage20_method_independent import verify
        return 'implicit_sensitivity',verify
    if kinds&MEAN:
        from stage22_mean_independent import verify
        return 'mean_marker',verify
    if REFLECTED in kinds:
        from stage22_method_independent import verify
        return 'reflected_sensitivity',verify
    from stage21_general_independent import verify
    return 'general_critical',verify

def verify(record,require_complete=False):
    from collections import Counter
    from copy import deepcopy
    import json
    from stage19_code_strict_verify import validate_contract
    from stage23_method_independent import KINDS as COMBINED,validate_pair as validate_combined
    from stage22_mean_independent import KINDS as MEAN,validate_pair as validate_mean
    from stage22_method_independent import KIND as REFLECTED,validate_pair as validate_reflected
    from stage20_method_independent import KIND as IMPLICIT
    from stage21_general_independent import KINDS as GENERAL,PATTERN_KINDS
    require(__debug__,'exact verification requires assertions enabled')
    require(type(record) is dict,'record must be dictionary');pairs(record)
    schema=deepcopy(record);pending=[schema.get('tree')];inherited_kinds=set()
    while pending:
        node=pending.pop();require(type(node) is dict,'tree node must be dictionary');kind=node.get('kind')
        if kind not in KINDS and kind is not None:inherited_kinds.add(kind)
        if kind in KINDS|COMBINED|MEAN|GENERAL|{REFLECTED,IMPLICIT}:
            if kind in KINDS|COMBINED|MEAN|PATTERN_KINDS|{REFLECTED}:
                require(set(node)=={'kind','positive_marker','negative_marker'},'malformed explicit-pair leaf')
                validator=validate_combined if kind in COMBINED else validate_mean if kind in MEAN else validate_reflected if kind==REFLECTED else validate_pattern_pair
                validator(record,node['positive_marker'],node['negative_marker'])
            else:require(set(node)=={'kind'},'malformed legacy leaf')
            node.clear();node['kind']='bridge_direct'
        elif 'kind' not in node:
            require(set(node)=={'axis','left','right'},'malformed split node');pending.extend((node['left'],node['right']))
    schema.pop('statistics',None);validate_contract(schema,require_complete)
    legacy_name,old_verify=legacy_verifier(inherited_kinds)
    reduced=deepcopy(record);special=[];actual_open=[];mapped_open=[];counts=Counter();nodes=0
    def walk(node,lo,hi,depth):
        nonlocal nodes
        nodes+=1;lo=tuple(max(lo[:j+1]) for j in range(4));hi=tuple(min(hi[j:]) for j in range(4))
        if 'kind' in node:
            kind=node['kind'];counts[kind]+=1
            if kind in KINDS:
                special.append(((lo,hi),kind,node['positive_marker'],node['negative_marker']));node.clear();node['kind']='open'
            if kind=='open' or kind in KINDS:
                row={'box':(lo,hi),'depth':depth,'reason':{'kind':'open'}};mapped_open.append(row)
                if kind=='open':actual_open.append(row)
            return
        j=node['axis'];mid=(lo[j]+hi[j])//2;left=list(hi);left[j]=mid;right=list(lo);right[j]=mid
        walk(node['left'],lo,tuple(left),depth+1);walk(node['right'],tuple(right),hi,depth+1)
    N=record['grid'];walk(reduced['tree'],(0,)*4,(N,)*4,0)
    mapped_counts=Counter(counts)
    for kind in KINDS:mapped_counts['open']+=mapped_counts.pop(kind,0)
    reduced.update(remaining_boxes=mapped_open,complete=not mapped_open,statistics=dict(mapped_counts,nodes=nodes))
    old_verify(reduced,require_complete=False)
    for box,kind,p,n in special:require(bound(record,box,kind,p,n)<=0,'universal upper bound remains positive')
    freeze=lambda rows:sorted((tuple(r['box'][0]),tuple(r['box'][1]),r['depth'],json.dumps(r['reason'],sort_keys=True)) for r in rows)
    require(freeze(actual_open)==freeze(record['remaining_boxes']),'remaining boxes mismatch')
    require(record['complete']==(not actual_open),'complete flag mismatch')
    require(not require_complete or record['complete'],'complete certificate required')
    if 'statistics' in record:
        stats=record['statistics'];require(type(stats) is dict,'statistics must be dictionary')
        require(type(stats.get('nodes')) is int and stats['nodes']==nodes,'node count mismatch')
        for kind,value in counts.items():require(type(stats.get(kind,0)) is int and stats.get(kind,0)==value,'leaf count mismatch')
        for kind,value in stats.items():require(type(value) is int and (kind=='nodes' or value==counts.get(kind,0)),'invalid statistics field/count')
    return {'counts':dict(counts),'nodes':nodes,'open':len(actual_open),'complete':record['complete'],'strict_contract':True,
            'general_sensitivity_leaves':counts[SENSITIVE],'universal_leaves':len(special),'legacy_verifier':legacy_name}

def verify_file(path,require_complete=False):
    import json,hashlib
    from pathlib import Path
    from stage19_code_strict_verify import _unique_object
    path=Path(path);raw=path.read_bytes();r=json.loads(raw,object_pairs_hook=_unique_object)
    return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(r,require_complete)}
