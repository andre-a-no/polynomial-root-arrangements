"""Independent exact replay for general critical-endpoint factor bounds.

Root enclosures use independent Taylor shift isolation. Integration uses the
independent recursive coefficient formula, not the search DP implementation.
The search bound module is never imported by this checker.
"""
from verify_stage15_independent import enclosure
from verify_stage18_tree import integrate

DIRECT='general_critical_direct'
CENTERED='general_critical_centered'
PATTERN_DIRECT='general_pattern_direct'
PATTERN_CENTERED='general_pattern_centered'
PATTERN_KINDS={PATTERN_DIRECT,PATTERN_CENTERED}
KINDS={DIRECT,CENTERED}|PATTERN_KINDS

def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
    values=[x*y for x in a for y in b]
    return min(values),max(values)
def times(a,c):return (a[0]*c,a[1]*c) if c>=0 else (a[1]*c,a[0]*c)
def layout(tail):
    used=[0]*6;nodes=[]
    for symbol in tail:
        d=int(symbol);nodes.append((d,used[d]));used[d]+=1
    assert used==[6,5,4,3,2,1]
    return nodes
def bounds(l,u,node):return enclosure(l,*node)[0],enclosure(u,*node)[1]
def distances(marker,l,u):return [(marker[0]-r,marker[1]-q) for q,r in zip(l,u)]
def jac(node,j):
    if node[0]==0:return (6,6) if node[1]==j else (0,0)
    return (1,1) if node[0]==5 else (0,6)

def bound(record,box,centered=False):
    nodes=layout(record['tail']);p,n=record['positive_marker'],record['negative_marker']
    if nodes[p][0]==0:bp,ap,sign=p,n,-1
    elif nodes[n][0]==0:bp,ap,sign=n,p,1
    else:raise ValueError('general factor needs a critical endpoint')
    ai,bi=nodes[ap],nodes[bp];k=bi[1]
    lo,hi=box;N=record['grid'];l=(0,*lo,N);u=(0,*hi,N)
    a=bounds(l,u,ai);b=(l[k],u[k]);da=distances(a,l,u);db=distances(b,l,u)
    indices=[i for i in range(6) if i!=k]
    if not centered:
        rootpos={node[1]:pos for pos,node in enumerate(nodes) if node[0]==0}
        for values,pos in ((da,ap),(db,bp)):
            for i,(x,y) in enumerate(values):
                if pos==rootpos[i]:x=y=0
                elif pos<rootpos[i]:y=min(y,0)
                else:x=max(x,0)
                if x>y:return -1
                values[i]=x,y
        return times(integrate([da[i] for i in indices],[db[i] for i in indices],1),sign)[1]
    c=tuple(x+y for x,y in zip(l,u));ca=distances(bounds(c,c,ai),c,c);cb=distances((c[k],c[k]),c,c)
    total=6*times(integrate([ca[i] for i in indices],[cb[i] for i in indices],1),sign)[1]
    if total>0:return total
    A=B=(0,0);partial={}
    for j in indices:
        others=[i for i in indices if i!=j]
        xa=[da[i] for i in others];xb=[db[i] for i in others]
        partial[j]=integrate(xa,xb,1)
        A=add(A,integrate(xa,xb,2));B=add(B,integrate(xa,xb,1,1))
    for j in range(1,5):
        gradient=add(times(partial.get(j,(0,0)),-6),add(mul(A,jac(ai,j)),mul(B,jac(bi,j))))
        total+=16*(u[j]-l[j])*max(map(abs,gradient))
    return total

def validate_pattern_pair(record,p,n):
    from stage19_code_strict_verify import require
    require(type(p) is int and type(n) is int and 0<=p<21 and 0<=n<21 and p!=n,'malformed pattern marker pair')
    marker=record.get('marker');sign=record.get('target_sign')
    require(type(marker) is int and 0<=marker<21,'pattern marker must be a plain integer in 0..20')
    require(type(sign) is int and sign in (-1,1),'pattern target sign must be plain +/-1')
    nodes=layout(record['tail'])
    require(nodes[marker][0]>0,'pattern marker must be a higher derivative root')
    if sign==1:
        require(p==marker and nodes[n][0]==0 and nodes[n][1]%2==1,'positive pattern requires a critical minimum as negative marker')
    else:
        require(n==marker and nodes[p][0]==0 and nodes[p][1]%2==0,'negative pattern requires a critical maximum as positive marker')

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
        if node.get('kind') in KINDS:
            if node['kind'] in PATTERN_KINDS:
                require(set(node)=={'kind','positive_marker','negative_marker'},'unexpected pattern-factor leaf fields')
                validate_pattern_pair(record,node['positive_marker'],node['negative_marker'])
                validate_pattern_pair(record,record.get('positive_marker'),record.get('negative_marker'))
            else:require(set(node)=={'kind'},'unexpected general-factor leaf fields')
            node.clear();node['kind']='bridge_direct'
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
            if kind in KINDS:
                pair=(node['positive_marker'],node['negative_marker']) if kind in PATTERN_KINDS else None
                special.append(((lo,hi),kind,pair));node.clear();node['kind']='open'
            if kind=='open' or kind in KINDS:
                row={'box':(lo,hi),'depth':depth,'reason':{'kind':'open'}}
                mapped_open.append(row)
                if kind=='open':actual_open.append(row)
            return
        j=node['axis'];mid=(lo[j]+hi[j])//2
        left=list(hi);left[j]=mid;right=list(lo);right[j]=mid
        walk(node['left'],lo,tuple(left),depth+1);walk(node['right'],tuple(right),hi,depth+1)
    N=record['grid'];walk(reduced['tree'],(0,)*4,(N,)*4,0)
    mapped_counts=Counter(counts)
    for kind in KINDS:mapped_counts['open']+=mapped_counts.pop(kind,0)
    reduced.update(remaining_boxes=mapped_open,complete=not mapped_open,statistics=dict(mapped_counts,nodes=nodes))
    old_verify(reduced,require_complete=False)
    for box,kind,pair in special:
        model=record if pair is None else dict(record,positive_marker=pair[0],negative_marker=pair[1])
        require(bound(model,box,kind in {CENTERED,PATTERN_CENTERED})<=0,'general-factor upper bound remains positive')
    freeze=lambda rows:sorted((tuple(r['box'][0]),tuple(r['box'][1]),r['depth'],json.dumps(r['reason'],sort_keys=True)) for r in rows)
    require(freeze(actual_open)==freeze(record['remaining_boxes']),'remaining boxes mismatch')
    require(record['complete']==(not actual_open),'complete flag mismatch')
    require(not require_complete or record['complete'],'complete certificate required')
    if 'statistics' in record:
        stats=record['statistics'];require(type(stats) is dict,'statistics must be dictionary')
        require(type(stats.get('nodes')) is int and stats['nodes']==nodes,'node count mismatch')
        for kind,value in counts.items():require(type(stats.get(kind,0)) is int and stats.get(kind,0)==value,'leaf count mismatch')
        for kind,value in stats.items():
            require(type(value) is int,'statistics values must be plain integers')
            require(kind=='nodes' or value==counts.get(kind,0),'unexpected statistics field/count')
    return {'counts':dict(counts),'nodes':nodes,'open':len(actual_open),'complete':record['complete'],'strict_contract':True,'general_factor_leaves':len(special)}

def verify_file(path,require_complete=False):
    import json,hashlib
    from pathlib import Path
    from stage19_code_strict_verify import _unique_object
    path=Path(path);raw=path.read_bytes();rec=json.loads(raw,object_pairs_hook=_unique_object)
    return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(rec,require_complete)}
