"""Independent strict replay of Stage27 joint noncritical sign covers.

The search implementation is not imported. Beta coefficients are expanded
recursively and endpoint Jacobians are reconstructed by elementary subset
products. Exact Taylor-shift root enclosures and old coarse necessary
polynomials are inherited, documented low-level dependencies.
"""
from collections import Counter
from copy import deepcopy
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial
import hashlib,json
from pathlib import Path
from stage19_code_strict_verify import require,validate_contract,_unique_object
from verify_stage15_independent import enclosure
from verify_stage16_tree import verify as coarse_replay
from rolle7.words import validate_word

DIRECT='joint_pair_direct'
SENSITIVE='joint_pair_sensitive_centered'
KINDS={DIRECT,SENSITIVE}
COARSE={'open','order_domain','polynomial','centered_polynomial','derivative_order'}

def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def scale(a,c):return (c*a[0],c*a[1]) if c>=0 else (c*a[1],c*a[0])
def layout(tail):
    used=[0]*6;nodes=[]
    for ch in tail:
        d=int(ch);nodes.append((d,used[d]));used[d]+=1
    require(used==[6,5,4,3,2,1],'invalid derivative multiplicities')
    return nodes

def validate_pair(record,p=None,n=None):
    require(type(record) is dict,'record must be dictionary')
    require(record.get('condition_kind')=='joint_noncritical','wrong condition kind')
    tail=record.get('tail');require(type(tail) is str,'tail must be string')
    try:validate_word(tail,6)
    except (ValueError,TypeError) as e:raise ValueError('invalid degree-six tail') from e
    sign=record.get('mean_sign');require(type(sign) is int and sign in (-1,1),'mean sign must be plain +/-1')
    require((tail,sign)<= (tail[::-1],-sign),'signed-tail orientation is not canonical')
    rp,rn=record.get('positive_marker'),record.get('negative_marker')
    for v in (rp,rn):require(type(v) is int and 0<=v<21,'marker must be plain integer in0..20')
    require(rp!=rn,'markers must differ');nodes=layout(tail)
    require(nodes[rp][0]>0 and nodes[rn][0]>0,'both endpoints must be noncritical')
    p=rp if p is None else p;n=rn if n is None else n
    require(type(p) is int and type(n) is int and (p,n)==(rp,rn),'leaf pair differs from primary pair')
    require(record.get('pattern_id')==f'joint:{tail}:{sign:+d}:p{p:02d}:n{n:02d}','stable pair identifier mismatch')
    return nodes

def beta_integral(a,b,a_power=0,b_power=0):
    """420 times integral (1-t)^a_power t^b_power prod((1-t)a+t*b)."""
    require(len(a)==len(b),'endpoint factor length mismatch')
    m=len(a)
    @lru_cache(None)
    def coefficient(j,k):
        if not 0<=k<=j:return (0,0)
        if j==0:return (1,1)
        return add(mul(a[j-1],coefficient(j-1,k)),mul(b[j-1],coefficient(j-1,k-1)))
    answer=(0,0)
    for k in range(m+1):
        weight=F(420*factorial(m-k+a_power)*factorial(k+b_power),factorial(m+a_power+b_power+1))
        answer=add(answer,scale(coefficient(m,k),weight))
    return answer

def marker_interval(l,u,node):return enclosure(tuple(l),*node)[0],enclosure(tuple(u),*node)[1]
def offsets(a,l,u):return [(a[0]-high,a[1]-low) for low,high in zip(l,u)]

def root_jacobian(l,u,node,j):
    d,k=node
    require(type(j) is int and 0<=j<6,'invalid source-root index')
    if d==0:return (F(int(k==j)),)*2
    if d==5:return (F(1,6),)*2
    require(1<=d<=4 and 0<=k<6-d,'invalid derivative-root marker')
    a=marker_interval(l,u,node);dist=offsets(a,l,u)
    denominator=(F(factorial(6),factorial(6-d)),)*2
    for z in range(6-d):
        if z==k:continue
        other=marker_interval(l,u,(d,z));denominator=mul(denominator,(a[0]-other[1],a[1]-other[0]))
    expected=(-1)**(5-d-k)
    if denominator[0]<=0<=denominator[1] or (expected>0 and denominator[1]<0) or (expected<0 and denominator[0]>0):return F(0),F(1)
    numerator=(0,0)
    for indices in combinations([i for i in range(6) if i!=j],5-d):
        term=(1,1)
        for i in indices:term=mul(term,dist[i])
        numerator=add(numerator,term)
    numerator=scale(numerator,factorial(d))
    ratios=[x/y for x in numerator for y in denominator]
    left,right=max(F(0),min(ratios)),min(F(1),max(ratios))
    return (left,right) if left<=right else (F(0),F(1))

def bound(record,box,kind=DIRECT,p=None,n=None):
    """Nonpositive return certifies exclusion; positive may short-circuit."""
    nodes=validate_pair(record,p,n);require(kind in KINDS,'unknown joint bound kind')
    p,n=record['positive_marker'],record['negative_marker'];sign=1 if p>n else -1
    N=record.get('grid');require(type(N) is int and N>0,'grid must be positive plain integer')
    require(type(box) in (tuple,list) and len(box)==2,'invalid box')
    lo,hi=box
    require(all(type(q) in (tuple,list) and len(q)==4 for q in box),'invalid box corners')
    require(all(type(x) is int and 0<=x<=N for q in box for x in q),'invalid box coordinate')
    require(all(a<=b for a,b in zip(lo,hi)),'inverted box')
    require(all(a<=b for a,b in zip(lo,lo[1:])) and all(a<=b for a,b in zip(hi,hi[1:])),'box must be order-contracted')
    l=(0,*lo,N);u=(0,*hi,N);ai,bi=nodes[p],nodes[n]
    da=offsets(marker_interval(l,u,ai),l,u);db=offsets(marker_interval(l,u,bi),l,u)
    if kind==DIRECT:
        root_positions={node[1]:i for i,node in enumerate(nodes) if node[0]==0}
        for distances,pos in ((da,p),(db,n)):
            for i,(a,b) in enumerate(distances):
                if pos<root_positions[i]:b=min(b,0)
                else:a=max(a,0)
                if a>b:return F(-1)
                distances[i]=(a,b)
        return scale(beta_integral(tuple(da),tuple(db)),sign)[1]
    # No tail-order clipping is valid for the midpoint or the connecting path.
    c=tuple(a+b for a,b in zip(l,u))
    ca=offsets(marker_interval(c,c,ai),c,c);cb=offsets(marker_interval(c,c,bi),c,c)
    result=scale(beta_integral(tuple(ca),tuple(cb)),sign)[1]
    if result>0:return result
    A=B=(0,0);partial={}
    for j in range(6):
        a=tuple(da[i] for i in range(6) if i!=j);b=tuple(db[i] for i in range(6) if i!=j)
        partial[j]=beta_integral(a,b)
        A=add(A,beta_integral(a,b,1,0));B=add(B,beta_integral(a,b,0,1))
    for j in range(1,5):
        gradient=add(scale(partial[j],-1),add(mul(A,root_jacobian(l,u,ai,j)),mul(B,root_jacobian(l,u,bi,j))))
        result+=32*(u[j]-l[j])*max(abs(x) for x in gradient)
    return result

def validate_coverage(record):
    rows=record.get('covered_words');require(type(rows) is list and rows,'covered_words must be nonempty list')
    require(all(type(w) is str for w in rows),'covered words must be strings')
    require(rows==sorted(set(rows)),'covered words must be sorted and unique')
    wanted=(record['tail'],record['mean_sign'])
    for w in rows:
        validate_word(w,7);require(w<w[::-1],'covered word must be reflection canonical')
        def sig(v):
            tail=''.join(str(int(ch)-1) for ch in v if ch!='0')
            return tail,(-1)**v[v.index('6')+1:].count('0')
        own=sig(w);ref=sig(w[::-1]);require(min(own,ref)==wanted,'covered word has different signed tail')
        v=w if own==wanted else w[::-1]
        signs=[(-1)**v[i+1:].count('0') for i,ch in enumerate(v) if ch!='0']
        require(signs[record['positive_marker']]==1 and signs[record['negative_marker']]==-1,'covered word violates required pair signs')

def verify(record,require_complete=False):
    require(__debug__,'exact replay requires Python without -O/-OO')
    require(type(require_complete) is bool,'require_complete must be bool')
    validate_pair(record);validate_coverage(record)
    require(type(record.get('index')) is int and 1000000<=record['index']<1000012,'invalid pilot index')
    require(type(record.get('grid')) is int and record['grid']==2**22,'joint pilot requires exact grid2**22')
    require(type(record.get('maxdepth')) is int and record['maxdepth']==88,'joint pilot requires maxdepth88')
    schema=deepcopy(record);stack=[schema.get('tree')]
    while stack:
        node=stack.pop();require(type(node) is dict,'tree node must be dictionary')
        if 'kind' not in node:
            require(set(node)=={'axis','left','right'},'malformed split node');stack.extend((node['left'],node['right']));continue
        kind=node['kind'];require(type(kind) is str,'leaf kind must be string')
        if kind in KINDS:
            require(set(node)=={'kind','positive_marker','negative_marker'},'malformed joint leaf')
            validate_pair(record,node['positive_marker'],node['negative_marker']);node.clear();node['kind']='open'
        else:require(kind in COARSE,'unsupported legacy or unknown joint leaf')
    # The ordinary schema checks all split axes, epsilon, exact types, and rows.
    schema.pop('statistics',None)
    # Build remapped leaves and exact geometry independently from saved boxes.
    counts=Counter();nodes_count=0;actual_open=[];mapped_open=[];special=[]
    def walk(node,lower,upper,depth):
        nonlocal nodes_count
        nodes_count+=1;require(depth<=88,'tree exceeds maxdepth')
        lower=tuple(max(lower[:j+1]) for j in range(4));upper=tuple(min(upper[j:]) for j in range(4))
        if 'kind' in node:
            kind=node['kind'];counts[kind]+=1
            if kind in KINDS:special.append(((lower,upper),kind,node['positive_marker'],node['negative_marker']))
            if kind=='open' or kind in KINDS:
                row={'box':(lower,upper),'depth':depth,'reason':{'kind':'open'}};mapped_open.append(row)
                if kind=='open':actual_open.append(row)
            return
        j=node.get('axis');require(type(j) is int and 0<=j<4,'invalid split axis')
        middle=(lower[j]+upper[j])//2;require(lower[j]<middle<upper[j],'degenerate split')
        left=list(upper);left[j]=middle;right=list(lower);right[j]=middle
        walk(node['left'],lower,tuple(left),depth+1);walk(node['right'],tuple(right),upper,depth+1)
    walk(record['tree'],(0,)*4,(record['grid'],)*4,0)
    original_schema=deepcopy(record)
    # Replace special leaves by benign bridge leaves solely for contract typing.
    stack=[original_schema['tree']]
    while stack:
        node=stack.pop()
        if node.get('kind') in KINDS:node.clear();node['kind']='bridge_direct'
        elif 'kind' not in node:stack.extend((node['left'],node['right']))
    original_schema.pop('statistics',None);validate_contract(original_schema,require_complete)
    schema.update(remaining_boxes=mapped_open,complete=not mapped_open)
    validate_contract(schema,False)
    coarse_replay(schema)
    for box,kind,p,n in special:require(bound(record,box,kind,p,n)<=0,'joint upper bound remains positive')
    freeze=lambda rows:sorted((tuple(r['box'][0]),tuple(r['box'][1]),r['depth'],json.dumps(r['reason'],sort_keys=True)) for r in rows)
    require(freeze(actual_open)==freeze(record['remaining_boxes']),'remaining boxes mismatch')
    require(record['complete']==(not actual_open),'complete flag mismatch')
    require(not require_complete or record['complete'],'complete certificate required')
    stats=record.get('statistics');require(type(stats) is dict,'statistics required')
    require(type(stats.get('nodes')) is int and stats['nodes']==nodes_count,'node count mismatch')
    for kind,v in counts.items():require(type(stats.get(kind,0)) is int and stats.get(kind,0)==v,'leaf count mismatch')
    for kind,v in stats.items():require(type(v) is int and (kind=='nodes' or v==counts.get(kind,0)),'invalid statistics field/count')
    return {'counts':dict(counts),'nodes':nodes_count,'open':len(actual_open),'complete':record['complete'],'strict_contract':True,'joint_leaves':len(special)}

def verify_file(path,require_complete=False):
    path=Path(path);raw=path.read_bytes();record=json.loads(raw,object_pairs_hook=_unique_object)
    return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(record,require_complete)}
