"""Strict refined-grid ordinary replay with two frozen derivative-order bounds.

No search implementation is imported. Degree-one root-marker differences use
frozen independent Taylor-shift enclosures and independent endpoint Jacobians.
The original Stage24 checker validates all inherited ordinary leaves and tree geometry.
"""
from collections import Counter
from copy import deepcopy
from pathlib import Path
import hashlib,json
from stage19_code_strict_verify import require,_unique_object
import stage27_pair_independent as joint
import stage24_method_independent as inherited
from rolle7.words import validate_word

CENTERED='derivative_order_centered'
OSCILLATION='derivative_order_oscillation'
KINDS={CENTERED,OSCILLATION}
GRID=2**24
MAXDEPTH=96
from stage34_oscillation_independent import bound as frozen_oscillation_bound

def validate_adjacent(record,left_marker,right_marker):
    require(type(record) is dict,'record must be dictionary')
    require(record.get('condition_kind')!='joint_noncritical','ordinary order wrapper cannot validate joint covers')
    tail=record.get('tail');require(type(tail) is str,'tail must be string')
    try:validate_word(tail,6)
    except (ValueError,TypeError) as error:raise ValueError('invalid degree-six Rolle tail') from error
    sign=record.get('mean_sign');require(type(sign) is int and sign in (-1,1),'mean sign must be plain +/-1')
    require((tail,sign)<=(tail[::-1],-sign),'signed-tail orientation is not canonical')
    inherited.pairs(record)
    nodes=joint.layout(tail)
    require(type(left_marker) is int and type(right_marker) is int,'order positions must be plain integers')
    require(0<=left_marker<20 and right_marker==left_marker+1,'order leaf must bind consecutive original-tail positions')
    return nodes[left_marker],nodes[right_marker]

def root_box(record,box):
    N=record.get('grid');require(type(N) is int and N>0,'grid must be positive plain integer')
    require(type(box) in (tuple,list) and len(box)==2,'invalid box')
    require(all(type(c) in (tuple,list) and len(c)==4 for c in box),'invalid corners')
    require(all(type(x) is int and 0<=x<=N for c in box for x in c),'invalid coordinate')
    lo,hi=map(tuple,box)
    require(all(x<=y for x,y in zip(lo,hi)),'inverted coordinate interval')
    require(all(x<=y for c in (lo,hi) for x,y in zip(c,c[1:])),'corners must be order-contracted')
    return (0,*lo,N),(0,*hi,N)

def centered_bound(record,box,left_marker,right_marker):
    require(__debug__,'exact order bound requires Python without -O/-OO')
    A,B=validate_adjacent(record,left_marker,right_marker)
    l,u=root_box(record,box);c=tuple(a+b for a,b in zip(l,u))
    # This encloses 2*(B(midpoint)-A(midpoint)); no tail-order clipping.
    ai=joint.marker_interval(c,c,A);bi=joint.marker_interval(c,c,B)
    score=bi[1]-ai[0]
    for j in range(1,5):
        da=joint.root_jacobian(l,u,A,j);db=joint.root_jacobian(l,u,B,j)
        derivative=(db[0]-da[1],db[1]-da[0])
        score+=(u[j]-l[j])*max(abs(derivative[0]),abs(derivative[1]))
    return score

def bound(record,box,kind,left_marker,right_marker):
    require(kind in KINDS,'unknown derivative-order kind')
    return centered_bound(record,box,left_marker,right_marker) if kind==CENTERED else frozen_oscillation_bound(record,box,left_marker,right_marker,'order')


from fractions import Fraction
from functools import lru_cache
from math import prod
from rolle7.primitive import constraints
from verify_stage15_independent import upper,partial,enclosure
from verify_stage18_tree import bound as bridge_bound,SPECIAL as BRIDGE_KINDS
from verify_stage17_heights import height_upper
from stage20_method_independent import bound as critical_sensitive_bound,KIND as CRITICAL_SENSITIVE

@lru_cache(maxsize=16)
def polynomial_model(tail,sign):
    ps=tuple(constraints(tail,sign))
    return ps,tuple(tuple(partial(q,j) for j in range(4)) for q in ps)

def leaf_valid(record,box,node):
    """Recheck one recorded reason on this actual box; unknown kinds fail closed.

    Returns False only for a mathematically nonclosing bound. Malformed leaf
    schemas raise, so data corruption cannot be hidden as an ordinary reopen.
    The complete-tree checker below remains a separate required acceptance.
    """
    require(__debug__,'leaf replay requires Python without -O/-OO')
    require(type(node) is dict and type(node.get('kind')) is str,'leaf dictionary required')
    N=record['grid'];lo,hi=map(tuple,box);l=(0,*lo,N);u=(0,*hi,N);kind=node['kind']
    impossible=any(a>b for a,b in zip(l,u)) or any(l[j]>=u[j+1] for j in range(5))
    if kind=='order_domain':
        require(set(node)=={'kind'},'malformed domain leaf');return impossible
    require(not impossible,'non-domain inherited leaf on empty domain')
    root_box(record,box)
    if kind=='open':require(set(node)=={'kind'},'malformed open leaf');return False
    if kind in KINDS:
        require(set(node)=={'kind','left_marker','right_marker'},'malformed order leaf')
        return bound(record,box,kind,node['left_marker'],node['right_marker'])<=0
    if kind in inherited.KINDS:
        require(set(node)=={'kind','positive_marker','negative_marker'},'malformed universal leaf')
        return inherited.bound(record,box,kind,node['positive_marker'],node['negative_marker'])<=0
    if kind==CRITICAL_SENSITIVE:
        require(set(node)=={'kind'},'malformed critical sensitivity leaf')
        return critical_sensitive_bound(record,box)<=0
    if kind in BRIDGE_KINDS:
        require(set(node)=={'kind'},'malformed bridge leaf')
        score=height_upper(record,box,kind.endswith('centered')) if kind.startswith('height_') else bridge_bound(record,box,kind)
        return score<=0
    if kind=='derivative_order':
        require(set(node)=={'kind','edge'},'malformed derivative leaf')
        i=node['edge'];require(type(i) is int and 0<=i<20,'invalid derivative edge')
        markers=joint.layout(record['tail']);a,b=markers[i:i+2]
        return enclosure(l,*a)[0]>=enclosure(u,*b)[1]
    if kind in ('polynomial','centered_polynomial'):
        require(set(node)=={'kind','index'},'malformed polynomial leaf')
        i=node['index'];ps,ds=polynomial_model(record['tail'],record['mean_sign'])
        require(type(i) is int and 0<=i<len(ps),'invalid polynomial index')
        gaps=[(max(0,l[j+1]-u[j]),u[j+1]-l[j]) for j in range(5)]
        if kind=='polynomial':return upper(ps[i],gaps)<=0
        center=[Fraction(a+b,2) for a,b in zip(l,u)];gc=[b-a for a,b in zip(center,center[1:])]
        score=sum(c*prod(x**e for x,e in zip(gc,powers)) for powers,c in ps[i].items())
        for j,gradient in enumerate(ds[i]):score+=Fraction(hi[j]-lo[j],2)*max(upper(gradient,gaps),upper({m:-c for m,c in gradient.items()},gaps))
        return score<=0
    raise ValueError('Unsupported refined-grid inherited leaf: '+kind)


def verify(record,require_complete=False):
    require(__debug__,'exact replay requires Python without -O/-OO')
    require(type(require_complete) is bool,'require_complete must be bool')
    validate_adjacent(record,0,1)
    require(type(record.get('epsilon')) is int and record['epsilon']==0,'epsilon must be zero plain integer')
    require(type(record.get('maxdepth')) is int and record['maxdepth']==MAXDEPTH,'maxdepth must be96')
    require(type(record.get('grid')) is int and record['grid']==GRID,'invalid refined ordinary grid')
    require(type(record.get('complete')) is bool,'complete must be bool')
    reduced=deepcopy(record);stack=[reduced.get('tree')]
    while stack:
        node=stack.pop();require(type(node) is dict,'tree node must be dictionary')
        if 'kind' not in node:
            require(set(node)=={'axis','left','right'},'malformed split');stack.extend((node['left'],node['right']));continue
        require(type(node['kind']) is str,'leaf kind must be string')
        if node['kind'] in KINDS:
            require(set(node)=={'kind','left_marker','right_marker'},'malformed order leaf')
            validate_adjacent(record,node['left_marker'],node['right_marker'])
            node.clear();node['kind']='open'
    N=record['grid'];counts=Counter();nodes=0;special=[];actual_open=[];mapped_open=[]
    def walk(node,lo,hi,depth):
        nonlocal nodes
        nodes+=1;require(depth<=MAXDEPTH,'tree exceeds maximum depth')
        lo=tuple(max(lo[:j+1]) for j in range(4));hi=tuple(min(hi[j:]) for j in range(4))
        if 'kind' in node:
            kind=node['kind'];counts[kind]+=1
            if kind in KINDS:special.append(((lo,hi),kind,node['left_marker'],node['right_marker']))
            if kind=='open' or kind in KINDS:
                row={'box':(lo,hi),'depth':depth,'reason':{'kind':'open'}};mapped_open.append(row)
                if kind=='open':actual_open.append(row)
            return
        j=node.get('axis');require(type(j) is int and 0<=j<4,'invalid split axis');mid=(lo[j]+hi[j])//2
        require(lo[j]<mid<hi[j],'degenerate split');left=list(hi);left[j]=mid;right=list(lo);right[j]=mid
        walk(node['left'],lo,tuple(left),depth+1);walk(node['right'],tuple(right),hi,depth+1)
    walk(record['tree'],(0,)*4,(N,)*4,0)
    mapped_counts=Counter(counts);mapped_counts['open']+=sum(mapped_counts.pop(k,0) for k in KINDS)
    reduced.update(remaining_boxes=mapped_open,complete=not mapped_open,statistics=dict(mapped_counts,nodes=nodes))
    previous=inherited.verify(reduced,False)
    for box,kind,a,b in special:require(bound(record,box,kind,a,b)<=0,'derivative order upper bound remains positive')
    require(type(record.get('remaining_boxes')) is list,'remaining boxes must be list')
    for row in record['remaining_boxes']:
        require(type(row) is dict and set(row)=={'box','depth','reason'},'malformed remaining box')
        require(type(row['depth']) is int and row['depth']>=0,'invalid remaining depth')
        require(type(row['reason']) is dict and row['reason']=={'kind':'open'},'invalid remaining reason')
        root_box(record,row['box'])
    frozen=lambda rows:sorted((tuple(r['box'][0]),tuple(r['box'][1]),r['depth'],json.dumps(r['reason'],sort_keys=True)) for r in rows)
    require(frozen(actual_open)==frozen(record['remaining_boxes']),'remaining boxes mismatch')
    require(record['complete']==(not actual_open),'complete flag mismatch')
    require(not require_complete or record['complete'],'complete cover required')
    stats=record.get('statistics');require(type(stats) is dict,'statistics required')
    require(type(stats.get('nodes')) is int and stats['nodes']==nodes,'node count mismatch')
    for kind,value in counts.items():require(type(stats.get(kind,0)) is int and stats.get(kind,0)==value,'leaf count mismatch')
    for kind,value in stats.items():require(type(value) is int and (kind=='nodes' or value==counts.get(kind,0)),'invalid statistics')
    return {'counts':dict(counts),'nodes':nodes,'open':len(actual_open),'complete':record['complete'],'strict_contract':True,'order_leaves':len(special),'centered_order_leaves':counts[CENTERED],'oscillation_leaves':counts[OSCILLATION],'general_sensitivity_leaves':previous['general_sensitivity_leaves'],'universal_leaves':previous['universal_leaves'],'legacy_verifier':'general_sensitivity'}

def verify_file(path,require_complete=False):
    path=Path(path);raw=path.read_bytes();record=json.loads(raw,object_pairs_hook=_unique_object)
    return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(record,require_complete)}
