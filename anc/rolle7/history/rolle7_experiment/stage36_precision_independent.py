"""Strict fixed-geometry, Q=256 derivative-order certificate replay.

New bounds use independent Taylor-shift marker enclosures and endpoint root
Jacobians. No search code is imported; legacy trees retain their actual grids.
"""
from collections import Counter
from copy import deepcopy
from pathlib import Path
import hashlib,json
from stage19_code_strict_verify import require,_unique_object
import stage27_pair_independent as exact
import stage33_order_independent as ordinary_bounds
import stage34_order_independent as coarse_legacy
import stage35_grid_independent as fine_legacy

Q=256
OSCILLATION='derivative_order_precise_oscillation'
CENTERED='derivative_order_precise_centered'
KINDS={OSCILLATION,CENTERED}
TAG='general_order_precise'

def profile(record):
    require(type(record) is dict,'record must be dictionary')
    require(record.get('condition_kind')!='joint_noncritical','ordinary precision verifier rejects joint covers')
    require(type(record.get('grid')) is int and type(record.get('maxdepth')) is int,'grid/depth must be plain integers')
    regime=(record['grid'],record['maxdepth'])
    require(regime in ((2**22,88),(2**24,96)),'unsupported ordinary grid/depth profile')
    return coarse_legacy if regime==(2**22,88) else fine_legacy

def validate_adjacent(record,left_marker,right_marker):
    return ordinary_bounds.validate_adjacent(record,left_marker,right_marker)

def root_box(record,box):
    return ordinary_bounds.root_box(record,box)

def arithmetic_bound(record,box,kind,left_marker,right_marker,scale):
    """Positive-integer scaling formula, also exposed for Q=1 reference tests.

    This is a bound helper, not certificate acceptance. verify/bound insist on
    the declared actual profile and precision_scale exactly256.
    """
    require(__debug__,'exact bound requires Python without -O/-OO')
    require(kind in KINDS,'unknown precise order leaf')
    require(type(scale) is int and scale>0,'scale must be a positive plain integer')
    A,B=validate_adjacent(record,left_marker,right_marker)
    l,u=root_box(record,box)
    sl=tuple(scale*x for x in l);su=tuple(scale*x for x in u)
    c=tuple(a+b for a,b in zip(sl,su))
    ai=exact.marker_interval(c,c,A);bi=exact.marker_interval(c,c,B)
    score=bi[1]-ai[0]
    widths=tuple(high-low for low,high in zip(sl,su))
    if kind==OSCILLATION:
        return score+max(widths[i]+widths[j] for i in range(6) for j in range(i+1,6))
    for j in range(1,5):
        da=exact.root_jacobian(sl,su,A,j);db=exact.root_jacobian(sl,su,B,j)
        interval=(db[0]-da[1],db[1]-da[0])
        score+=widths[j]*max(abs(interval[0]),abs(interval[1]))
    return score

def bound(record,box,kind,left_marker,right_marker,precision_scale=Q):
    profile(record)
    require(type(precision_scale) is int and precision_scale==Q,'precision_scale must be plain integer256')
    return arithmetic_bound(record,box,kind,left_marker,right_marker,precision_scale)

def verify(record,require_complete=False):
    require(__debug__,'exact replay requires Python without -O/-OO')
    require(type(require_complete) is bool,'require_complete must be bool')
    legacy=profile(record);validate_adjacent(record,0,1)
    require(type(record.get('epsilon')) is int and record['epsilon']==0,'epsilon must be zero plain integer')
    require(type(record.get('complete')) is bool,'complete must be bool')
    reduced=deepcopy(record);stack=[reduced.get('tree')]
    while stack:
        node=stack.pop();require(type(node) is dict,'tree node must be dictionary')
        if 'kind' not in node:
            require(set(node)=={'axis','left','right'},'malformed split');stack.extend((node['left'],node['right']));continue
        require(type(node['kind']) is str,'leaf kind must be string')
        if node['kind'] in KINDS:
            require(set(node)=={'kind','left_marker','right_marker','precision_scale'},'malformed precise leaf')
            require(type(node['precision_scale']) is int and node['precision_scale']==Q,'invalid precision_scale')
            validate_adjacent(record,node['left_marker'],node['right_marker'])
            node.clear();node['kind']='open'
    N=record['grid'];counts=Counter();nodes=0;special=[];actual_open=[];mapped_open=[]
    def walk(node,lo,hi,depth):
        nonlocal nodes
        nodes+=1;require(depth<=record['maxdepth'],'tree exceeds profile maximum depth')
        lo=tuple(max(lo[:j+1]) for j in range(4));hi=tuple(min(hi[j:]) for j in range(4))
        if 'kind' in node:
            kind=node['kind'];counts[kind]+=1
            if kind in KINDS:special.append(((lo,hi),kind,node['left_marker'],node['right_marker'],node['precision_scale']))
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
    previous=legacy.verify(reduced,False)
    for box,kind,a,b,scale in special:require(bound(record,box,kind,a,b,scale)<=0,'precise order upper bound remains positive')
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
    return {**previous,'counts':dict(counts),'nodes':nodes,'open':len(actual_open),'complete':record['complete'],'strict_contract':True,'precise_leaves':len(special),'precise_oscillation_leaves':counts[OSCILLATION],'precise_centered_leaves':counts[CENTERED],'precision_scale':Q,'legacy_verifier':'general_order_oscillation' if N==2**22 else 'general_order_refined_grid'}

def verify_file(path,require_complete=False):
    path=Path(path);raw=path.read_bytes();record=json.loads(raw,object_pairs_hook=_unique_object)
    return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(record,require_complete)}
