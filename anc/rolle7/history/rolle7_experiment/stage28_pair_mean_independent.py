"""Strict mean-sign strengthening of existing joint and component covers.

Existing leaves retain their frozen component checker. Each new leaf is bound
to the unique additional comparison forced by the signed-tail mean marker.
The search implementation is never imported.
"""
from collections import Counter
from copy import deepcopy
import hashlib,json
from pathlib import Path
import stage27_pair_independent as joint
import stage27_pair_component_independent as component
from stage19_code_strict_verify import require,_unique_object
DIRECT='joint_mean_direct'
SENSITIVE='joint_mean_sensitive_centered'
KINDS={DIRECT,SENSITIVE}
TRANSLATE={DIRECT:joint.DIRECT,SENSITIVE:joint.SENSITIVE}

def allowed_pairs(record):
    nodes=joint.validate_pair(record)
    p,n=record['positive_marker'],record['negative_marker']
    mean=[i for i,node in enumerate(nodes) if node==(5,0)]
    require(len(mean)==1,'unique mean marker required')
    m=mean[0]
    pair=(p,m) if record['mean_sign']==-1 else (m,n)
    require(pair[0]!=pair[1],'primary sign contradicts the signed-tail mean sign')
    return () if pair==(p,n) else (pair,)

def alternate_model(record,p,n):
    require(type(p) is int and type(n) is int,'mean leaf markers must be plain integers')
    require((p,n) in allowed_pairs(record),'mean pair is not the unique additional signed-tail consequence')
    tail,sign=record['tail'],record['mean_sign']
    model={'tail':tail,'mean_sign':sign,'grid':record['grid'],
           'condition_kind':'joint_noncritical','positive_marker':p,'negative_marker':n,
           'pattern_id':f'joint:{tail}:{sign:+d}:p{p:02d}:n{n:02d}'}
    joint.validate_pair(model)
    return model

def bound(record,box,kind,p,n):
    require(type(kind) is str and kind in KINDS,'unknown mean leaf kind')
    return joint.bound(alternate_model(record,p,n),box,TRANSLATE[kind],p,n)

def verify(record,require_complete=False):
    require(__debug__,'exact replay requires Python without -O/-OO')
    require(type(require_complete) is bool,'require_complete must be bool')
    allowed_pairs(record)
    require(type(record.get('grid')) is int and record['grid']==2**22,'invalid joint grid')
    require(type(record.get('complete')) is bool,'complete must be bool')
    reduced=deepcopy(record);stack=[reduced.get('tree')]
    while stack:
        node=stack.pop();require(type(node) is dict,'tree node must be dictionary')
        if 'kind' not in node:
            require(set(node)=={'axis','left','right'},'malformed split');stack.extend((node['left'],node['right']));continue
        if node.get('kind') in KINDS:
            require(set(node)=={'kind','positive_marker','negative_marker'},'malformed mean leaf')
            alternate_model(record,node['positive_marker'],node['negative_marker']);node.clear();node['kind']='open'
    N=record['grid'];counts=Counter();nodes=0;special=[];actual_open=[];mapped_open=[]
    def walk(node,lo,hi,depth):
        nonlocal nodes
        nodes+=1;require(depth<=88,'tree exceeds maximum depth')
        lo=tuple(max(lo[:j+1]) for j in range(4));hi=tuple(min(hi[j:]) for j in range(4))
        if 'kind' in node:
            kind=node['kind'];counts[kind]+=1
            if kind in KINDS:special.append(((lo,hi),kind,node['positive_marker'],node['negative_marker']))
            if kind=='open' or kind in KINDS:
                row={'box':(lo,hi),'depth':depth,'reason':{'kind':'open'}};mapped_open.append(row)
                if kind=='open':actual_open.append(row)
            return
        j=node.get('axis');require(type(j) is int and 0<=j<4,'invalid split axis');mid=(lo[j]+hi[j])//2
        require(lo[j]<mid<hi[j],'degenerate split');left=list(hi);left[j]=mid;right=list(lo);right[j]=mid
        walk(node['left'],lo,tuple(left),depth+1);walk(node['right'],tuple(right),hi,depth+1)
    walk(record['tree'],(0,)*4,(N,)*4,0)
    mapped_counts=Counter(counts)
    for kind in KINDS:mapped_counts['open']+=mapped_counts.pop(kind,0)
    reduced.update(remaining_boxes=mapped_open,complete=not mapped_open,statistics=dict(mapped_counts,nodes=nodes))
    inherited=component.verify(reduced,False)
    for box,kind,p,n in special:require(bound(record,box,kind,p,n)<=0,'mean upper bound remains positive')
    require(type(record.get('remaining_boxes')) is list,'remaining boxes must be list')
    for row in record['remaining_boxes']:
        require(type(row) is dict and set(row)=={'box','depth','reason'},'malformed remaining box')
        require(type(row['depth']) is int and row['depth']>=0,'invalid remaining depth')
        require(type(row['reason']) is dict and row['reason']=={'kind':'open'},'invalid remaining reason')
        require(type(row['box']) in (tuple,list) and len(row['box'])==2,'invalid remaining corners')
        for corner in row['box']:
            require(type(corner) in (tuple,list) and len(corner)==4,'invalid remaining corner')
            require(all(type(x) is int and 0<=x<=N for x in corner),'invalid remaining coordinate')
    frozen=lambda rows:sorted((tuple(r['box'][0]),tuple(r['box'][1]),r['depth'],json.dumps(r['reason'],sort_keys=True)) for r in rows)
    require(frozen(actual_open)==frozen(record['remaining_boxes']),'remaining boxes mismatch')
    require(record['complete']==(not actual_open),'complete flag mismatch')
    require(not require_complete or record['complete'],'complete cover required')
    stats=record.get('statistics');require(type(stats) is dict,'statistics required')
    require(type(stats.get('nodes')) is int and stats['nodes']==nodes,'node count mismatch')
    for kind,value in counts.items():require(type(stats.get(kind,0)) is int and stats.get(kind,0)==value,'leaf count mismatch')
    for kind,value in stats.items():require(type(value) is int and (kind=='nodes' or value==counts.get(kind,0)),'invalid statistics')
    return {'counts':dict(counts),'nodes':nodes,'open':len(actual_open),'complete':record['complete'],'strict_contract':True,'mean_leaves':len(special),'component_leaves':inherited['component_leaves'],'joint_leaves':inherited['joint_leaves'],'legacy_verifier':'joint_component_sensitivity'}

def verify_file(path,require_complete=False):
    path=Path(path);raw=path.read_bytes();record=json.loads(raw,object_pairs_hook=_unique_object)
    return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(record,require_complete)}
