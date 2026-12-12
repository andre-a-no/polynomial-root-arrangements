"""Strict combined replay: old implicit sensitivity and all critical maxima.

The stored primary pair stays r2 / first Qsecond. New leaves independently
bind one of r0,r2,r4 to that same negative target, and use the stage21 exact
general factor implementation without importing any search bound.
"""
from stage19_code_strict_verify import require
from stage21_general_independent import layout,bound as general_bound
DIRECT='combined_critical_direct'
CENTERED='combined_critical_centered'
KINDS={DIRECT,CENTERED}

def validate_shape(record):
    require(type(record) is dict,'record must be dictionary')
    nodes=layout(record['tail']);p=record.get('positive_marker');n=record.get('negative_marker')
    require(type(p) is int and type(n) is int and 0<=p<21 and 0<=n<21,'primary markers must be plain integers in 0..20')
    require(nodes[p]==(0,2) and nodes[n]==(2,0) and n<p,'primary pair must remain r2 / first Qsecond')
    require(type(record.get('marker')) is int and record['marker']==n,'target marker must equal original first Qsecond')
    require(type(record.get('target_sign')) is int and record['target_sign']==-1,'target sign must be plain -1')
    return nodes

def prepare(record):
    """Add old conditions' formerly implicit target metadata, without mutation."""
    result=dict(record)
    result.setdefault('marker',result.get('negative_marker'));result.setdefault('target_sign',-1)
    validate_shape(result);return result

def pairs(record):
    nodes=validate_shape(record);return tuple((nodes.index((0,j)),record['marker']) for j in (0,2,4))

def validate_pair(record,p,n):
    require(type(p) is int and type(n) is int,'leaf markers must be plain integers')
    require((p,n) in pairs(record),'leaf pair must compare r0/r2/r4 to the same negative first Qsecond')

def bound(record,box,kind=DIRECT,p=None,n=None):
    require(kind in KINDS,'unknown combined leaf kind')
    p=record['positive_marker'] if p is None else p;n=record['negative_marker'] if n is None else n
    validate_pair(record,p,n);N=record['grid'];require(type(N) is int and N>0,'grid must be a positive plain integer')
    model=dict(record,positive_marker=p,negative_marker=n)
    return general_bound(model,box,kind==CENTERED)

def verify(record,require_complete=False):
    from collections import Counter
    from copy import deepcopy
    import json
    from stage19_code_strict_verify import validate_contract
    from stage20_method_independent import verify as old_verify,KIND as SENSITIVITY
    require(__debug__,'exact verification requires assertions enabled')
    validate_shape(record)
    schema=deepcopy(record);pending=[schema.get('tree')]
    while pending:
        node=pending.pop();require(type(node) is dict,'tree node must be dictionary');kind=node.get('kind')
        if kind in KINDS:
            require(set(node)=={'kind','positive_marker','negative_marker'},'malformed combined critical leaf')
            validate_pair(record,node['positive_marker'],node['negative_marker']);node.clear();node['kind']='bridge_direct'
        elif kind==SENSITIVITY:
            require(set(node)=={'kind'},'malformed inherited sensitivity leaf');node['kind']='critical_bridge_centered'
        elif 'kind' not in node:
            require(set(node)=={'axis','left','right'},'malformed split node');pending.extend((node['left'],node['right']))
    schema.pop('statistics',None);validate_contract(schema,require_complete)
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
    inherited=old_verify(reduced,require_complete=False)
    for box,kind,p,n in special:require(bound(record,box,kind,p,n)<=0,'combined critical upper bound remains positive')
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
    return {'counts':dict(counts),'nodes':nodes,'open':len(actual_open),'complete':record['complete'],'strict_contract':True,
            'combined_critical_leaves':len(special),'sensitivity_leaves':inherited['sensitivity_leaves']}

def verify_file(path,require_complete=False):
    import json,hashlib
    from pathlib import Path
    from stage19_code_strict_verify import _unique_object
    path=Path(path);raw=path.read_bytes();rec=json.loads(raw,object_pairs_hook=_unique_object)
    return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(rec,require_complete)}
