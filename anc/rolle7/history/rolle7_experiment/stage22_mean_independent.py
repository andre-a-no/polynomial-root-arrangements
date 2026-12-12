"""Strict independent replay of necessary target/mean height comparisons.

The primary critical pair remains the coverage key. A mean leaf is permitted
only for the same target pattern, with the unique Q^(5) root of opposite sign.
The bound is the inherited independent generic Bernstein bridge bound.
"""
from stage19_code_strict_verify import require
from stage21_general_independent import layout,validate_pattern_pair
from verify_stage18_tree import bound as independent_bridge_bound
DIRECT='mean_marker_direct'
CENTERED='mean_marker_centered'
KINDS={DIRECT,CENTERED}

def pair(record):
    validate_pattern_pair(record,record.get('positive_marker'),record.get('negative_marker'))
    sign=record.get('mean_sign')
    require(type(sign) is int and sign in (-1,1),'mean sign must be plain +/-1')
    require(record['target_sign']==-sign,'target and mean must have opposite signs')
    nodes=layout(record['tail']);mean=nodes.index((5,0));target=record['marker']
    require(nodes[mean]==(5,0) and record['tail'][mean]=='5','mean must be unique Qfifth root')
    require(target!=mean,'target and mean markers must differ')
    return (target,mean) if record['target_sign']==1 else (mean,target)

def validate_pair(record,p,n):
    require(type(p) is int and type(n) is int,'mean leaf markers must be plain integers')
    require((p,n)==pair(record),'mean leaf pair does not match signed target/mean')

def bound(record,box,kind=DIRECT,p=None,n=None):
    require(kind in KINDS,'unknown mean leaf kind')
    expected=pair(record);p=expected[0] if p is None else p;n=expected[1] if n is None else n
    validate_pair(record,p,n)
    model=dict(record,positive_marker=p,negative_marker=n)
    return independent_bridge_bound(model,box,'bridge_centered' if kind==CENTERED else 'bridge_direct')

def verify(record,require_complete=False):
    from collections import Counter
    from copy import deepcopy
    import json
    from stage19_code_strict_verify import validate_contract
    from stage22_method_independent import verify as old_verify,KIND as REFLECTED,validate_pair as reflection_pair
    from stage21_general_independent import KINDS as GENERAL,PATTERN_KINDS
    require(__debug__,'exact verification requires assertions enabled')
    require(type(record) is dict,'record must be dictionary')
    schema=deepcopy(record);pending=[schema.get('tree')]
    while pending:
        node=pending.pop();require(type(node) is dict,'tree node must be dictionary');kind=node.get('kind')
        if kind in KINDS or kind==REFLECTED or kind in GENERAL:
            if kind in KINDS or kind==REFLECTED or kind in PATTERN_KINDS:
                require(set(node)=={'kind','positive_marker','negative_marker'},'malformed pattern leaf')
                validator=validate_pair if kind in KINDS else reflection_pair if kind==REFLECTED else validate_pattern_pair
                validator(record,node['positive_marker'],node['negative_marker'])
                validate_pattern_pair(record,record.get('positive_marker'),record.get('negative_marker'))
            else:require(set(node)=={'kind'},'malformed inherited general leaf')
            node.clear();node['kind']='bridge_direct'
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
    for box,kind,p,n in special:require(bound(record,box,kind,p,n)<=0,'mean bridge upper bound remains positive')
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
            'mean_marker_leaves':len(special),'reflected_sensitivity_leaves':inherited['reflected_sensitivity_leaves']}

def verify_file(path,require_complete=False):
    import json,hashlib
    from pathlib import Path
    from stage19_code_strict_verify import _unique_object
    path=Path(path);raw=path.read_bytes();rec=json.loads(raw,object_pairs_hook=_unique_object)
    return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(rec,require_complete)}
