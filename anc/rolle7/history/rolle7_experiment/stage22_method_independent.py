"""Strict replay of reflected stage20 sensitivity, with inherited stage21 leaves.

This checker does not import the search reflection adapter. It reuses the
independent stage20 Taylor/interval implementation only after independently
validating the marker map and reflecting the four-dimensional root box.
"""
from stage19_code_strict_verify import require
from stage21_general_independent import layout,validate_pattern_pair
from stage20_method_independent import bound as old_independent_bound
KIND='reflected_sensitive_centered'
def validate_pair(record,p,n):
    validate_pattern_pair(record,p,n)
    validate_pattern_pair(record,record.get('positive_marker'),record.get('negative_marker'))
    nodes=layout(record['tail'])
    require(record['target_sign']==1 and record['marker']==p,'reflection requires positive target marker')
    require(nodes[p]==(2,3) and nodes[n]==(0,3),'reflection requires last Qsecond / critical root3 pair')
    require(p>n,'last Qsecond must lie right of critical root3')
def reflected_model(record,p=None,n=None):
    p=record['positive_marker'] if p is None else p
    n=record['negative_marker'] if n is None else n
    validate_pair(record,p,n)
    N=record['grid'];require(type(N) is int and N>0,'grid must be a positive plain integer')
    sign=record['mean_sign'];require(type(sign) is int and sign in (-1,1),'mean sign must be plain +/-1')
    tail=''.join(reversed(record['tail']))
    # Find labels independently instead of assuming the position map alone.
    labels=layout(tail);pp=labels.index((0,2));nn=labels.index((2,0))
    require(pp==len(tail)-1-n and nn==len(tail)-1-p,'reflection marker position mismatch')
    return dict(record,tail=tail,mean_sign=-sign,positive_marker=pp,negative_marker=nn)
def bound(record,box,p=None,n=None):
    model=reflected_model(record,p,n);N=record['grid'];lo,hi=box
    require(len(lo)==len(hi)==4,'box needs four coordinates')
    reflected=([N-hi[3-j] for j in range(4)],[N-lo[3-j] for j in range(4)])
    return old_independent_bound(model,reflected)
def verify(record,require_complete=False):
    from collections import Counter
    from copy import deepcopy
    import json
    from stage19_code_strict_verify import validate_contract
    from stage21_general_independent import verify as old_verify,KINDS,PATTERN_KINDS
    require(__debug__,'exact verification requires assertions enabled')
    require(type(record) is dict,'record must be dictionary')
    schema=deepcopy(record);pending=[schema.get('tree')]
    while pending:
        node=pending.pop();require(type(node) is dict,'tree node must be dictionary')
        kind=node.get('kind')
        if kind==KIND:
            require(set(node)=={'kind','positive_marker','negative_marker'},'malformed reflected sensitivity leaf')
            validate_pair(record,node['positive_marker'],node['negative_marker'])
            node.clear();node['kind']='bridge_direct'
        elif kind in KINDS:
            if kind in PATTERN_KINDS:
                require(set(node)=={'kind','positive_marker','negative_marker'},'malformed inherited pattern leaf')
                validate_pattern_pair(record,node['positive_marker'],node['negative_marker'])
                validate_pattern_pair(record,record.get('positive_marker'),record.get('negative_marker'))
            else:require(set(node)=={'kind'},'malformed inherited general leaf')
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
            if kind==KIND:
                special.append(((lo,hi),node['positive_marker'],node['negative_marker']))
                node.clear();node['kind']='open'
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
    for box,p,n in special:require(bound(record,box,p,n)<=0,'reflected sensitivity upper bound remains positive')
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
    return {'counts':dict(counts),'nodes':nodes,'open':len(actual_open),'complete':record['complete'],
            'strict_contract':True,'reflected_sensitivity_leaves':len(special)}
def verify_file(path,require_complete=False):
    import json,hashlib
    from pathlib import Path
    from stage19_code_strict_verify import _unique_object
    path=Path(path);raw=path.read_bytes();rec=json.loads(raw,object_pairs_hook=_unique_object)
    return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(rec,require_complete)}
