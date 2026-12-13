"""Independent exact whole-box derivative-marker oscillation certificates.

No search implementation is imported. New leaves use independent Taylor-shift
center enclosures and the maximum width sum of two distinct root coordinates.
Frozen ordinary33/joint31 replay validates every inherited leaf and split.
"""
from collections import Counter
from copy import deepcopy
from pathlib import Path
import hashlib,json
from stage19_code_strict_verify import require,_unique_object
import stage27_pair_independent as joint
import stage33_order_independent as ordinary_legacy
import stage31_order_independent as joint_legacy
from rolle7.words import validate_word

KIND='derivative_order_oscillation'

def legacy(mode):
    require(mode in ('order','pairs'),'invalid oscillation wrapper mode')
    return ordinary_legacy if mode=='order' else joint_legacy

def validate_adjacent(record,left_marker,right_marker,mode):
    return legacy(mode).validate_adjacent(record,left_marker,right_marker)

def root_box(record,box):
    return ordinary_legacy.root_box(record,box)

def bound(record,box,left_marker,right_marker,mode):
    require(__debug__,'exact oscillation bound requires Python without -O/-OO')
    A,B=validate_adjacent(record,left_marker,right_marker,mode)
    l,u=root_box(record,box);c=tuple(low+high for low,high in zip(l,u))
    # Independent Taylor-shift enclosure at twice the un-clipped center.
    ai=joint.marker_interval(c,c,A);bi=joint.marker_interval(c,c,B)
    # Enumerate distinct coordinate pairs independently of the search sorting.
    widths=tuple(high-low for low,high in zip(l,u))
    cap=max(widths[i]+widths[j] for i in range(6) for j in range(i+1,6))
    return bi[1]-ai[0]+cap

def verify(record,require_complete=False,mode='order'):
    require(__debug__,'exact replay requires Python without -O/-OO')
    require(type(require_complete) is bool,'require_complete must be bool')
    validate_adjacent(record,0,1,mode)
    require(type(record.get('epsilon')) is int and record['epsilon']==0,'epsilon must be zero plain integer')
    require(type(record.get('maxdepth')) is int and record['maxdepth']==88,'maxdepth must be88')
    require(type(record.get('grid')) is int and record['grid']==2**22,'invalid oscillation grid')
    require(type(record.get('complete')) is bool,'complete must be bool')
    reduced=deepcopy(record);stack=[reduced.get('tree')]
    while stack:
        node=stack.pop();require(type(node) is dict,'tree node must be dictionary')
        if 'kind' not in node:
            require(set(node)=={'axis','left','right'},'malformed split');stack.extend((node['left'],node['right']));continue
        require(type(node['kind']) is str,'leaf kind must be string')
        if node['kind']==KIND:
            require(set(node)=={'kind','left_marker','right_marker'},'malformed order leaf')
            validate_adjacent(record,node['left_marker'],node['right_marker'],mode)
            node.clear();node['kind']='open'
    N=record['grid'];counts=Counter();nodes=0;special=[];actual_open=[];mapped_open=[]
    def walk(node,lo,hi,depth):
        nonlocal nodes
        nodes+=1;require(depth<=88,'tree exceeds maximum depth')
        lo=tuple(max(lo[:j+1]) for j in range(4));hi=tuple(min(hi[j:]) for j in range(4))
        if 'kind' in node:
            kind=node['kind'];counts[kind]+=1
            if kind==KIND:special.append(((lo,hi),node['left_marker'],node['right_marker']))
            if kind=='open' or kind==KIND:
                row={'box':(lo,hi),'depth':depth,'reason':{'kind':'open'}};mapped_open.append(row)
                if kind=='open':actual_open.append(row)
            return
        j=node.get('axis');require(type(j) is int and 0<=j<4,'invalid split axis');mid=(lo[j]+hi[j])//2
        require(lo[j]<mid<hi[j],'degenerate split');left=list(hi);left[j]=mid;right=list(lo);right[j]=mid
        walk(node['left'],lo,tuple(left),depth+1);walk(node['right'],tuple(right),hi,depth+1)
    walk(record['tree'],(0,)*4,(N,)*4,0)
    mapped_counts=Counter(counts);mapped_counts['open']+=mapped_counts.pop(KIND,0)
    reduced.update(remaining_boxes=mapped_open,complete=not mapped_open,statistics=dict(mapped_counts,nodes=nodes))
    previous=legacy(mode).verify(reduced,False)
    for box,a,b in special:require(bound(record,box,a,b,mode)<=0,'derivative order upper bound remains positive')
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
    return {**previous,'counts':dict(counts),'nodes':nodes,'open':len(actual_open),'complete':record['complete'],'strict_contract':True,'oscillation_leaves':len(special),'legacy_verifier':'general_order_sensitivity' if mode=='order' else 'joint_order_sensitivity'}

def verify_file(path,require_complete=False,mode='order'):
    path=Path(path);raw=path.read_bytes();record=json.loads(raw,object_pairs_hook=_unique_object)
    return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(record,require_complete,mode)}
