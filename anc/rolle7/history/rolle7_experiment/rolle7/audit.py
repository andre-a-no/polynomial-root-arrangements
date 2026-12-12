"""Offline exact audit. Python standard library only; no numerical solvers.

The degree-six completeness theorem is an explicit input assumption.
Exclusions are rechecked in node coordinates, independently of the searcher's
gap-matrix construction. Reflections are included using x -> -x.
"""
import gzip,json,time,hashlib
from collections import Counter
from pathlib import Path
from .enumerate import lifts,shifted_tableau_count
from .words import count_words,kostov_shapiro_admissible,derivative_word,validate_word
from .witnesses import read_json,verify_witness,verify_collection,_unique_object

ROOT=Path(__file__).resolve().parents[1]

def read_rows(path):
    with gzip.open(path,'rt') as f:
        for line in f:yield json.loads(line,object_pairs_hook=_unique_object)

def check_linear_nodes(word,certificate,n=7):
    """Check yE=zB as an identity in the ORDERED NODE coordinates."""
    validate_word(word,n);N=len(word)
    pos=[[i for i,c in enumerate(word) if c==str(j)] for j in range(n)]
    E=[[(i,1) for i in pos[j]]+[(pos[-1][0],-(n-j))] for j in range(n-1)]
    B=[[(i,-1),(i+1,1)] for i in range(N-1)]
    for j in range(n-2):
        m=n-j;x,y=pos[j],pos[j+1]
        for k in range(1,m):
            B.append([(y[k-1],m-k+1),(x[k-1],-(m-k)),(x[k],-1)])
            B.append([(x[k-1],1),(x[k],k),(y[k-1],-(k+1))])
        for k in range(1,m-1):
            B.append([(i,k) for i in x[:k+1]]+[(i,-k-1) for i in y[:k]])
            B.append([(i,-k) for i in x[-k-1:]]+[(i,k+1) for i in y[-k:]])
    acc=[0]*N
    for field,rows,sign in [('equalities',E,1),('positive',B,-1)]:
        used=set()
        if field=='positive' and not certificate[field]:raise ValueError('Empty positive part')
        for index,weight in certificate[field]:
            if type(index)is not int or type(weight)is not int or not 0<=index<len(rows) or index in used or weight==0:raise ValueError('Bad certificate')
            if field=='positive' and weight<=0:raise ValueError('Negative multiplier')
            used.add(index)
            for node,coefficient in rows[index]:acc[node]+=sign*weight*coefficient
    if any(acc):raise ValueError('Node identity failed')

def reflect(record):
    q=record['denominator'];b=[-x for x in record['boundaries'][::-1]]
    if 'roots' in record:poly={'roots':[-x for x in record['roots'][::-1]]}
    else:poly={'coefficients':[(-1)**i*a for i,a in enumerate(record['coefficients'])]}
    return dict(poly,denominator=q,boundaries=b)

def main():
    t=time.monotonic();out=ROOT/'results'
    W6=verify_collection(ROOT/'data/certificates_n6.json',6)
    if len(W6)!=2706 or {w[::-1] for w in W6}!=W6:raise ValueError('Sextic input')
    C=set();tail_count=ks_count=0
    for v in sorted(W6):
        for w in lifts(v):
            tail_count+=1
            if kostov_shapiro_admissible(w,7):
                ks_count+=1
                if w<w[::-1]:C.add(w)
    with gzip.open(out/'candidates_canonical.txt.gz','rt') as f:stored=[w.strip() for w in f]
    if set(stored)!=C or len(stored)!=len(C) or len(C)*2!=ks_count:raise ValueError('Candidate completeness')
    if count_words(7)!=shifted_tableau_count(7):raise ValueError('Formal count')
    print('Candidate set regenerated exactly:',ks_count,flush=True)
    W={};witness_sources={}
    for path in sorted(out.glob('witnesses_*.jsonl.gz')):
        for row in read_rows(path):
            w=row['word'];record=row['certificate']
            if w not in C:raise ValueError('Witness outside candidate set')
            if w in W:continue
            verify_witness(w,record,7);verify_witness(w[::-1],reflect(record),7)
            W[w]=record;witness_sources[w]=path.name
    print('Integer witness words:',2*len(W),flush=True)
    R=set();rejected_by_tail=Counter()
    stats=[]
    for i in range(8):
        path=out/f'linear_{i}_8.jsonl.gz';count=0
        stat=read_json(path.with_suffix('.stats.json'));stats.append(stat)
        for row in read_rows(path):
            w=row['word']
            if w not in C or w in R or w in W:raise ValueError('Exclusion overlap or bad membership')
            check_linear_nodes(w,row['certificate']);R.add(w);count+=1
            v=derivative_word(w);rejected_by_tail[v]+=1;rejected_by_tail[v[::-1]]+=1
        if count!=stat['excluded_pairs']:raise ValueError('Worker count mismatch')
        print('Audited linear worker',i,'pairs',count,flush=True)
    if sum(s['processed'] for s in stats)!=len(C):raise ValueError('Incomplete linear pass')
    survivors=C-R;unresolved=survivors-W.keys()
    # Final archival corpus and explicit unresolved list.
    with gzip.open(out/'certificates_n7.jsonl.gz','wt',compresslevel=9) as f:
        for w in sorted(W):f.write(json.dumps({'word':w,'certificate':W[w]},separators=(',',':'))+'\n')
    with gzip.open(out/'unresolved_canonical.txt.gz','wt',compresslevel=9) as f:
        f.write(''.join(w+'\n' for w in sorted(unresolved)))
    prior=read_json(out/'counts_by_tail.json');dead=[v for v,d in prior.items() if d['after_ks']==rejected_by_tail[v]]
    realized_tails={derivative_word(w) for w in W};realized_tails|={v[::-1] for v in realized_tails}
    summary={'degree':7,'formal_words':count_words(7),'after_sextic_tail':tail_count,
             'after_kostov_shapiro':ks_count,'linear_exclusions':2*len(R),
             'upper_bound_conditional_on_degree6_completeness':2*len(survivors),
             'certified_realizations':2*len(W),'unresolved_words':2*len(unresolved),
             'possible_derivative_words_after_linear':2706-len(dead),
             'realized_derivative_words':len(realized_tails),
             'unreconstructed_linear_solutions':sum(s['unreconstructed'] for s in stats),
             'audit_seconds':round(time.monotonic()-t,2),
             'complete_classification':False,
             'upper_bound_assumption':'Completeness of the 2706 degree-six words in arXiv:2611.15505v1; its 53-stage exclusion chain was not rerun here.',
             'reflection_convention':'Words and their reversals counted separately; files store canonical representatives.'}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (out/'nonextendible_sextic_words.json').write_text(json.dumps(sorted(dead),indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
