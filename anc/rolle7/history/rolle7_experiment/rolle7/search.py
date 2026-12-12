"""Numerical proposals, accepted ONLY by the integer witness checker."""
import argparse, gzip, json, time
from pathlib import Path
import numpy as np
from .witnesses import from_integer_roots, verify_witness, VerificationError

ROOT=Path(__file__).resolve().parents[1]

def propose(roots):
    roots=sorted(int(x) for x in roots)
    if len(set(roots)) != 7: return None
    mid=(roots[0]+roots[-1])/2
    scale=(roots[-1]-roots[0])/2
    rr=(np.array(roots,dtype=float)-mid)/scale
    c=np.poly(rr)
    nodes=[(float(x),0) for x in rr]
    for j in range(1,7):
        c=np.polyder(c)
        r=np.roots(c)
        if np.max(np.abs(r.imag))>1e-10: return None
        nodes.extend((float(x.real),j) for x in r)
    nodes.sort()
    xs=np.array([x for x,j in nodes])*scale+mid
    if np.min(np.diff(xs))<1e-9: return None
    word=''.join(str(j) for x,j in nodes)
    if word>word[::-1]:
        roots=[-r for r in roots[::-1]]
        xs=-xs[::-1];word=word[::-1]
    return word,roots,xs

def certificate(proposal):
    word,roots,xs=proposal
    return certify_nodes(word,{'roots':roots},xs)

def certify_nodes(word,polynomial,xs):
    for q in (2**24,2**40,2**52):
        boundaries=[int(np.floor((xs[0]-1)*q))]
        boundaries.extend(int(np.floor((a+b)*0.5*q)) for a,b in zip(xs,xs[1:]))
        boundaries.append(int(np.ceil((xs[-1]+1)*q)))
        record={**polynomial,'denominator':q,'boundaries':boundaries}
        try: verify_witness(word,record,7)
        except (VerificationError,ValueError): continue
        return record
    return None

def reflected(record):
    out=dict(record)
    out['boundaries']=[-x for x in record['boundaries'][::-1]]
    if 'roots' in record: out['roots']=[-x for x in record['roots'][::-1]]
    else:
        n=len(record['coefficients'])-1
        out['coefficients']=[((-1)**i)*a for i,a in enumerate(record['coefficients'])]
    return out

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--samples',type=int,default=100000)
    ap.add_argument('--seed',type=int,default=17112026);a=ap.parse_args()
    rng=np.random.default_rng(a.seed);seen=set();fails=0;t=time.monotonic()
    path=ROOT/'results'/f'witnesses_{a.seed}.jsonl.gz'
    with gzip.open(path,'wt',compresslevel=5) as out:
        for i in range(a.samples):
            sigma=(0.12,0.4,0.8,1.3,2.0,3.0)[i%6]
            gaps=np.exp(rng.normal(0,sigma,6));gaps/=sum(gaps)
            roots=np.rint(np.r_[0,np.cumsum(gaps)]*1000000).astype(np.int64)-500000
            prop=propose(roots)
            if prop is None: continue
            word=prop[0]
            if word in seen: continue
            cert=certificate(prop)
            if cert is None: fails+=1;continue
            verify_witness(word[::-1],reflected(cert),7)
            seen.add(word);out.write(json.dumps({'word':word,'certificate':cert},separators=(',',':'))+'\n')
            if len(seen)%5000==0: print('seed',a.seed,'samples',i+1,'pairs',len(seen),'seconds',round(time.monotonic()-t,1),flush=True)
    stats={'seed':a.seed,'samples':a.samples,'certified_pairs':len(seen),'exact_rejections_of_proposals':fails,'seconds':time.monotonic()-t}
    path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n')
    print(stats,flush=True)

if __name__=='__main__':main()
