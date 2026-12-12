"""Incrementally verify live marker certificates for safe scheduling skips.

This cache is only a search accelerator. The final audit reconstructs all
proofs independently from the archived certificate streams.
"""
import gzip,json,hashlib,time
from pathlib import Path
import numpy as np
from .marker_primitive import verify,signatures,reflected_key

ROOT=Path(__file__).resolve().parents[1]

def main():
    out=ROOT/'results/stage3';t=time.monotonic();cache=out/'live_marker_verified.json'
    if cache.exists():data=json.loads(cache.read_text());seen=set(data['hashes']);bad={tuple(k):v for k,v in data['keys']}
    else:seen=set();bad={}
    new=0
    for p in sorted(out.glob('marker_j*_d*_*_*.jsonl.gz')):
        try:
            with gzip.open(p,'rt') as f:
                for i,line in enumerate(f):
                    if not line.endswith('\n'):break
                    row=json.loads(line);key=tuple(row['key']);digest=hashlib.sha256(json.dumps(row,sort_keys=True,separators=(',',':')).encode()).hexdigest()
                    if digest in seen:continue
                    verify(key,row['certificate']);seen.add(digest);new+=1
                    ref=p.name+':'+str(i);bad.setdefault(key,ref);bad.setdefault(reflected_key(key),ref)
        except EOFError:pass
    known=set()
    with gzip.open(ROOT/'results/certificates_n7.jsonl.gz','rt') as f:known.update(json.loads(x)['word'] for x in f)
    for p in out.glob('neighbor_witnesses_*.jsonl.gz'):
        if p.with_suffix('.stats.json').exists():
            with gzip.open(p,'rt') as f:known.update(json.loads(x)['word'] for x in f)
    ders=sorted({(key[2],len(key)==6) for key in bad})
    for w in known:
        for oriented in (w,w[::-1]):
            if any(k in bad for j,paired in ders for k in signatures(oriented,j,paired)):raise ValueError('Marker proof conflicts with an exact realization')
    with gzip.open(out/'after_primitive_d5.txt.gz','rt') as f:words=[w.strip() for w in f]
    mask=np.load(out/'verified_scan_exclusions.npy');before=int(mask.sum());newledger=[]
    for i,w in enumerate(words):
        if mask[i]:continue
        ref=next((bad[k] for j,paired in ders for k in signatures(w,j,paired) if k in bad),None)
        if ref:mask[i]=True;newledger.append((w,ref))
    for i,w in enumerate(words):
        if mask[i] and w in known:raise ValueError('Shared coverage conflicts with a realization')
    temp=out/'verified_scan_exclusions.live.tmp.npy';np.save(temp,mask);temp.replace(out/'verified_scan_exclusions.npy')
    cache.write_text(json.dumps({'hashes':sorted(seen),'keys':[[list(k),v] for k,v in sorted(bad.items())]},separators=(',',':')))
    with open(out/'live_marker_ledger.tsv','a') as f:
        for w,ref in newledger:f.write(w+'\t'+ref+'\n')
    # 59,300 pairs were excluded before the fixed scan input was produced.
    upper=1176248-2*(59300+int(mask.sum()))
    summary={'new_marker_certificates_verified':new,'total_distinct_marker_certificates_verified':len(seen),
             'newly_covered_words':2*(int(mask.sum())-before),'upper_bound_conditional_on_degree6_completeness':upper,
             'certified_realizations':2*len(known),'seconds':round(time.monotonic()-t,2),'provisional_scheduling_checkpoint':True}
    (out/'live_coverage_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(summary,flush=True)

if __name__=='__main__':main()
