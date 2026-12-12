"""Find a certified subdivision box for each true witness without floating point."""
import gzip,json,subprocess
from collections import Counter
from pathlib import Path
from seed_points import coefficients
from restore44 import signature
R=Path(__file__).resolve().parent
def box(word,c):
    # Refine certified P' intervals on a common rational grid.
    den=c['denominator']<<48
    poly=coefficients(c);p=[poly[i]*(7-i)*den**i for i in range(7)]
    def val(x):
        y=p[0]
        for a in p[1:]:y=y*x+a
        return y
    critical=[];v=c['boundaries']
    for i,letter in enumerate(word):
        if letter!='1':continue
        a,b=v[i]<<48,v[i+1]<<48;left,right=val(a),val(b)
        assert left*right<0
        for _ in range(57):
            m=(a+b)//2
            if m==a:break
            y=val(m)
            if not y:a=b=m;break
            if (y<0)==(left<0):a=m
            else:b=m
        critical.append((a,b))
    a0,b0=critical[0];a5,b5=critical[-1];scale=65536
    bounds=[((a-b0)*scale,b5-a0,(b-a0)*scale,a5-b0) for a,b in critical[1:-1]]
    assert min(a5-b0,b5-a0)>0
    sig=signature(word);back=signature(word[::-1])
    if back<sig:
        sig=back
        bounds=[(scale*hd-h,hd,scale*ld-l,ld) for l,ld,h,hd in reversed(bounds)]
    l=[0]*4;h=[scale]*4;depth=0
    for _ in range(46):
        k=max(range(4),key=lambda j:h[j]-l[j])
        if h[k]-l[k]<=1:break
        m=(h[k]+l[k])//2;lo,ld,hi,hd=bounds[k]
        if hi<=m*hd:
            h[k]=m
            for j in range(2,-1,-1):h[j]=min(h[j],h[j+1])
        elif lo>=m*ld:
            l[k]=m
            for j in range(1,4):l[j]=max(l[j],l[j-1])
        else:break
        depth+=1
    return (word,*sig,depth,*l,*h)
def main():
    stats=Counter();(R/'output').mkdir(exist_ok=True);out=R/'output/witness_boxes.txt'
    with out.open('w') as f:
        new=R/'results/new_witnesses.jsonl.gz'
        if not new.exists():new=R/'output/new_witnesses.jsonl'
        for path in [R/'inputs/witnesses.jsonl.gz',new]:
            opener=gzip.open if path.suffix=='.gz' else open
            with opener(path,'rt') as s:
                for line in s:
                    r=json.loads(line);v=box(r['word'],r['certificate'])
                    f.write(' '.join(map(str,v))+'\n');stats[v[3]]+=1
    result=subprocess.run([R/'control_paths',out],check=True,capture_output=True,text=True)
    (R/'output/path_controls.json').write_text(json.dumps({'tested':sum(stats.values()),'depths':dict(sorted(stats.items())),'checker':result.stdout.strip()},indent=2)+'\n')
    print(result.stdout.strip(),stats,flush=True)
if __name__=='__main__':main()
