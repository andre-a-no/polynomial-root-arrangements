from cross52 import *
def extra():
    ws=words();reg=load_bounds(True);old={}
    with gzip.open(S49/'results/support_bounds.jsonl.gz','rt')as f:
        for w,rows in map(json.loads,f):
            a=[min(d)*65536 for d in dirs()]
            for i,b in rows:a[i]=b
            old[w]=a
    tested=set((P/'cross.targets').read_text().split());inh=inherit()
    ws=sorted(set(ws)-tested,key=lambda w:hashlib.sha256(('x'+w).encode()).digest())[:1800]
    folder=P/'cross_extra';folder.mkdir(exist_ok=True)
    (P/'cross_extra.targets').write_text(''.join(w+'\n' for w in sorted(ws)))
    def job(w):
        t,m,ks,boxes=domains(w,*inh,False,False);flip=(t,m)!=signature(w)
        cuts=supported(old[w],flip);sc=shape_coeff(reg[w],flip)
        f=folder/(w+'.in');c=f.with_suffix('.lin');f.write_text(f'{t} {w} {m} '+' '.join(map(str,ks))+'\n')
        c.write_text(''.join(' '.join(map(str,[*r,v]))+'\n' for r,v in sorted(cuts.items())))
        Path(str(c)+'.s').write_text(''.join(' '.join(map(str,r))+'\n' for r in sc))
        for rect in boxes:
            o=f.with_suffix('.out');subprocess.run([P/'cross_chart',f,'58',o,'search','1200',*map(str,rect),c],check=True,stderr=subprocess.DEVNULL)
            if o.read_text().split()!=[w]:return
        f.with_suffix('.yes').touch()
    with ThreadPoolExecutor(5)as pool:list(pool.map(job,ws))
    (P/'cross_extra.done').touch()
if __name__=='__main__':extra()
