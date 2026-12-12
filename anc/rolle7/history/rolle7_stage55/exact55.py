"""Exact real-polynomial systems for the whole word or a common projection."""
from base55 import *
import ctypes as C,re,math
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
class Solver:
    def __init__(self):
        lib=C.CDLL('libz3.so.4');self.lib=lib
        for n,r,a in [('mk_config',C.c_void_p,[]),('mk_context',C.c_void_p,[C.c_void_p]),('del_context',None,[C.c_void_p]),('del_config',None,[C.c_void_p]),('eval_smtlib2_string',C.c_char_p,[C.c_void_p,C.c_char_p])]:
            f=getattr(lib,'Z3_'+n);f.restype=r;f.argtypes=a
        cfg=lib.Z3_mk_config();self.ctx=lib.Z3_mk_context(cfg);lib.Z3_del_config(cfg)
    def eval(self,s):return self.lib.Z3_eval_smtlib2_string(self.ctx,s.encode()).decode().strip()
    def close(self):self.lib.Z3_del_context(self.ctx)
def order_graph(w):
    nodes=[(int(c),w[:i].count(c)) for i,c in enumerate(w)]
    reach=[set() for _ in w]
    for i,(a,b) in enumerate(nodes):
        for j in range(i+1,28):
            c,d=nodes[j]
            if abs(a-c)<=1:reach[i].add(j)
    for i in range(27,-1,-1):
        for j in tuple(reach[i]):reach[i]|=reach[j]
    return reach
def anchors(w,full):
    must={i for i,c in enumerate(w) if c in '16'}
    if not full:return sorted(must)
    G=order_graph(w);best={(False,): (0,[]),(True,):(0,[])}
    for i,c in enumerate(w):
        nxt={}
        for select in (False,True):
            if i in must and not select:continue
            for (prev,), (cost,ls) in best.items():
                if i and i not in G[i-1] and not(prev or select):continue
                val=cost+(0 if i in must else 100+(6-int(c)) if select else 0)
                if (select,) not in nxt or val<nxt[select,][0]:nxt[select,]=val,(ls+[i] if select else ls)
        best=nxt
    return min(best.values())[1]
def smt(w,full,timeout):
    fixed=anchors(w,full);qs=[i for i,c in enumerate(w) if c=='1'];mu=w.index('6')
    roots=['0','a','b','c','d','1'];at={i:x for i,x in zip(qs,roots)};at[mu]='mu'
    for i in fixed:at.setdefault(i,'x'+str(i))
    L=['(set-logic QF_NRA)',f'(set-option :timeout {int(timeout)})','(set-option :pp.decimal true)','(set-option :pp.decimal_precision 36)']
    for x in roots[1:-1]+[at[i] for i in fixed if i not in qs and i!=mu]:L.append(f'(declare-const {x} Real)')
    L+=['(define-fun mu () Real (/ (+ a b c d 1) 6))']
    # Construct Q coefficient by coefficient; all factors have leading coefficient one.
    coeff=['1']
    for j,r in enumerate(roots):
        nxt=[]
        for k in range(len(coeff)+1):
            u=coeff[k-1] if k else '0';v=coeff[k] if k<len(coeff) else '0';name=f'e{j}_{k}'
            if r=='0':nxt.append(u)
            elif v=='0':nxt.append(u)
            else:L.append(f'(define-fun {name} () Real (- {u} (* {r} {v})))');nxt.append(name)
        coeff=nxt
    def horner(coeff):
        s=coeff[-1]
        for c in coeff[-2::-1]:s=f'(+ {c} (* x {s}))'
        return s
    den=420
    for degree in range(7):
        c=[f'(* {math.factorial(k)//math.factorial(k-degree)} {coeff[k]})' for k in range(degree,7)]
        L.append(f'(define-fun f{degree+1} ((x Real)) Real {horner(c)})')
    c=['0']+[f'(* {den//(k+1)} {v})' for k,v in enumerate(coeff)]
    L.append(f'(define-fun prim ((x Real)) Real {horner(c)})')
    for i,j in zip(fixed,fixed[1:]):L.append(f'(assert (< {at[i]} {at[j]}))')
    lower=[];upper=[]
    for i in fixed:
        z=at[i]
        for h in range(1,7):
            if h==int(w[i]) and (i in qs or i==mu):continue
            sense='=' if h==int(w[i]) else '<' if w[i+1:].count(str(h))%2 else '>'
            L.append(f'(assert ({sense} (f{h} {z}) 0))')
        if w[i]=='0':upper.append(z);lower.append(z)
        elif w[i+1:].count('0')%2:lower.append(z)
        else:upper.append(z)
    # A true zero is an equality with the common level. The other comparisons are strict.
    for a in lower:
        for b in upper:
            if a==b:continue
            rel='=' if a in upper and b in lower else '<'
            L.append(f'(assert ({rel} (prim {a}) (prim {b})))')
    return '\n'.join(L)+'\n'
def solve(job):
    w,full,limit=job;s=Solver();r=s.eval(smt(w,full,limit)+'(check-sat-using qfnra-nlsat)');model=''
    if r=='sat':model=s.eval('(get-value (a b c d))')
    s.close();return w,r,model
def run():
    full=sys.argv[1]=='whole';d=W/('whole' if full else 'projection');d.mkdir(exist_ok=True);ws=ordered('smt')[:int(sys.argv[2])];limit=int(sys.argv[4])
    if not full:
        index={}
        for w in ws:
            # All constraints on fixed anchors follow from their signs and mutual order.
            sig=tuple((w[i],tuple(w[i+1:].count(str(j))%2 for j in range(7))) for i in anchors(w,False))
            index.setdefault(sig,[]).append(w)
        classes={v[0]:v for v in index.values()}
    else:classes={w:[w] for w in ws}
    with ProcessPoolExecutor(int(sys.argv[3]))as pool,(d/'answers.jsonl').open('w')as f:
        for i,(w,r,m) in enumerate(pool.map(solve,((w,full,limit) for w in classes),chunksize=1)):
            assert r in ('sat','unsat','unknown'),r
            print(json.dumps([w,r,m,classes[w]],separators=(',',':')),file=f,flush=True)
            if (i+1)%200==0:print(i+1,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
