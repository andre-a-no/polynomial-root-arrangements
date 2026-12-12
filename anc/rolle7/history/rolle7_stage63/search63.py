"""Find and verify an exclusion for a canonical word from the stage-62 remainder."""
from base63 import dataset
from audit63 import check_one
from strong57 import verified
from grid60 import grid
import argparse,json,sys
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('words',nargs='+')
    parser.add_argument('--method',choices=('moments','rank','quadrature','integral','ratios','reciprocal','tangent','bridge','slice'),default='rank')
    parser.add_argument('--grid',choices=(256,512,1024,2048),type=int,default=1024)
    parser.add_argument('--depth',type=int,default=4);parser.add_argument('--rounds',type=int,default=5)
    parser.add_argument('--subrounds',type=int,default=3)
    parser.add_argument('--nodes',type=int,default=80)
    a=parser.parse_args();_,base=dataset();ws=list(dict.fromkeys(a.words))
    if not set(ws)<=base:parser.error('word outside stage-62 canonical remainder')
    if min(a.depth,a.rounds,a.subrounds)<0:parser.error('negative search budget')
    import rank62,windows62,corner62,marked57
    verified(set(ws))
    for w in ws:
        if a.method=='moments':
            m='G'
            with grid(a.grid):tree=marked57.run(w,a.depth,a.rounds,a.subrounds)
            p=[a.grid,tree] if tree else None
        elif a.method in ('ratios','bridge','slice'):
            import cone63,bridge63,slice63
            if a.method=='slice':m,p='S',slice63.search(w,a.nodes,a.rounds)
            elif a.method=='bridge':m,p='B',bridge63.test(w,'lp',a.nodes)
            else:m,p='C',cone63.test(w,'lp',a.nodes)
        else:
            import native63,tangent63
            m,module={'reciprocal':('N',native63),'tangent':('T',tangent63),'rank':('R',rank62),'quadrature':('W',windows62),'integral':('E',corner62)}[a.method]
            p=module.search(w,a.grid,a.depth,a.rounds,a.subrounds)
        if p:
            case=[w,m,p];assert check_one(case)>0;print(json.dumps(case,separators=(',',':')),flush=True)
        else:print(w,'budget exhausted',file=sys.stderr,flush=True)
if __name__=='__main__':main()
