from cover49 import *
from pathlib import Path
import zipfile,gzip,sys
ROOT=Path(__file__).resolve().parent
def inherited(root):
 reg=dictionary((root/'results/regional.tsv').read_text().splitlines());db=strips((root/'results/bands.tsv').read_text().splitlines())
 with zipfile.ZipFile(root/'stage47.zip') as z:old=set(gzip.decompress(z.read('rolle7_stage47/runs/inside.proved.gz')).decode().splitlines())
 return reg,old,db
def pass_run(name,source,search,checker,depth,budget,workers,reverse):
 r=ROOT;reg,old,db=inherited(r.parent/'input49/rolle7_stage48');rows=Path(source).read_text().splitlines()
 v=run(rows,reg,old,db,r/name,r/search,depth,budget,workers,False,reverse)
 run(v,reg,old,db,r/(name+'_checked'),r/checker,depth,0,workers,True,reverse)
if __name__=='__main__':
 name,source,search,checker,d,b,j,rev=sys.argv[1:];pass_run(name,source,search,checker,int(d),int(b),int(j),bool(int(rev)))
