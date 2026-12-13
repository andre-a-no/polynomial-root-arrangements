"""Check a concrete NEW branch exclusion; it is not a whole-word exclusion."""
import json
from rolle7.stage13_common import ROOT,freeze
from rolle7 import multinode_confluent as c,refined_cover as r,square_cone as sq
from rolle7.audit_stage14 import leaves,read_rows
OUT=ROOT/'results/stage14'
def main():
 choices=[]
 for f in sorted(OUT.glob('covers_[0-9].jsonl')):
  for ref,row in read_rows(f):
   for path,leaf in leaves(row['tree']):
    if 'square_certificate' in leaf and leaf['square_certificate']['squares']:choices.append((len(path),row['ordinal'],path,ref,row,leaf))
 _,ordinal,path,ref,row,leaf=min(choices,key=lambda v:v[:4]);E,B=c.constraints('one',freeze('one',row['key']),original=True);nv=6;tree=row['tree'];splits=[]
 for branch in path:
  i,j,ratio=tree['i'],tree['j'],tree['ratio'];splits.append({'i':i,'j':j,'ratio':ratio,'branch':branch});E=r.transform(E,nv,i,j,ratio,branch);B=r.transform(B,nv,i,j,ratio,branch);nv-=branch=='equal';tree=tree[branch]
 sq.verify(E,B,nv,leaf['square_certificate'])
 result={'source_reference':ref,'cover_ordinal':ordinal,'key':row['key'],'splits':splits,'certificate':leaf['square_certificate'],'exact_identity_verified':True,'whole_class_excluded':False}
 (OUT/'example_partial_exclusion.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k not in ('key','certificate','splits')}))
if __name__=='__main__':main()
