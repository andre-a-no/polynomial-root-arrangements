import json,time,warnings,argparse
from .scaled_primitive import solve,ROOT
warnings.filterwarnings('ignore')
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--mode',type=int,default=0);a=ap.parse_args();out=ROOT/'results/stage5'
 keys=json.loads((ROOT/'results/stage4/primitive_keys.json').read_text());bad=set()
 for path in (ROOT/'results/stage4').glob('positive_primitive*.jsonl'):
  for line in path.read_text().splitlines():
   r=json.loads(line)
   if r['type']=='certificate':bad.add(tuple(r['key']))
 keys=[tuple(k) for k in keys if tuple(k) not in bad]
 configs=[(8,True,'highs-ipm',1),(8,True,'highs-ds',1),(10,False,'primal-ipm',1),(10,False,'primal-simplex',.5)]
 degree,products,method,rho=configs[a.mode]
 with (out/f'primitive_pilot_{a.mode}.jsonl').open('w') as f:
  for key in keys[:3]:
   cert,status,stats=solve(*key,degree,products,30,method,rho);row=dict(key=key,type='certificate' if cert else 'unsolved',status=status,**stats)
   if cert:row['certificate']=cert
   f.write(json.dumps(row,separators=(',',':'))+'\n');f.flush();print({k:v for k,v in row.items() if k!='certificate'},flush=True)
if __name__=='__main__':main()
