import argparse,json,time,warnings
from .anchor_model import ROOT
warnings.filterwarnings('ignore',message='Unrecognized options detected')
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--family',choices=('remainder','joint','tower','inflection','marker3','primitive10'),required=True);ap.add_argument('--degree',type=int,default=5);ap.add_argument('--seconds',type=float,default=5);ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=1);ap.add_argument('--limit',type=int,default=100000);ap.add_argument('--keys');ap.add_argument('--tag',default='full');a=ap.parse_args();out=ROOT/'results/stage5'
 if a.family=='inflection':
  from . import joint_inflections as module
  keys=[tuple(k) for k in json.loads((out/'inflection_targeted_keys.json').read_text())]
 elif a.family=='tower':
  from . import tower_remainders as module
  keys=[tuple(k) for k in json.loads((out/'tower_keys.json').read_text())]
 elif a.family in('remainder','joint'):
  from . import cubic_remainders,joint_cubic
  module=cubic_remainders if a.family=='remainder' else joint_cubic;keys=[tuple(k) for k in json.loads((out/'cubic_keys.json').read_text())]
 elif a.family=='marker3':
  from . import marker_primitive as module
  keys=[tuple(k) for k in json.loads((out/'marker_keys_j3.json').read_text())]
 else:
  from . import scaled_primitive as module
  keys=[tuple(k) for k in json.loads((out/'primitive_keys.json').read_text())]
 if a.keys:keys=[tuple(k) for k in json.loads((out/a.keys).read_text())]
 path=out/f'{a.family}_d{a.degree}_{a.tag}_{a.start}_{a.workers}.jsonl';selected=keys[a.start::a.workers];old=set();certs=failures=0;done=0
 if path.exists():
  for line in path.read_text().splitlines():
   r=json.loads(line);old.add(tuple(r['key']));certs+=r['type']=='certificate';failures+=r['status'] not in(0,2)
  done=len(old)
 prior=set()
 if a.family=='joint':
  for f in out.glob('remainder*.jsonl'):
   for line in f.read_text().splitlines():
    r=json.loads(line)
    if r['type']=='certificate':prior.add(tuple(r['key']))
 t=time.monotonic();stats={'family':a.family,'degree':a.degree,'done':done,'total':len(selected),'all_keys':len(keys),'certificates':certs,'numerical_failures':failures,'seconds':0.,'seconds_budget':a.seconds}
 if all(key in old for key in selected[:a.limit]) and path.with_suffix('.stats.json').exists():
  print(json.loads(path.with_suffix('.stats.json').read_text()),flush=True);return
 with path.open('a') as f:
  for key in selected[:a.limit]:
   if key in old:continue
   started=time.monotonic();extra={}
   if key in prior:cert=None;status=2;extra['previously_excluded']=True
   elif a.family=='primitive10':cert,status,extra=module.solve(*key,a.degree,False,a.seconds,'primal-simplex',.5)
   elif a.family=='marker3':cert,status=module.solve(key,a.degree)
   else:cert,status=module.solve(key,a.degree,a.seconds)
   row={'key':key,'type':'certificate' if cert else 'unresolved','status':status,'seconds':round(time.monotonic()-started,3),**extra}
   if cert:
    if a.family=='primitive10':
     from .primitive import verify
     verify(*key,cert)
    else:module.verify(key,cert)
    row['certificate']=cert;certs+=1
   if status not in(0,2):failures+=1
   f.write(json.dumps(row,separators=(',',':'))+'\n');f.flush();done+=1
   stats={'family':a.family,'degree':a.degree,'done':done,'total':len(selected),'all_keys':len(keys),'certificates':certs,'numerical_failures':failures,'seconds':round(time.monotonic()-t,2),'seconds_budget':a.seconds}
   if done%20==0:path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n');print(stats,flush=True)
 path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)
if __name__=='__main__':main()
