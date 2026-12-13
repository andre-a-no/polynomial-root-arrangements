from base51 import *
from positive_checks import check_all
from heights_exact import get_cert
from controls import verify
records=[]
for w_and_r in sorted({s for f in (P/'numeric').glob('*.hits') for s in f.read_text().splitlines()}):
    w,*r=w_and_r.split(); c=get_cert(w,list(map(int,r)))
    if c:verify(w,c);records.append({'word':w,'certificate':c})
print('exact positive witnesses',check_all(records))
(P/'positive.jsonl').write_text(''.join(json.dumps(r,separators=(',',':'))+'\n' for r in records))
