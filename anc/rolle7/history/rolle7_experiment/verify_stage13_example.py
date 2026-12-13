"""Verify one new exclusion, including the word and its reflection."""
from rolle7.stage13_common import *
from rolle7 import multinode_confluent as c,product_cone as p,deep_product_cover as d,all_marker_pairs as ap

def main():
 e=json.loads((OUT/'example_exclusion.json').read_text());w=e['word'];mode=e['mode'];key=freeze(mode,e['key'])
 assert e['reflection']==w[::-1] and w<w[::-1] and w in set(residual())
 for v in (w,w[::-1]):assert key in (ap.signatures_independent(v,pairs=ap.PAIRS) if mode=='two' else signatures(mode,v))
 E,B=c.constraints(mode,key,original=True)
 if e['method']=='transfer':c.verify(mode,key,e['certificate'])
 elif e['method']=='covers':d.verify_complete(E,B,c.nv(mode),e['tree'])
 else:p.verify(E,B,c.nv(mode),e['certificate'])
 result={'word':w,'reflection':w[::-1],'method':e['method'],'exact_identity_verified':True}
 (OUT/'example_check.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
if __name__=='__main__':main()
