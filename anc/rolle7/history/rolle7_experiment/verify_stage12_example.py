"""Check a concrete new exclusion, without numerical search."""
import json,gzip
from pathlib import Path
from rolle7.audit_stage12 import sig
from rolle7 import multinode as m,multinode_confluent as c,refined_cover as rc,three_markers as t
from rolle7.stage12_common import freeze
ROOT=Path(__file__).resolve().parent
def main():
 e=json.loads((ROOT/'results/stage12/example_exclusion.json').read_text());w=e['word'];mode=e['mode'];key=t.freeze(e['key']) if mode=='three' else freeze(mode,e['key'])
 assert e['reflection']==w[::-1] and w<w[::-1]
 with gzip.open(ROOT/'results/stage11/unresolved_canonical.txt.gz','rt') as f:assert w in {l.strip() for l in f}
 assert key in set(sig(mode,w,True)) and key in set(sig(mode,w[::-1],True))
 if e['method']=='covers':rc.verify(mode,key,e['tree'])
 elif e['method'] in ('transfer','remaining_pairs'):m.verify(mode,key,e['certificate'])
 else:c.verify(mode,key,e['certificate'])
 print(json.dumps({'word':w,'reflection':w[::-1],'method':e['method'],'exact_identity_verified':True}))
if __name__=='__main__':main()
