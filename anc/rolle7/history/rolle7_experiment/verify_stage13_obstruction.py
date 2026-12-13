"""Bind the 108 one-marker obstructions to exact previous realizations."""
from rolle7.stage13_common import *
from rolle7.witnesses import verify_witness
from rolle7.search import reflected

def main():
 known=known_records();family=json.loads((OUT/'family_words.json').read_text());witness_for={}
 for w in sorted(known):
  for k in signatures('one',w):witness_for.setdefault(k,w)
 indices=[i for i,w in enumerate(family) if all(k in witness_for for k in signatures('one',w))]
 assert indices==json.loads((OUT/'one_family_uncovered.json').read_text())[0] and len(indices)==108
 records=[];used=set()
 for i in indices:
  projections=[]
  for k in sorted(signatures('one',family[i])):
   witness=witness_for[k];assert k in signatures('one',witness);used.add(witness)
   projections.append({'key':k,'realized_word':witness})
  records.append({'target_word':family[i],'projections':projections})
 for w in sorted(used):verify_witness(w,known[w],7);verify_witness(w[::-1],reflected(known[w]),7)
 result={'target_words':len(records),'distinct_realized_controls':len(used),'all_control_witnesses_checked_exactly':True,'records':records}
 (OUT/'one_marker_obstruction.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:v for k,v in result.items() if k!='records'}))
if __name__=='__main__':main()
