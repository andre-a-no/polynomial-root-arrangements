"""Recreate the deterministic positive controls from existing exact witnesses."""
import json
from fractions import Fraction as F
from rolle7.stage13_common import ROOT,known_records
from rolle7 import ordered_root_boxes as b, primitive as p
from rolle7.witnesses import verify_witness

def normalized_box(word,cert,N):
 ends=cert['boundaries'];intervals=[(ends[j],ends[j+1]) for j,c in enumerate(word) if c=='1'];lower=[];upper=[]
 for a,c in intervals[1:-1]:
  # (r_i-r_0)/(r_5-r_0) increases in r_i and decreases in r_0,r_5.
  l=F(a-intervals[0][1],intervals[-1][1]-intervals[0][1])*N
  u=F(c-intervals[0][0],intervals[-1][0]-intervals[0][0])*N
  lower.append(max(0,l.numerator//l.denominator));upper.append(min(N,-(-u.numerator//u.denominator)))
 return tuple(lower),tuple(upper)

def main():
 known=known_records();words=sorted(known);N=2**20;records=[]
 for i in range(32):
  word=words[i*(len(words)-1)//31];cert=known[word];verify_witness(word,cert,7)
  tail,sign=p.signature(word);box=normalized_box(word,cert,N)
  reason,narrow=b.classify(tail,sign,box,N,0,'centered');assert reason is None,(word,reason)
  records.append({'word':word,'certificate':cert,'tail':tail,'mean_sign':sign,'grid':N,'box':box})
 (ROOT/'results/stage15/realized_controls.json').write_text(json.dumps(records,separators=(',',':'))+'\n')
 print('Accepted all',len(records),'exact realized controls')
if __name__=='__main__':main()
