"""Fix a further, cost-bounded list of derivative tails before the depth-46 pass."""
import json
from fractions import Fraction
from pathlib import Path
from run import make_groups
R=Path(__file__).resolve().parent
def main():
    directory=R/'discovery40'
    stats={s[0]:tuple(map(int,s[1:])) for p in directory.glob('*.log') for line in p.read_text().splitlines() if (s:=line.split()) and len(s)==4}
    remaining=(R/'output/after40.txt').read_text().splitlines()
    groups=make_groups(remaining)
    eligible=sorted((t for t in groups if stats[t][2]<=400000),key=lambda t:(-Fraction(len(groups[t]),stats[t][2]+8000),t))
    budget=0;selected=[]
    for t in eligible:
        if budget+stats[t][2]>14000000:continue
        selected.append(t);budget+=stats[t][2]
    selected=set(selected)
    rows=sorted(w for t in selected for w,m in groups[t])
    (R/'output/target46.txt').write_text(''.join(w+'\n' for w in rows))
    (R/'output/selection46.json').write_text(json.dumps({'depth':46,'input_words':len(rows),'selected_tails':sorted(selected),'max_old_nodes_per_tail':400000,'sum_old_nodes_cap':14000000,'sum_old_nodes':budget,'ranking':'descending current words/(depth40 nodes+8000), then tail','total_remaining':len(remaining)},indent=2)+'\n')
    print(len(selected),'tails,',len(rows),'words',flush=True)
if __name__=='__main__':main()
