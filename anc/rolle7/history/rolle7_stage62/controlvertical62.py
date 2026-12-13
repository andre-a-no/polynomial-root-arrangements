"""Hold out 256 known realizable pairs and check both translation directions."""
from base62 import *
from vertical62 import replay
from control59 import select
def run():
    known,base=dataset();xs=select(known,base)
    held=xs|{w[::-1] for w in xs};full=base|{w[::-1] for w in base}|held
    known-=held
    for w in sorted(held):
        for sign in (-1,1):assert replay(w,['vertical',sign],known,full)==0,w
    return dict(withheld_pairs=len(xs),oriented_words=len(held),directions_per_word=2,false_exclusions=0)
if __name__=='__main__':print(json.dumps(run()),flush=True)
