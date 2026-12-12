"""Reproduce the accounting and exact finite covers of Stage45 (Python 3.10+)."""
import argparse,gzip,hashlib,json,subprocess,tempfile
from fractions import Fraction
from pathlib import Path
from controls import verify as verify_witness
from restore44 import stage44
from run import make_groups,run
from families import ledger

ROOT=Path(__file__).resolve().parent

def lines(path):
    with gzip.open(path,'rt') as f:return f.read().splitlines()

def main():
    if not __debug__:raise SystemExit("Run Python without -O or -OO")
    parser=argparse.ArgumentParser()
    parser.add_argument('--ledger-only',action='store_true',help='check hashes, words and counts without geometric replay')
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ',1);assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    weights=(41,216,27,272,27,216,41)
    for k in range(7):
        assert sum(Fraction(w,840)*Fraction(i,6)**k for i,w in enumerate(weights))==Fraction(1,k+1)
    summary=json.loads((ROOT/'summary.json').read_text())
    base,old=stage44((ROOT/'inputs/stage43.txt.gz').read_bytes())
    assert base==lines(ROOT/'inputs/stage44.txt.gz') and old==lines(ROOT/'inputs/stage44_excluded.txt.gz')
    assert len(base)==74819 and len(old)==224
    known=set()
    with gzip.open(ROOT/'inputs/witnesses.jsonl.gz','rt') as f:
        for record in map(json.loads,f):
            w=record['word'];assert w not in known
            if not args.ledger_only:verify_witness(w,record['certificate'])
            known.add(w)
    assert len(known)==52361 and not known.intersection(base) and not known.intersection(old)
    excluded=set();stages=[(64,old)]
    for item in summary['passes']:
        ws=lines(ROOT/item['words']);assert ws==sorted(set(ws)) and len(ws)==item['canonical']
        assert not excluded.intersection(ws) and not known.intersection(ws)
        candidates=set(base)-excluded
        if item['depth']==46:
            target=lines(ROOT/'results/target46.txt.gz')
            selection=json.loads((ROOT/'results/selection46.json').read_text())
            groups=make_groups(candidates)
            tails=set(selection['selected_tails'])
            assert selection['total_remaining']==len(candidates) and tails<=groups.keys()
            assert target==sorted(w for t in tails for w,_ in groups[t])
            assert len(target)==selection['input_words'] and len(tails)==item['tails']
            candidates=set(target)
        assert item['examined_canonical']==len(candidates) and set(ws)<=candidates
        assert item['oriented']==2*len(ws)
        excluded.update(ws);stages.append((item['depth'],ws))
    assert excluded<=set(base)
    assert sorted(excluded)==lines(ROOT/'results/excluded45.txt.gz')
    positive=set()
    with gzip.open(ROOT/'results/new_witnesses.jsonl.gz','rt') as f:
        for rec in map(json.loads,f):
            w=rec['word'];assert w<w[::-1] and w not in positive
            verify_witness(w,rec['certificate']);positive.add(w)
    assert positive<=set(base) and not positive.intersection(known|excluded)
    remaining=sorted(set(base)-excluded-positive)
    assert remaining==lines(ROOT/'results/unresolved_canonical.txt.gz')
    assert summary['new_excluded_oriented']==2*len(excluded)
    assert summary['new_realized_oriented']==2*len(positive)
    table,family_counts=ledger(ROOT/'inputs/stage43_derivative_families.tsv',known,lines(ROOT/'inputs/stage43.txt.gz'),base,positive,remaining)
    assert table==(ROOT/'results/derivative_families.tsv').read_text() and summary['derivative_families']==family_counts
    assert summary['lower']==2*(len(known)+len(positive)) and summary['gap']==2*len(remaining)
    assert summary['upper']==summary['lower']+summary['gap']==254360-2*len(excluded)
    assert summary['gain']==149638-summary['gap']==2*(len(excluded)+len(positive))
    if not args.ledger_only:
        subprocess.run(['g++','-std=c++17','-O3',str(ROOT/'replay.cpp'),'-o',str(ROOT/'replay')],check=True)
        with tempfile.TemporaryDirectory() as tmp:
            for i,(depth,words) in enumerate(stages):
                actual=run(words,Path(tmp)/str(i),depth,args.workers,'independent')
                assert actual==words,(i,set(words)-set(actual))
                print('Confirmed',len(actual),'canonical exclusions at depth',depth,flush=True)
    print(json.dumps({k:summary[k] for k in ('lower','upper','gap','gain','new_excluded_oriented','new_realized_oriented')}))

if __name__=='__main__':main()
