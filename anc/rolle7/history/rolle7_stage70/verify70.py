"""Reproduce the new certificates, exact remainder and derivative-family table."""
import argparse
import csv
import gzip
import json
import multiprocessing
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

from base70 import ROOT, PARENT, digest, lines, positives, signature
from strong57 import BOX, verified
from verify67 import check_one
import contact70
import graph70

RESULTS = ROOT / "results"

def both(words):
    return set(words) | {w[::-1] for w in words}

def read_json(path):
    return json.loads(path.read_text())

def individual(row):
    w, method, proof = json.loads(gzip.decompress(row))
    assert method in ("R","reverse67","support66")
    if method == "reverse67":
        assert proof[0] in ("R","support66")
    count = check_one([w, method, proof])
    assert type(count) is int and count > 0, w
    return w, count

def contact_check(packed):
    word,i,j,proof=json.loads(gzip.decompress(packed))
    n=contact70.replay(word,i,j,proof)
    assert type(n) is int and n>0
    return n

def compute(workers):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    known = positives()
    base = set(lines(PARENT / "results/unresolved_canonical.txt.gz"))
    prior = read_json(PARENT / "summary.json")
    assert len(known) == prior["lower"] == 104792
    assert len(base) == prior["remaining_canonical"] == 1561
    assert len(known) + 2 * len(base) == prior["upper"] == 107914
    assert known == both(known) and known.isdisjoint(both(base))
    assert all(w < w[::-1] for w in base)
    remaining = set(base)
    rows = {}
    methods = Counter()
    with gzip.open(RESULTS / "individual.jsonl.gz","rb") as stream:
        for line in stream:
            w, method, proof = json.loads(line)
            assert w in remaining and w not in rows
            methods[method] += 1
            rows[w] = gzip.compress(line,compresslevel=1,mtime=0)
    BOX.clear()
    verified(set(rows))
    if workers == 1:
        counts = dict(map(individual,rows.values()))
    else:
        with ProcessPoolExecutor(workers,mp_context=multiprocessing.get_context("fork")) as pool:
            counts = dict(pool.map(individual,rows.values()))
    BOX.clear()
    assert counts.keys() == rows.keys()
    remaining.difference_update(rows)
    contacts={}
    with gzip.open(RESULTS / "contacts.jsonl.gz","rb") as stream:
        for line in stream:
            word,i,j,proof=json.loads(line)
            assert word in base and (word,i,j) not in contacts
            assert j==i+1 and abs(int(word[i])-int(word[j]))>=2 or j==i+2 and word[i:j+1]=="010"
            contacts[word,i,j]=gzip.compress(line,compresslevel=1,mtime=0)
    BOX.clear()
    verified({w for w,i,j in contacts})
    if workers==1:
        steps=sum(map(contact_check,contacts.values()))
    else:
        with ProcessPoolExecutor(workers,mp_context=multiprocessing.get_context("fork")) as pool:
            steps=sum(pool.map(contact_check,contacts.values()))
    BOX.clear()
    assert contact70.generic()==21
    from control70 import run as controls
    control_chambers,control_rows=controls()
    blocked=contact70.walls(contacts)
    graph_counts=[]
    for wave in read_json(RESULTS / "graphs.json"):
        assert wave and wave.keys()<=remaining
        full=known|both(remaining)
        for word,(direction,count) in wave.items():
            assert type(count) is int and count>0
            if type(direction) is int:
                assert direction in (-1,1)
                n=contact70.graph(word,direction,known,full,blocked)
            else:
                p=direction
                if p[0]=="reverse":
                    word=word[::-1];p=p[1]
                assert p[0]=="finite2"
                n=graph70.replay(word,p,known,full-known,lambda v,i,j:(v,i,j) in blocked)
            assert n==count,word
        graph_counts.append(len(wave))
        remaining.difference_update(wave)
    full=known|both(remaining)
    assert all(not contact70.graph(w,d,known,full,blocked) for w in remaining for d in (-1,1))
    from random import Random
    witness_pairs=sorted(w for w in known if w<w[::-1])
    adjacent={min(w,w[::-1]) for w,i,j in blocked if w in known}
    rng=Random(7009)
    held=set(rng.sample(sorted(adjacent),min(128,len(adjacent))))
    held.update(rng.sample(sorted(set(witness_pairs)-held),256-len(held)))
    held=both(held)
    assert len(held)==512
    training=known-held
    control_full=known|both(base)
    for w in held:
        for d in (-1,1):
            assert not contact70.graph(w,d,training,control_full,blocked),w
    excluded = base - remaining
    assert len(excluded) == len(counts) + sum(graph_counts)
    frequencies = lambda ws: Counter(signature(v)[0] for v in ws)
    positive, old, new = frequencies(known), frequencies(both(base)), frequencies(both(remaining))
    with (PARENT / "results/derivative_families.tsv").open() as stream:
        families = list(csv.DictReader(stream,delimiter="\t"))
    tails = {row["tail"] for row in families}
    assert len(tails) == len(families) == 2706 and set(positive) | set(old) <= tails
    table = ["tail\tcertified_oriented\tunknown_oriented\tstatus70\tstatus69"]
    family_counts = Counter()
    open_tails = set()
    closed = []
    for row in families:
        tail = row["tail"]
        assert positive[tail] == int(row["certified_oriented"])
        assert old[tail] == int(row["unknown_oriented"])
        status = "extends" if positive[tail] else ("unresolved" if new[tail] else "does_not_extend")
        if status != row["status69"]:
            assert row["status69"] == "unresolved" and status == "does_not_extend"
            closed.append(tail)
        if status == "unresolved":
            open_tails.add(tail)
        family_counts[status] += 1
        table.append("\t".join((tail,str(positive[tail]),str(new[tail]),status,row["status69"])))
    open_pairs = sum(any(signature(v)[0] in open_tails for v in (w,w[::-1])) for w in remaining)
    summary = dict(stage=70,lower=len(known),upper=len(known)+2*len(remaining),gap=2*len(remaining),
                   rational_control_chambers=control_chambers,rational_control_rows=control_rows,held_out_orientations=len(held),held_out_vertical_checks=2*len(held),contacts=len(contacts),contact_check_steps=steps,gain=2*len(excluded),remaining_canonical=len(remaining),canonical_exclusions=len(excluded),
                   canonical_realizations=0,individual=len(counts),graph=sum(graph_counts),wave_sizes=graph_counts,
                   individual_methods=dict(methods),individual_check_steps=sum(counts.values()),
                   remaining_in_open_families=open_pairs,family_status=dict(family_counts),
                   newly_closed_oriented_families=closed)
    return summary, counts, sorted(excluded), sorted(remaining), "\n".join(table)+"\n"

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=2)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        checksum, name = line.split("  ",1)
        assert digest(ROOT / name) == checksum, name
    s,c,x,r,f = compute(args.workers)
    assert s == read_json(ROOT / "summary.json") and c == read_json(RESULTS / "individual_counts.json")
    assert x == lines(RESULTS / "excluded_canonical.txt.gz") and r == lines(RESULTS / "unresolved_canonical.txt.gz")
    assert f == (RESULTS / "derivative_families.tsv").read_text()
    print(json.dumps(s,ensure_ascii=False,indent=2))

if __name__ == "__main__":
    main()
