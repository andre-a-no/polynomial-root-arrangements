"""Reproduce the new certificates, exact remainder and derivative-family table."""
import argparse
import csv
import gzip
import json
import multiprocessing
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

from base69 import ROOT, PARENT, digest, lines, positives, signature
from strong57 import BOX, verified
from verify67 import check_one
from graph68 import replay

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

def compute(workers):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    known = positives()
    base = set(lines(PARENT / "results/unresolved_canonical.txt.gz"))
    prior = read_json(PARENT / "summary.json")
    assert len(known) == prior["lower"] == 104792
    assert len(base) == prior["remaining_canonical"] == 1575
    assert len(known) + 2 * len(base) == prior["upper"] == 107942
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
    graph_counts = []
    for wave in read_json(RESULTS / "graphs.json"):
        assert wave and wave.keys() <= remaining
        full = both(remaining)
        for word,(program, expected) in wave.items():
            w = word
            if program[0] == "reverse":
                w = word[::-1]
                program = program[1]
            assert program[0] == "finite2"
            count = replay(w,program,known,full)
            assert count == expected and count > 0, word
        graph_counts.append(len(wave))
        remaining.difference_update(wave)
    excluded = base - remaining
    assert len(excluded) == len(counts) + sum(graph_counts)
    frequencies = lambda ws: Counter(signature(v)[0] for v in ws)
    positive, old, new = frequencies(known), frequencies(both(base)), frequencies(both(remaining))
    with (PARENT / "results/derivative_families.tsv").open() as stream:
        families = list(csv.DictReader(stream,delimiter="\t"))
    tails = {row["tail"] for row in families}
    assert len(tails) == len(families) == 2706 and set(positive) | set(old) <= tails
    table = ["tail\tcertified_oriented\tunknown_oriented\tstatus69\tstatus68"]
    family_counts = Counter()
    open_tails = set()
    closed = []
    for row in families:
        tail = row["tail"]
        assert positive[tail] == int(row["certified_oriented"])
        assert old[tail] == int(row["unknown_oriented"])
        status = "extends" if positive[tail] else ("unresolved" if new[tail] else "does_not_extend")
        if status != row["status68"]:
            assert row["status68"] == "unresolved" and status == "does_not_extend"
            closed.append(tail)
        if status == "unresolved":
            open_tails.add(tail)
        family_counts[status] += 1
        table.append("\t".join((tail,str(positive[tail]),str(new[tail]),status,row["status68"])))
    open_pairs = sum(any(signature(v)[0] in open_tails for v in (w,w[::-1])) for w in remaining)
    summary = dict(stage=69,lower=len(known),upper=len(known)+2*len(remaining),gap=2*len(remaining),
                   gain=2*len(excluded),remaining_canonical=len(remaining),canonical_exclusions=len(excluded),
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
