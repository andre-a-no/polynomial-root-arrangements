"""Reproduce the new certificates, exact remainder and derivative-family table."""
import argparse
import csv
import gzip
import json
import multiprocessing
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

from base72 import ROOT, PARENT, digest, lines, positives, signature
from strong57 import BOX, verified
from verify67 import check_one
from graph68 import replay

RESULTS = ROOT / "results"

def both(words):
    return set(words) | {w[::-1] for w in words}

def read_json(path):
    return json.loads(path.read_text())

def individual(row):
    from verify71 import individual as prior_individual
    w,method,proof=json.loads(gzip.decompress(row))
    assert method in ("R","reverse67")
    return prior_individual(row)

def graph(w,p,known,full):
    if p[0]=='reverse':w=w[::-1];p=p[1]
    if p[0].startswith(('arc_','bern_','exact_')):
        from graph72 import replay
    elif p[0]=='vertical':
        from vertical62 import replay
    elif p[0]=='drop71':
        from drop71 import replay
    elif p[0]=='finite2':
        from graph68 import replay
    else:
        from verify67 import replay_graph as replay
    return replay(w,p,known,full)

def compute(workers):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    known = positives()
    base = set(lines(PARENT / "results/unresolved_canonical.txt.gz"))
    prior = read_json(PARENT / "summary.json")
    assert len(known) == prior["lower"] == 104792
    assert len(base) == prior["remaining_canonical"] == 1522
    assert len(known) + 2 * len(base) == prior["upper"] == 107836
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
    alternate_steps=0
    alternate_words=set()
    with gzip.open(RESULTS / "alternate_orientation.jsonl.gz","rb") as stream:
        for record in stream:
            w,m,_=json.loads(record)
            assert w in rows and w not in alternate_words
            wm,main_method,_=json.loads(gzip.decompress(rows[w]))
            assert wm==w and {m,main_method}=={"R","reverse67"}
            assert m in ("R","reverse67")
            v,num=individual(gzip.compress(record))
            assert v==w
            alternate_words.add(w);alternate_steps+=num
    BOX.clear()
    assert counts.keys() == rows.keys()
    remaining.difference_update(rows)
    import bern72
    from control72 import check_graphs,audit_signs,check_subdivision
    bern72.valid.cache_clear();bern72.coverage.cache_clear();bern72.incompatible.cache_clear()
    bern72.AUDIT=set()
    graph_counts = []
    for wave in read_json(RESULTS / "graphs.json"):
        assert wave and wave.keys() <= remaining
        full = both(remaining)
        for word,(program, expected) in wave.items():
            count=graph(word,program,known,full)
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
    table = ["tail\tcertified_oriented\tunknown_oriented\tstatus72\tstatus71"]
    family_counts = Counter()
    open_tails = set()
    closed = []
    for row in families:
        tail = row["tail"]
        assert positive[tail] == int(row["certified_oriented"])
        assert old[tail] == int(row["unknown_oriented"])
        status = "extends" if positive[tail] else ("unresolved" if new[tail] else "does_not_extend")
        if status != row["status71"]:
            assert row["status71"] == "unresolved" and status == "does_not_extend"
            closed.append(tail)
        if status == "unresolved":
            open_tails.add(tail)
        family_counts[status] += 1
        table.append("\t".join((tail,str(positive[tail]),str(new[tail]),status,row["status71"])))
    open_pairs = sum(any(signature(v)[0] in open_tails for v in (w,w[::-1])) for w in remaining)
    summary = dict(stage=72,lower=len(known),upper=len(known)+2*len(remaining),gap=2*len(remaining),
                   gain=2*len(excluded),remaining_canonical=len(remaining),canonical_exclusions=len(excluded),
                   canonical_realizations=0,individual=len(counts),graph=sum(graph_counts),wave_sizes=graph_counts,
                   individual_methods=dict(methods),individual_check_steps=sum(counts.values()),
                   remaining_in_open_families=open_pairs,family_status=dict(family_counts),
                   newly_closed_oriented_families=closed)
    summary["alternate_orientation_checks"]=len(alternate_words)
    summary["alternate_orientation_steps"]=alternate_steps
    from control72 import check_sturm_cases
    summary["sturm_control_cases"]=check_sturm_cases()
    summary["sturm_checks"]=audit_signs(bern72.AUDIT)
    bern72.AUDIT=None
    summary["subdivision_checks"]=check_subdivision()
    from control72 import crossing_controls
    summary["crossing_controls"]=crossing_controls(read_json(RESULTS / "graphs.json"))
    summary["graph_controls"]=check_graphs(read_json(RESULTS / "graphs.json"),known,base,graph)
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
