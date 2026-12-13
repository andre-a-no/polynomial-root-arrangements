"""Reconstruct the stage-58 classification from the parent and the ordered certificates."""
from base58 import ROOT, PARENT, dataset, lines, signature
from waves58 import replay
from collections import Counter
import csv
import hashlib
import json


def proof_type(proof):
    if proof[0] == 'shape' and len(proof[1]) == 8 and proof[2] == -1:
        return 'degree_drop'
    return proof[0]


def classify(waves):
    known, original = dataset()
    assert all(w < w[::-1] for w in original)
    assert {w[::-1] for w in known} == known
    remainder = original.copy()
    methods = Counter()
    for wave in waves:
        assert wave and set(wave) <= remainder
        available = remainder | {w[::-1] for w in remainder}
        for word, (proof, expected) in wave.items():
            actual = replay(word, proof, known, available)
            assert type(expected) == int and actual == expected > 0, (word, proof, expected, actual)
            methods[proof_type(proof)] += 1
        remainder.difference_update(wave)
    def by_tail(words):
        return Counter(signature(v)[0] for w in words for v in (w, w[::-1]))
    previous = json.loads((PARENT/'summary.json').read_text())
    assert [previous[x] for x in ('lower','upper','gap')] == [104792,110094,5302]
    with (PARENT/'results/derivative_families.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    tails = {row['tail'] for row in rows}
    initial, remaining = by_tail(original), by_tail(remainder)
    certified = Counter(signature(w)[0] for w in known)
    assert len(rows) == len(tails) == 2706 and set(initial) | set(certified) <= tails
    table = ['tail\tcertified_oriented\tunknown_oriented\tstatus58\tstatus57']
    families = Counter()
    open_tails = set()
    for row in rows:
        t = row['tail']
        assert initial[t] == int(row['unknown_oriented']) and certified[t] == int(row['certified_oriented'])
        status = 'extends' if certified[t] else 'unresolved' if remaining[t] else 'does_not_extend'
        families[status] += 1
        if status == 'unresolved':
            open_tails.add(t)
        table.append('\t'.join([t, str(certified[t]), str(remaining[t]), status, row['status57']]))
    n_open = sum(any(signature(v)[0] in open_tails for v in (w, w[::-1])) for w in remainder)
    gap = 2*len(remainder)
    summary = dict(stage=58, lower=len(known), upper=len(known)+gap, gap=gap, gain=previous['gap']-gap,
                   remaining_canonical=len(remainder), canonical_exclusions=len(original-remainder),
                   canonical_realizations=0, methods=dict(sorted(methods.items())),
                   wave_sizes=list(map(len, waves)), family_status=dict(families), remaining_in_open_families=n_open)
    return summary, original-remainder, remainder, '\n'.join(table)+'\n'


def main():
    if not __debug__:
        raise RuntimeError('Run without python -O to enable all checks.')
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ',1)
        with (ROOT/name).open('rb') as f:
            assert hashlib.file_digest(f,'sha256').hexdigest() == digest, name
    from generic58 import check
    assert check() == json.loads((ROOT/'generic.json').read_text())
    r = ROOT/'results'
    waves = json.loads((r/'certificates.json').read_text())
    summary, excluded, remainder, families = classify(waves)
    assert summary == json.loads((ROOT/'summary.json').read_text())
    assert sorted(excluded) == lines(r/'excluded_canonical.txt.gz')
    assert sorted(remainder) == lines(r/'unresolved_canonical.txt.gz')
    assert families == (r/'derivative_families.tsv').read_text()
    print(json.dumps(summary,ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()
