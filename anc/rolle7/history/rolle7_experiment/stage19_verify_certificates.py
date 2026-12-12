"""Portable exact verification of the stage19 increment (standard library).

Replays the 41 accepted stage18 covers through the strict contract, then all
new accepted covers. Verifies every new ledger entry and exact realization,
and reconciles the inherited and resulting residual sets. Earlier global
classification results are inherited assumptions, not reproved here.
"""
from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import argparse
import gzip
import hashlib
import json
import time

from rolle7.primitive import signature
from rolle7.words import validate_word
from rolle7.witnesses import verify_witness
from stage19_code_strict_verify import verify, _unique_object

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results/stage19'


def read(path):
    return json.loads(path.read_text(), object_pairs_hook=_unique_object)


def key(word):
    t, s = signature(word)
    return min((t, s), (t[::-1], -s))


def check(item):
    path = ROOT / item['file']
    raw = path.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == item['sha256']
    record = json.loads(raw, object_pairs_hook=_unique_object)
    assert all(record[k] == item[k] for k in
               ('index', 'tail', 'mean_sign', 'positive_marker', 'negative_marker'))
    method = item.get('verifier', 'stage18_strict')
    assert method in ('stage18_strict', 'critical_identity'), 'unknown verifier'
    if method == 'critical_identity':
        from stage19_refine_verify_curvature import verify as replay
    else:
        replay = verify
    proof = replay(record, require_complete=True)
    return item, record, proof


def reflect(cert):
    result = dict(cert)
    result['boundaries'] = [-x for x in reversed(cert['boundaries'])]
    if 'roots' in cert:
        result['roots'] = [-x for x in reversed(cert['roots'])]
    else:
        result['coefficients'] = [(-1) ** i * a for i, a in enumerate(cert['coefficients'])]
    return result


def main():
    if not __debug__:
        raise RuntimeError('Use Python without -O/-OO')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    started = time.monotonic()
    for line in (ROOT / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
    old = read(ROOT / 'results/stage18/summary.json')
    summary = read(OUT / 'summary.json')
    old_index = read(ROOT / 'results/stage18/certificate_index.json')['certificates']
    index = read(OUT / 'certificate_index.json')
    items = old_index + index['certificates']
    assert len({r['file'] for r in items}) == len(items)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        checked = list(pool.map(check, items))
    records = {item['file']: (item, record, proof) for item, record, proof in checked}
    old_counts = Counter()
    for item in old_index:
        old_counts.update(records[item['file']][2]['counts'])
    assert len(old_index) == 41 and sum(old_counts.values()) == 377959
    assert old_counts['open'] == old_counts['boundary'] == 0
    with gzip.open(ROOT / 'results/stage18/unresolved_canonical.txt.gz', 'rt') as f:
        previous = {w.strip() for w in f}
    assert len(previous) * 2 == old['unresolved_words']
    ledger = [json.loads(line) for line in (OUT / 'exclusion_ledger.jsonl').read_text().splitlines()]
    words, members = set(), {r['file']: set() for r in index['certificates']}
    for row in ledger:
        w = row['word']
        validate_word(w, 7)
        validate_word(w[::-1], 7)
        assert w < w[::-1] and w in previous and w not in words
        words.add(w)
        item, record, proof = records[row['file']]
        assert row['file'] in members and row['certificate_index'] == record['index']
        assert row['sha256'] == item['sha256']
        k = key(w)
        assert k == (record['tail'], record['mean_sign'])
        oriented = w if signature(w) == k else w[::-1]
        signs = [(-1) ** oriented[i + 1:].count('0')
                 for i, label in enumerate(oriented) if label != '0']
        assert signs[record['positive_marker']] == 1 and signs[record['negative_marker']] == -1
        members[row['file']].add(w)
    leaves = Counter()
    for item in index['certificates']:
        record, proof = records[item['file']][1:]
        assert members[item['file']] == set(record['covered_words'])
        assert len(record['covered_words']) == len(members[item['file']])
        leaves.update(proof['counts'])
    realized = set()
    with gzip.open(OUT / 'certificates_n7_new.jsonl.gz', 'rt') as f:
        for line in f:
            row = json.loads(line)
            w, cert = row['word'], row['certificate']
            assert w < w[::-1] and w in previous and w not in realized and w not in words
            verify_witness(w, cert, 7)
            verify_witness(w[::-1], reflect(cert), 7)
            realized.add(w)
    with gzip.open(OUT / 'unresolved_canonical.txt.gz', 'rt') as f:
        rest_rows = [w.strip() for w in f]
    assert len(rest_rows) == len(set(rest_rows))
    assert set(rest_rows) == previous - words - realized
    assert len(words) * 2 == index['oriented_exclusions'] == summary['newly_excluded_words']
    assert len(realized) * 2 == summary['new_realizations']
    assert old['certified_realizations'] + len(realized) * 2 == summary['certified_realizations']
    assert old['upper_bound_conditional_on_degree6_completeness'] - len(words) * 2 == summary['upper_bound_conditional_on_degree6_completeness']
    assert len(rest_rows) * 2 == summary['unresolved_words']
    assert summary['certified_realizations'] + summary['unresolved_words'] == summary['upper_bound_conditional_on_degree6_completeness']
    assert leaves['open'] == leaves['boundary'] == 0
    print(json.dumps({'verified_previous_complete_covers': len(old_index),
                      'verified_new_complete_covers': len(index['certificates']),
                      'new_closed_leaves': sum(leaves.values()),
                      'new_excluded_oriented_words': len(words) * 2,
                      'new_realized_oriented_words': len(realized) * 2,
                      'remaining_oriented_words': len(rest_rows) * 2,
                      'seconds': round(time.monotonic() - started, 3)}, indent=2))


if __name__ == '__main__':
    main()
