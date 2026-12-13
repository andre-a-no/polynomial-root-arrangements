"""Portable exact verification of the stage43 increment (standard library).

Replays all new accepted covers through the strict contract. Verifies every new ledger entry and exact realization,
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
OUT = ROOT / 'results/stage43'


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
    assert method in ('stage18_strict', 'critical_identity', 'implicit_sensitivity', 'general_critical', 'reflected_sensitivity', 'mean_marker', 'combined_critical', 'general_sensitivity', 'joint_sensitivity', 'joint_component_sensitivity', 'joint_mean_sensitivity','joint_order_sensitivity','general_order_sensitivity','general_order_oscillation','joint_order_oscillation','general_order_refined_grid','general_order_precise','joint_mean_fresh'), 'unknown verifier'
    if method == 'joint_mean_fresh':
        assert record['condition_kind']==item['condition_kind']=='joint_noncritical'
        from stage43_pair_independent import verify as replay
    elif method == 'general_order_precise':
        assert record.get('condition_kind') != 'joint_noncritical'
        from stage36_precision_independent import verify as replay
    elif method == 'general_order_refined_grid':
        assert record.get('condition_kind') != 'joint_noncritical'
        from stage35_grid_independent import verify as replay
    elif method == 'general_order_oscillation':
        assert record.get('condition_kind') != 'joint_noncritical'
        from stage34_order_independent import verify as replay
    elif method == 'joint_order_oscillation':
        assert record['condition_kind']==item['condition_kind']=='joint_noncritical'
        from stage34_pair_independent import verify as replay
    elif method == 'general_order_sensitivity':
        assert record.get('condition_kind') != 'joint_noncritical'
        from stage33_order_independent import verify as replay
    elif method == 'joint_order_sensitivity':
        assert record['condition_kind']==item['condition_kind']=='joint_noncritical'
        from stage31_order_independent import verify as replay
    elif method == 'joint_mean_sensitivity':
        assert record['condition_kind']==item['condition_kind']=='joint_noncritical'
        from stage28_pair_mean_independent import verify as replay
    elif method == 'joint_component_sensitivity':
        assert record['condition_kind']==item['condition_kind']=='joint_noncritical'
        from stage27_pair_component_independent import verify as replay
    elif method == 'joint_sensitivity':
        assert record['condition_kind']==item['condition_kind']=='joint_noncritical'
        from stage27_pair_independent import verify as replay
    elif method == 'general_sensitivity':
        from stage24_method_independent import verify as replay
    elif method == 'combined_critical':
        from stage23_method_independent import verify as replay
    elif method == 'implicit_sensitivity':
        from stage20_method_independent import verify as replay
    elif method == 'mean_marker':
        from stage22_mean_independent import verify as replay
    elif method == 'reflected_sensitivity':
        from stage22_method_independent import verify as replay
    elif method == 'general_critical':
        from stage21_general_independent import verify as replay
    elif method == 'critical_identity':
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
    old = read(ROOT / 'results/stage42/summary.json')
    summary = read(OUT / 'summary.json')
    index = read(OUT / 'certificate_index.json')
    items = index['certificates']
    assert len({r['file'] for r in items}) == len(items)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        checked = list(pool.map(check, items))
    records = {item['file']: (item, record, proof) for item, record, proof in checked}
    with gzip.open(ROOT / 'results/stage42/unresolved_canonical.txt.gz', 'rt') as f:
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
        assert row['supporting_files'] and len(row['supporting_files']) == len(set(row['supporting_files']))
        assert row['file'] == row['supporting_files'][0]
        primary = records[row['file']][0]
        assert row['certificate_index'] == primary['index'] and row['sha256'] == primary['sha256']
        for name in row['supporting_files']:
            item, record, proof = records[name]
            k = key(w)
            assert k == (record['tail'], record['mean_sign'])
            oriented = w if signature(w) == k else w[::-1]
            signs = [(-1) ** oriented[i + 1:].count('0')
                     for i, label in enumerate(oriented) if label != '0']
            assert signs[record['positive_marker']] == 1 and signs[record['negative_marker']] == -1
            members[name].add(w)
    previous_by_key = {}
    for w in previous:
        previous_by_key.setdefault(key(w), set()).add(w)
    leaves = Counter()
    for item in index['certificates']:
        record, proof = records[item['file']][1:]
        expected = set()
        k = (record['tail'], record['mean_sign'])
        for w in previous_by_key[k]:
            v = w if signature(w) == k else w[::-1]
            signs = [(-1) ** v[i + 1:].count('0') for i, ch in enumerate(v) if ch != '0']
            if signs[record['positive_marker']] == 1 and signs[record['negative_marker']] == -1:
                expected.add(w)
        assert members[item['file']] == set(record['covered_words']) == expected
        assert len(record['covered_words']) == len(expected)
        leaves.update(proof['counts'])
    from stage30_realization_merge import collect
    source_index=read(OUT/'realization_sources.json')
    expected_sources=[f'results/stage43/{branch}/certificates_n7_new.jsonl.gz'
                      for branch in ('agent_realize',)]
    assert [r['file'] for r in source_index['files']]==expected_sources, 'the exact realization source is required'
    merged=collect(ROOT,source_index['files'],residual=previous,excluded=words)
    assert merged['sources']==source_index['files']
    provenance=[json.loads(line,object_pairs_hook=_unique_object) for line in (OUT/'realization_provenance.jsonl').read_text().splitlines()]
    assert provenance==merged['provenance']
    assert summary['realization_certificate_incidences']==merged['certificate_incidences']
    assert summary['duplicate_realization_proposals']==merged['duplicate_certificates']
    assert summary['realization_source_oriented_words']=={r['file']:r['oriented_witnesses'] for r in merged['sources']}
    realized = set()
    with gzip.open(OUT / 'certificates_n7_new.jsonl.gz', 'rt') as f:
        for line in f:
            row = json.loads(line)
            w, cert = row['word'], row['certificate']
            assert w < w[::-1] and w in previous and w not in realized and w not in words
            verify_witness(w, cert, 7)
            verify_witness(w[::-1], reflect(cert), 7)
            assert cert==merged['witnesses'][w], 'consolidated certificate is not the preferred source'
            realized.add(w)
    assert realized==set(merged['witnesses'])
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
    assert dict(leaves) == summary['verified_new_complete_leaf_counts']
    assert sum(map(len, members.values())) == summary['word_certificate_incidences'] == index['word_certificate_incidences']
    print(json.dumps({'verified_new_complete_covers': len(index['certificates']),
                      'new_closed_leaves': sum(leaves.values()),
                      'new_excluded_oriented_words': len(words) * 2,
                      'new_realized_oriented_words': len(realized) * 2,
                      'remaining_oriented_words': len(rest_rows) * 2,
                      'seconds': round(time.monotonic() - started, 3)}, indent=2))


if __name__ == '__main__':
    main()
