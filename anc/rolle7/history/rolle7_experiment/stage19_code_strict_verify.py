"""Strict contract for stage18 root-box certificates, followed by exact replay.

Historical verifiers are intentionally unchanged. This entry point rejects
nonpositive or inexact normalization grids, epsilon/boundary covers, malformed
marker metadata, and inconsistent completeness before mathematical replay.
It refuses optimized Python because the historical replay uses assertions.
"""
from collections import Counter
from pathlib import Path
import hashlib
import json

from rolle7.words import validate_word
from verify_stage18_tree import verify as replay_stage18


class VerificationError(ValueError):
    """A certificate violates the exact-cover contract."""


def require(condition, message):
    if not condition:
        raise VerificationError(message)


def validate_contract(record, require_complete=False):
    """Validate schema and completeness; this alone is NOT proof replay."""
    require(__debug__, "Exact replay requires Python without -O/-OO")
    require(type(require_complete) is bool, "require_complete must be bool")
    require(type(record) is dict, "record must be a dictionary")
    needed = {'grid', 'epsilon', 'tail', 'mean_sign', 'positive_marker',
              'negative_marker', 'complete', 'remaining_boxes', 'tree'}
    require(needed <= set(record), "missing required record fields")
    grid = record['grid']
    require(type(grid) is int and grid > 0, "grid must be a positive plain integer")
    require(type(record['epsilon']) is int and record['epsilon'] == 0,
            "this exact-cover schema requires integer epsilon=0")
    require(type(record['complete']) is bool, "complete must be bool")
    require(type(record['tail']) is str, "tail must be a string")
    try:
        validate_word(record['tail'], 6)
    except (ValueError, TypeError) as error:
        raise VerificationError("tail must be a valid strict degree-six Rolle word") from error
    require(type(record['mean_sign']) is int and record['mean_sign'] in (-1, 1),
            "mean_sign must be a plain integer in {-1,+1}")
    for name in ('positive_marker', 'negative_marker'):
        value = record[name]
        require(type(value) is int and 0 <= value < 21,
                name + " must be a plain integer in 0..20")
    require(record['positive_marker'] != record['negative_marker'],
            "positive and negative markers must differ")

    counts = Counter()
    nodes = 0
    stack = [record['tree']]
    while stack:
        node = stack.pop()
        nodes += 1
        require(type(node) is dict, "each tree node must be a dictionary")
        if 'kind' not in node:
            require(set(node) == {'axis', 'left', 'right'}, "malformed split node")
            require(type(node['axis']) is int and 0 <= node['axis'] < 4,
                    "split axis must be a plain integer in 0..3")
            stack.extend((node['left'], node['right']))
            continue
        kind = node['kind']
        require(type(kind) is str, "leaf kind must be a string")
        require(kind != 'boundary', "boundary leaves are unresolved, not exact exclusions")
        if kind in ('polynomial', 'centered_polynomial'):
            require(set(node) == {'kind', 'index'}, "malformed polynomial leaf")
            require(type(node['index']) is int and 0 <= node['index'] < 42,
                    "polynomial index must be a plain integer in 0..41")
        elif kind == 'derivative_order':
            require(set(node) == {'kind', 'edge'}, "malformed derivative-order leaf")
            require(type(node['edge']) is int and 0 <= node['edge'] < 20,
                    "derivative edge must be a plain integer in 0..19")
        else:
            require(kind in {'open', 'order_domain', 'bridge_direct', 'bridge_centered',
                             'critical_bridge_direct', 'critical_bridge_centered',
                             'height_direct', 'height_centered'}, "unknown leaf kind")
            require(set(node) == {'kind'}, "unexpected leaf fields")
        counts[kind] += 1

    remaining = record['remaining_boxes']
    require(type(remaining) is list, "remaining_boxes must be a list")
    require(len(remaining) == counts['open'], "remaining_boxes/open leaf count mismatch")
    require(record['complete'] == (counts['open'] == 0), "complete/open leaf mismatch")
    require(not require_complete or record['complete'], "a complete exclusion is required")
    for row in remaining:
        require(type(row) is dict and set(row) == {'box', 'depth', 'reason'},
                "malformed remaining-box record")
        require(type(row['depth']) is int and row['depth'] >= 0,
                "remaining-box depth must be a nonnegative plain integer")
        require(type(row['reason']) is dict and row['reason'] == {'kind': 'open'},
                "remaining-box reason must be open")
        box = row['box']
        require(type(box) in (tuple, list) and len(box) == 2, "box must have two corners")
        for corner in box:
            require(type(corner) in (tuple, list) and len(corner) == 4,
                    "box corners must have four coordinates")
            require(all(type(x) is int and 0 <= x <= grid for x in corner),
                    "box coordinates must be plain integers in [0,grid]")
        require(all(a <= b for a, b in zip(*box)), "box lower corner exceeds upper corner")
    require(nodes == 2 * sum(counts.values()) - 1, "invalid binary-tree node count")
    if 'statistics' in record:
        stats = record['statistics']
        require(type(stats) is dict, "statistics must be a dictionary")
        if 'nodes' in stats:
            require(type(stats['nodes']) is int and stats['nodes'] == nodes,
                    "statistics.nodes does not match the tree")
        for kind, count in counts.items():
            if kind in stats:
                require(type(stats[kind]) is int and stats[kind] == count,
                        "statistics leaf count does not match the tree: " + kind)
    return {'counts': dict(counts), 'nodes': nodes, 'open': counts['open'],
            'complete': record['complete']}


def verify(record, require_complete=False):
    contract = validate_contract(record, require_complete)
    result = replay_stage18(record, require_complete=require_complete)
    require(result['complete'] == contract['complete'] and result['open'] == contract['open'],
            "contract/replay completeness mismatch")
    for kind in set(contract['counts']) | set(result['counts']):
        require(contract['counts'].get(kind, 0) == result['counts'].get(kind, 0),
                "contract/replay leaf count mismatch: " + kind)
    return {**result, 'nodes': contract['nodes'], 'strict_contract': True}


def _unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate JSON object key: " + key)
        result[key] = value
    return result


def verify_file(path, require_complete=False):
    path = Path(path)
    raw = path.read_bytes()
    record = json.loads(raw, object_pairs_hook=_unique_object)
    return {'file': str(path), 'sha256': hashlib.sha256(raw).hexdigest(),
            **verify(record, require_complete)}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('files', nargs='+')
    parser.add_argument('--require-complete', action='store_true')
    args = parser.parse_args()
    for path in args.files:
        print(json.dumps(verify_file(path, args.require_complete), sort_keys=True), flush=True)
