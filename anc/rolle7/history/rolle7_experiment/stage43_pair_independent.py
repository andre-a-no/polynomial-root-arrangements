"""Stage43 fresh-ID adapter to the immutable Stage28 exact joint checker.

No leaf inequality, box geometry, or coverage rule is changed here. The old
Stage27 pilot checker accepts only twelve bookkeeping IDs. After validating
the distinct finite Stage43 namespace and primary condition, this adapter
normalizes that irrelevant metadata field in a deep copy. The original record
is never modified. Selection-rank/ID binding is checked against the frozen
Stage43 plan by the independent accounting and review programs.
"""
from copy import deepcopy
from pathlib import Path
import hashlib
import json

from stage19_code_strict_verify import require, _unique_object
from stage27_pair_independent import validate_pair
from stage28_pair_mean_independent import verify as legacy_verify

FIRST_INDEX = 1000012
STOP_INDEX = 1000076
LEGACY_INDEX = 1000000


def verify(record, require_complete=False):
    require(__debug__, 'exact replay requires Python without -O/-OO')
    require(type(record) is dict, 'record must be dictionary')
    require(type(require_complete) is bool, 'require_complete must be bool')
    index = record.get('index')
    require(type(index) is int and FIRST_INDEX <= index < STOP_INDEX,
            'fresh joint index must be a plain integer in 1000012..1000075')
    validate_pair(record)
    normalized = deepcopy(record)
    normalized['index'] = LEGACY_INDEX
    result = legacy_verify(normalized, require_complete=require_complete)
    return {**result, 'fresh_joint_index': index,
            'legacy_bookkeeping_index': LEGACY_INDEX,
            'verifier': 'joint_mean_fresh'}


def verify_file(path, require_complete=False):
    path = Path(path)
    raw = path.read_bytes()
    record = json.loads(raw, object_pairs_hook=_unique_object)
    return {'file': str(path), 'sha256': hashlib.sha256(raw).hexdigest(),
            **verify(record, require_complete=require_complete)}
