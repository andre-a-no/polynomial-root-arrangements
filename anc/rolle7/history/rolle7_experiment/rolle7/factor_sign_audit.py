"""Compile and replay every saved factor-sign rejection using integer arithmetic."""
import json
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def verify_saved(realized):
    started = time.monotonic()
    out = ROOT / 'results/stage3'
    source = (out / 'factor_sign_full_input.txt').read_text().splitlines()
    if len(set(source)) != len(source):
        raise ValueError('Duplicate factor-sign input')
    sextic = sorted(json.loads((ROOT / 'data/certificates_n6.json').read_text()))
    if (ROOT / 'data/word_types_n6.txt').read_text().splitlines() != sextic:
        raise ValueError('Sextic type file differs from the source corpus')
    controls = (out / 'factor_sign_all_realizations.txt').read_text().splitlines()
    if len(controls) != len(set(controls)) or set(controls) != set(realized):
        raise ValueError('Factor-sign control corpus differs from all realizations')
    rejected = set()
    for kind, words, shards in [('full', source, 8), ('controls', controls, 4)]:
        for shard in range(shards):
            prefix = out / f'factor_sign_{kind}_{shard}_{shards}'
            stats = json.loads(prefix.with_suffix('.stats.json').read_text())
            expected = words[shard::shards]
            rows = prefix.with_suffix('.txt').read_text().splitlines()
            if stats['processed'] != len(expected) or stats['excluded_pairs'] != len(rows):
                raise ValueError('Incomplete factor-sign pass')
            if len(rows) != len(set(rows)) or not set(rows) <= set(expected):
                raise ValueError('Invalid factor-sign shard output')
            if kind == 'controls' and rows:
                raise ValueError('Factor-sign rule rejects a certified realization')
            rejected.update(rows)
    if rejected & set(realized):
        raise ValueError('Factor-sign rejection conflicts with a realization')
    # Rebuild from the archived source; no saved binary or LP status is trusted.
    with tempfile.TemporaryDirectory(prefix='rolle7-factor-sign-audit-') as tmp:
        directory = Path(tmp)
        executable = directory / 'factor_signs_exact'
        subprocess.run(['g++', '-O3', '-std=c++17', '-Wall', '-Wextra',
                        str(ROOT / 'factor_signs_exact.cpp'), '-o', str(executable)], check=True)
        input_path = directory / 'words.txt'
        input_path.write_text(''.join(w + '\n' for w in sorted(rejected)))
        types_path = directory / 'sextic.txt'
        types_path.write_text(''.join(w + '\n' for w in sextic))
        processes = []
        for shard in range(8):
            result_path = directory / f'replay_{shard}.txt'
            process = subprocess.Popen([str(executable), str(input_path), str(types_path),
                                        str(shard), '8', str(result_path)],
                                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            processes.append((process, result_path))
        recovered = set()
        processed = 0
        for process, result_path in processes:
            stdout, stderr = process.communicate()
            if process.returncode:
                raise RuntimeError('Integer factor-sign replay failed: ' + stderr)
            stats = json.loads(stdout)
            rows = result_path.read_text().splitlines()
            if stats['excluded_pairs'] != stats['processed'] or len(rows) != stats['processed']:
                raise ValueError('A saved rejection did not replay')
            processed += stats['processed']
            recovered.update(rows)
        if recovered != rejected or processed != len(rejected):
            raise ValueError('Factor-sign replay set mismatch')
    return rejected, {
        'input_pairs': len(source), 'control_pairs': len(controls),
        'rejected_pairs_replayed': len(rejected), 'full_pass': True,
        'seconds': round(time.monotonic() - started, 2),
    }
