"""Cross-stage accounting. No numerical solver and no inference from failed searches."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
SIX = HERE.parent / "rolle6_artifact"
sys.path.insert(0, str(SIX))
from rolle6.witnesses import verify_collection
from rolle6.words import count_words, derivative_word, kostov_shapiro_admissible
from final import lower85


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sextics(report=None):
    words = verify_collection(SIX / "data/certificates_n6.json", 6)
    require(len(words) == 2706 and {t[::-1] for t in words} == words, "sextic corpus")
    if report:
        rows = json.loads(report.read_text())["realizable_words"]
        require(len(rows) == len(words) and set(rows) == words, "sextic replay disagrees")
    return words


def lifts(tail):
    shifted = "".join(str(int(c) + 1) for c in tail)
    roots = [i for i, c in enumerate(tail) if c == "0"]
    slots = [range(i + 1, j + 1) for i, j in itertools.pairwise(roots)]
    for indices in itertools.product(*slots):
        cuts = (0, *indices, len(tail))
        yield "0" + "0".join(shifted[i:j] for i, j in itertools.pairwise(cuts)) + "0"


def candidates(tails):
    result = set()
    raw = kept = 0
    for t in tails:
        for w in lifts(t):
            raw += 1
            if kostov_shapiro_admissible(w, 7):
                kept += 1
                if w < w[::-1]:
                    result.add(w)
    counts = count_words(7), raw, kept, len(result)
    require(counts == (23178480, 1961720, 1926986, 963493), counts)
    print("formal, lifted, filtered, pairs:", *counts, flush=True)
    return result


def unique(words, name):
    seen = set()
    for w in words:
        require(w not in seen and len(w) == 28 and w < w[::-1], f"{name}: {w!r}")
        seen.add(w)
    return seen


def records(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as f:
        yield from map(json.loads, f)


def words(path, skip=0):
    with gzip.open(path, "rt") as f:
        return unique((line.rstrip().split("\t")[0] for line in itertools.islice(f, skip, None)), path)


def digest(group):
    return hashlib.sha256("".join(w + "\n" for w in sorted(group)).encode("ascii")).hexdigest()


def lower(tails, final):
    lower85.R = final / "results"
    print("witness verification:", lower85.validate(), flush=True)
    with gzip.open(lower85.R / "positive.txt.gz", "rt") as f:
        positive = set(f.read().splitlines())
    counts = Counter(map(derivative_word, positive))
    with (lower85.R / "derivative_families.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    require(len(rows) == len(tails) and {r["tail"] for r in rows} == tails, "sextic keys")
    for row in rows:
        t = row["tail"]
        n = counts[t]
        require(n == counts[t[::-1]] == int(row["certified_oriented"]), t)
        require(int(row["unknown_oriented"]) == 0, t)
        require(row["status85"] == ("extends" if n else "does_not_extend"), t)
    require(set(counts) <= tails and len(counts) == 1820, "extension support")
    print("tails with witnesses, without witnesses, maximum:", len(counts),
          len(tails - counts.keys()), max(counts.values()), flush=True)
    return {w for w in positive if w < w[::-1]}


def transition(before, after, gained, removed, number):
    require(after <= before, f"stage {number}: reappearance")
    require(gained <= before - after, f"stage {number}: bad witness transition")
    excluded = before - after - gained
    if removed is not None:
        require(excluded == removed, f"stage {number}: exclusion list mismatch")
    return excluded


def stage(root, final, number):
    early = root / "rolle7_experiment/results"
    bridge = root / "rolle7_stage45/inputs"
    if number <= 43:
        d = early if number == 1 else early / f"stage{number}"
        new = d / ("certificates_n7.jsonl.gz" if number == 1 else "certificates_n7_new.jsonl.gz")
        if number == 1:
            excluded = unique((r["word"] for i in range(8)
                               for r in records(d / f"linear_{i}_8.jsonl.gz")), "linear")
        elif number <= 14:
            excluded = words(d / ("new_exclusion_ledger.tsv.gz" if number <= 3
                                  else "exclusion_ledger.tsv.gz"), 1)
        else:
            excluded = None  # Derived by difference only. No obstruction is inferred here.
        after = words(d / "unresolved_canonical.txt.gz")
        if number == 43:
            require(after == words(bridge / "stage43.txt.gz"), "bridge to stage 44")
    elif number == 44:
        return words(bridge / "stage44.txt.gz"), set(), words(bridge / "stage44_excluded.txt.gz")
    else:
        d = (final if number == 85 else root / f"rolle7_stage{number}") / "results"
        after = words(d / "unresolved_canonical.txt.gz")
        excluded = words(d / {45: "excluded45.txt.gz", 46: "excluded_by_depth.tsv.gz"}
                         .get(number, "excluded_canonical.txt.gz"))
        new = d / ("new_witnesses.jsonl.gz" if number == 45 else "positive.jsonl")
    positive = unique((r["word"] for r in records(new)), new) if new.exists() and number <= 48 else set()
    return after, positive, excluded


def ledger(root, final, initial, target):
    early = root / "rolle7_experiment/results"
    require(initial == words(early / "candidates_canonical.txt.gz"), "candidate set mismatch")
    before, found = initial, set()
    rows = ["stage\tnew_pairs\texcluded_pairs\topen_pairs\twitness_pairs\texcluded_sha256\topen_sha256"]
    for number in range(1, 86):
        after, gained, removed = stage(root, final, number)
        excluded = transition(before, after, gained, removed, number)
        require(excluded.isdisjoint(target) and gained <= target, f"stage {number}: witness overlap")
        found.update(gained)
        if number == 43:
            base = root / "rolle7_stage45/inputs/witnesses.jsonl.gz"
            require(found == unique((r["word"] for r in records(base)), base), "witness bridge")
        if number == 84:
            require(after == words(final / "results/input.txt.gz"), "input to 85")
        rows.append("\t".join(map(str, (number, len(gained), len(excluded), len(after),
                                      len(found), digest(excluded), digest(after)))))
        before = after
        print(number, len(gained), len(excluded), len(after), flush=True)
    require(not before and found == target, "terminal partition")
    return "\n".join(rows) + "\n"


def main():
    if not __debug__:
        raise SystemExit("Assertions required, remove -O or -OO")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["enumerate", "lower", "ledger"])
    p.add_argument("--root", type=Path, default=HERE / "work")
    p.add_argument("--final", type=Path, default=HERE / "final")
    p.add_argument("--six-report", type=Path)
    p.add_argument("--output", type=Path, help="write a fresh ledger instead of comparing")
    args = p.parse_args()
    tails = sextics(args.six_report)
    if args.mode == "enumerate":
        print("candidate SHA-256:", digest(candidates(tails)))
        return
    target = lower(tails, args.final)
    if args.mode == "ledger":
        table = ledger(args.root, args.final, candidates(tails), target)
        if args.output:
            args.output.write_text(table)
        else:
            require(table == (HERE / "ledger.tsv").read_text(), "reference ledger mismatch")
        print("Partition checked. Earlier mathematical exclusions still require their own proofs.")


if __name__ == "__main__":
    main()
