"""Recompute the first obstruction in the dual of the 27-dimensional gap space."""
import argparse
from pathlib import Path


def forms(word):
    # A row [(k,c), ...] denotes the translation-invariant sum of c*x[k].
    roots = [[k for k, label in enumerate(word) if label == str(d)] for d in range(7)]
    if list(map(len, roots)) != list(range(7, 0, -1)):
        raise ValueError("multiplicities")
    centre, = roots[-1]
    equal = [[(i, 1) for i in xs] + [(centre, -len(xs))] for xs in roots[:-1]]
    strict = [[(j+1, 1), (j, -1)] for j in range(27)]
    for xs, ys in zip(roots[:5], roots[1:]):
        m = len(xs)
        for k, y in enumerate(ys, start=1):
            left, right = xs[k-1:k+1]
            strict.append([(y, m-k+1), (left, k-m), (right, -1)])
            strict.append([(right, k), (left, 1), (y, -1-k)])
        # Delete roots to the right, then to the left. Compare critical-point means.
        for k in range(1, m-1):
            for side in (1, -1):
                outer = [(i, side*k) for i in xs[::side][:k+1]]
                inner = [(i, -side*(k+1)) for i in ys[::side][:k]]
                strict.append(outer + inner)
    return equal, strict


def verify(word, certificate):
    equal, strict = forms(word)
    if set(certificate) != {"equalities", "positive"} or not certificate["positive"]:
        raise ValueError("expected a nonempty strict combination")
    difference = [0] * 28
    for table, field, sign in ((strict, "positive", 1), (equal, "equalities", -1)):
        seen = set()
        for i, multiplier in certificate[field]:
            if (type(i) is not int or i in seen or not 0 <= i < len(table)
                    or type(multiplier) is not int or not multiplier
                    or (sign == 1 and multiplier < 0)):
                raise ValueError("invalid row or multiplier")
            seen.add(i)
            for position, scalar in table[i]:
                difference[position] += sign * multiplier * scalar
    # Substitute x_j = x_0 + g_0 + ... + g_{j-1} and test all coefficients.
    if sum(difference):
        raise ValueError("translation")
    total = 0
    for delta in reversed(difference[1:]):
        total += delta
        if total:
            raise ValueError(f"non-zero gap coefficient for {word}")


def run(root):
    from audit import words, records, candidates, sextics, require
    initial = candidates(sextics())
    d = root / "rolle7_experiment/results"
    require(words(d / "candidates_canonical.txt.gz") == initial, "initial set")
    removed = set()
    for i in range(8):
        for row in records(d / f"linear_{i}_8.jsonl.gz"):
            w = row["word"]
            require(w in initial and w not in removed, "bad exclusion")
            verify(w, row["certificate"])
            removed.add(w)
    require(len(removed) == 290727, "expected stage 1")
    print("linear exclusions, oriented:", 2 * len(removed))
    print("upper bound given degree six:", 2 * len(initial - removed))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent / "work")
    run(parser.parse_args().root)
