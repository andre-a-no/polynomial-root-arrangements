"""Construct a certified example from seven integer roots, using integer arithmetic only."""
import argparse
import json
from final import lower85


def value(coeffs, t):
    result = 0
    for c in coeffs:
        result = result * t + c
    return result


def isolate(coeffs, a, b):
    left = value(coeffs, a)
    if a >= b or left * value(coeffs, b) >= 0:
        raise ArithmeticError("bracket")
    while b - a > 1:
        m = (a + b) // 2
        y = value(coeffs, m)
        if not y:
            return m - 1, m + 1
        if left * y > 0:
            a = m
        else:
            b = m
    return a, b


def build(roots, q):
    data = {"roots": roots, "denominator": q, "boundaries": []}
    p = [a * q**i for i, a in enumerate(lower85.polynomial(data))]
    cells = [(x*q - 1, x*q + 1) for x in roots]
    nodes = []
    for order in range(7):
        nodes.extend((a, b, str(order)) for a, b in cells)
        p = [(7-order-i) * c for i, c in enumerate(p[:-1])]
        cells = [isolate(p, u[1], v[0]) for u, v in zip(cells, cells[1:])]
    nodes.sort()
    if any(u[1] > v[0] for u, v in zip(nodes, nodes[1:])):
        raise ArithmeticError("overlapping brackets")
    word = "".join(label for _, _, label in nodes)
    grid = [nodes[0][0]] + [b for _, b, _ in nodes]
    if word > word[::-1]:
        word = word[::-1]
        data["roots"] = [-x for x in reversed(roots)]
        grid = [-x for x in reversed(grid)]
    data["boundaries"] = grid
    lower85.check(word, data)
    return word, data


def example(roots):
    if not __debug__:
        raise RuntimeError("Assertions required")
    if len(roots) != 7 or len(set(roots)) != 7 or any(type(x) is not int for x in roots):
        raise ValueError("Provide seven distinct integer roots")
    for e in range(8, 257, 8):
        try:
            return build(sorted(roots), 2**e)
        except ArithmeticError:
            pass
    raise ValueError("Unseparated roots. No conclusion about feasibility.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("roots", type=int, nargs=7)
    print(json.dumps(example(parser.parse_args().roots)))
