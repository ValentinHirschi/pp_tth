"""Selected ∂k·v identities for the native D3, D5, D6 triangle at fixed l."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement

VECTORS = ("k", "l", "p1", "p2", "t", "tb")


def mask(word):
    return sum(1 << i for i, n in enumerate(word[:8]) if n > 0)


def order(word, reverse=False):
    return (
        mask(word).bit_count(),
        sum(max(0, n - 1) for n in word[:8]),
        sum(-min(0, n) for n in word),
        word[::-1] if reverse else word,
    )


def seeds():
    for dot in (None, 2, 4, 5):
        for rank in range(9):
            for indices in combinations_with_replacement((3, 8, 9, 10), rank):
                word = [int(i < 8 and i != 3) for i in range(11)]
                if dot is not None:
                    word[dot] += 1
                for i in indices:
                    word[i] -= 1
                yield tuple(word)


def derivatives(chart):
    """v·∂k X_i in the eleven X slots, with -1 denoting the constant."""
    h, s, t13, t14, t23, t24 = map(Q, chart)
    half = Q(1, 2)
    dot = {}

    def put(a, b, poly):
        dot[a, b] = dot[b, a] = poly

    for a, row in zip(
        VECTORS[2:],
        (
            [0, s / 2, (1 - t13) / 2, (1 - t14) / 2],
            [s / 2, 0, (1 - t23) / 2, (1 - t24) / 2],
            [(1 - t13) / 2, (1 - t23) / 2, 1, (h + 2 - s - t13 - t14 - t23 - t24) / 2],
            [(1 - t14) / 2, (1 - t24) / 2, (h + 2 - s - t13 - t14 - t23 - t24) / 2, 1],
        ),
        strict=True,
    ):
        for b, value in zip(VECTORS[2:], row, strict=True):
            put(a, b, {-1: value})
    put("k", "k", {5: 1})
    put("l", "l", {1: 1})
    put("k", "l", {5: half, 1: half, 2: -half})
    put("k", "p1", {5: half, 4: -half})
    put("k", "p2", {3: half, 2: -half, 10: 1})
    put("k", "t", {8: 1})
    put("k", "tb", {9: 1})
    put("l", "p1", {1: half, 0: -half, -1: s / 2, 10: -1})
    put("l", "p2", {10: 1})
    put("l", "t", {1: half, 7: -half})
    put("l", "tb", {6: half, 0: -half, -1: dot["p1", "tb"][-1] + dot["p2", "tb"][-1]})
    result = {}
    for v in VECTORS:
        entries = {}
        for i, pieces in (
            (2, [(2, "k"), (-2, "l")]),
            (3, [(2, "k"), (-2, "l"), (2, "p2")]),
            (4, [(2, "k"), (-2, "p1")]),
            (5, [(2, "k")]),
            (8, [(1, "t")]),
            (9, [(1, "tb")]),
        ):
            coeffs = defaultdict(int)
            for factor, partner in pieces:
                for j, c in dot[v, partner].items():
                    coeffs[j] += factor * c
            entries[i] = [(j, c) for j, c in coeffs.items() if c]
        result[v] = entries
    return result


def equation(seed, vector, deriv):
    """Affine coefficients a+b ε of the signed divergence at D=4−2 ε."""
    row = defaultdict(int)
    if vector == "k":
        row[seed] = 4
    for i, entries in deriv[vector].items():
        if seed[i]:
            up = list(seed)
            up[i] += 1
            for j, c in entries:
                word = up.copy()
                if j >= 0:
                    word[j] -= 1
                row[tuple(word)] -= seed[i] * c
    return {
        w: (a, -2 if vector == "k" and w == seed else 0)
        for w, a in row.items()
        if a or (vector == "k" and w == seed)
    }
