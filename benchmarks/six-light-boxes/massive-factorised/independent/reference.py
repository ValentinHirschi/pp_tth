"""Regenerate all 309 kernels at two independent threshold-split/semicircle quadratures."""

import argparse
import gzip
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import contours
import tensor_series as integrals


def read(path, sha):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != sha:
        raise ValueError(f"Wrong reference input {path.name}")
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def quadratures(matrix, keys):
    if len(matrix) == 4:
        return (
            contours.box_moments_clean(matrix, keys, kmax=4, mu_n=85, mv_n=85, mz_n=64, R_semi=0.50),
            contours.box_moments_clean(matrix, keys, kmax=4, mu_n=70, mv_n=70, mz_n=52, R_semi=0.40),
        )
    swap = matrix[0][2] != 0 and matrix[1][2] == 0

    def swap_key(key):
        (a, b, c), n = key
        return (b, a, c), n

    if swap:
        matrix = [[matrix[i][j] for j in (1, 0, 2)] for i in (1, 0, 2)]
        keys = [swap_key(key) for key in keys]
    pair = (
        contours.triangle_moments_root_centered(matrix, keys, kmax=4, mt_n=70, mw_n=45, R_frac=0.45),
        contours.triangle_moments_root_centered(matrix, keys, kmax=4, mt_n=55, mw_n=35, R_frac=0.60),
    )
    return tuple({swap_key(k): v for k, v in grid.items()} for grid in pair) if swap else pair


def run(output):
    mp.mp.dps = 35
    fixture = read(
        HERE.parent / "fixture.json.gz",
        "c7d85fd6df49ef1dcd931fa8c9fc7489b9c193bfe637ef63776c7ea9035a5d9f",
    )
    routing = read(
        HERE.parent.parent / "d0934-routing.json",
        "9ae3ffa725295a0704d22b64cc633e70e2c0d3b6bedfa048dcee87ac349243b4",
    )
    gram = integrals.gram_from_chart(fixture["kinematic_chart"])
    forms = integrals.parse_routing(routing, gram)
    needed = defaultdict(set)
    geometry = {}
    for row in fixture["requests"]:
        word = tuple(row["word"])
        k_lines, _, tensor = integrals.tensor_average_word(word, forms, gram)
        lines = tuple(k_lines)
        geometry[word] = lines
        n = len(lines)
        needed[lines].add(((0,) * n, 2 - n))
        for factors, j, _ in tensor:
            alpha = tuple(factors.count(("x", 0, i)) for i in range(n))
            needed[lines].add((alpha, j[0] + 2 - n))
    moments = {}
    scalars = []

    def packed(z):
        return [mp.nstr(mp.re(z), 38), mp.nstr(mp.im(z), 38)]

    for lines, keys in needed.items():
        n = len(lines)
        grids = quadratures(integrals.build_A_matrix(lines, gram), sorted(keys))
        moments[lines] = grids
        pair_indices = (
            ((0, 1), (1, 2), (2, 0)) if n == 3 else ((0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3))
        )
        squared = []
        for i, j in pair_indices:
            d = tuple(x - y for x, y in zip(lines[i][0], lines[j][0], strict=True))
            squared.append(str(integrals.gdot(d, d, gram)))
        scalars.append(
            {
                "masses_sq": [str(m) for _, m in lines],
                "invariants": squared,
                "scalar_eps0": [
                    packed(((-1) ** n) * math.factorial(n - 3) * grid[((0,) * n, 2 - n)][0])
                    for grid in grids
                ],
            }
        )
    cache = {}
    rows = []
    for row in fixture["requests"]:
        w = tuple(row["word"])
        values = [
            integrals.eval_word_from_moments(w, forms, gram, grid, cache) for grid in moments[geometry[w]]
        ]
        rows.append(
            {
                "target": row["target"],
                "word": w,
                "primary": [packed(values[0][o]) for o in range(-4, 1)],
                "second_rule": [packed(values[1][o]) for o in range(-4, 1)],
            }
        )
    if len(rows) != 309 or len(scalars) != 5:
        raise ValueError("Unexpected request or geometry count")
    doc = {
        "schema": "pp-tth-independent-massive-kernels-v1",
        "chart": fixture["kinematic_chart"],
        "orders": list(range(-4, 1)),
        "scalar_comparisons": scalars,
        "rows": rows,
    }
    data = json.dumps(doc, sort_keys=True, separators=(",", ":")).encode()
    with output.open("xb") as stream:
        stream.write(gzip.compress(data, mtime=0, compresslevel=9))
    print("sha256", hashlib.sha256(data).hexdigest(), "uncompressed JSON")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fresh_output", type=Path)
    run(parser.parse_args().fresh_output)
