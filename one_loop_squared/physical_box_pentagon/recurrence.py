"""Exact fixed-chart Cayley matrix and reconstruction of the dimension recurrence from its pieces."""

import hashlib
import itertools
import json
import math
from fractions import Fraction as Q

POWERS = range(-2, 3)


def require(test, message):
    if not test:
        raise ValueError(message)


def close(a, b, *, rtol=5e-13, atol=1e-20):
    return abs(a - b) <= atol + rtol * max(abs(a), abs(b))


def as_series(row):
    require(set(row) == {str(p) for p in POWERS}, "Incomplete Laurent series")
    return {p: complex(*(float(x) for x in row[str(p)])) for p in POWERS}


def pairs(master, point):
    masses = [Q({"zero": 0, "top": 1}[m]) for m in master["masses"]]
    chart = [Q(1), Q(point["h"]), *map(Q, point["coordinates"])]
    invariants = [
        sum((Q(a) * x for a, x in zip(line, chart, strict=True)), Q(0))
        for line in master["intervals"]
    ]
    require(
        len(invariants) == math.comb(len(masses), 2),
        "Unexpected number of external invariants",
    )
    return masses, invariants


def check_weights(master, point, info):
    masses, invariants = pairs(master, point)
    n = len(masses)
    matrix = [[Q(0)] * n for _ in range(n)]
    for i in range(n):
        matrix[i][i] = masses[i]
    for (i, j), sij in zip(
        itertools.combinations(range(n), 2), invariants, strict=True
    ):
        matrix[i][j] = matrix[j][i] = (masses[i] + masses[j] - sij) / 2
    b = list(map(Q, info["b"]))
    require(
        len(b) == n and sum(b) == Q(info["B"]), "Inconsistent recurrence weight sum"
    )
    require(
        all(sum(x * y for x, y in zip(row, b, strict=True)) == 1 for row in matrix),
        "S b differs from 1",
    )
    return masses, b, sum(b)


def components(raw, master, point, records):
    """Recover independent linear terms at all five Laurent orders in the stored convention."""
    info = raw["info"]
    masses, b, B = check_weights(master, point, info)
    n = len(b)
    if "parts" in info:
        parts = []
        for filename, sha in info["parts"].items():
            text = records["results/parts/" + filename]
            require(
                hashlib.sha256(text.encode()).hexdigest() == sha,
                "Changed pinched/D+2 integral",
            )
            part = json.loads(text)
            require(
                all(
                    part[k] == raw[k]
                    for k in ("channel", "point", "column", "definition_sha256")
                ),
                "Wrong recurrence input",
            )
            parts.append(part)
        pinches = sorted(
            (p for p in parts if p["kind"] == "pinch"), key=lambda p: p["index"]
        )
        (higher,) = (p for p in parts if p["kind"] == "d6")
        require(
            len(parts) == n + 1 and higher["masses2"] == list(map(str, masses)),
            "Wrong shifted geometry",
        )
        require(
            [p["index"] for p in pinches] == list(range(n)),
            "Incomplete list of pinches",
        )
        require(
            sum(p["evals"] for p in parts) == info["evals"],
            "Wrong parallel evaluation count",
        )
        require(
            close(max(p["wall_s"] for p in parts), raw["wall_s"]),
            "Wrong parallel critical-part time",
        )
        require(
            close(sum(p["cpu_s"] for p in parts), raw["cpu_s"]),
            "Wrong parallel CPU time",
        )
        shifted = as_series(higher["laurent"])
    else:
        pinches = info["pinched"]
        require([p["pinch"] for p in pinches] == list(range(n)), "Wrong pinch index")
        require([Q(p["b"]) for p in pinches] == b, "Wrong pinched-line weight")
        shifted = as_series(info["shifted_D6"])
    for i, part in enumerate(pinches):
        require(
            list(map(Q, part["masses2"])) == masses[:i] + masses[i + 1 :],
            "Wrong pinched masses",
        )
    values = [as_series(p["laurent"]) for p in pinches]
    A = {
        p: sum(float(bi) * v[p] for bi, v in zip(b, values, strict=True))
        for p in POWERS
    }
    H = {
        p: float(B) * ((n - 5) * shifted[p] + 2 * shifted.get(p - 1, 0)) for p in POWERS
    }
    return A, H


def verify(raw, master, point, records):
    A, H = components(raw, master, point, records)
    observed = as_series(raw["laurent"])
    for p in POWERS:
        require(
            close((-A[p] + H[p]) / 2, observed[p], atol=3e-15),
            "Dimension recurrence differs",
        )
    return A, H


def fit_two_real(A, H, y):
    """Normal equations from the five complex orders; the published identity uses exact halves."""

    def inner(x, z):
        return math.fsum((x[p].conjugate() * z[p]).real for p in POWERS)

    aa, ah, hh = inner(A, A), inner(A, H), inner(H, H)
    ay, hy = inner(A, y), inner(H, y)
    det = aa * hh - ah * ah
    require(det > 0, "Recurrence coefficients are not independently identifiable")
    return [(ay * hh - hy * ah) / det, (aa * hy - ah * ay) / det]
