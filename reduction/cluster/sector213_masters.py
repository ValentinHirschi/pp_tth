"""Published T1 rows spanning native sector 213 (paper sector 87) and its daughters.

Paper rho -> canonical native line: 1->0, 2->6, 3->7, 5->4, 7->2 (outgoing-top
exchange, checked against the archived routing witness).  Insertions 1/z_i
raise the power of rho_i by one.  The ancillary roots are principal real-axis
square roots; sqrtC1 is the product sqrt(qsq) sqrt(qsq-4 mTsq) of two
principal roots, as in the transport code.
"""

import hashlib
import re
from fractions import Fraction as Q

import mpmath as mp

RHO_TO_LINE = {1: 0, 2: 6, 3: 7, 5: 4, 7: 2}
# T1 row -> (paper rho support, root label, published insertion text,
#            [(polynomial in eps (ascending), kinematic key, extra dots)])
ROWS = {
    5: ((2, 5, 7), None, "(ep^2*(mTsq+v15))/(z2*z7)", [((0, 0, 1), "m+v15", (2, 7))]),
    6: (
        (2, 5, 7),
        None,
        "(ep^2*((2*mTsq)/z2-v15/z5))/z7",
        [((0, 0, 1), "2m", (2, 7)), ((0, 0, -1), "v15", (5, 7))],
    ),
    7: ((3, 5, 7), None, "(ep^2*(mTsq+v34))/(z3*z7)", [((0, 0, 1), "m+v34", (3, 7))]),
    8: (
        (3, 5, 7),
        None,
        "(ep^2*((2*mTsq)/z3-v34/z5))/z7",
        [((0, 0, 1), "2m", (3, 7)), ((0, 0, -1), "v34", (5, 7))],
    ),
    17: ((1, 3, 5, 7), None, "(ep^3*(qsq+v12-v34))/z5", [((0, 0, 0, 1), "q+v12-v34", (5,))]),
    18: ((2, 3, 5, 7), "sqrtG5", "(ep^3*sqrtG5)/z5", [((0, 0, 0, 1), "1", (5,))]),
    19: (
        (2, 3, 5, 7),
        "sqrtC1",
        "ep^2*sqrtC1*((1-2*ep)*(z2^(-1)+z3^(-1))-ep/z5)",
        [((0, 0, 1, -2), "1", (2,)), ((0, 0, 1, -2), "1", (3,)), ((0, 0, 0, -1), "1", (5,))],
    ),
    39: ((1, 2, 3, 5, 7), "sqrtG1", "(1-2*ep)*ep^3*sqrtG1", [((0, 0, 0, 1, -2), "1", ())]),
    40: ((1, 2, 3, 5, 7), None, "(ep^3*(qsq+v12)*v15)/z5", [((0, 0, 0, 1), "(q+v12)*v15", (5,))]),
}
ORDER = (5, 6, 7, 8, 17, 18, 19, 39, 40)


def crossed(chart):
    h, s, t13, t14, t23, t24 = map(Q, chart)
    return {
        "v12": s + t13 + t23 - 2 - h,
        "v23": s + t14 + t24 - 2 - h,
        "v34": t13 - 1,
        "v45": s,
        "v15": t24 - 1,
        "m": Q(1),
        "q": h,
    }


def kinematic(key, c):
    return {
        "m+v15": c["m"] + c["v15"],
        "2m": 2 * c["m"],
        "v15": c["v15"],
        "m+v34": c["m"] + c["v34"],
        "v34": c["v34"],
        "q+v12-v34": c["q"] + c["v12"] - c["v34"],
        "1": Q(1),
        "(q+v12)*v15": (c["q"] + c["v12"]) * c["v15"],
    }[key]


def word(support, dots):
    w = [0] * 11
    for r in support:
        w[RHO_TO_LINE[r]] = 1
    for r in dots:
        w[RHO_TO_LINE[r]] += 1
    return tuple(w)


def row_terms(chart):
    """{row: (root label, [(eps polynomial, native word)])}."""
    c = crossed(chart)
    out = {}
    for r in ORDER:
        support, root, _, terms = ROWS[r]
        out[r] = (
            root,
            [([Q(x) * kinematic(k, c) for x in poly], word(support, dots)) for poly, k, dots in terms],
        )
    return out


def roots(chart):
    """Principal real-axis roots used by the canonical normalizations."""
    c = crossed(chart)
    v12, v34, v15, m, q = (c[k] for k in ("v12", "v34", "v15", "m", "q"))

    def num(x):
        return mp.mpf(x.numerator) / x.denominator

    def sq(x):
        return mp.sqrt(mp.mpc(num(x)))  # principal branch, +i for negative x

    return {
        "sqrtG1": sq(v12**2 - 4 * m * q),
        "sqrtG5": sq((q + v34 - v15) ** 2 - 4 * q * (m + v34)),
        "sqrtC1": sq(q) * sq(q - 4 * m),
        None: mp.mpc(1),
    }, {
        "sqrtG1": str(v12**2 - 4 * m * q),
        "sqrtG5": str((q + v34 - v15) ** 2 - 4 * q * (m + v34)),
        "sqrtC1": f"{q} * ({q - 4 * m})",
    }


def verify_basis(basis_path, roots_path):
    """Literal comparison of the nine rows and three root definitions."""
    basis = basis_path.read_bytes()
    entries = re.findall(r"Topology\[\{([^}]+)\},\s*Insertion\[(.*?)\]\]", basis.decode(), re.DOTALL)
    for r in ORDER:
        support, _, text, _ = ROWS[r]
        powers, insertion = entries[r - 1]
        expected = [int(i + 1 in support) for i in range(11)]
        if list(map(int, powers.split(","))) != expected:
            raise ValueError(f"published T1 row {r} has a different topology")
        if re.sub(r"\s+", "", insertion) != text:
            raise ValueError(f"published T1 row {r} has a different insertion")
    rtext = re.sub(r"\s+", "", roots_path.read_text())
    for name, expr in (
        ("sqrtG1", "v12^2-4*mTsq*qsq"),
        ("sqrtG5", "(qsq+v34-v15)^2-4*qsq*(mTsq+v34)"),
        ("sqrtC1", "qsq*(qsq-4*mTsq)"),
    ):
        if f"{name}->root[{expr}]" not in rtext:
            raise ValueError(f"unexpected published root {name}")
    return {
        "T1_basis_sha256": hashlib.sha256(basis).hexdigest(),
        "roots_sha256": hashlib.sha256(roots_path.read_bytes()).hexdigest(),
        "literal_rows_checked": list(ORDER),
    }
