"""Published T1 rows spanning native sector 151 (paper sector 93) and its daughters.

Paper rho -> canonical native line (outgoing-top exchange, archived routing
witness): 1->0, 2->6, 3->7, 4->1, 5->4, 7->2.  Native sector 151 = lines
{0,1,2,4,7} = A, N, L, K, C, i.e. paper sector 93 = rho {1,3,4,5,7}.  The
non-vanishing subtopologies containing the bubble lines rho5, rho7 are
{3,5,7} (rows 7,8), {1,3,5,7} (row 17), {1,4,5,7} (row 20) and the box (rows
43,44); {3,4,5,7} has no published row (it reduces), {1,5,7}, {4,5,7} and
{5,7} are scaleless.  Insertions 1/z_i raise rho_i by one.  The only root is
sqrtG4 = root[(qsq+v12-v45)^2-4 mTsq v45], taken as the principal square root
of the real radicand (as in evaluate_shared_five_masters).

Crossed kinematics are *derived* before use (``derive_crossing``): an explicit
all-incoming paper momentum assignment in the native basis
    P1=-ptbar, P2=-pH, P3=-pt, P4=p1, P5=p2   (sum zero, pH=p1+p2-pt-ptbar)
gives v_ij = 2 P_i.P_j, mTsq = P1^2 = P3^2, qsq = P2^2, P4^2 = P5^2 = 0 exactly
from the native Gram matrix, and every kinematic factor of the six rows and
the root radicand is re-derived as an invariant of the native propagator
offsets of the A, N, C, Ft lines.
"""

import re
import sys
from fractions import Fraction as Q

import mpmath as mp

import sector151_family  # noqa: F401  (aliases sector87_family)
import sector151_rebind
import sector87_masters as _m87  # sector independent: pinned-basis reader, PINNED_BASIS

RHO_TO_LINE = {1: 0, 2: 6, 3: 7, 4: 1, 5: 4, 7: 2}
PAPER_SECTOR = (1, 3, 4, 5, 7)
PAPER_SECTOR_ID = sum(1 << (r - 1) for r in PAPER_SECTOR)  # 93
# T1 row -> (paper rho support, root label, published insertion text,
#            [(polynomial in eps (ascending), kinematic key, extra dots)])
ROWS = {
    7: ((3, 5, 7), None, "(ep^2*(mTsq+v34))/(z3*z7)", [((0, 0, 1), "m+v34", (3, 7))]),
    8: (
        (3, 5, 7),
        None,
        "(ep^2*((2*mTsq)/z3-v34/z5))/z7",
        [((0, 0, 1), "2m", (3, 7)), ((0, 0, -1), "v34", (5, 7))],
    ),
    17: ((1, 3, 5, 7), None, "(ep^3*(qsq+v12-v34))/z5", [((0, 0, 0, 1), "q+v12-v34", (5,))]),
    20: ((1, 4, 5, 7), None, "(1-3*ep)*(1-2*ep)*ep^2", [((0, 0, 1, -5, 6), "1", ())]),
    43: ((1, 3, 4, 5, 7), "sqrtG4", "(1-2*ep)*ep^3*sqrtG4", [((0, 0, 0, 1, -2), "1", ())]),
    44: ((1, 3, 4, 5, 7), None, "(ep^3*v34*v45)/z5", [((0, 0, 0, 1), "v34*v45", (5,))]),
}
ORDER = (7, 8, 17, 20, 43, 44)
BOX_ROW = 43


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
        "m+v34": c["m"] + c["v34"],
        "2m": 2 * c["m"],
        "v34": c["v34"],
        "1": Q(1),
        "q+v12-v34": c["q"] + c["v12"] - c["v34"],
        "v34*v45": c["v34"] * c["v45"],
    }[key]


def word(support, dots):
    w = [0] * 11
    for r in support:
        w[RHO_TO_LINE[r]] = 1
    for r in dots:
        w[RHO_TO_LINE[r]] += 1
    return tuple(w)


KNOWN = (word(PAPER_SECTOR, ()), word(PAPER_SECTOR, (5,)))  # T1 rows 43/44 corner words


def row_terms(chart):
    """{row: (root label, [(eps polynomial, native word)])}; the crossing is derived exactly first."""
    derive_crossing(chart)
    c = crossed(chart)
    out = {}
    for r in ORDER:
        support, root, _, terms = ROWS[r]
        out[r] = (
            root,
            [([Q(x) * kinematic(k, c) for x in poly], word(support, dots)) for poly, k, dots in terms],
        )
    return out


def radicand_G4(chart):
    c = crossed(chart)
    return (c["q"] + c["v12"] - c["v45"]) ** 2 - 4 * c["m"] * c["v45"]


def roots(chart):
    x = radicand_G4(chart)
    val = mp.sqrt(mp.mpc(mp.mpf(x.numerator) / x.denominator))  # principal; +i for x<0
    return {"sqrtG4": val, None: mp.mpc(1)}, {"sqrtG4": str(x)}


# ---------------------------------------------------------------------------
# Exact derivation of the crossed relations (done before any crossed use)
# ---------------------------------------------------------------------------

# Paper momenta (all incoming) in the native basis (p1, p2, pt, ptbar).
PAPER_MOMENTA = {
    "P1": (0, 0, 0, -1),  # -ptbar
    "P2": (-1, -1, 1, 1),  # -pH = -(p1+p2-pt-ptbar)
    "P3": (0, 0, -1, 0),  # -pt
    "P4": (1, 0, 0, 0),  # p1
    "P5": (0, 1, 0, 0),  # p2
}


def derive_crossing(chart):
    """Derive v_ij, mTsq, qsq and every row factor exactly; raise on any mismatch."""
    from sector151_family import PROPS, Kinematics

    kin = Kinematics(chart)
    P = PAPER_MOMENTA
    if [sum(v[i] for v in P.values()) for i in range(4)] != [0, 0, 0, 0]:
        raise ValueError("paper momenta do not conserve momentum")
    sp = lambda a, b: kin.sp(P[a], P[b])  # noqa: E731
    derived = {
        "v12": 2 * sp("P1", "P2"),
        "v23": 2 * sp("P2", "P3"),
        "v34": 2 * sp("P3", "P4"),
        "v45": 2 * sp("P4", "P5"),
        "v15": 2 * sp("P1", "P5"),
        "m": sp("P1", "P1"),
        "q": sp("P2", "P2"),
    }
    masses = {k: sp(k, k) for k in P}
    if masses != {"P1": 1, "P2": Q(chart[0]), "P3": 1, "P4": 0, "P5": 0} or sp("P3", "P3") != derived["m"]:
        raise ValueError(f"paper momenta off shell: {masses}")
    c = crossed(chart)
    if derived != c:
        raise ValueError(f"crossed() differs from the derived paper invariants: {derived} vs {c}")
    # Native propagator geometry of the sector-151 lines.
    off = {n: PROPS[i][1] for i, n in enumerate("ANBCF")}
    msq = {n: PROPS[i][2] for i, n in enumerate("ANBCF")}

    def d2(a, b):
        v = tuple(x - y for x, y in zip(off[a], off[b]))
        return kin.sp(v, v)

    S, Q2, T = d2("N", "A"), d2("A", "C"), d2("C", "F")
    if (d2("N", "C"), d2("N", "F"), d2("A", "F"), msq["C"], msq["A"], msq["N"]) != (1, 0, 0, 1, 0, 0):
        raise ValueError("unexpected on-shell / light-like pairs in sector 151")
    lam = (Q2 - S - 1) ** 2 - 4 * S  # Kallen lambda(Q2, S, m^2) of the box {A,N,C,Ft}
    identities = {
        "row7_m+v34_equals_(rC-rF)^2": (c["m"] + c["v34"], T),
        "row8_v34_equals_(rC-rF)^2-m^2": (c["v34"], T - 1),
        "row17_q+v12-v34_equals_(rA-rC)^2-(rC-rF)^2": (c["q"] + c["v12"] - c["v34"], Q2 - T),
        "row44_v45_equals_(rN-rA)^2": (c["v45"], S),
        "sqrtG4_radicand_equals_lambda((rA-rC)^2,(rN-rA)^2,m^2)": (radicand_G4(chart), lam),
    }
    for name, (a, b) in identities.items():
        if a != b:
            raise ValueError(f"crossed identity fails: {name}: {a} != {b}")
    return {
        "paper_momenta_in_native_basis_p1_p2_pt_ptbar": {k: list(v) for k, v in P.items()},
        "derived_invariants": {k: str(v) for k, v in derived.items()},
        "native_box_invariants": {"S=(rN-rA)^2": str(S), "Q2=(rA-rC)^2": str(Q2), "T=(rC-rF)^2": str(T)},
        "identities_checked_exactly": sorted(identities),
    }


def verify_basis(basis_path=None, roots_path=None, pinned=_m87.PINNED_BASIS):
    """Literal comparison of the six rows, completeness and the root definition.

    Reads anc/T1/basis.m and anc/roots.m of arXiv:2312.08131v2 when present,
    otherwise the byte-identical pinned copy tracked for sector 87
    (``sector87_masters._basis_texts``: SHA-256 checked either way).
    """
    basis, rtext, digests, source = _m87._basis_texts(basis_path, roots_path, pinned)
    entries = re.findall(r"Topology\[\{([^}]+)\},\s*Insertion\[(.*?)\]\]", basis.decode(), re.DOTALL)
    for r in ORDER:
        support, _, text, _ = ROWS[r]
        powers, insertion = entries[r - 1]
        expected = [int(i + 1 in support) for i in range(11)]
        if list(map(int, powers.split(","))) != expected:
            raise ValueError(f"published T1 row {r} has a different topology")
        if re.sub(r"\s+", "", insertion) != text:
            raise ValueError(f"published T1 row {r} has a different insertion")
    # Completeness: every published row whose topology lies inside paper sector 93
    # and contains the bubble lines rho5, rho7 is one of ORDER.
    inside = []
    for i, (powers, _) in enumerate(entries, 1):
        sup = {j + 1 for j, x in enumerate(map(int, powers.split(","))) if x}
        if sup <= set(PAPER_SECTOR) and {5, 7} <= sup:
            inside.append(i)
    if tuple(inside) != ORDER:
        raise ValueError(f"T1 rows inside paper sector 93: {inside}")
    rtext = re.sub(r"\s+", "", rtext)
    if "sqrtG4->root[(qsq+v12-v45)^2-4*mTsq*v45]" not in rtext:
        raise ValueError("unexpected published root sqrtG4")
    verify_basis.last_source = source  # not in the receipt: it differs between checkouts
    return {
        "T1_basis_sha256": digests["T1/basis.m"],
        "roots_sha256": digests["roots.m"],
        "published_rows": len(entries),
        "literal_rows_checked": list(ORDER),
        "rows_inside_paper_sector_93_with_rho5_rho7": inside,
        "root": "sqrtG4->root[(qsq+v12-v45)^2-4*mTsq*v45]",
        "crossing_derived_at_500_GeV_and_paper1": _crossing_receipts(),
    }


def _crossing_receipts():
    import json

    from sector151_family import ROOT

    banks = {
        "500_GeV": ROOT / "benchmarks/two-loop-D0937-planar-daughters.json",
        "fixed_mass_paper1": ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json",
    }
    return {p: derive_crossing(json.loads(b.read_bytes())["native_event"]["coordinates"]) for p, b in banks.items()}


def main():
    import argparse
    import json
    from pathlib import Path

    ap = argparse.ArgumentParser(description="verify_basis receipt for the sector-151 rows")
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    receipt = verify_basis()
    args.output.write_text(json.dumps(receipt, indent=1) + "\n")
    print(json.dumps({k: v for k, v in receipt.items() if k != "crossing_derived_at_500_GeV_and_paper1"}), "| source:", verify_basis.last_source)


sector151_rebind.alias("sector87_masters", sys.modules[__name__])

if __name__ == "__main__":
    main()
