"""Published T1 rows spanning native sector 87 (paper sector 91) and its daughters.

Paper rho -> canonical native line (outgoing-top exchange, archived routing
witness): 1->0, 2->6, 3->7, 4->1, 5->4, 7->2.  Paper sector 91 = rho
{1,2,4,5,7}.  The non-vanishing subtopologies containing the bubble lines
rho5, rho7 are {2,5,7} (rows 5,6), {1,4,5,7} (row 20), {2,4,5,7} (row 21) and
the box (rows 41,42); {1,2,5,7} has no published row (it reduces), {1,5,7},
{4,5,7} and {5,7} are scaleless.  Insertions 1/z_i raise rho_i by one.  The
only root is sqrtG3 = root[(qsq+v23-v45)^2-4 mTsq v45], taken as the
principal square root of the real radicand, as in evaluate_shared_five_masters.
"""

import hashlib
import json
import re
from pathlib import Path
from fractions import Fraction as Q

import mpmath as mp

RHO_TO_LINE = {1: 0, 2: 6, 3: 7, 4: 1, 5: 4, 7: 2}
PAPER_SECTOR = (1, 2, 4, 5, 7)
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
    20: ((1, 4, 5, 7), None, "(1-3*ep)*(1-2*ep)*ep^2", [((0, 0, 1, -5, 6), "1", ())]),
    21: ((2, 4, 5, 7), None, "(ep^3*(qsq-v15+v23))/z5", [((0, 0, 0, 1), "q-v15+v23", (5,))]),
    41: ((1, 2, 4, 5, 7), "sqrtG3", "(1-2*ep)*ep^3*sqrtG3", [((0, 0, 0, 1, -2), "1", ())]),
    42: ((1, 2, 4, 5, 7), None, "(ep^3*v15*v45)/z5", [((0, 0, 0, 1), "v15*v45", (5,))]),
}
ORDER = (5, 6, 20, 21, 41, 42)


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
        "1": Q(1),
        "q-v15+v23": c["q"] - c["v15"] + c["v23"],
        "v15*v45": c["v15"] * c["v45"],
    }[key]


def word(support, dots):
    w = [0] * 11
    for r in support:
        w[RHO_TO_LINE[r]] = 1
    for r in dots:
        w[RHO_TO_LINE[r]] += 1
    return tuple(w)


KNOWN = (word(PAPER_SECTOR, ()), word(PAPER_SECTOR, (5,)))  # T1 rows 41/42 corner words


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


def radicand_G3(chart):
    c = crossed(chart)
    return (c["q"] + c["v23"] - c["v45"]) ** 2 - 4 * c["m"] * c["v45"]


def roots(chart):
    x = radicand_G3(chart)
    val = mp.sqrt(mp.mpc(mp.mpf(x.numerator) / x.denominator))  # principal; +i for x<0
    return {"sqrtG3": val, None: mp.mpc(1)}, {"sqrtG3": str(x)}


ANC = Path(__file__).resolve().parents[2] / "checks/oracle/two-loop/2312.08131v2/anc"
PINNED_BASIS = Path(__file__).resolve().parents[2] / "reduction/fixtures/two-loop-gg-sector87-pinned-basis.json"


def _basis_texts(basis_path=None, roots_path=None, pinned=PINNED_BASIS):
    """Literal basis.m / roots.m text: from the ancillary files when present
    (then the pinned copy must be byte-identical), else from the pinned copy
    (its SHA-256 must match the recorded ancillary digests)."""
    pin = json.loads(pinned.read_bytes())
    texts = {"T1/basis.m": pin["files"]["T1/basis.m"], "roots.m": pin["files"]["roots.m"]}
    for name, text in texts.items():
        if hashlib.sha256(text.encode()).hexdigest() != pin["sha256"][name]:
            raise ValueError(f"pinned {name} does not match its recorded SHA-256")
    source = "pinned copy (" + str(pinned.name) + ")"
    paths = {"T1/basis.m": basis_path or ANC / "T1/basis.m", "roots.m": roots_path or ANC / "roots.m"}
    if all(Path(x).exists() for x in paths.values()):
        for name, path in paths.items():
            if Path(path).read_bytes() != texts[name].encode():
                raise ValueError(f"ancillary {name} differs from the pinned copy")
        source = "ancillary files, byte-identical to the pinned copy"
    elif basis_path or roots_path:
        raise ValueError("requested ancillary files are missing")
    return texts["T1/basis.m"].encode(), texts["roots.m"], pin["sha256"], source


def verify_basis(basis_path=None, roots_path=None, pinned=PINNED_BASIS):
    """Literal comparison of the six rows, completeness and the root definition.

    Reads the published anc/T1/basis.m and anc/roots.m of arXiv:2312.08131v2
    when present, otherwise the byte-identical pinned copy in reduction/fixtures.
    """
    basis, rtext, digests, source = _basis_texts(basis_path, roots_path, pinned)
    entries = re.findall(r"Topology\[\{([^}]+)\},\s*Insertion\[(.*?)\]\]", basis.decode(), re.DOTALL)
    for r in ORDER:
        support, _, text, _ = ROWS[r]
        powers, insertion = entries[r - 1]
        expected = [int(i + 1 in support) for i in range(11)]
        if list(map(int, powers.split(","))) != expected:
            raise ValueError(f"published T1 row {r} has a different topology")
        if re.sub(r"\s+", "", insertion) != text:
            raise ValueError(f"published T1 row {r} has a different insertion")
    # Completeness: every published row whose topology lies inside paper sector 91
    # and contains the bubble lines rho5, rho7 is one of ORDER.
    inside = []
    for i, (powers, _) in enumerate(entries, 1):
        sup = {j + 1 for j, x in enumerate(map(int, powers.split(","))) if x}
        if sup <= set(PAPER_SECTOR) and {5, 7} <= sup:
            inside.append(i)
    if tuple(inside) != ORDER:
        raise ValueError(f"T1 rows inside paper sector 91: {inside}")
    rtext = re.sub(r"\s+", "", rtext)
    if "sqrtG3->root[(qsq+v23-v45)^2-4*mTsq*v45]" not in rtext:
        raise ValueError("unexpected published root sqrtG3")
    verify_basis.last_source = source  # not in the receipt: it differs between checkouts
    return {
        "T1_basis_sha256": digests["T1/basis.m"],
        "roots_sha256": digests["roots.m"],
        "published_rows": len(entries),
        "literal_rows_checked": list(ORDER),
        "rows_inside_paper_sector_91_with_rho5_rho7": inside,
        "root": "sqrtG3->root[(qsq+v23-v45)^2-4*mTsq*v45]",
    }


def main():
    import argparse

    ap = argparse.ArgumentParser(description="verify_basis: literal T1 rows 5,6,20,21,41,42, completeness, sqrtG3")
    ap.add_argument("output", type=Path, nargs="?")
    ap.add_argument("--pin", type=Path, help="write the pinned copy from the ancillary files (bootstrap only)")
    args = ap.parse_args()
    if args.pin:
        files = {n: (ANC / n).read_text() for n in ("T1/basis.m", "roots.m")}
        doc = {
            "schema": "ttH-sector87-pinned-T1-basis-v1",
            "source": "arXiv:2312.08131v2 ancillary files anc/T1/basis.m and anc/roots.m, verbatim",
            "sha256": {n: hashlib.sha256(t.encode()).hexdigest() for n, t in files.items()},
            "files": files,
        }
        args.pin.write_text(json.dumps(doc, indent=1) + "\n")
    receipt = verify_basis()
    print("verify_basis read:", verify_basis.last_source)
    if args.output:
        args.output.write_text(json.dumps(receipt, indent=1) + "\n")
    print(json.dumps(receipt, indent=1))


if __name__ == "__main__":
    main()
