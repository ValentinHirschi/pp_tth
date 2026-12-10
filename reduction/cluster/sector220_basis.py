"""Native family, literal T1 sector-118 basis and RustRed manifest for native mask 220.

The thirteen published T1 rows whose propagators lie inside sector 118 are read
from the ancillary basis.m and evaluated by a small exact algebra: z_j is the
inverse propagator rho_j, 1/z_j raises its power, the kinematic symbols are the
outgoing-top-crossed paper coordinates of the event and every square root is
kept as a symbol.  Each row becomes

    g_i = r_i * N_i(eps) * J_i,   J_i = sum_k c_ik(eps) I_k   (c_ik polynomial),

with r_i a published root or 1 and N_i = eps^a / den_i(eps).  RustRed reduces to
the J_i; the physical step divides the transported canonical g_i by r_i N_i.
Kinematic symbols may be dual numbers, which gives exact derivatives of all
coefficients for the canonical-form check.
"""

import json
import re
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ANC = ROOT / "checks/oracle/two-loop/2312.08131v2/anc"
PAPER_SECTOR = 118
NATIVE_MASK = 220
# Native slot -> published rho (outgoing-top exchange witness of the D0937 transport).
SLOT_TO_RHO = {0: 1, 1: 4, 2: 7, 3: 6, 4: 5, 6: 2, 7: 3}
RHO_TO_SLOT = {r: s for s, r in SLOT_TO_RHO.items()}
EDGES = (7, 8, 9, 10, 12, 11, 5, 6)
ROOTS = {
    "sqrtG1": "v12^2-4*mTsq*qsq",
    "sqrtG5": "(qsq+v34-v15)^2-4*qsq*(mTsq+v34)",
    "sqrtC1": "qsq*(qsq-4*mTsq)",
}
# Canonical D0937 routing (three_line_sunsets.LINES): l-p1-p2, l, k-l, k-l+p2,
# k-p1, k, l-p1-p2+tb (massive), l-t (massive); ISPs k.t, k.tb, l.p2.
PROPAGATORS = (
    ("D1", "(l-p1-p2)^2"),
    ("D2", "l^2"),
    ("D3", "(k-l)^2"),
    ("D4", "(k-l+p2)^2"),
    ("D5", "(k-p1)^2"),
    ("D6", "k^2"),
    ("D7", "(l-p1-p2+tb)^2-1"),
    ("D8", "(l-t)^2-1"),
)
ISPS = (("X", "sp(k,t)"), ("Y", "sp(k,tb)"), ("Z", "sp(l,p2)"))


class Dual:
    """Exact value with one directional derivative."""

    def __init__(self, v, d=0):
        self.v, self.d = Q(v), Q(d)

    def _c(o):
        return o if isinstance(o, Dual) else Dual(o)

    def __add__(a, b):
        b = Dual._c(b)
        return Dual(a.v + b.v, a.d + b.d)

    __radd__ = __add__

    def __neg__(a):
        return Dual(-a.v, -a.d)

    def __sub__(a, b):
        return a + (-Dual._c(b))

    def __rsub__(a, b):
        return Dual._c(b) - a

    def __mul__(a, b):
        b = Dual._c(b)
        return Dual(a.v * b.v, a.d * b.v + a.v * b.d)

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = Dual._c(b)
        return Dual(a.v / b.v, (a.d * b.v - a.v * b.d) / (b.v * b.v))

    def __rtruediv__(a, b):
        return Dual._c(b) / a

    def __pow__(a, n):
        r = Dual(1)
        for _ in range(n):
            r = r * a
        return r

    def __eq__(a, b):
        b = Dual._c(b)
        return a.v == b.v and a.d == b.d

    def __bool__(a):
        return bool(a.v) or bool(a.d)


def crossed(chart):
    """Top-crossed paper chart (v12,v23,v34,v45,v15,mTsq,qsq) of a native chart (h,s,t13,t14,t23,t24)."""
    h, s, t13, t14, t23, t24 = chart
    return {
        "v12": s + t13 + t23 - 2 - h,
        "v23": s + t14 + t24 - 2 - h,
        "v34": t13 - 1,
        "v45": s,
        "v15": t24 - 1,
        "mTsq": Dual(1) if isinstance(h, Dual) else Q(1),
        "qsq": h,
    }


class Expr:
    """sum over (dots over rho_1..rho_11, root) of polynomials in eps, over a common eps polynomial."""

    def __init__(self, terms=None, den=(1,)):
        self.t = {k: list(v) for k, v in (terms or {}).items()}
        self.den = list(den)

    @staticmethod
    def const(c):
        return Expr({((0,) * 11, None): [c]})

    @staticmethod
    def eps():
        return Expr({((0,) * 11, None): [0, 1]})

    @staticmethod
    def z(j):
        d = [0] * 11
        d[j - 1] = -1
        return Expr({(tuple(d), None): [1]})

    @staticmethod
    def root(name):
        return Expr({((0,) * 11, name): [1]})

    def _lift(o):
        return o if isinstance(o, Expr) else Expr.const(o)

    @staticmethod
    def _pmul(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] = out[i + j] + x * y
        return out

    @staticmethod
    def _padd(a, b):
        n = max(len(a), len(b))
        return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]

    def _scale(self, p):
        return {k: Expr._pmul(v, p) for k, v in self.t.items()}

    def __add__(a, b):
        b = Expr._lift(b)
        ta, tb = a._scale(b.den), b._scale(a.den)
        for k, v in tb.items():
            ta[k] = Expr._padd(ta.get(k, [0]), v)
        return Expr(ta, Expr._pmul(a.den, b.den))

    __radd__ = __add__

    def __neg__(a):
        return Expr({k: [-x for x in v] for k, v in a.t.items()}, a.den)

    def __sub__(a, b):
        return a + (-Expr._lift(b))

    def __rsub__(a, b):
        return Expr._lift(b) - a

    def __mul__(a, b):
        b = Expr._lift(b)
        out = {}
        for (da, ra), pa in a.t.items():
            for (db, rb), pb in b.t.items():
                if ra and rb:
                    raise ValueError("product of two square roots")
                k = (tuple(x + y for x, y in zip(da, db)), ra or rb)
                out[k] = Expr._padd(out.get(k, [0]), Expr._pmul(pa, pb))
        return Expr(out, Expr._pmul(a.den, b.den))

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = Expr._lift(b)
        if len(b.t) != 1:
            raise ValueError("division by a sum")
        (db, rb), pb = next(iter(b.t.items()))
        if rb:
            raise ValueError("division by a root")
        inv = Expr({(tuple(-x for x in db), None): [1]}, pb)
        return Expr._mul_den(a * inv, b.den)

    def _mul_den(self, p):
        return Expr(self._scale(p), self.den)

    def __rtruediv__(a, b):
        return Expr._lift(b) / a

    def __pow__(a, n):
        if n >= 0:
            r = Expr.const(1)
            for _ in range(n):
                r = r * a
            return r
        return Expr.const(1) / (a ** (-n))


def parse_basis(path=ANC / "T1/basis.m"):
    text = path.read_text()
    return re.findall(r"Topology\[\{([^}]+)\},\s*Insertion\[(.*?)\]\]", text, re.DOTALL)


# The ancillary files of arXiv:2312.08131v2 are not part of the repository.  Without them the published extract of the
# sector-118 rows and roots (reduction/sector220_rank5/basis.json, which records the digests of both ancillary files)
# is used; it yields the same rows with their original indices (fallback added 2026-12-10 for the rank-six release).
EXTRACT = ROOT / "reduction/sector220_rank5/basis.json"


def basis_rows():
    """(index in the full basis, rho powers, insertion) for every row available."""
    if (ANC / "T1/basis.m").exists():
        return [(i, list(map(int, powers.split(","))), ins) for i, (powers, ins) in enumerate(parse_basis(ANC / "T1/basis.m"), 1)]
    return [(i, list(top), ins) for i, top, ins in json.loads(EXTRACT.read_text())["rows"]]


def evaluate(insertion, kin):
    expr = re.sub(r"\s+", "", insertion).replace("^", "**")
    names = {"ep": Expr.eps(), **{k: Expr.const(v) for k, v in kin.items()}}
    names.update({f"z{j}": Expr.z(j) for j in range(1, 12)})
    names.update({r: Expr.root(r) for r in ROOTS})
    if re.search(r"[A-Za-z_]\w*", re.sub(r"\b(ep|v\d\d|mTsq|qsq|z\d+|sqrt[A-Z]\d)\b", "", expr)):
        raise ValueError(f"unexpected symbol in {insertion}")
    return eval(expr, {"__builtins__": {}}, names)  # noqa: S307 - restricted literal file


def tree_rows(kin):
    """Literal rows of basis.m inside the sector-118 tree as native combinations."""
    rows = []
    for index, top, insertion in basis_rows():
        sector = sum(1 << j for j, x in enumerate(top) if x)
        if sector & ~PAPER_SECTOR:
            continue
        g = evaluate(insertion, kin)
        terms, roots, low = {}, set(), None
        for (dots, root), poly in g.t.items():
            if not any(poly):
                continue
            roots.add(root)
            total = [a + b for a, b in zip(top, dots)]  # z_j is -1, so 1/z_j raises rho_j
            if any(x < 0 for x in total) or any(x and not top[j] for j, x in enumerate(total)):
                raise ValueError(f"row {index} leaves its sector")
            word = [0] * 11
            for j, x in enumerate(total, 1):
                if x:
                    word[RHO_TO_SLOT[j]] = x
            first = next(i for i, c in enumerate(poly) if c)
            low = first if low is None else min(low, first)
            terms[tuple(word)] = poly
        if len(roots) != 1:
            raise ValueError(f"row {index} mixes square roots")
        rows.append(
            {
                "row": index,
                "paper_sector": sector,
                "root": roots.pop(),
                "epsilon_power": low,
                "denominator": g.den,
                "terms": [(w, p[low:]) for w, p in sorted(terms.items())],
            }
        )
    return rows


def source(chart):
    h, s, t13, t14, t23, t24 = (Q(x) for x in chart)
    tt = (h + 2 - s - t13 - t14 - t23 - t24) / 2
    gram = [
        ("p1", "p1", 0), ("p2", "p2", 0), ("t", "t", 1), ("tb", "tb", 1),
        ("p1", "p2", s / 2), ("p1", "t", (1 - t13) / 2), ("p1", "tb", (1 - t14) / 2),
        ("p2", "t", (1 - t23) / 2), ("p2", "tb", (1 - t24) / 2), ("t", "tb", tt),
    ]
    props = [f"prop({n},{e},1)" for n, e in PROPAGATORS] + [f"prop({n},{e},0)" for n, e in ISPS]
    grams = [f"gram({a},{b},({v}))" for a, b, v in gram]
    return (
        "I(name(native_mask220),loops(k,l),externals(p1,p2,t,tb),parameters(d),dimension(d),"
        + ",".join(props + grams)
        + ")"
    )


def check_witness(transport):
    w = transport["native_routing_witness"]
    perm = {i["edge"]: i["rho"] for i in w["edges"]}
    if (
        w["parent"] != "T1"
        or w["beam_exchange"]
        or not w["top_exchange"]
        or [perm.get(e) for e in EDGES] != [SLOT_TO_RHO.get(i) for i in range(8)]
    ):
        raise ValueError("native routing differs from the transported T1 witness")
    if not (ANC / "roots.m").exists():
        if json.loads(EXTRACT.read_text())["roots"] != ROOTS:
            raise ValueError("unexpected published root definitions in the bundled extract")
        return
    text = re.sub(r"\s+", "", (ANC / "roots.m").read_text())
    for name, rad in ROOTS.items():
        if f"{name}->root[{rad}]" not in text:
            raise ValueError(f"unexpected published definition of {name}")


def manifest(chart, words):
    kin = crossed([Q(x) for x in chart])
    rows = tree_rows(kin)
    return {
        "schema": "ttH-sector220-manifest-v1",
        "chart": [str(Q(x)) for x in chart],
        "source": source(chart),
        "targets": [list(w) for w in words],
        "basis": [
            {
                "row": r["row"],
                "paper_sector": r["paper_sector"],
                "root": r["root"],
                "normalization": {
                    "epsilon_power": r["epsilon_power"],
                    "denominator": [str(x) for x in r["denominator"]],
                },
                "terms": [
                    {"word": list(w), "epsilon_polynomial": [str(Q(c)) for c in p]}
                    for w, p in r["terms"]
                ],
            }
            for r in rows
        ],
    }


if __name__ == "__main__":
    import argparse
    import gzip

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("weights", type=Path, help="sector220_weights.py output")
    ap.add_argument("output", type=Path)
    ap.add_argument("--max-dots", type=int, default=2)
    ap.add_argument("--max-rank", type=int, default=6)
    a = ap.parse_args()
    weights = json.loads(gzip.decompress(a.weights.read_bytes()))
    transport = json.loads((ROOT / "benchmarks/two-loop-D0937-planar-daughters.json").read_text())
    check_witness(transport)
    if transport["native_event"]["coordinates"] != weights["chart"]:
        raise ValueError("weights and transport use different events")
    def inside(w):
        dots = sum(max(x - 1, 0) for x in w)
        rank = -sum(min(x, 0) for x in w)
        return dots <= a.max_dots and rank <= a.max_rank

    m = manifest(weights["chart"], sorted(tuple(r[0]) for r in weights["rows"] if inside(r[0])))
    m["class"] = {"max_dots": a.max_dots, "max_numerator_rank": a.max_rank,
                  "words_in_class": len(m["targets"]), "words_in_sector": len(weights["rows"])}
    a.output.write_text(json.dumps(m, indent=1) + "\n")
    print(json.dumps({"targets": len(m["targets"]), "rows": [(b["row"], b["paper_sector"], b["root"], b["normalization"], len(b["terms"])) for b in m["basis"]]}, indent=None))
