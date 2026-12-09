"""Complete grouped native-247 row on native mask 165 = T1 sector 149, rows T1[23] and T1[24], at the 500 GeV point.

From the tracked exact Q(eps) coefficients (coefficients.json.gz), the fresh-field modular share ledger
(ledger.json.gz), the literal T1 tables (paper-tables.json), the sanitized producer/cluster/reviewer evidence
(evidence.json.gz) and the tracked repository inputs (D0409 transports s4/s0, the e951f88 native planar master bank,
its events, the scalar-request kinematics and the released five-line fixture), this script

  * derives the unique crossing of native 247 onto T1 223, native 165 -> T1 sector 149 -> rows 23/24, the 36 rows
    below T1 223, the source census {245, 231, 183}, the mids {167, 181, 229}, the unreachability of 173 and the
    routing, and checks them against the chain configuration and the producer's nf247 census;
  * checks the literal basis.m rows: X = D3dot = T1[23]/(eps^3 sqrtG4), Y = (1-2eps) a D8dot - eps (b/2) D3dot =
    T1[24]/eps^2 with a = Q^2, b = Q^2 - m_t^2 + P^2 and G4 the triangle Kallen function at all three events, the
    principal positive sqrtG4, and the archived four-vectors;
  * checks the CRT reconstruction threshold M > 2 H^2 of both fits from the shipped prime lists and heights;
  * re-evaluates the exact coefficients modulo the ledger primes and compares with the chain's single-source shares
    (default, other master basis, other 247 ordering, doubled-source negatives, order dependence of the shares);
  * compares the 181/229 mid functions exactly with the released five-line fixture (9740de1);
  * contracts the complete class with the T1 masters (s4, s0 and the e951f88 bank; both flavours,
    total/induced/direct, raw orders eps^-4..0, exp(2 gamma_E eps), X/Y split, propagated transport radii);
  * forms the signed D0496 spin and D0939-D0937 orientation ledger (total kind);
  * re-scores the reviewer's non-transport scalar anchor of T1[23,24] at archived/fresh/paper1;
  * runs the contraction-level negative controls, counts the public row union, compares with the producer and the
    independent receipt, and compares everything with the tracked projections.json (or writes one with --output).

Run from anywhere (Python >= 3.11 with mpmath):
    python -B -I reduction/sector247_common_native165/release.py
    python -B -I reduction/sector247_common_native165/release.py --output OUT_DIR/projections.json
"""
import argparse
import ast
import gzip
import hashlib
import json
import math
import re
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PKG = "reduction/sector247_common_native165"
mp.mp.dps = 50

INPUTS = {
    "table": "benchmarks/two-loop-D0409-matched-masters.json",
    "alternate": "benchmarks/two-loop-D0409-independent-sources.json",
    "roots": "benchmarks/two-loop-D0409-subsector-roots.json",
    "events": "benchmarks/oracle/native_planar/events.json",
    "bank_archived": "benchmarks/oracle/native_planar/bank-archived.json.gz",
    "bank_fresh": "benchmarks/oracle/native_planar/bank-fresh.json.gz",
    "bank_paper1": "benchmarks/oracle/native_planar/bank-paper1.json.gz",
    "requests": "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json",
    "five_line": "reduction/sector247_common_five_line/coefficients.json.gz",
}
LOCAL = ("coefficients.json.gz", "ledger.json.gz", "paper-tables.json", "producer.json", "evidence.json.gz")
EVIDENCE_PRODUCER = "checks/native-campaign/gg-common-native165-0fVWgoID"
EVIDENCE_REVIEW = "checks/native-campaign/post-maintenance-20261209T0909Z/gg-common-native165-independent-review"
EVIDENCE_MILESTONES = "checks/native-campaign/post-maintenance-20261209T0909Z/milestones"
MT = mp.mpf("173.3")
FLAVOURS = ("n_l^1", "n_l^0")
KINDS = ("total", "induced", "direct")
SOURCES = ("s4", "s0", "bank")
EVENTS = ("archived", "fresh", "paper1")
TARGET, TOP = 165, 247
ROWS = (23, 24)
# raw direction -> (T1 row, eps power of the basis.m factor, root)
DIRECTIONS = {"X": (23, 3, "sqrtG4"), "Y": (24, 2, None)}
EXPECTED_LINE_MAP = {1: 1, 2: 4, 3: 5, 5: 7, 6: 8, 7: 2, 8: 3}
PRECISION = 17


class ReleaseError(Exception):
    pass


def check(cond, msg):
    if not cond:
        raise ReleaseError(msg)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def digits(x, n=PRECISION):
    return mp.nstr(x, n, min_fixed=1, max_fixed=0) if x else "0"


def mpq(x):
    q = Q(x)
    return mp.mpf(q.numerator) / q.denominator


def lines(mask):
    return [k for k in range(1, 9) if mask >> (k - 1) & 1]


# ----------------------------------------------------------------------------------------------- inputs
def load_inputs(root=ROOT, here=HERE):
    prov = json.loads((here / "provenance.json").read_text())
    pinned = prov["repository_inputs"]
    data = {"provenance": prov}
    for key, rel in INPUTS.items():
        check(sha256(root / rel) == pinned[rel], f"input digest changed: {rel}")
        raw = (root / rel).read_bytes()
        data[key] = json.loads(gzip.decompress(raw) if rel.endswith(".gz") else raw)
    for name in LOCAL:
        check(sha256(here / name) == pinned[f"{PKG}/{name}"], f"release fixture digest changed: {name}")
        raw = (here / name).read_bytes()
        data[name.split(".")[0]] = json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)
    return data


def evidence(data, rel):
    f = data["evidence"]["files"][rel]
    return json.loads(f["text"]) if rel.endswith(".json") else f["text"]


# ----------------------------------------------------------------------------------------------- exact algebra
def rat(pair):
    return [Q(x) for x in pair[0]], [Q(x) for x in pair[1]]


def pmul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def padd(a, b, s=1):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + s * (b[i] if i < len(b) else 0) for i in range(n)]


def radd(a, b, s=1):
    (n1, d1), (n2, d2) = a, b
    return padd(pmul(n1, d2), pmul(n2, d1), s), pmul(d1, d2)


def rmul_poly(a, poly):
    return pmul(a[0], poly), a[1]


def rational_equal(a, b):
    return not any(padd(pmul(a[0], b[1]), pmul(b[0], a[1]), -1))


def laurent(num, den, high):
    """Exact Laurent coefficients {k: Fraction} of num/den for k <= high."""
    if not any(num):
        return {}
    vn = next(i for i, x in enumerate(num) if x)
    vd = next(i for i, x in enumerate(den) if x)
    n, d = num[vn:], den[vd:]
    v = vn - vd
    terms = high - v + 1
    if terms <= 0:
        return {}
    inv = [1 / d[0]]
    for k in range(1, terms):
        inv.append(-sum(d[j] * inv[k - j] for j in range(1, min(k, len(d) - 1) + 1)) / d[0])
    out = {}
    for k in range(terms):
        c = sum(n[i] * inv[k - i] for i in range(min(k, len(n) - 1) + 1))
        if c:
            out[k + v] = c
    return out


def mod_eval(r, x, p):
    def ev(poly):
        acc = 0
        for c in reversed(poly):
            acc = (acc * x + c.numerator % p * pow(c.denominator % p, -1, p)) % p
        return acc
    d = ev(r[1])
    return None if d == 0 else ev(r[0]) * pow(d, -1, p) % p


# ----------------------------------------------------------------------------------------------- basis.m parsing
class Term:
    """Polynomial in eps with rational coefficients times named roots and powers of the dotted lines z3, z5."""

    def __init__(self, c, roots=(), dots=None):
        self.c = {k: Q(v) for k, v in c.items() if v}
        self.roots = tuple(sorted(roots))
        self.dots = {k: v for k, v in (dots or {}).items() if v}

    @staticmethod
    def of(x):
        return x if isinstance(x, Term) else Term({0: Q(x)})

    def same(self, o):
        return self.roots == o.roots and self.dots == o.dots


def evaluate(expr, env):
    """AST-whitelisted evaluation of a basis.m / roots.m expression into a sum of Terms {(roots, dots): Term}."""
    def add(a, b, s=1):
        out = dict(a)
        for k, t in b.items():
            if k in out:
                c = dict(out[k].c)
                for e, v in t.c.items():
                    c[e] = c.get(e, 0) + s * v
                out[k] = Term(c, t.roots, t.dots)
            else:
                out[k] = Term({e: s * v for e, v in t.c.items()}, t.roots, t.dots)
        return {k: v for k, v in out.items() if v.c}

    def mul(a, b):
        out = {}
        for x in a.values():
            for y in b.values():
                c = {}
                for i, u in x.c.items():
                    for j, w in y.c.items():
                        c[i + j] = c.get(i + j, 0) + u * w
                dots = dict(x.dots)
                for k, v in y.dots.items():
                    dots[k] = dots.get(k, 0) + v
                t = Term(c, x.roots + y.roots, dots)
                out = add(out, {(t.roots, tuple(sorted(t.dots.items()))): t})
        return out

    def key(t):
        return (t.roots, tuple(sorted(t.dots.items())))

    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, int):
            t = Term.of(n.value)
            return {key(t): t}
        if isinstance(n, ast.Name):
            check(n.id in env, f"unknown symbol {n.id}")
            t = env[n.id]
            return {key(t): t}
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
            v = ev(n.operand)
            return v if isinstance(n.op, ast.UAdd) else add({}, v, -1)
        if isinstance(n, ast.BinOp):
            a = ev(n.left)
            if isinstance(n.op, ast.Pow):
                check(isinstance(n.right, ast.Constant) and isinstance(n.right.value, int) and n.right.value >= 0,
                      "non-integer power")
                r = {key(Term.of(1)): Term.of(1)}
                for _ in range(n.right.value):
                    r = mul(r, a)
                return r
            b = ev(n.right)
            if isinstance(n.op, ast.Add):
                return add(a, b)
            if isinstance(n.op, ast.Sub):
                return add(a, b, -1)
            if isinstance(n.op, ast.Mult):
                return mul(a, b)
            if isinstance(n.op, ast.Div):
                check(len(b) == 1, "division by a sum")
                (t,) = b.values()
                check(set(t.c) == {0} and not t.roots, "division by eps or a root")
                inv = Term({0: 1 / t.c[0]}, (), {k: -v for k, v in t.dots.items()})
                return mul(a, {key(inv): inv})
        raise ReleaseError(f"unsupported expression node {ast.dump(n)[:60]}")

    return ev(ast.parse(expr.replace("^", "**"), mode="eval"))


def chart_env(chart):
    return {k: Term.of(v) for k, v in zip(("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq"), chart, strict=True)}


def row_terms(tables, row, chart):
    text = tables["definitions"][str(row)]
    m = re.fullmatch(r"Topology\[\{([^}]*)\}, Insertion\[(.*)\]\]", text)
    check(m is not None, f"bad basis row {row}")
    env = chart_env(chart)
    env["ep"] = Term({1: 1})
    env["z3"] = Term({0: 1}, (), {"z3": 1})
    env["z5"] = Term({0: 1}, (), {"z5": 1})
    for r in tables["radicands"]:
        env[r] = Term({0: 1}, (r,))
    return [int(x) for x in m.group(1).split(",")], evaluate(m.group(2), env)


def radicand(tables, name, chart):
    t = evaluate(tables["radicands"][name], chart_env(chart))
    check(len(t) == 1, f"radicand {name} is not a chart constant")
    (v,) = t.values()
    check(set(v.c) <= {0} and not v.roots and not v.dots, f"radicand {name} is not a chart constant")
    return v.c.get(0, Q(0))


# ----------------------------------------------------------------------------------------------- structure
def crossing(data):
    """Unique (gluon, top) crossing of the literal T1 propagators onto native 247 (ported from the review's step 2)."""
    req = data["requests"]
    order = req["canonical_D0937_family"]["ordered_inverse_propagator_native_edges"]
    by_edge = {e["edge"]: e for e in req["native_loop_edge_momenta"]}
    native = {}
    for i, eid in enumerate(order):
        e = by_edge[eid]
        ck, cl = e["loops"]
        s1, s2, st, stb = e["shift"]
        native[i + 1] = ((Q(cl), Q(ck), Q(s1 - ck), Q(s2 - ck), Q(st), Q(stb)), Q(0) if e["massless"] else Q(1))

    def canon(v):
        for x in v:
            if x:
                return tuple(-y for y in v) if x < 0 else v
        return v

    unit = {n: tuple(Q(int(i == j)) for j in range(6)) for i, n in enumerate(("k", "l", "k1", "k2", "pt", "ptb"))}

    def lin(*terms):
        return tuple(sum(c * v[i] for c, v in terms) for i in range(6))

    l1 = lin((1, unit["k1"]), (1, unit["k2"]), (-1, unit["l"]))
    l2 = lin((1, unit["k"]), (-1, unit["k1"]), (-1, unit["k2"]))
    lookup = {(canon(v), m): k for k, (v, m) in native.items() if k != 4}
    valid = []
    for glabel, p4, p5 in (("k1,k2", unit["k1"], unit["k2"]), ("k2,k1", unit["k2"], unit["k1"])):
        for tlabel, p1, p3 in (("t=-p1, tbar=-p3 (uncrossed)", lin((-1, unit["pt"])), lin((-1, unit["ptb"]))),
                               ("tbar=-p1, t=-p3 (top-crossed)", lin((-1, unit["ptb"])), lin((-1, unit["pt"])))):
            p2 = lin((-1, p1), (-1, p3), (-1, p4), (-1, p5))
            mom = {"l1": l1, "l2": l2, "p1": p1, "p2": p2, "p3": p3, "p4": p4, "p5": p5}
            t1 = {}
            for rho, (expr, mass) in data["paper-tables"]["T1_propagators"].items():
                t1[rho] = (canon(lin(*((1, mom[s]) for s in expr.split("+")))), Q(mass))
            if all(v in lookup for r, v in t1.items() if r != "rho6"):
                valid.append({"gluons": glabel, "tops": tlabel,
                              "map": {lookup[v]: int(r[3:]) for r, v in t1.items() if r != "rho6"}})
    check(len(valid) == 1, f"expected one valid crossing of native 247, found {len(valid)}")
    c = valid[0]
    check(c["tops"].startswith("tbar=-p1"), "the valid crossing is not the top-crossed one")
    check(c["map"] == EXPECTED_LINE_MAP, f"native line map {c['map']} differs from the released witness map")
    return c


def structure(data):
    cross = crossing(data)
    lm = cross["map"]
    tables = data["paper-tables"]
    sec = {m: sum(1 << (lm[k] - 1) for k in lines(m)) for m in (TOP, TARGET)}
    check(4 not in lines(TOP) and sec[TOP] == 223, "native 247 does not map onto T1 223")
    check(sec[TARGET] == 149, f"native 165 maps to T1 sector {sec[TARGET]}, not 149")
    topo = {int(r): v for r, v in tables["topologies"].items()}
    check(len(topo) == 111, "basis.m must have 111 T1 rows")

    def tsec(v):
        check(all(x in (0, 1) for x in v[:8]) and v[8:] == [0, 0, 0], "T1 topology with dots or numerators")
        return sum(1 << i for i, x in enumerate(v[:8]) if x)

    rows149 = sorted(r for r, v in topo.items() if tsec(v) == 149)
    check(rows149 == list(ROWS), f"T1 sector 149 rows are {rows149}")
    below = sorted(r for r, v in topo.items() if tsec(v) & ~223 == 0 and tsec(v) != 223)
    check(len(below) == 36, f"{len(below)} T1 rows below T1 223")
    by_lines = {}
    for r in below:
        by_lines.setdefault(bin(tsec(topo[r])).count("1"), []).append(r)
    # census: six-line daughters of 247 (one line removed) that contain 165; five-line masks between 165 and 247
    daughters = [TOP & ~(1 << (k - 1)) for k in lines(TOP)]
    sources = sorted((d for d in daughters if d & TARGET == TARGET), reverse=True)
    check(sources == [245, 231, 183], f"census sources {sources}")
    supersets5 = sorted(TARGET | (1 << (k - 1)) for k in range(1, 9) if not TARGET >> (k - 1) & 1)
    mids = [m for m in supersets5 if m & TOP == m]
    check(supersets5 == [167, 173, 181, 229] and mids == [167, 181, 229], f"five-line masks {supersets5}, mids {mids}")
    check(4 in lines(173) and 4 not in lines(TOP), "173 must be unreachable through the D4 line absent from 247")
    routing = {m: sorted((s for s in sources if s & m == m), reverse=True) for m in mids}
    check(routing == {167: [231, 183], 181: [245, 183], 229: [245, 231]}, f"routing {routing}")
    # agreement with the chain configuration and the producer's nf247 census (shipped evidence)
    cfg = evidence(data, f"{EVIDENCE_PRODUCER}/cfg/cfg165.json")
    check(sorted(map(int, cfg["sources"]), reverse=True) == sources, "chain sources differ from the census")
    check({int(m): sorted(map(int, v["from"]), reverse=True) for m, v in cfg["mid"].items()} == routing,
          "chain mid routing differs from the derived routing")
    cen = evidence(data, f"{EVIDENCE_PRODUCER}/census/census.json")
    for ordering in ("nf247_k", "nf247_kalt"):
        check(sorted(map(int, cen[ordering]["masks_containing_165"]), reverse=True) == sources,
              f"{ordering}: word masks containing 165 differ from the derived sources")
    check(data["coefficients"]["chain_sources"] == [str(s) for s in sources], "fixture chain sources differ")
    return {"crossing": cross, "native_165_lines": [f"D{k}" for k in lines(TARGET)],
            "T1_rho_of_165": sorted(lm[k] for k in lines(TARGET)), "T1_sector": 149, "T1_rows": list(ROWS),
            "rows_below_T1_223": {"count": len(below), "by_line_count": {str(k): v for k, v in sorted(by_lines.items())}},
            "census": {"six_line_daughters_of_247": daughters, "sources_containing_165": sources,
                       "five_line_supersets_of_165": supersets5, "mids_reachable_from_247": mids,
                       "unreachable": {"173": "contains D4, which native 247 lacks (n_4 <= 0 is preserved by IBP)"},
                       "routing": {str(k): v for k, v in routing.items()},
                       "nf247_word_masks_containing_165": {o: cen[o]["masks_containing_165"] for o in ("nf247_k", "nf247_kalt")}}}


def literal_basis(data, st):
    tables = data["paper-tables"]
    table = data["table"]
    chart = [Q(x) for x in table["top_crossed_paper_chart"]]
    check(table["ordering"] == ["v12", "v23", "v34", "v45", "v15", "mt²", "q²"], "unexpected chart ordering")
    v12, v23, v34, v45, v15, mt2, q2 = chart
    a, b = q2 + mt2 + v12, q2 + v12 + v45
    inv_lm = {v: k for k, v in st["crossing"]["map"].items()}
    check(inv_lm[5] == 3 and inv_lm[3] == 8, "z5 must be native D3 and z3 native D8")
    _, t23 = row_terms(tables, 23, chart)
    _, t24 = row_terms(tables, 24, chart)
    check(len(t23) == 1, "T1[23] must be a single monomial")
    (m23,) = t23.values()
    check(m23.roots == ("sqrtG4",) and m23.dots == {"z5": -1} and m23.c == {3: 1}, "T1[23] != eps^3 sqrtG4 / z5")
    parts = {("z3" if "z3" in t.dots else "z5"): t for t in t24.values()}
    check(set(parts) == {"z3", "z5"} and all(not t.roots for t in parts.values()), "T1[24] must be rootless z3 and z5 terms")
    check(parts["z3"].dots == {"z3": -1} and parts["z3"].c == {2: a, 3: -2 * a}, "T1[24] z3 term != eps^2 (1-2eps) a / z3")
    check(parts["z5"].dots == {"z5": -1} and parts["z5"].c == {3: -b / 2}, "T1[24] z5 term != -eps^3 (b/2) / z5")
    word = {"D3dot": [1, 0, 2, 0, 0, 1, 0, 1, 0, 0, 0], "D8dot": [1, 0, 1, 0, 0, 1, 0, 2, 0, 0, 0]}
    cfg = evidence(data, f"{EVIDENCE_PRODUCER}/cfg/cfg165.json")["targets"]["165"]
    check(cfg["X"] == [[word["D3dot"], ["1"]]], "chain X direction is not the D3-dotted unit")
    check(cfg["Y"] == [[word["D8dot"], [str(a), str(-2 * a)]], [word["D3dot"], ["0", str(-b / 2)]]],
          "chain Y direction is not (1-2eps) a D8dot - eps (b/2) D3dot")
    g4 = radicand(tables, "sqrtG4", chart)
    roots = {r["root"]: r for r in data["roots"]["roots"]}
    check(data["roots"]["top_crossed_paper_chart"] == table["top_crossed_paper_chart"], "roots chart differs")
    check(Q(roots["sqrtG4"]["radicand"]) == g4 and g4 > 0 and roots["sqrtG4"]["physical_sheet"] == "principal",
          "sqrtG4 radicand or sheet differs")
    root = mp.sqrt(mpq(g4))
    check(abs(root - mp.mpf(roots["sqrtG4"]["re"])) < mp.mpf("1e-45") and mp.mpf(roots["sqrtG4"]["im"]) == 0,
          "principal sqrtG4 differs from the released root table")
    # all three events: chart from native invariants, a = Q^2, b = Q^2 - m_t^2 + P^2, G4 = triangle Kallen
    events = {}
    for ev in EVENTS:
        e = data["events"][ev]
        h, s, t13, t14, t23_, t24_ = (Q(x) for x in e["native"])
        derived = [s + t13 + t23_ - h - 2, s + t14 + t24_ - h - 2, t13 - 1, s, t24_ - 1, Q(1), h]
        check(derived == [Q(x) for x in e["chart"]], f"{ev}: top-crossed chart differs from the native invariants")
        bank = data[f"bank_{ev}"]
        check([Q(x) for x in bank["chart_v12_v23_v34_v45_v15_mt2_q2"]] == derived, f"{ev}: bank chart differs")
        V12, _, _, V45, _, M2, H = derived
        Qsq, Psq = s + t13 + t23_ - 1, s
        ea, eb = H + M2 + V12, H + V12 + V45
        eg = radicand(tables, "sqrtG4", derived)
        check(ea == Qsq and eb == Qsq - 1 + Psq and eg == (Qsq - 1 - Psq) ** 2 - 4 * Psq and eg > 0,
              f"{ev}: a, b or G4 differ from the triangle invariants")
        events[ev] = {"a_equals_Q2": str(ea), "b_equals_Q2_minus_mt2_plus_P2": str(eb), "P2": str(Psq),
                      "G4_equals_triangle_kallen": str(eg), "sqrtG4_principal": digits(mp.sqrt(mpq(eg)), 30)}
    check(derived and [Q(x) for x in data["events"]["archived"]["chart"]] == chart, "archived event chart differs")
    pt = data["requests"]["point"]
    mom, mt = pt["external_momenta_GeV"], pt["top_mass_GeV"]

    def dot(u, v):
        return u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3]

    P = [mom[0][i] + mom[1][i] for i in range(4)]
    Qv = [P[i] - mom[2][i] for i in range(4)]
    fa, fb = dot(Qv, Qv) / mt ** 2, (dot(Qv, Qv) - mt ** 2 + dot(P, P)) / mt ** 2
    rel = max(abs(fa - float(a)) / float(a), abs(fb - float(b)) / float(b))
    check(rel < 1e-13, f"archived four-vectors give a, b off by {rel}")
    return {"T1[23]": tables["definitions"]["23"], "T1[24]": tables["definitions"]["24"],
            "X": "D3dot = T1[23] / (eps^3 sqrtG4)", "Y": "(1 - 2 eps) a D8dot - eps (b/2) D3dot = T1[24] / eps^2",
            "dotted_lines": {"z5": "rho5 = native D3", "z3": "rho3 = native D8"},
            "a": str(a), "b": str(b), "sqrtG4_radicand": str(g4), "sqrtG4_principal": digits(root, 30),
            "row24_has_no_root": True, "events": events, "archived_four_vector_max_relative_difference": f"{rel:.3g}"}, chart, a, b, root


# ----------------------------------------------------------------------------------------------- reconstruction
def reconstruction(data):
    out = {}
    co = data["coefficients"]
    all_primes = set()
    for tag, fit in co["fits"].items():
        crt = [int(p) for p in fit["crt_primes"]]
        extra = [int(p) for p in fit["stability_primes"] + fit["fresh_primes"]]
        check(len(set(crt)) == len(crt) and not set(crt) & set(extra), f"{tag}: CRT primes repeat or overlap held-out primes")
        M = math.prod(crt)
        recs = [r for k, r in co["records"].items() if (k.split("|")[1] == "16") == (tag == "main")]
        H = max(max(abs(x.numerator), x.denominator) for r in recs for part in ("re", "im") for x in rat(r[part])[0] + rat(r[part])[1])
        deg = max(len(rat(r[part])[i]) - 1 for r in recs for part in ("re", "im") for i in (0, 1))
        check(M.bit_length() == fit["recorded_crt_bits"], f"{tag}: CRT modulus has {M.bit_length()} bits")
        check(H.bit_length() <= fit["max_height_bits_all_functions"], f"{tag}: shipped height exceeds the recorded one")
        check(M > 2 * H * H, f"{tag}: symmetric rational reconstruction threshold M > 2 H^2 fails")
        check(deg <= max(fit["recorded_max_degrees"]) and fit["fit_points_per_prime"] >= 2 * deg + 1,
              f"{tag}: degrees {deg} not covered by {fit['fit_points_per_prime']} points")
        check(all(fit["fresh_primes_pass"].values()) and len(fit["fresh_primes_pass"]) == 4, f"{tag}: fresh primes")
        all_primes |= set(crt) | set(extra)
        out[tag] = {"crt_primes": len(crt), "crt_modulus_bits": M.bit_length(),
                    "max_height_bits_shipped": H.bit_length(),
                    "max_height_bits_all_functions": fit["max_height_bits_all_functions"],
                    "nominal_excess_bits": M.bit_length() - 2 * fit["max_height_bits_all_functions"],
                    "log2_M_over_2H2_shipped": f"{math.log2(M) - 1 - 2 * math.log2(H):.4f}",
                    "max_degree": deg, "fit_points_per_prime": fit["fit_points_per_prime"],
                    "holdout_points_per_prime": fit["holdout_points_per_prime"],
                    "stability_primes": len(fit["stability_primes"]), "fresh_primes": len(fit["fresh_primes"]),
                    "functions_in_fit": fit["functions"]}
    out["statement"] = ("M > 2 H^2 with H the largest recovered numerator/denominator: a reconstruction check conditional on "
                        "that recovered height (plus held-out stability and fresh primes), not a proof of an a-priori "
                        "bound on the physical numerators.  Nominal excess bits = bits(M) - 2 bits(H) over all fitted "
                        "functions (bit-length convention).")
    return out, all_primes


def lowest_orders(data):
    low = {}
    for k, r in data["coefficients"]["records"].items():
        for part in ("re", "im"):
            n, d = rat(r[part])
            lau = laurent(n, d, 0)
            if lau:
                low[k] = min(low.get(k, 99), min(lau))
    by = {}
    for k, v in low.items():
        if k.split("|")[3] in ("X165", "Y165"):
            by.setdefault(k.split("|")[1], set()).add(v)
    check(by.get("16") == {-1} and by.get("19") == {-1} and by.get("1") == {-1},
          f"raw X/Y coefficients must start at eps^-1: {by}")
    return {c: sorted(v) for c, v in by.items()}


# ----------------------------------------------------------------------------------------------- ledger
def ledger_checks(data, fit_primes):
    co = data["coefficients"]["records"]
    runs = data["ledger"]["runs"]
    out, cache = {}, {}

    def exact(key, p, x):
        f, col, kind, part = key[0]
        name = key[2]
        r = co[f"{f}|{col}|{kind}|{name}"]["re" if part == 0 else "im"]
        ck = (f, col, kind, part, name, p, x)
        if ck not in cache:
            cache[ck] = mod_eval(rat(r), x, p)
        return cache[ck]

    def sums(run):
        acc, by = {}, {}
        for k, v in runs[run]["shares"].items():
            p, x, (key, src, name) = ast.literal_eval(k)
            acc[(p, x, key, name)] = (acc.get((p, x, key, name), 0) + v) % p
            by[(p, x, key, src, name)] = v
        return acc, by

    base, base_by = sums("default")
    for run in ("default", "alternate_master_basis", "k_alt_ordering", "negative_double183", "negative_double231"):
        r = runs[run]
        check(not set(r["primes"]) & fit_primes, f"{run}: ledger prime used by a fit")
        acc, by = sums(run) if run != "default" else (base, base_by)
        groups = {}
        for (p, x, key, name), v in acc.items():
            e = exact((key, None, name), p, x)
            if e is None:
                continue
            g = groups.setdefault(name, {"compared": 0, "equal": 0})
            g["compared"] += 1
            g["equal"] += int(e == v)
        out[run] = {"primes": r["primes"], "eps": r["eps"], "sum_of_shares_vs_exact": groups,
                    "chain_groups_recorded": {k: v for k, v in r["groups_recorded"].items() if k.startswith("all:")}}
        for name, g in groups.items():
            rec = r["groups_recorded"][f"all:{name}"]
            check(g == rec, f"{run}: {name} sum-of-shares check {g} differs from the recorded chain check {rec}")
            if not run.startswith("negative"):
                check(g["compared"] == 96 and g["equal"] == 96, f"{run}: {name} {g}")
        if run.startswith("negative"):
            src = run[-3:]
            check(groups["X165"]["equal"] == 0 and groups["Y165"]["equal"] == 0, f"{run}: doubled source not detected")
            # the doubled run is linear: its sum equals the exact class plus the default share of that source
            lin = sum(1 for (p, x, key, name), v in acc.items()
                      if exact((key, None, name), p, x) is not None
                      and v == (exact((key, None, name), p, x) + base_by[(p, x, key, f"from{src}", name)]) % p)
            out[run]["sum_equals_exact_plus_default_share"] = f"{lin}/{len(acc)}"
            check(lin == len(acc), f"{run}: doubled run is not exact + one more {src} share")
    # order dependence: single-source shares differ between the 247 orderings at every cell
    kalt = sums("k_alt_ordering")[1]
    dep = {}
    for (p, x, key, src, name), v in base_by.items():
        if name in ("X165", "Y165") and (p, x, key, src, name) in kalt:
            d = dep.setdefault(src, {"compared": 0, "equal": 0})
            d["compared"] += 1
            d["equal"] += int(kalt[(p, x, key, src, name)] == v)
    check(all(d["equal"] == 0 and d["compared"] == 192 for d in dep.values()) and len(dep) == 3,
          f"single-source shares are not order dependent: {dep}")
    out["shares_default_vs_k_alt_equal"] = dep
    # overlap guard: adding the (independently matched) 231-only share to the complete class changes it everywhere
    over = sum(1 for (p, x, key, src, name), v in base_by.items() if src == "from231" and name in ("X165", "Y165")
               and v % p == 0)
    check(over == 0, "a zero 231 share cell would make the overlap guard blind")
    out["overlap_guard"] = ("complete + from231 differs from complete in 192/192 default X165/Y165 cells: the mask231 "
                            "rows 23/24 share is contained in the complete class and must never be added")
    out["negative_drop167"] = runs["negative_drop167"]["error"]
    check("167" in (runs["negative_drop167"]["error"] or ""), "omitting mid 167 did not raise the completeness error")
    return out


# ----------------------------------------------------------------------------------------------- mids vs 9740de1
def mid_checks(data):
    five = data["five_line"]["targets"]
    co = data["coefficients"]["records"]
    out = {}
    for mid in ("181", "229"):
        recs = five[mid]["records"]
        cps = five[mid]["records_cprime"]
        main, spin = [0, 0], [0, 0]
        for f in FLAVOURS:
            for kind in ("total", "induced"):
                for part in ("re", "im"):
                    for ab, un in (("A", "UNIT"), ("B", "DOT3")):
                        main[0] += 1
                        main[1] += rational_equal(rat(co[f"{f}|16|{kind}|{ab}{mid}"][part]),
                                                  rat(recs[f"{f}|16|{kind}|combined"][f"{un}_{part}"]))
        for key, ref in (("n_l^0|19", recs["n_l^0|19|total|combined"]), ("n_l^1|19", recs["n_l^1|19|total|combined"]),
                         ("cprime|1", cps["n_l^0|cprime1|total|combined"])):
            for part in ("re", "im"):
                for ab, un in (("A", "UNIT"), ("B", "DOT3")):
                    spin[0] += 1
                    spin[1] += rational_equal(rat(co[f"{key}|total|{ab}{mid}"][part]), rat(ref[f"{un}_{part}"]))
        check(main == [16, 16] and spin == [12, 12], f"mid {mid} differs from the released five-line fixture: {main} {spin}")
        out[mid] = {"column16_total_induced": f"{main[1]}/{main[0]}", "spin_col19_and_cprime": f"{spin[1]}/{spin[0]}"}
    return out


# ----------------------------------------------------------------------------------------------- contraction
def master_tables(data):
    t, a = data["table"], data["alternate"]
    check(a["native_event"] == t["native_event"], "the two transports use different events")
    alts = {r["published_row"]: {c["weight"]: c for c in r["coefficients"]} for r in a["canonical"]}
    out = {"s4": {}, "s0": {}}
    for r in t["canonical"]:
        row = r["published_row"]
        out["s4"][row] = {c["weight"]: (mp.mpc(c["re"], c["im"]), mp.mpf(c["absolute_error"])) for c in r["coefficients"]}
        out["s0"][row] = {w: (mp.mpc(c["alternate_re"], c["alternate_im"]), mp.mpf(c["alternate_error"]))
                          for w, c in alts[row].items()}
    for ev in EVENTS:
        lab = {x["label"]: x for x in data[f"bank_{ev}"]["labels"]}
        out[f"bank_{ev}"] = {int(k[3:-1]): {w["weight"]: (mp.mpc(w["re"], w["im"]), mp.mpf(w["abs_error"]))
                                            for w in v["weights"]} for k, v in lab.items() if k.startswith("T1[")}
    out["bank"] = out["bank_archived"]
    for src, tab in out.items():
        for row in ROWS:
            check(sorted(tab.get(row, {})) == [0, 1, 2, 3, 4], f"{src}: T1[{row}] lacks a transported weight 0..4")
    return out


class Contractor:
    def __init__(self, masters, root, rows=ROWS, phase=-1, root_sheet=1):
        self.m = masters
        self.root = root * root_sheet
        self.rows = dict(zip(ROWS, rows))
        self.phase = phase
        self.norm = (16 * mp.pi ** 2) ** 2 * MT

    def series(self, rec):
        """{direction: {n: (re, im)}} exact raw Laurent coefficients (high enough for eps^0 after the eps powers)."""
        out = {}
        for d, (row, p, _) in DIRECTIONS.items():
            re_ = laurent(*rat(rec[d]["re"]), p)
            im_ = laurent(*rat(rec[d]["im"]), p)
            out[d] = {k: (re_.get(k, Q(0)), im_.get(k, Q(0))) for k in sorted(set(re_) | set(im_))}
        return out

    def contract(self, ser, source, wmax=None):
        """{direction: {k: (value, radius)}} for k <= 0; raises on a needed weight beyond the table."""
        out = {}
        for d, (row, p, rootname) in DIRECTIONS.items():
            tab = self.m[source][self.rows[row]]
            top = max(tab) if wmax is None else wmax
            res = {}
            for n, (cr, ci) in ser[d].items():
                c = mp.mpc(mpq(cr), mpq(ci))
                if rootname:
                    c = c / self.root
                for w in range(0, 1 - n + p):
                    k = n + w - p
                    check(w <= top, f"T1[{self.rows[row]}] weight {w} beyond the transported range is needed (order {k})")
                    v, err = tab[w]
                    acc = res.setdefault(k, [mp.mpc(0), mp.mpf(0)])
                    acc[0] += c * v
                    acc[1] += abs(c) * err
            out[d] = res
        return out

    def born(self, z):
        return 2 * mp.re(self.phase * mp.j * z) / self.norm


def with_exp(by_order):
    return mp.fsum(c * (2 * mp.euler) ** (-k) / mp.factorial(-k) for k, c in by_order.items() if k <= 0)


def classes(rec_of):
    """total, induced and exact direct = total - induced records for a flavour/column."""
    tot, ind = rec_of("total"), rec_of("induced")
    direct = {d: {part: [[str(x) for x in y] for y in radd(rat(tot[d][part]), rat(ind[d][part]), -1)] for part in ("re", "im")}
              for d in ("X", "Y")}
    return {"total": tot, "induced": ind, "direct": direct}


def records(data, f, col, kind):
    co = data["coefficients"]["records"]
    return {"X": co[f"{f}|{col}|{kind}|X165"], "Y": co[f"{f}|{col}|{kind}|Y165"]}


def born_entry(con, ser, sources=SOURCES):
    res = {s: con.contract(ser, s) for s in sources}
    out, raw, rad = {}, {}, {}
    for s in sources:
        tot, r = {}, {}
        for d, by in res[s].items():
            for k, (v, e) in by.items():
                tot[k] = tot.get(k, 0) + v
                r[k] = r.get(k, 0) + e
        b = {k: con.born(v) for k, v in sorted(tot.items())}
        raw[s], rad[s] = b, r
        out[s] = {"raw": {str(k): digits(v) for k, v in b.items()}, "finite_with_exp": digits(with_exp(b))}
    scale = 2 / con.norm
    out["by_direction_s4"] = {d: {str(k): digits(con.born(v)) for k, (v, _) in sorted(by.items())} for d, by in res["s4"].items()}
    out["transport_radius_finite_raw_s4_table"] = digits(scale * rad["s4"].get(0, 0), 5)
    out["transport_radius_finite_exp_s4_table"] = digits(with_exp({k: scale * v for k, v in rad["s4"].items()}), 5)
    if "bank" in rad:
        out["transport_radius_finite_raw_bank"] = digits(scale * rad["bank"].get(0, 0), 5)
    for s in sources:
        if s in ("s0", "bank"):
            out[f"s4_minus_{s}_finite_raw"] = digits(raw["s4"].get(0, 0) - raw[s].get(0, 0), 5)
            out[f"s4_minus_{s}_finite_exp"] = digits(with_exp(raw["s4"]) - with_exp(raw[s]), 5)
            out[f"s4_minus_{s}_max_all_orders"] = digits(max(abs(raw["s4"][k] - raw[s].get(k, 0)) for k in raw["s4"]), 5)
    return out, raw


def physics(data, con):
    phys, raw = {}, {}
    for f in FLAVOURS:
        phys[f] = {}
        for kind, rec in classes(lambda kd: records(data, f, 16, kd)).items():
            ser = con.series(rec)
            entry, r = born_entry(con, ser)
            for k in ("-4", "-3"):
                check(r["s4"].get(int(k), 0) == 0, f"{f} {kind}: Born eps^{k} must vanish exactly")
            phys[f][kind] = entry
            raw[(f, kind)] = r["s4"]
    return phys, raw


def spin_ledger(data, con, radius):
    """Signed spin/orientation ledger (total kind; the spin fit has no induced/direct split)."""
    def born(rec):
        r = born_entry(con, con.series(rec), ("s4", "s0", "bank"))[1]["s4"]
        return r

    def e2(rec):
        return {d: {p: [["0", "0"] + rec[d][p][0], rec[d][p][1]] for p in ("re", "im")} for d in ("X", "Y")}

    def summ(a, b, s=1, sc=None):
        return {d: {p: [[str(x) for x in y] for y in radd(rat(a[d][p]), rat(b[d][p]) if sc is None else
                                                       rmul_poly(rat(b[d][p]), sc), s)] for p in ("re", "im")} for d in ("X", "Y")}

    packed = records(data, "n_l^0", 19, "total")
    cp = records(data, "cprime", 1, "total")
    orient = records(data, "n_l^1", 19, "total")
    eff = {"n_l^0": {"P_minus_L68_full_spin_shift": summ(packed, e2(cp)), "packed_col19_2cprime_plus_3cprime_eps": packed,
                     "cprime_eps2": e2(cp), "col19_minus_(2+3eps)cprime_quantization": summ(packed, cp, -1, [Q(2), Q(3)])},
           "n_l^1": {"orientation_D0939_minus_D0937_col19": orient}}
    out = {}
    for f, effs in eff.items():
        sub = radius[f]
        out[f] = {}
        for name, rec in effs.items():
            b = born(rec)
            fin, ex = b.get(0, mp.mpf(0)), with_exp(b)
            out[f][name] = {"laurent_raw_s4": {str(k): digits(v, 12) for k, v in b.items()},
                            "finite_raw": digits(fin, 12), "finite_exp": digits(ex, 12),
                            "relative_to_column16_total_raw": digits(abs(fin / sub["value_raw"]), 4),
                            "over_master_transport_radius_raw": digits(abs(fin) / sub["radius_raw"], 4)}
    c = born(cp)
    lo = min(c)
    l67 = {k: (c.get(k, 0) + c.get(k - 1, 0)) / 2 for k in range(lo, 1)}
    l78 = {k: -(c.get(k, 0) + c.get(k - 1, 0) / 2) for k in range(lo, 1)}
    out["n_l^0"]["L67_minus_L68"] = {"finite_raw": digits(l67[0], 12), "finite_exp": digits(with_exp(l67), 12)}
    out["n_l^0"]["L78_minus_L68"] = {"finite_raw": digits(l78[0], 12), "finite_exp": digits(with_exp(l78), 12)}
    out["identities"] = ("P - L68 = c'(eps+1)(eps+2) = (2c' + 3c' eps) + c' eps^2 for the quadratic fit through D_s = 6, 7, 8; "
                         "L67 - L68 = c'(1+eps)/2; L78 - L68 = -c'(1+eps/2); all formed exactly before contraction")
    out["scope"] = "total kind only: the induced/direct split of the spin and orientation effects is not computed"
    return out


# ----------------------------------------------------------------------------------------------- scalar anchor
def scalar_anchor(data, masters, con_anchor_rows):
    s4 = evidence(data, f"{EVIDENCE_REVIEW}/step4_scalar_anchor.json")
    out = {"method": ("reviewer's independent non-IBP, non-DEQ, non-transport evaluation: analytic massless k-loop bubble, "
                      "massive-triangle Feynman parameters, exact 2F1 along a complex contour, Cauchy extraction in eps "
                      "(N = 32, radius 0.04, 40 digits); portable script scalar_anchor.py"),
           "metric": "per weight |anchor - reference| / max(1, |reference|); maximum over weights 0..4",
           "events": {}}
    worst = mp.mpf(0)
    anchors = {}
    for ev in EVENTS:
        e = s4["events"][ev]
        res = {}
        for row in ROWS:
            ws = e["rows"][str(row)]["weights"]
            anc = {int(w): mp.mpc(v["anchor_re"], v["anchor_im"]) for w, v in ws.items()}
            anchors[(ev, row)] = anc
            refs = {"bank_e951f88": masters[f"bank_{ev}"][row]}
            if ev == "archived":
                refs |= {"s4": masters["s4"][row], "s0": masters["s0"][row]}
            r = {}
            for name, tab in refs.items():
                sc = max(abs(anc[w] - tab[w][0]) / max(1, abs(tab[w][0])) for w in range(5))
                r[f"max_scaled_vs_{name}"] = digits(sc, 5)
                worst = max(worst, sc)
            rec = e["rows"][str(row)]
            check(abs(mp.mpf(r["max_scaled_vs_bank_e951f88"]) - mp.mpf(rec["max_scaled_diff_bank"])) <= mp.mpf("1e-3") * mp.mpf(rec["max_scaled_diff_bank"]),
                  f"{ev} T1[{row}]: recomputed scaled difference differs from the reviewer's")
            if ev != "archived":
                r["s4_s0"] = "not provided (the D0409 transports exist only at the archived event)"
            res[f"T1[{row}]"] = r
        out["events"][ev] = res
    check(worst < mp.mpf("1e-25"), f"scalar anchor differs from the masters by {worst}")
    out["max_scaled_difference_all"] = digits(worst, 5)
    out["anchor_negative_controls_recorded"] = s4["anchor_negative_controls_at_eps_0.04"]
    out["contour_checks_recorded"] = {"2F1_vs_contour_max": max(x["rel_diff"] for x in s4["contour_2f1_checks"]),
                                      "eta_invariance": s4["contour_invariance"]}
    out["scope"] = ("anchors the masters T1[23], T1[24], the principal sqrtG4 sign and the crossed-chart row-24 (a, b) "
                    "factors at all three events; it is a master anchor, NOT a complete-247 coefficient anchor")
    masters["anchor"] = {row: {w: (v, mp.mpf(0)) for w, v in anchors[("archived", row)].items()} for row in ROWS}
    return out


# ----------------------------------------------------------------------------------------------- controls
def negative_controls(data, masters, root, chart, a, b, base):
    """Each mutation must move the reviewed finite totals by far more than any recorded spread."""
    n0 = base["n_l^0"]["total"]["s4"]["raw"]["0"]
    n1 = base["n_l^1"]["total"]["s4"]["raw"]["0"]

    def finite(con, f, rec=None, high_mut=None):
        rec = rec or records(data, f, 16, "total")
        ser = con.series(rec)
        if high_mut:
            ser = high_mut(ser)
        r = born_entry(con, ser, ("s4",))[1]["s4"]
        return r.get(0, mp.mpf(0))

    def basis_change(rec, A_shift, B_scale):
        """top = A X + B Y = (A + A_shift(eps) B) X + (B_scale B) Y' (exact)."""
        out = {}
        for p in ("re", "im"):
            A, B = rat(rec["X"][p]), rat(rec["Y"][p])
            out.setdefault("X", {})[p] = [[str(x) for x in y] for y in radd(A, rmul_poly(B, A_shift))]
            out.setdefault("Y", {})[p] = [[str(x) for x in y] for y in rmul_poly(B, [B_scale])]
        return out

    unc = [Q(x) for x in data["table"]["native_paper_chart"]]
    a2, b2 = unc[6] + unc[5] + unc[0], unc[6] + unc[0] + unc[3]
    muts = {
        "flip_sqrtG4": lambda f: finite(Contractor(masters, root, root_sheet=-1), f),
        "uncrossed_chart_for_a_b": lambda f: finite(Contractor(masters, root), f,
                                                     basis_change(records(data, f, 16, "total"), [Q(0), a * b2 / (2 * a2) - b / 2], a / a2)),
        "flip_b_sign_in_Y": lambda f: finite(Contractor(masters, root), f,
                                             basis_change(records(data, f, 16, "total"), [Q(0), -b], Q(1))),
        "swap_X_Y": lambda f: finite(Contractor(masters, root), f,
                                     {"X": records(data, f, 16, "total")["Y"], "Y": records(data, f, 16, "total")["X"]}),
        "eps_power_of_X_lowered_by_one": lambda f: finite(Contractor(masters, root), f, None,
                                                          lambda s: {"X": {k + 1: v for k, v in s["X"].items()}, "Y": s["Y"]}),
        "eps_power_of_X_raised_by_one": lambda f: finite(Contractor(masters, root), f, None,
                                                         lambda s: {"X": {k - 1: v for k, v in s["X"].items()}, "Y": s["Y"]}),
        "flipped_native_phase": lambda f: finite(Contractor(masters, root, phase=1), f),
        "bad_master_rows_25_26": lambda f: finite(Contractor(masters, root, rows=(25, 26)), f),
        "membership_drop_induced_tails": lambda f: finite(Contractor(masters, root), f,
                                                          classes(lambda kd: records(data, f, 16, kd))["direct"]),
    }
    out = {}
    for name, fn in muts.items():
        try:
            v1, v0 = fn("n_l^1"), fn("n_l^0")
        except ReleaseError as e:
            out[name] = {"rejected": str(e)}
            continue
        rel = max(abs(v1 - mp.mpf(n1)) / abs(mp.mpf(n1)), abs(v0 - mp.mpf(n0)) / abs(mp.mpf(n0)))
        check(rel > mp.mpf("1e-3"), f"negative control {name} was not detected ({rel})")
        out[name] = {"n_l^1_finite_raw": digits(v1, 12), "n_l^0_finite_raw": digits(v0, 12), "max_relative_shift": digits(rel, 4)}
    try:
        Contractor(masters, root).contract(Contractor(masters, root).series(records(data, "n_l^0", 16, "total")), "s4", wmax=3)
        raise ReleaseError("dropping transported weight 4 was not detected")
    except ReleaseError as e:
        check("weight 4" in str(e), str(e))
        out["missing_weight_4"] = "rejected: " + str(e)
    prod = data["producer"]
    for name, key in (("flip_sqrtG4", "negative_flip_sqrtG4"), ("uncrossed_chart_for_a_b", "control_uncrossed_chart")):
        for f in FLAVOURS:
            ref = mp.mpf(prod[key][f"{f}|total"]["born_s4"]["0"])
            mine = mp.mpf(out[name][f"{f}_finite_raw"])
            check(abs(mine - ref) <= mp.mpf("1e-10") * abs(ref), f"{name} {f}: {mine} vs producer {ref}")
        out[name]["agrees_with_producer"] = True
    return out


# ----------------------------------------------------------------------------------------------- coverage
def coverage(data, st):
    u = data["provenance"]["public_row_union"]
    below = [r for v in st["rows_below_T1_223"]["by_line_count"].values() for r in v]
    public = sorted(u["public_rows_at_parent"])
    check(set(public) <= set(below), "public rows outside the 36")
    check(not set(public) & set(ROWS), "rows 23/24 were already public")
    check(len(public) == u["public_count_at_parent"], "public count inconsistent")
    after = sorted(set(public) | set(ROWS))
    private = sorted(set(after) | set(u["reviewed_not_public"]))
    check(len(after) == u["public_count_after_release"] and len(private) == u["private_union_count"],
          "union arithmetic inconsistent with provenance")
    return {"parent": u["parent"], "public_rows_at_parent": public, "public_count_at_parent": len(public),
            "new_directions": list(ROWS), "public_rows_after_release": after,
            "public_count_after_release": f"{len(after)}/36", "reviewed_not_public": u["reviewed_not_public"],
            "private_union_count": f"{len(private)}/36", "open_rows": sorted(set(below) - set(private)),
            "statement": ("only the two directions T1[23], T1[24] are new; the mask231 rows 23/24 values are an "
                          "order-dependent share contained in this complete class and are never added")}


def double_counting(data, phys):
    """The mask231 rows 23/24 values are the order-dependent 231-only share contained in this class: never add them."""
    ind = evidence(data, f"{EVIDENCE_MILESTONES}/gg-common-native165-independent.json")
    m = ind["independent_contraction_and_shares"]["order_dependent_shares_and_231_double_counting_warning"]
    v = m["mask231_only_values"]
    out = {"mask231_share_rows_23_24": v, "contained_in_complete_class": m["why_231_cannot_be_added"],
           "forbidden_sums_finite_raw": {}}
    for f, key in (("n_l^0", "default_n_l0_T1_23_24"), ("n_l^1", "default_n_l1_T1_23_24")):
        tot = mp.mpf(phys[f]["total"]["s4"]["raw"]["0"])
        share = mp.fsum(mp.mpf(x) for x in v[key])
        check(abs(share) > mp.mpf("1e-4") * abs(tot), "the 231 share is too small for the overlap guard")
        out["forbidden_sums_finite_raw"][f] = {"complete": digits(tot, 12), "complete_plus_231_share_WRONG": digits(tot + share, 12)}
    k0, k1 = (mp.mpf(x) for x in v["default_n_l0_T1_23_24"]), (mp.mpf(x) for x in v["kalt_n_l0_T1_23_24"])
    check(list(k0) != list(k1), "the 231 share must differ between the 247 orderings")
    return out


def privacy_scan(data, here=HERE):
    """No absolute, private, host or remote path and no secret-like token in any shipped text."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("native165_build", here / "build.py")
    b = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(b)
    texts = {p.name: p.read_text() for p in sorted(here.iterdir())
             if p.is_file() and p.suffix in (".py", ".md", ".json", ".sh")}
    for name in ("coefficients", "ledger"):
        texts[f"{name}.json.gz"] = json.dumps(data[name])
    texts["evidence.json.gz (index)"] = json.dumps({k: v for k, v in data["evidence"].items() if k != "files"}
                                                   | {"file_names": sorted(data["evidence"]["files"])})
    for rel, f in data["evidence"]["files"].items():
        texts[rel] = f["text"]
    hits = {k: b.privacy_hits(t)[:3] for k, t in texts.items()}
    hits = {k: v for k, v in hits.items() if v}
    check(not hits, f"privacy scan: {hits}")
    return {"texts_scanned": len(texts), "forbidden_patterns": len(b.FORBIDDEN), "hits": 0}


# ----------------------------------------------------------------------------------------------- comparisons
def compare_external(data, phys, spin, masters_rel):
    prod = data["producer"]["born_column16"]
    worst_p, n_p = mp.mpf(0), 0
    for f in FLAVOURS:
        for kind in KINDS:
            mine, theirs = phys[f][kind], prod[f"{f}|{kind}"]
            scale = max(abs(mp.mpf(v)) for v in mine["s4"]["raw"].values())
            for b in ("s4", "s0"):
                for k, v in theirs[f"born_{b}"].items():
                    worst_p = max(worst_p, abs(mp.mpf(mine[b]["raw"].get(k, "0")) - mp.mpf(v)) / scale)
                    n_p += 1
                worst_p = max(worst_p, abs(mp.mpf(mine[b]["finite_with_exp"]) - mp.mpf(theirs[f"finite_exp_{b}"])) / scale)
                n_p += 1
            for d, by in (theirs["by_direction_s4"] or {}).items():
                for k, v in by.items():
                    worst_p = max(worst_p, abs(mp.mpf(mine["by_direction_s4"][d].get(k, "0")) - mp.mpf(v)) / scale)
                    n_p += 1
            if kind != "direct":
                rr = mp.mpf(theirs["bound_finite"])
                check(abs(mp.mpf(mine["transport_radius_finite_raw_s4_table"]) - rr) <= mp.mpf("1e-3") * rr,
                      f"{f} {kind}: transport radius differs from the producer")
        bank = data["producer"]["born_column16_bank_masters"][f"{f}|total"]["born_s4"]["0"]
        b = mp.mpf(phys[f]["total"]["bank"]["raw"]["0"])
        check(abs(b - mp.mpf(bank)) <= mp.mpf("1e-15") * abs(b), f"{f}: bank-master contraction differs from the producer")
    check(worst_p < mp.mpf("1e-14"), f"producer comparison failed: {worst_p}")
    # producer and reviewer spin numbers (12 quoted digits)
    ps = data["producer"]["spin"]
    ind = evidence(data, f"{EVIDENCE_MILESTONES}/gg-common-native165-independent.json")
    rv = ind["spin_orientation_and_uncertainty_audit"]["spin_and_orientation_verification"]["reproduced_values_total_kind_GeV_minus2"]
    pairs = [(spin["n_l^0"]["P_minus_L68_full_spin_shift"], ps["n_l^0"]["P_minus_L68_full_spin_shift|total"], rv["n_l^0_P_minus_L68"]),
             (spin["n_l^0"]["packed_col19_2cprime_plus_3cprime_eps"], ps["n_l^0"]["packed_col19|total"], rv["n_l^0_packed_col19"]),
             (spin["n_l^0"]["cprime_eps2"], ps["n_l^0"]["cprime_eps2|total"], rv["n_l^0_cprime_eps2"]),
             (spin["n_l^1"]["orientation_D0939_minus_D0937_col19"], ps["n_l^1"]["orientation_D0939_minus_D0937_col19|total"],
              rv["n_l^1_D0939_minus_D0937"])]
    worst_s, n_s = mp.mpf(0), 0
    for mine, p, r in pairs:
        for ref in (p, r):
            for key in ("finite_raw", "finite_exp"):
                worst_s = max(worst_s, abs(mp.mpf(mine[key]) - mp.mpf(ref[key])) / abs(mp.mpf(ref[key])))
                n_s += 1
    for name, rk in (("L67_minus_L68", "n_l^0_L67_minus_L68"), ("L78_minus_L68", "n_l^0_L78_minus_L68")):
        worst_s = max(worst_s, abs(mp.mpf(spin["n_l^0"][name]["finite_raw"]) - mp.mpf(rv[rk]["finite_raw"])) / abs(mp.mpf(rv[rk]["finite_raw"])))
        n_s += 1
    check(worst_s < mp.mpf("1e-10"), f"spin comparison failed: {worst_s}")
    # reviewer's independently verified central values
    cv = ind["independent_contraction_and_shares"]["verified_central_values_s4_GeV_minus2"]
    worst_i, n_i = mp.mpf(0), 0
    for f in FLAVOURS:
        c = cv[f"{f}_total"]
        e = phys[f]
        for k, v in c["raw"].items():
            worst_i = max(worst_i, abs(mp.mpf(e["total"]["s4"]["raw"][k]) - mp.mpf(v)) / abs(mp.mpf(c["raw"]["0"])))
            n_i += 1
        for mine, ref in ((e["total"]["s4"]["finite_with_exp"], c["exp"]), (e["induced"]["s4"]["raw"]["0"], c["induced_finite_raw"]),
                          (e["direct"]["s4"]["raw"]["0"], c["direct_finite_raw"])):
            worst_i = max(worst_i, abs(mp.mpf(mine) - mp.mpf(ref)) / abs(mp.mpf(ref)))
            n_i += 1
    check(worst_i < mp.mpf("1e-14"), f"independent comparison failed: {worst_i}")
    # reviewer's master-source spreads (4-5 quoted digits)
    sp = ind["independent_contraction_and_shares"]["exact_80d_master_source_spreads"]
    worst_r = mp.mpf(0)
    for f in FLAVOURS:
        for kind in KINDS:
            for s in ("s0", "bank"):
                ref = mp.mpf(sp[f][kind][f"s4_minus_{s}"]["raw_finite"])
                mine = abs(mp.mpf(phys[f][kind][f"s4_minus_{s}_finite_raw"]))
                worst_r = max(worst_r, abs(mine - ref) / ref)
            ref = mp.mpf(sp[f][kind]["s4_minus_scalar_anchor"]["raw_finite"])
            mine = abs(mp.mpf(masters_rel[f][kind]))
            worst_r = max(worst_r, abs(mine - ref) / ref)
    check(worst_r < mp.mpf("1e-2"), f"reviewer spread comparison failed: {worst_r}")
    return {"producer_values_compared": n_p, "producer_max_difference_relative_to_largest_order": digits(worst_p, 3),
            "spin_values_compared_with_producer_and_reviewer": n_s, "spin_max_relative_difference": digits(worst_s, 3),
            "independent_central_values_compared": n_i, "independent_max_relative_difference": digits(worst_i, 3),
            "reviewer_master_spreads_max_relative_difference_at_quoted_digits": digits(worst_r, 3)}


# ----------------------------------------------------------------------------------------------- review record
def review_record(data):
    ind = evidence(data, f"{EVIDENCE_MILESTONES}/gg-common-native165-independent.json")
    s3b = evidence(data, f"{EVIDENCE_REVIEW}/step3b_indep_chain.json")
    neg = s3b["negative_controls"]
    z = neg["zero_mid_167"]
    check(z["all:X165"] == {"compared": 8, "equal": 0} and z["all:Y165"] == {"compared": 8, "equal": 0},
          "zero_mid_167 must change all 16 X165/Y165 comparisons")
    check(all(z[f"all:{n}"] == {"compared": 8, "equal": 8} for n in ("A181", "B181", "A229", "B229")),
          "zero_mid_167 must leave the four 181/229 mid functions unchanged")
    blind = {}
    for mut in ("zero_mid_167", "double183", "double231", "drop_245_mu_extra", "flip_Y_b_sign"):
        g = neg[mut]
        blind[mut] = {"unchanged": sorted(k for k, v in g.items() if v["equal"] == v["compared"]),
                      "changed": sorted(k for k, v in g.items() if v["equal"] == 0)}
    check("all:Y165" in blind["flip_Y_b_sign"]["unchanged"] and "all:X165" in blind["flip_Y_b_sign"]["changed"],
          "b-sign blind direction changed")
    check("all:Y165" in blind["drop_245_mu_extra"]["unchanged"] and "all:X165" in blind["drop_245_mu_extra"]["changed"],
          "mu_extra blind direction changed")
    return {
        "receipt_sha256": data["evidence"]["files"][f"{EVIDENCE_MILESTONES}/gg-common-native165-independent.json"]["original_sha256"],
        "verdict": ind["verdict"],
        "resolution_of_167_wording": {
            "zero_mid_167": {"X165": z["all:X165"], "Y165": z["all:Y165"],
                             "A181_B181_A229_B229": {n: z[f"all:{n}"] for n in ("A181", "B181", "A229", "B229")}},
            "reading": ("zeroing mid 167 changes every one of the 16 X165/Y165 comparisons (equal = 0 of 8 for each) "
                        "while each of the four 181/229 mid-direction checks stays equal 8/8; omitting 167 from the "
                        "routing instead raises the completeness error"),
            "drop_167_guard": neg["drop_167_guard"]},
        "blind_one_dimensional_directions": {
            "flip_b_sign_in_Y": blind["flip_Y_b_sign"]["unchanged"],
            "drop_245_mu_extra": blind["drop_245_mu_extra"]["unchanged"],
            "note": ("a single direction can miss a consequential mutation: Y165 alone is blind to both; X165, the pair "
                     "together, and the scalar anchor (for the b sign) detect them")},
        "mutation_groups": blind,
        "independent_modular_chain": {k: s3b[k] for k in ("fresh_primes", "eps_points")} | {
            "default_groups": s3b["default_chain"]["groups"], "alt_target_groups": s3b["alt_target_plan"]["groups"],
            "kalt_groups": s3b["kalt_chain"]["groups"], "shares_default_vs_kalt": s3b["kalt_chain"]["share_default_vs_kalt"]},
        "raw_ibp_rows": {k: v for k, v in ind["independent_ibp_and_exact_function_checks"]["step3a_raw_ibp_plan_validation"].items()
                         if k != "newly_discovered_plans"},
        "third_master_basis_UNIT_D8dot": ind["independent_ibp_and_exact_function_checks"]["step3c_meaningfully_different_elimination"]["archived_third_master_basis_UNIT_D8dot"]["vs_plan165_targets"],
        "receipt_sha256_step3a_step3b_step3c_step4": {
            n: data["evidence"]["files"][f"{EVIDENCE_REVIEW}/{n}"]["original_sha256"]
            for n in ("step3a_ibp_validation.json", "step3b_indep_chain.json", "step3c_different_elim.json", "step4_scalar_anchor.json")},
        "shared_assumptions": ind["shared_assumptions_and_limitations"],
        "required_publication_fixes": ind["required_publication_fixes"],
    }


# ----------------------------------------------------------------------------------------------- assembly
def run(data, stages=None):
    stages = {} if stages is None else stages
    t0 = time.perf_counter()
    st = structure(data)
    basis, chart, a, b, root = literal_basis(data, st)
    stages["structure"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    recon, fit_primes = reconstruction(data)
    low = lowest_orders(data)
    led = ledger_checks(data, fit_primes)
    mids = mid_checks(data)
    stages["exact_checks"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    masters = master_tables(data)
    con = Contractor(masters, root)
    phys, raw = physics(data, con)
    anchor = scalar_anchor(data, masters, ROWS)
    rel_anchor = {}
    for f in FLAVOURS:
        rel_anchor[f] = {}
        for kind, rec in classes(lambda kd: records(data, f, 16, kd)).items():
            r = born_entry(con, con.series(rec), ("s4", "anchor"))[1]
            rel_anchor[f][kind] = digits(r["s4"].get(0, 0) - r["anchor"].get(0, 0), 5)
            phys[f][kind]["s4_minus_scalar_anchor_finite_raw"] = rel_anchor[f][kind]
    radius = {f: {"value_raw": raw[(f, "total")][0],
                  "radius_raw": mp.mpf(phys[f]["total"]["transport_radius_finite_raw_s4_table"])} for f in FLAVOURS}
    spin = spin_ledger(data, con, radius)
    stages["contractions"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    neg = negative_controls(data, masters, root, chart, a, b, phys)
    stages["negative_controls"] = time.perf_counter() - t0
    cov = coverage(data, st)
    cov["never_add"] = double_counting(data, phys)
    t0 = time.perf_counter()
    privacy = privacy_scan(data)
    stages["privacy_scan"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    cmp = compare_external(data, phys, spin, rel_anchor)
    rev = review_record(data)
    stages["comparisons"] = time.perf_counter() - t0
    uncert = {f: {
        "master_only_modeled_transport_radius_finite_raw": phys[f]["total"]["transport_radius_finite_raw_s4_table"],
        "master_only_modeled_transport_radius_finite_exp": phys[f]["total"]["transport_radius_finite_exp_s4_table"],
        "s4_minus_s0_finite_raw": phys[f]["total"]["s4_minus_s0_finite_raw"],
        "s4_minus_bank_finite_raw": phys[f]["total"]["s4_minus_bank_finite_raw"],
        "s4_minus_scalar_anchor_finite_raw": phys[f]["total"]["s4_minus_scalar_anchor_finite_raw"],
        "nature": "masters only (modeled T1 transport radius and measured master-source spreads); NOT a total error"}
        for f in FLAVOURS}
    uncert["n_l^0"]["numerator_diagnostic_D0496_P_minus_L68"] = {
        k: spin["n_l^0"]["P_minus_L68_full_spin_shift"][k] for k in ("finite_raw", "finite_exp")}
    uncert["n_l^0"]["numerator_diagnostic_D0496_P_minus_L68"]["meaning"] = (
        "tests one analytically zero quadratic c' mode of the binary64 D0496 spin fit; it is NOT a bound on the "
        "degree-0/1 numerator bias")
    uncert["n_l^1"]["numerator_diagnostic_D0939_minus_D0937"] = {
        k: spin["n_l^1"]["orientation_D0939_minus_D0937_col19"][k] for k in ("finite_raw", "finite_exp")}
    uncert["unmeasured_here"] = ["D0496 colour route C - A (column 17 - 16)", "D0496 vanishing-colour fit (column 18)",
                                 "induced/direct decomposition of the spin and orientation effects",
                                 "common degree-0/1 binary64 bias of the upstream numerator fits"]
    proj = {
        "schema": "ttH-common247-native165-projections-v1",
        "units": "GeV^-2",
        "observable": ("bare, unaveraged 2 Re sum_h B_h^dagger G M_h with g_s = |g_Htt| = 1, native phase "
                       "-i/[(16 pi^2)^2 m_t], m_t = mu = 173.3 GeV, raw measure d^Dk/(i pi^{D/2}) per loop, "
                       "D = 4 - 2 eps; 'finite_with_exp' multiplies the Laurent series by exp(2 gamma_E eps)"),
        "flavours": {"n_l^1": "D0937+D0939 per light flavour", "n_l^0": "D0496"},
        "classes": {"total": "all 297 weighted native-247 words", "induced": "222 eight-line upper-row tails",
                    "direct": "75 native-direct words = total - induced (exact)"},
        "master_sources": {"s4": INPUTS["table"], "s0": INPUTS["alternate"], "bank": INPUTS["bank_archived"]},
        "scope": ("partial lower projection of the complete grouped native-247 row onto T1[23] and T1[24] (T1 sector 149) "
                  "at the fixed archived 500 GeV event; a building block, not a physical parent or full-channel total, "
                  "not a second-point result"),
        "structure": st, "literal_basis": basis, "reconstruction": recon,
        "raw_coefficient_lowest_order": low, "fresh_field_ledger": led, "mids_vs_released_five_line": mids,
        "born": phys, "spin_orientation_total_kind": spin, "uncertainties_kept_separate": uncert,
        "scalar_anchor": anchor, "negative_controls": neg, "coverage": cov, "independent_review": rev,
        "privacy_scan": privacy,
    }
    proj["comparisons"] = cmp
    return proj


def dump(obj):
    return json.dumps(obj, indent=1, sort_keys=True, default=str) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--output", type=Path, help="write projections here instead of comparing with the tracked file")
    a = ap.parse_args(argv)
    stages = {}
    t0 = time.perf_counter()
    data = load_inputs()
    stages["load"] = time.perf_counter() - t0
    proj = run(data, stages)
    text = dump(proj)
    if a.output:
        a.output.parent.mkdir(parents=True, exist_ok=True)
        a.output.write_text(text)
    else:
        check(text == (HERE / "projections.json").read_text(), "recomputed projections differ from projections.json")
    print(json.dumps({"result": "pass", "projections_sha256": hashlib.sha256(text.encode()).hexdigest(),
                      "comparisons": proj["comparisons"],
                      "stage_seconds": {k: round(v, 2) for k, v in stages.items()}}, indent=1))


if __name__ == "__main__":
    try:
        main()
    except ReleaseError as e:
        print(f"FAIL: {e}", file=sys.stderr)
        sys.exit(1)
