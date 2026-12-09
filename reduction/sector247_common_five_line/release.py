"""Common mask-247 five-line projections at the fixed 500 GeV Born point: replay, checks and physical tables.

From the exact Q(eps) top-level coefficients (coefficients.json.gz), the literal T1 basis rows (paper-tables.json)
and the two independently transported canonical T1 master vectors in benchmarks/, this script

  * re-checks the readable native -> T1 mapping through the native line map and the basis.m topologies,
  * re-checks the exact identity  combined = mother + second  and the exact eps^-5 cancellation per pair,
  * contracts the combined class onto both T1 rows (both flavours, total/induced/direct, both boundaries s4/s0,
    raw Laurent orders and the exp(2 gamma_E eps) measure, propagated transport bounds),
  * forms the D0937/D0939 and D0496 control columns and the D0496 spin-fit shift P - L68 exactly,
  * contracts the published D0409 below-215 weights as an anchor control on the ten rows that have one,
  * compares with the producer's numbers (producer.json) and the independent receipt (provenance.json), and
  * compares everything with the tracked projections.json (or writes a fresh one with --output).

Run from anywhere (Python >= 3.11 with mpmath):
    python -B -I reduction/sector247_common_five_line/release.py
    python -B -I reduction/sector247_common_five_line/release.py --output /tmp/x/projections.json
"""
import argparse
import ast
import gzip
import hashlib
import json
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
mp.mp.dps = 50

TABLE = "benchmarks/two-loop-D0409-matched-masters.json"
ALT = "benchmarks/two-loop-D0409-independent-sources.json"
BELOW = "reduction/fixtures/two-loop-gg-d0409-below215-matched-masters.json"
BELOW_COEF = "reduction/fixtures/two-loop-gg-d0409-below215-master-coefficients.json.gz"
LOCAL = ("coefficients.json.gz", "paper-tables.json", "producer.json", "provenance.json")
MT = mp.mpf("173.3")
FLAVOURS = ("n_l^1", "n_l^0")
CLASSES = ("total", "induced", "direct")
BOUNDARIES = ("s4", "s0")
ANCHORED = (39, 40, 53, 54, 68, 69, 70, 71, 72, 73)
# native line Dk -> paper T1 propagator rho_j (k = L + p1, l = -K, outgoing t <-> tbar exchange; D4 is irreducible):
# D1->E3->rho1, D2->E4->rho4, D3->E7->rho5, D5->E5->rho7, D6->E6->rho8, D7->E1->rho2, D8->E2->rho3
LINE_MAP = {1: 1, 2: 4, 3: 5, 5: 7, 6: 8, 7: 2, 8: 3}
DOT_LINE = 3            # the dotted native line D3 = rho5 = z5 of basis.m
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


# ----------------------------------------------------------------------------------------------- inputs
def load_inputs(root=ROOT, here=HERE):
    data = {
        "coefficients": json.loads(gzip.decompress((here / "coefficients.json.gz").read_bytes())),
        "tables": json.loads((here / "paper-tables.json").read_text()),
        "producer": json.loads((here / "producer.json").read_text()),
        "provenance": json.loads((here / "provenance.json").read_text()),
        "canonical": json.loads((root / TABLE).read_text()),
        "alternate": json.loads((root / ALT).read_text()),
        "below": json.loads((root / BELOW).read_text()),
        "below_coef": json.loads(gzip.decompress((root / BELOW_COEF).read_bytes())),
    }
    pinned = data["provenance"]["repository_inputs"]
    for rel_path in (TABLE, ALT, BELOW, BELOW_COEF):
        check(sha256(root / rel_path) == pinned[rel_path], f"input digest changed: {rel_path}")
    for name in LOCAL[:3]:
        check(sha256(here / name) == pinned[f"reduction/sector247_common_five_line/{name}"],
              f"release fixture digest changed: {name}")
    return data


# ----------------------------------------------------------------------------------------------- algebra
class Term:
    """Polynomial in eps with rational coefficients times a monomial of named roots and a power of z5."""

    def __init__(self, c, roots=(), z5=0):
        self.c = {k: Q(v) for k, v in c.items() if v}
        self.roots = tuple(sorted(roots))
        self.z5 = z5

    @staticmethod
    def of(x):
        return x if isinstance(x, Term) else Term({0: Q(x)})

    def __add__(self, o):
        o = Term.of(o)
        if not o.c:
            return self
        if not self.c:
            return o
        check(self.roots == o.roots and self.z5 == o.z5, "sum of unlike root/dot monomials")
        c = dict(self.c)
        for k, v in o.c.items():
            c[k] = c.get(k, 0) + v
        return Term(c, self.roots, self.z5)

    def __neg__(self):
        return Term({k: -v for k, v in self.c.items()}, self.roots, self.z5)

    def __sub__(self, o):
        return self + (-Term.of(o))

    def __mul__(self, o):
        o = Term.of(o)
        c = {}
        for a, x in self.c.items():
            for b, y in o.c.items():
                c[a + b] = c.get(a + b, 0) + x * y
        return Term(c, self.roots + o.roots, self.z5 + o.z5)

    def __truediv__(self, o):
        o = Term.of(o)
        check(set(o.c) == {0} and not o.roots, "division by eps, a root or a non-constant")
        v = o.c[0]
        return Term({a: x / v for a, x in self.c.items()}, self.roots, self.z5 - o.z5)

    def __pow__(self, n):
        r = Term({0: 1})
        for _ in range(n):
            r = r * self
        return r


def evaluate(expr, env):
    """Evaluate a basis.m / roots.m expression with an AST whitelist (no eval)."""
    tree = ast.parse(expr.replace("^", "**"), mode="eval")

    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, int):
            return Term.of(n.value)
        if isinstance(n, ast.Name):
            check(n.id in env, f"unknown symbol {n.id}")
            return env[n.id]
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
            v = ev(n.operand)
            return -v if isinstance(n.op, ast.USub) else v
        if isinstance(n, ast.BinOp):
            a = ev(n.left)
            if isinstance(n.op, ast.Pow):
                check(isinstance(n.right, ast.Constant) and isinstance(n.right.value, int), "non-integer power")
                return a ** n.right.value
            b = ev(n.right)
            if isinstance(n.op, ast.Add):
                return a + b
            if isinstance(n.op, ast.Sub):
                return a - b
            if isinstance(n.op, ast.Mult):
                return a * b
            if isinstance(n.op, ast.Div):
                return a / b
        raise ReleaseError(f"unsupported expression node {ast.dump(n)[:60]}")

    return ev(tree)


def chart_env(chart):
    names = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")
    return {k: Term.of(v) for k, v in zip(names, chart, strict=True)}


def parse_definition(text):
    head, ins = text.split(", Insertion[", 1)
    check(head.startswith("Topology[{") and ins.endswith("]]"), f"bad basis row {text[:40]}")
    topo = [int(x) for x in head[len("Topology[{"):].rstrip("}").split(",")]
    return topo, ins[:-2]


def row_factor(tables, row, chart, dotted, swap=None):
    """Literal basis.m insertion for a T1 row; dotted rows must carry exactly one 1/z5 (the native D3 dot)."""
    topo, ins = parse_definition(tables["definitions"][str(swap or row)])
    env = chart_env(chart)
    env["ep"] = Term({1: 1})
    env["z5"] = Term({0: 1}, (), 1)
    for r in tables["radicands"]:
        env[r] = Term({0: 1}, (r,))
    t = evaluate(ins, env)
    check(t.z5 == (-1 if dotted else 0), f"T1[{row}]: dot structure {t.z5} does not match the {'DOT3' if dotted else 'UNIT'} direction")
    return topo, Term(t.c, t.roots, 0)


def root_value(tables, name, chart, sheet=1):
    rad = evaluate(tables["radicands"][name], chart_env(chart))
    check(set(rad.c) <= {0} and not rad.roots, f"radicand {name} is not a chart constant")
    r = rad.c.get(0, Q(0))
    v = mp.sqrt(mp.mpf(r.numerator) / r.denominator) if r >= 0 else mp.mpc(0, 1) * mp.sqrt(mp.mpf(-r.numerator) / r.denominator)
    return sheet * v


def laurent(num, den, poly, high=0):
    """Exact Laurent coefficients {k: Fraction} of num(eps) / (den(eps) * poly(eps)) for k <= high."""
    num = [Q(x) for x in num]
    if not any(num):
        return {}
    pc = [poly.c.get(k, Q(0)) for k in range(max(poly.c) + 1)]
    d = [Q(0)] * (len(den) + len(pc) - 1)
    for i, a in enumerate(den):
        a = Q(a)
        if a:
            for j, b in enumerate(pc):
                d[i + j] += a * b
    v = next(i for i, x in enumerate(d) if x)
    d = d[v:]
    n_terms = high + v + 1
    if n_terms <= 0:
        return {}
    inv = [1 / d[0]]
    for k in range(1, n_terms):
        inv.append(-sum(d[j] * inv[k - j] for j in range(1, min(k, len(d) - 1) + 1)) / d[0])
    out = {}
    for k in range(n_terms):
        c = sum(num[i] * inv[k - i] for i in range(min(k, len(num) - 1) + 1))
        if c:
            out[k - v] = c
    return out


def rational_equal_sum(a, b, c):
    """a == b + c for exact rational functions given as (num, den) ascending lists."""
    def mul(x, y):
        o = [0] * (len(x) + len(y) - 1)
        for i, p in enumerate(x):
            if p:
                for j, q in enumerate(y):
                    o[i + j] += p * q
        return o

    def add(x, y, s=1):
        n = max(len(x), len(y))
        return [(x[i] if i < len(x) else 0) + s * (y[i] if i < len(y) else 0) for i in range(n)]

    (na, da), (nb, db), (nc, dc) = ([[Q(t) for t in p] for p in r] for r in (a, b, c))
    lhs = mul(na, mul(db, dc))
    rhs = mul(da, add(mul(nb, dc), mul(nc, db)))
    return not any(add(lhs, rhs, -1))


# ----------------------------------------------------------------------------------------------- physics
def canonical(data, rows):
    t, a = data["canonical"], data["alternate"]
    check(a["native_event"] == t["native_event"], "the two canonical transports use different events")
    check(t["ordering"] == ["v12", "v23", "v34", "v45", "v15", "mt²", "q²"], "unexpected chart ordering")
    alts = {r["published_row"]: {c["weight"]: c for c in r["coefficients"]} for r in a["canonical"]}
    out = {}
    for r in t["canonical"]:
        if r["published_row"] in rows:
            al = alts[r["published_row"]]
            out[r["published_row"]] = {c["weight"]: {"s4": mp.mpc(c["re"], c["im"]),
                                                     "s0": mp.mpc(al[c["weight"]]["alternate_re"], al[c["weight"]]["alternate_im"]),
                                                     "err": mp.mpf(c["absolute_error"])} for c in r["coefficients"]}
    check(set(out) == set(rows), "missing canonical rows")
    return out, [Q(x) for x in t["top_crossed_paper_chart"]]


class Contractor:
    def __init__(self, data, rows, chart_override=None, sheet=1, swap_rows=False, phase=-1):
        self.tables = data["tables"]
        self.canon, chart = canonical(data, rows)
        self.chart = chart_override or chart
        self.sheet, self.swap, self.phase = sheet, swap_rows, phase
        self.norm = (16 * mp.pi ** 2) ** 2 * MT
        self._fac = {}

    def factor(self, row, dotted, partner):
        key = (row, dotted)
        if key not in self._fac:
            _, poly = row_factor(self.tables, row, self.chart, dotted, swap=partner if self.swap else None)
            rv = mp.mpf(1)
            for r in poly.roots:
                rv *= root_value(self.tables, r, self.chart, self.sheet)
            self._fac[key] = (poly, rv)
        return self._fac[key]

    def exact_series(self, rec, pair, high=0):
        """{row: {k: (re, im)}} exact T1 Laurent coefficients of A*UNIT + B*DOT3, before dividing by roots."""
        a, b = pair
        out = {}
        for name, row, dotted, partner in (("UNIT", a, False, b), ("DOT3", b, True, a)):
            poly, _ = self.factor(row, dotted, partner)
            re_ = laurent(*rec[f"{name}_re"], poly, high)
            im_ = laurent(*rec[f"{name}_im"], poly, high)
            out[row] = {k: (re_.get(k, Q(0)), im_.get(k, Q(0))) for k in sorted(set(re_) | set(im_))}
        return out

    def numeric(self, exact, pair):
        out = {}
        for row, dotted, partner in ((pair[0], False, pair[1]), (pair[1], True, pair[0])):
            _, rv = self.factor(row, dotted, partner)
            out[row] = {k: mp.mpc(mp.mpf(re.numerator) / re.denominator, mp.mpf(im.numerator) / im.denominator) / rv
                        for k, (re, im) in exact[row].items()}
        return out

    def contract(self, series, high=0):
        """{order: {s4, s0, err}} complex T1 contraction; set of (row, weight) beyond the transported weights."""
        tot, missing = {}, set()
        for row, ser in series.items():
            if not ser:
                continue
            canon = self.canon[row]
            wmax = max(canon)
            for k in range(min(ser), high + 1):
                acc = tot.setdefault(k, {"s4": mp.mpc(0), "s0": mp.mpc(0), "err": mp.mpf(0)})
                for n, c in ser.items():
                    w = k - n
                    if w < 0:
                        continue
                    if w > wmax:
                        missing.add((row, w))
                        continue
                    acc["s4"] += c * canon[w]["s4"]
                    acc["s0"] += c * canon[w]["s0"]
                    acc["err"] += abs(c) * canon[w]["err"]
        return tot, missing

    def born(self, z):
        return 2 * mp.re(self.phase * mp.j * z) / self.norm


def with_exp(by_order):
    return mp.fsum(c * (2 * mp.euler) ** (-k) / mp.factorial(-k) for k, c in by_order.items() if k <= 0)


def physical(con, series):
    tot, missing = con.contract(series)
    check(not {(r, w) for r, w in missing}, f"T1 weight beyond the transported range needed: {sorted(missing)}")
    out = {}
    for b in BOUNDARIES:
        raw = {k: con.born(v[b]) for k, v in sorted(tot.items())}
        out[b] = {"raw": {str(k): digits(v) for k, v in raw.items()}, "finite_with_exp": digits(with_exp(raw))}
    bound = {k: 2 * v["err"] / con.norm for k, v in tot.items()}
    out["finite_raw_bound"] = digits(bound.get(0, 0), 3)
    out["finite_exp_bound"] = digits(mp.fsum(c * (2 * mp.euler) ** (-k) / mp.factorial(-k) for k, c in bound.items()), 3)
    s4 = {k: con.born(v["s4"]) for k, v in tot.items()}
    s0 = {k: con.born(v["s0"]) for k, v in tot.items()}
    out["finite_raw_s4_minus_s0"] = digits(s4.get(0, 0) - s0.get(0, 0), 3)
    out["finite_exp_s4_minus_s0"] = digits(with_exp(s4) - with_exp(s0), 3)
    return out, s4


def sub_exact(x, y):
    rows = set(x) | set(y)
    out = {}
    for r in rows:
        ks = set(x.get(r, {})) | set(y.get(r, {}))
        out[r] = {}
        for k in sorted(ks):
            a = x.get(r, {}).get(k, (Q(0), Q(0)))
            b = y.get(r, {}).get(k, (Q(0), Q(0)))
            d = (a[0] - b[0], a[1] - b[1])
            if d[0] or d[1]:
                out[r][k] = d
    return out


def add_exact(x, y, s=1):
    return sub_exact(x, {r: {k: (-s * a, -s * b) for k, (a, b) in v.items()} for r, v in y.items()})


def shift(x, n):
    return {r: {k + n: v for k, v in s.items()} for r, s in x.items()}


def scale_exact(x, s):
    return {r: {k: (s * a, s * b) for k, (a, b) in v.items()} for r, v in x.items()}


# ----------------------------------------------------------------------------------------------- checks
def mapping_checks(data):
    """Definition-level checks for all sixteen rows: native mask -> T1 sector -> basis.m topology and dot."""
    out = {}
    tables = data["tables"]
    chart = [Q(x) for x in data["canonical"]["top_crossed_paper_chart"]]
    for T, t in data["coefficients"]["targets"].items():
        lines = [k for k in range(1, 9) if int(T) >> (k - 1) & 1]
        check(4 not in lines, f"native {T} contains the irreducible D4")
        sector = sum(1 << (LINE_MAP[k] - 1) for k in lines)
        check(sector == t["T1_sector"], f"native {T}: line map gives T1 sector {sector}, record says {t['T1_sector']}")
        check(DOT_LINE in lines, f"native {T}: no native D3 to carry the dot")
        rows = {}
        for row, dotted in zip(t["T1_rows"], (False, True), strict=True):
            topo, ins = parse_definition(tables["definitions"][str(row)])
            tsec = sum(1 << i for i, x in enumerate(topo[:8]) if x)
            check(tsec == sector and topo[8:] == [0, 0, 0], f"T1[{row}] topology {topo} is not T1 sector {sector}")
            check(all(x in (0, 1) for x in topo), f"T1[{row}] topology carries powers")
            _, poly = row_factor(tables, row, chart, dotted)
            rows[str(row)] = {"basis_m": tables["definitions"][str(row)], "direction": "DOT3" if dotted else "UNIT",
                              "roots": list(poly.roots), "eps_order_of_factor": min(poly.c),
                              "published_D0409_anchor": row in ANCHORED}
        for parent in (t["mother_basis_source"], t["second_source"]):
            check(int(T) & parent == int(T) and parent != int(T), f"source {parent} does not contain native {T}")
        out[T] = {"native_lines": [f"D{k}" for k in lines], "T1_rho": sorted(LINE_MAP[k] for k in lines),
                  "T1_sector": sector, "rows": rows}
    return out


def anchors(data, mutation=""):
    """Contract the published D0409 below-215 raw weights and compare with the published row values."""
    pairs = {214: (72, 73), 213: (70, 71), 211: (68, 69), 151: (53, 54), 87: (39, 40)}
    below, coef = data["below"], data["below_coef"]
    con = Contractor(data, set(ANCHORED), sheet=-1 if mutation == "sheet" else 1, swap_rows=mutation == "swap",
                     chart_override=[Q(x) for x in data["canonical"]["native_paper_chart"]] if mutation == "chart" else None)
    check([Q(x) for x in below["crossed_paper_chart"]] == canonical(data, set(ANCHORED))[1], "anchor chart differs")
    pub = {r["T1_master"]: {e["epsilon"]: mp.mpc(*e["value"]) for e in r["values"]} for r in below["rows"]}
    defs = {r["T1_master"]: " ".join(r["published_basis_definition"].split()).rstrip(",") for r in below["rows"]}
    for r, text in defs.items():
        check(text.replace(" ", "") == data["tables"]["definitions"][str(r)].replace(" ", ""),
              f"published D0409 definition of T1[{r}] differs from basis.m")
    per, worst = {}, mp.mpf(0)
    for f in coef["fits"]:
        a, b = pairs[f["paper_sector"]]
        terms = json.loads(f["terms"]) if isinstance(f["terms"], str) else f["terms"]
        rec = {}
        for t in terms:
            nm = "UNIT" if t["raw_basis"].startswith("undotted") else "DOT3"
            part = "re" if t["component"] == "real" else "im"
            num, den = t["numerator"], t["denominator"]
            if mutation == "conj" and part == "im":
                num = [-Q(x) for x in num]
            rec[f"{nm}_{part}"] = (num, den)
        try:
            ser = con.numeric(con.exact_series(rec, (a, b)), (a, b))
        except ReleaseError:
            per[str(a)] = per[str(b)] = "factor mismatch"
            worst = mp.inf
            continue
        for row in (a, b):
            tot, _ = con.contract({row: ser[row]})
            d = max(abs(tot.get(k, {"s4": 0})["s4"] - z) / max(1, abs(z)) for k, z in pub[row].items())
            per[str(row)] = digits(d, 3)
            worst = max(worst, d)
    return {"max_relative_difference": digits(worst, 3) if worst != mp.inf else "inf", "per_row": dict(sorted(per.items()))}, worst


# ----------------------------------------------------------------------------------------------- assembly
def target_projection(data, T, t, con_cache):
    pair = tuple(t["T1_rows"])
    con = con_cache.setdefault(pair, Contractor(data, set(pair)))
    rec = t["records"]
    ex = {}
    for f in FLAVOURS:
        for cl in ("total", "induced"):
            for src in ("combined", "mother", "second"):
                ex[(f, 16, cl, src)] = con.exact_series(rec[f"{f}|16|{cl}|{src}"], pair)
    # 1. exact identity combined = mother + second (rational functions, both A and B, re and im)
    ident = [rational_equal_sum(rec[f"{f}|16|{cl}|combined"][k], rec[f"{f}|16|{cl}|mother"][k], rec[f"{f}|16|{cl}|second"][k])
             for f in FLAVOURS for cl in ("total", "induced") for k in ("UNIT_re", "UNIT_im", "DOT3_re", "DOT3_im")]
    check(all(ident), f"native {T}: combined != mother + second in {ident.count(False)} components")
    # 2. weight five: eps^-5 T1 coefficients per class; combined must have none, shares cancel exactly
    w5 = {"rows_where_shares_need_T1_weight5": set(), "nonzero_share_components": 0, "components": 0,
          "counting": "flavour x class x row x (re, im) of the mother share; the second share is its exact negative"}
    for f in FLAVOURS:
        for cl in ("total", "induced"):
            for row in pair:
                c = ex[(f, 16, cl, "combined")][row]
                check(min(c, default=0) >= -4, f"native {T}: combined T1[{row}] coefficient has order {min(c)}")
                m = ex[(f, 16, cl, "mother")][row].get(-5, (Q(0), Q(0)))
                s = ex[(f, 16, cl, "second")][row].get(-5, (Q(0), Q(0)))
                check(m[0] == -s[0] and m[1] == -s[1], f"native {T}: share eps^-5 residues on T1[{row}] do not cancel")
                check(min(ex[(f, 16, cl, 'mother')][row], default=0) >= -5, f"native {T}: share pole beyond eps^-5")
                for part in (0, 1):
                    w5["components"] += 1
                    if m[part]:
                        w5["nonzero_share_components"] += 1
                        w5["rows_where_shares_need_T1_weight5"].add(row)
    w5["rows_where_shares_need_T1_weight5"] = sorted(w5["rows_where_shares_need_T1_weight5"])
    w5["combined_needs_T1_weight5"] = False
    w5["combined_lowest_T1_order"] = {f"{f}|{cl}|T1[{row}]": min(ex[(f, 16, cl, 'combined')][row], default=None)
                                      for f in FLAVOURS for cl in ("total", "induced") for row in pair}
    w5["share_lowest_T1_order"] = {f"{f}|{cl}|{src}|T1[{row}]": min(ex[(f, 16, cl, src)][row], default=None)
                                   for f in FLAVOURS for cl in ("total", "induced") for src in ("mother", "second") for row in pair}
    # 3. physical projection of the combined class
    phys, s4raw = {}, {}
    for f in FLAVOURS:
        phys[f] = {}
        series = {"total": ex[(f, 16, "total", "combined")], "induced": ex[(f, 16, "induced", "combined")]}
        series["direct"] = sub_exact(series["total"], series["induced"])
        for cl in CLASSES:
            num = con.numeric(series[cl], pair)
            entry, raw = physical(con, num)
            entry["per_row_finite_raw_s4"] = {}
            for row in pair:
                tot, _ = con.contract({row: num[row]})
                entry["per_row_finite_raw_s4"][str(row)] = digits(con.born(tot[0]["s4"])) if 0 in tot else "0"
            phys[f][cl] = entry
            s4raw[(f, cl)] = raw
    # 4. controls of the combined class (exact column differences before contraction)
    controls = {}
    for cl in ("total", "induced"):
        col = {}
        for f, c in (("n_l^1", 19), ("n_l^0", 16), ("n_l^0", 17), ("n_l^0", 18), ("n_l^0", 19)):
            col[(f, c)] = con.exact_series(rec[f"{f}|{c}|{cl}|combined"], pair)
        cp = {c: rec_cp for c, rec_cp in ((0, t["records_cprime"][f"n_l^0|cprime0|{cl}|combined"]),
                                         (1, t["records_cprime"][f"n_l^0|cprime1|{cl}|combined"]))}
        for k in ("UNIT_re", "UNIT_im", "DOT3_re", "DOT3_im"):
            check(rational_equal_sum(cp[0][k], rec[f"n_l^0|19|{cl}|combined"][k], ([0], [1])),
                  f"native {T}: packed c' chain column differs from main column 19")
        cps = con.exact_series(cp[1], pair, high=-2)
        controls[cl] = {
            "D0939_minus_D0937": col[("n_l^1", 19)],
            "D0496_colour_route_C_minus_A": sub_exact(col[("n_l^0", 17)], col[("n_l^0", 16)]),
            "D0496_vanishing_colour_fit": col[("n_l^0", 18)],
            "D0496_packed_affine": col[("n_l^0", 19)],
            "D0496_cprime_eps2": shift(cps, 2),
        }
        controls[cl]["D0496_P_minus_L68"] = add_exact(controls[cl]["D0496_packed_affine"], controls[cl]["D0496_cprime_eps2"])
    controls["direct"] = {k: sub_exact(controls["total"][k], controls["induced"][k]) for k in controls["total"]}
    ctl = {}
    for cl in CLASSES:
        ctl[cl] = {}
        for k, ser in controls[cl].items():
            tot, missing = con.contract(con.numeric(ser, pair))
            check(not missing, f"native {T}: control {k} needs T1 weight beyond 4: {sorted(missing)}")
            raw = {o: con.born(v["s4"]) for o, v in tot.items()}
            ctl[cl][k] = {"finite_raw_s4": digits(raw.get(0, 0), 8), "finite_exp_s4": digits(with_exp(raw), 8)}
    return {"exact_identity_combined_equals_mother_plus_second": f"{sum(ident)}/{len(ident)}",
            "weight_five": w5, "born": phys, "controls_s4": ctl}, s4raw


def compare_external(data, proj):
    """Producer numbers (all orders, both boundaries) and the independent review receipt (finite values)."""
    worst_p, worst_i, worst_c, n_p, n_i, n_c = mp.mpf(0), mp.mpf(0), mp.mpf(0), 0, 0, 0
    for T, p in proj["targets"].items():
        ref = data["producer"]["targets"][T]["born_column16"]
        for f in FLAVOURS:
            for cl in CLASSES:
                mine, theirs = p["born"][f][cl], ref[f"{f}|{cl}|combined"]
                scale = max(abs(mp.mpf(v)) for v in mine["s4"]["raw"].values())
                for b in BOUNDARIES:
                    for k, v in theirs[f"born_{b}"].items():
                        d = abs(mp.mpf(mine[b]["raw"].get(k, "0")) - mp.mpf(v)) / scale
                        worst_p, n_p = max(worst_p, d), n_p + 1
                    d = abs(mp.mpf(mine[b]["finite_with_exp"]) - mp.mpf(theirs[f"finite_exp_{b}"])) / scale
                    worst_p, n_p = max(worst_p, d), n_p + 1
        ctl = data["producer"]["targets"][T]["controls"]
        for cl in CLASSES:
            mine, theirs = p["controls_s4"][cl], ctl[f"all|{cl}"]
            pairs = [(mine["D0939_minus_D0937"], theirs["D0939_minus_D0937_finite_raw_exp"]),
                     (mine["D0496_colour_route_C_minus_A"], theirs["D0496_routeC_minus_routeA_finite_raw_exp"]),
                     (mine["D0496_vanishing_colour_fit"], theirs["D0496_vanishing_colour_fit_finite_raw_exp"]),
                     (mine["D0496_P_minus_L68"], [theirs["D0496_full_spin_shift_P_minus_L68"]["finite_raw"],
                                                  theirs["D0496_full_spin_shift_P_minus_L68"]["finite_exp"]])]
            pairs.append((mine["D0496_cprime_eps2"], [theirs["D0496_full_spin_shift_P_minus_L68"]["cprime_eps2_finite"], None]))
            for m, (raw, exp) in pairs:
                for x, y in ((m["finite_raw_s4"], raw), (m["finite_exp_s4"], exp)):
                    if y is None:
                        continue
                    d = abs(mp.mpf(x) - mp.mpf(y)) / max(abs(mp.mpf(y)), mp.mpf("1e-30"))
                    worst_c, n_c = max(worst_c, d), n_c + 1
        ind = data["provenance"]["independent_review"]["finite_born_s4_combined"][T]
        for f in FLAVOURS:
            for key, (cl, kind) in {"raw_finite_s4": ("total", "raw"), "exp_finite_s4": ("total", "exp"),
                                    "induced_raw_finite_s4": ("induced", "raw")}.items():
                e = p["born"][f][cl]["s4"]
                mine = mp.mpf(e["raw"]["0"] if kind == "raw" else e["finite_with_exp"])
                d = abs(mine - mp.mpf(ind[f][key])) / abs(mp.mpf(ind[f][key]))
                worst_i, n_i = max(worst_i, d), n_i + 1
    return {"producer_values_compared": n_p, "producer_max_difference_relative_to_largest_order": digits(worst_p, 3),
            "producer_control_values_compared": n_c,
            "producer_control_max_relative_difference_at_quoted_digits": digits(worst_c, 3),
            "independent_values_compared": n_i, "independent_max_relative_difference": digits(worst_i, 3)}, worst_p, worst_c, worst_i


def run(data, stages=None):
    stages = {} if stages is None else stages
    t0 = time.perf_counter()
    coeff = data["coefficients"]
    mapping = mapping_checks(data)
    stages["mapping"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    anchor, worst = anchors(data)
    check(worst < 1e-14, f"D0409 anchor control failed: {anchor['max_relative_difference']}")
    negatives = {}
    for m in ("sheet", "swap", "chart", "conj"):
        res, w = anchors(data, m)
        check(w > 1e-6, f"anchor negative control '{m}' was not detected")
        negatives[m] = res
    stages["anchors"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    cache, targets, totals = {}, {}, {}
    for T, t in coeff["targets"].items():
        res, raw = target_projection(data, T, t, cache)
        targets[T] = {"native_mask": t["native_mask"], "T1_sector": t["T1_sector"], "T1_rows": t["T1_rows"],
                      "mother_basis_source": t["mother_basis_source"], "second_source": t["second_source"],
                      "label_counts_column16": t["label_counts_column16"], **res}
        for k, v in raw.items():
            acc = totals.setdefault(k, {})
            for o, x in v.items():
                acc[o] = acc.get(o, 0) + x
    stages["projections"] = time.perf_counter() - t0
    sums = {f: {cl: {"raw_s4": {str(o): digits(v) for o, v in sorted(totals[(f, cl)].items())},
                     "finite_with_exp_s4": digits(with_exp(totals[(f, cl)]))} for cl in CLASSES} for f in FLAVOURS}
    proj = {
        "schema": "ttH-common247-five-line-projections-v1",
        "units": "GeV^-2",
        "observable": ("bare, unaveraged 2 Re sum_h B_h^dagger G M_h with g_s = |g_Htt| = 1, native phase "
                       "-i/[(16 pi^2)^2 m_t], m_t = mu = 173.3 GeV, raw measure d^Dk/(i pi^{D/2}) per loop, "
                       "D = 4 - 2 eps; 'finite_with_exp' multiplies the Laurent series by exp(2 gamma_E eps)"),
        "flavours": {"n_l^1": "D0937+D0939 per light flavour", "n_l^0": "D0496"},
        "classes": {"total": "all 297 weighted native-247 words", "induced": "222 eight-line upper-row tails",
                    "direct": "75 native-direct words = total - induced (exact)"},
        "boundaries": {"s4": TABLE, "s0": ALT},
        "scope": ("partial lower projections of the fixed native-247 row onto sixteen five-line T1 rows; combined "
                  "(grouped-by-label) class only; not physical parent totals"),
        "mapping": mapping,
        "D0409_anchor_control": {"rows": list(ANCHORED), **anchor, "negative_controls": negatives,
                                 "rows_without_anchor_definition_level_only": [41, 42, 43, 44, 45, 46]},
        "targets": targets,
        "sum_of_sixteen_rows_s4": sums,
    }
    t0 = time.perf_counter()
    cmp, wp, wc, wi = compare_external(data, proj)
    check(wp < 1e-12, f"producer comparison failed: {cmp}")
    check(wc < 1e-5, f"producer control comparison (6-8 quoted digits) failed: {cmp}")
    check(wi < 1e-12, f"independent-review comparison failed: {cmp}")
    proj["comparisons"] = cmp
    stages["comparisons"] = time.perf_counter() - t0
    return proj


def dump(obj):
    return json.dumps(obj, indent=1, sort_keys=True) + "\n"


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
