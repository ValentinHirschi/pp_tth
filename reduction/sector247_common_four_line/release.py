"""Common mask-247 four-line projections T1[18,19] (native 212) and T1[25,26] (native 228) at the 500 GeV point.

From the exact Q(eps) top-level coefficients of the grouped class (coefficients.json.gz), the literal T1 basis rows
(paper-tables.json) and the transported canonical T1 masters in benchmarks/, this script

  * certifies the contributing parents: the native-247 six-line daughters containing each target, recomputed from
    the masks ({245, 246, 215} for 212, {245, 246, 231} for 228), and the five-line mids as their pairwise
    intersections (the fixed-chart three-level chain 244/213/214 -> 212 and 244/229/230 -> 228);
  * re-checks the native -> T1 sector map and, literally, that each basis.m row equals eps^p * root * the producer's
    raw direction (X = D3dot; Y = (1 - 2 eps)(D7dot + D8dot) - eps D3dot), which fixes the rotation and its roots;
  * checks the principal roots against benchmarks/two-loop-D0409-subsector-roots.json and the released S95 rows
    18/19 (convention control), with root-flip negative controls;
  * compares the portable parametric anchor (anchor.json) with the transported masters at all three events
    (archived, fresh, paper1; scalar-master validation only) and contracts the grouped coefficients with the anchor
    masters at the 500 GeV event (the only chart with a signed reduction);
  * contracts the grouped class onto both rows: both flavours, total/induced/direct, boundaries s4/s0, raw Laurent
    orders and the exp(2 gamma_E eps) measure, per-row splits and propagated transport bounds;
  * compares with the producer's numbers (producer.json) and the independent review (review.json), checks the
    review receipts (plans, fresh primes, alternate/k-alt orderings, negatives),
  * recomputes the measured numerator diagnostics from the exact spin/orientation fits (spin-coefficients.json.gz):
    the D0496 spin-fit shift P - L68 with its packed (2c' + 3c' eps) and c' eps^2 components, L67 - L68, L78 - L68,
    the packed-vs-c' quantization and the column-19 orientation D0939 - D0937, raw and exp, with their norms against
    the column-16 values and against the transport-only radii; checks every shipped function of the 212 spin fit
    against the producer's fresh-prime engine evaluations; compares with the producer's numbers (spin.json),
  * runs the corrected final checking stage of the producer's clean replay on the tracked evidence
    (replay_check.py --evidence, with its mutations), and
  * compares everything with the tracked projections.json (or writes a fresh one with --output).

Run from anywhere (Python >= 3.11 with mpmath):
    python -B -I reduction/sector247_common_four_line/release.py
    python -B -I reduction/sector247_common_four_line/release.py --output /tmp/x/projections.json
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
PKG = "reduction/sector247_common_four_line"

TABLE = "benchmarks/two-loop-D0409-matched-masters.json"
ALT = "benchmarks/two-loop-D0409-independent-sources.json"
ROOTS = "benchmarks/two-loop-D0409-subsector-roots.json"
EVENTS = "benchmarks/oracle/native_planar/events.json"
BANKS = {e: f"benchmarks/oracle/native_planar/bank-{e}.json.gz" for e in ("archived", "fresh", "paper1")}
S95 = "reduction/fixtures/two-loop-gg-d0409-complete-95-ordinary.json.gz"
REPO = (TABLE, ALT, ROOTS, EVENTS, S95, *BANKS.values())
LOCAL = ("coefficients.json.gz", "paper-tables.json", "producer.json", "review.json", "anchor.json",
         "spin-coefficients.json.gz", "spin.json", "replay-evidence.json.gz", "replay-check.json")
MT = mp.mpf("173.3")
FLAVOURS = ("n_l^1", "n_l^0")
CLASSES = ("total", "induced", "direct")
BOUNDARIES = ("s4", "s0")
NATIVE_247 = 247
# native line Dk -> paper T1 propagator rho_j (k = L + p1, l = -K, outgoing t <-> tbar exchange; D4 is irreducible)
LINE_MAP = {1: 1, 2: 4, 3: 5, 5: 7, 6: 8, 7: 2, 8: 3}
EXPECTED = {"212": {"T1_sector": 86, "rows": [18, 19], "parents": [215, 245, 246]},
            "228": {"T1_sector": 150, "rows": [25, 26], "parents": [231, 245, 246]}}
PRECISION = 16
ANCHOR_TOL = mp.mpf("1e-20")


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
    x = Q(x)
    return mp.mpf(x.numerator) / x.denominator


# ----------------------------------------------------------------------------------------------- inputs
def load_inputs(root=ROOT, here=HERE):
    gzj = lambda p: json.loads(gzip.decompress(Path(p).read_bytes()))  # noqa: E731
    data = {
        "coefficients": gzj(here / "coefficients.json.gz"),
        "tables": json.loads((here / "paper-tables.json").read_text()),
        "producer": json.loads((here / "producer.json").read_text()),
        "review": json.loads((here / "review.json").read_text()),
        "anchor": json.loads((here / "anchor.json").read_text()),
        "spin": gzj(here / "spin-coefficients.json.gz"),
        "spin_ref": json.loads((here / "spin.json").read_text()),
        "replay_check": json.loads((here / "replay-check.json").read_text()),
        "provenance": json.loads((here / "provenance.json").read_text()),
        "canonical": json.loads((root / TABLE).read_text()),
        "alternate": json.loads((root / ALT).read_text()),
        "roots": json.loads((root / ROOTS).read_text()),
        "events": json.loads((root / EVENTS).read_text()),
        "s95": gzj(root / S95),
        "banks": {e: gzj(root / p) for e, p in BANKS.items()},
    }
    man = data["provenance"]["replay_spin_manifest"]
    check(sha256(here / "replay-spin-manifest.json") == man["sha256"], "replay/spin manifest digest changed")
    data["manifest"] = json.loads((here / "replay-spin-manifest.json").read_text())
    pinned = data["provenance"]["repository_inputs"]
    for rel_path in REPO:
        check(sha256(root / rel_path) == pinned[rel_path], f"input digest changed: {rel_path}")
    for name in LOCAL:
        check(sha256(here / name) == pinned[f"{PKG}/{name}"], f"release fixture digest changed: {name}")
    return data


# ----------------------------------------------------------------------------------------------- algebra
class Expr:
    """Finite sum over (root monomial, dot monomial) of polynomials in eps with rational coefficients.

    roots: sorted tuple of root names; dots: sorted tuple of (z name, power)."""

    def __init__(self, terms=None):
        self.t = {}
        for key, poly in (terms or {}).items():
            poly = {k: Q(v) for k, v in poly.items() if v}
            if poly:
                self.t[key] = poly

    @staticmethod
    def const(x, roots=(), dots=()):
        return Expr({(tuple(sorted(roots)), tuple(sorted(dots))): {0: Q(x)}})

    @staticmethod
    def of(x):
        return x if isinstance(x, Expr) else Expr.const(x)

    def __add__(self, o):
        o = Expr.of(o)
        t = {k: dict(v) for k, v in self.t.items()}
        for key, poly in o.t.items():
            acc = t.setdefault(key, {})
            for k, v in poly.items():
                acc[k] = acc.get(k, 0) + v
        return Expr(t)

    def __neg__(self):
        return Expr({key: {k: -v for k, v in p.items()} for key, p in self.t.items()})

    def __sub__(self, o):
        return self + (-Expr.of(o))

    def __mul__(self, o):
        o = Expr.of(o)
        out = Expr()
        for (r1, d1), p1 in self.t.items():
            for (r2, d2), p2 in o.t.items():
                dots = {}
                for z, n in d1 + d2:
                    dots[z] = dots.get(z, 0) + n
                key = (tuple(sorted(r1 + r2)), tuple(sorted((z, n) for z, n in dots.items() if n)))
                poly = {}
                for a, x in p1.items():
                    for b, y in p2.items():
                        poly[a + b] = poly.get(a + b, 0) + x * y
                out = out + Expr({key: poly})
        return out

    def __truediv__(self, o):
        o = Expr.of(o)
        check(len(o.t) == 1, "division by a sum")
        (roots, dots), poly = next(iter(o.t.items()))
        check(not roots and set(poly) == {0}, "division by eps or a root")
        inv = Expr({((), tuple((z, -n) for z, n in dots)): {0: 1 / poly[0]}})
        return self * inv

    def __pow__(self, n):
        r = Expr.const(1)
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
            return Expr.const(n.value)
        if isinstance(n, ast.Name):
            check(n.id in env, f"unknown symbol {n.id}")
            return env[n.id]
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
            v = ev(n.operand)
            return -v if isinstance(n.op, ast.USub) else v
        if isinstance(n, ast.BinOp):
            a = ev(n.left)
            if isinstance(n.op, ast.Pow):
                e = n.right
                sign = 1
                if isinstance(e, ast.UnaryOp) and isinstance(e.op, ast.USub):
                    sign, e = -1, e.operand
                check(isinstance(e, ast.Constant) and isinstance(e.value, int), "non-integer power")
                if sign < 0:
                    return Expr.const(1) / (a ** e.value)
                return a ** e.value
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
    return {k: Expr.const(v) for k, v in zip(names, chart, strict=True)}


def parse_definition(text):
    head, ins = text.split(", Insertion[", 1)
    check(head.startswith("Topology[{") and ins.endswith("]]"), f"bad basis row {text[:40]}")
    topo = [int(x) for x in head[len("Topology[{"):].rstrip("}").split(",")]
    return topo, ins[:-2]


def row_expr(tables, row, chart):
    _, ins = parse_definition(tables["definitions"][str(row)])
    env = chart_env(chart)
    env["ep"] = Expr({((), ()): {1: 1}})
    for j in range(1, 10):
        env[f"z{j}"] = Expr.const(1, dots=((f"z{j}", 1),))
    for r in tables["radicands"]:
        env[r] = Expr.const(1, roots=(r,))
    return evaluate(ins, env)


def radicand_value(tables, name, chart):
    rad = evaluate(tables["radicands"][name], chart_env(chart))
    check(set(rad.t) <= {((), ())} and set(rad.t.get(((), ()), {0: 0})) <= {0}, f"radicand {name} is not a chart constant")
    return rad.t.get(((), ()), {0: Q(0)}).get(0, Q(0))


def principal_root(r, sheet=1):
    v = mp.sqrt(mpq(r)) if r >= 0 else mp.mpc(0, 1) * mp.sqrt(mpq(-r))
    return sheet * v


def laurent(num, den, shift=0, high=0):
    """Exact Laurent coefficients {k: Fraction} of eps^(-shift) num(eps)/den(eps) for k <= high."""
    num = [Q(x) for x in num]
    den = [Q(x) for x in den]
    if not any(num):
        return {}
    v = next(i for i, x in enumerate(den) if x)
    d = den[v:]
    n_terms = high + shift + v + 1
    if n_terms <= 0:
        return {}
    inv = [1 / d[0]]
    for k in range(1, n_terms):
        inv.append(-sum(d[j] * inv[k - j] for j in range(1, min(k, len(d) - 1) + 1)) / d[0])
    out = {}
    for k in range(n_terms):
        c = sum(num[i] * inv[k - i] for i in range(min(k, len(num) - 1) + 1))
        if c:
            out[k - v - shift] = c
    return out


# ----------------------------------------------------------------------------------------------- mapping
def lines_of(mask):
    return [k for k in range(1, 9) if mask >> (k - 1) & 1]


def direction_expr(words, mask):
    """Raw native direction (list of [word, eps-coefficients]) as an Expr over T1 dots z_rho."""
    base = [1 if k in lines_of(mask) else 0 for k in range(1, 9)]
    out = Expr()
    for word, coeffs in words:
        check(len(word) == 11 and all(x == 0 for x in word[8:]), f"direction word {word} has numerators")
        diff = [w - b for w, b in zip(word[:8], base)]
        check(sorted(diff) == [0] * 7 + [1], f"direction word {word} is not a single dot on native {mask}")
        line = diff.index(1) + 1
        out = out + Expr({((), ((f"z{LINE_MAP[line]}", -1),)): {i: Q(c) for i, c in enumerate(coeffs)}})
    return out


def factor_out(row, direction):
    """row == eps^p * root * direction exactly; return (p, root)."""
    check(set(row.t) and {k[1] for k in row.t} == {k[1] for k in direction.t}, "row and direction dot supports differ")
    roots = {k[0] for k in row.t}
    check(len(roots) == 1 and len(next(iter(roots))) == 1, f"row is not a single root monomial: {roots}")
    root = next(iter(roots))[0]
    shifts = set()
    for (_, dots), poly in row.t.items():
        dp = direction.t[((), dots)]
        p = min(poly) - min(dp)
        check({k - p: v for k, v in poly.items()} == dp, f"row/direction coefficient mismatch on {dots}")
        shifts.add(p)
    check(len(shifts) == 1, f"inconsistent eps powers {shifts}")
    return shifts.pop(), root


def certify(data):
    """Parents, mids, sector map, literal row = eps^p root direction, rotation regularity."""
    tables = data["tables"]
    chart = [Q(x) for x in data["canonical"]["top_crossed_paper_chart"]]
    daughters = sorted(NATIVE_247 & ~(1 << (k - 1)) for k in lines_of(NATIVE_247))
    out = {"native_247_six_line_daughters": daughters, "targets": {}}
    for T, t in data["coefficients"]["targets"].items():
        mask = int(T)
        exp = EXPECTED.get(T)
        check(exp is not None, f"unexpected target {T}")
        ls = lines_of(mask)
        check(4 not in ls and len(ls) == 4, f"native {T} is not a four-line sector without D4")
        sector = sum(1 << (LINE_MAP[k] - 1) for k in ls)
        check(sector == t["T1_sector"] == exp["T1_sector"], f"native {T}: line map gives T1 sector {sector}, record says {t['T1_sector']}")
        parents = [d for d in daughters if d & mask == mask]
        check(parents == sorted(t["contributing_parents"]) == exp["parents"],
              f"native {T}: contributing parents {t['contributing_parents']} differ from the census {parents}")
        mids = {}
        for i, a in enumerate(parents):
            for b in parents[i + 1:]:
                m = a & b
                check(m & mask == mask and len(lines_of(m)) == 5, f"native {T}: {a} & {b} = {m} is not a five-line mid")
                mids[str(m)] = sorted([a, b])
        check(mids == {k: sorted(v) for k, v in t["mids"].items()},
              f"native {T}: chain mids {t['mids']} differ from the pairwise parent intersections {mids}")
        check(t["T1_rows"] == exp["rows"], f"native {T}: rows {t['T1_rows']}")
        rows = {}
        dirs = {}
        for name, row in zip(("X", "Y"), t["T1_rows"], strict=True):
            topo, _ = parse_definition(tables["definitions"][str(row)])
            tsec = sum(1 << i for i, x in enumerate(topo[:8]) if x)
            check(tsec == sector and topo[8:] == [0, 0, 0] and all(x in (0, 1) for x in topo),
                  f"T1[{row}] topology {topo} is not T1 sector {sector}")
            d = direction_expr(t["directions"][name], mask)
            p, root = factor_out(row_expr(tables, row, chart), d)
            pd = t["producer_definitions"][name]
            check((pd["T1_row"], pd["eps_power"], pd["root"]) == (row, p, root),
                  f"T1[{row}]: literal factor eps^{p} {root} differs from the producer's {pd}")
            dirs[name] = d
            rows[str(row)] = {"basis_m": tables["definitions"][str(row)], "direction": name, "eps_power": p,
                              "root": root, "raw_direction_native": [[w, c] for w, c in t["directions"][name]]}
        # rotation regularity: X and Y must be independent combinations of the dotted words
        keys = sorted({k[1] for d in dirs.values() for k in d.t})
        mat = [[dirs[n].t.get(((), k), {}) for k in keys] for n in ("X", "Y")]
        det_nonzero = any(mat[0][i] and mat[1][j] and i != j for i in range(len(keys)) for j in range(len(keys)))
        check(det_nonzero, f"native {T}: X and Y are not independent")
        out["targets"][T] = {"native_lines": [f"D{k}" for k in ls], "T1_rho": sorted(LINE_MAP[k] for k in ls),
                             "T1_sector": sector, "contributing_parents": parents,
                             "fixed_chart_chain": {"level1": parents, "level2_mids": mids, "level3": mask},
                             "native_masters": t["native_masters"], "rows": rows}
    return out


# ----------------------------------------------------------------------------------------------- masters
def canonical_rows(data, rows):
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
    return out


def bank_rows(data, event, rows):
    b = data["banks"][event]
    check(b["chart_v12_v23_v34_v45_v15_mt2_q2"] == data["events"][event]["chart"], f"bank {event}: chart differs")
    check(b["native_event_h_s_t13_t14_t23_t24"] == data["events"][event]["native"], f"bank {event}: native event differs")
    out = {L["row"]: {w["weight"]: {"v": mp.mpc(w["re"], w["im"]), "err": mp.mpf(w["abs_error"])} for w in L["weights"]}
           for L in b["labels"] if L["family"] == "T1" and L["row"] in rows}
    check(set(out) == set(rows), f"bank {event}: missing rows")
    return out


def roots_check(data, sheet=1):
    """Principal roots of the literal radicands vs the published subsector-root file, archived chart."""
    tables, rr = data["tables"], data["roots"]
    chart = [Q(x) for x in data["canonical"]["top_crossed_paper_chart"]]
    check([Q(x) for x in rr["top_crossed_paper_chart"]] == chart, "subsector-root chart differs")
    pub = {x["root"]: x for x in rr["roots"]}
    out, vals = {}, {}
    for name in sorted(tables["radicands"]):
        r = radicand_value(tables, name, chart)
        v = principal_root(r, sheet)
        p = pub[name]
        check(Q(p["radicand"]) == r, f"{name}: radicand differs from {ROOTS}")
        check(p["physical_sheet"] == "principal", f"{name}: published sheet is not principal")
        d = abs(v - mp.mpc(p["re"], p["im"]))
        check(d < mp.mpf("1e-40"), f"{name}: root differs from {ROOTS} by {digits(d, 3)}")
        out[name] = {"radicand": str(r), "value": [digits(v.real, 25), digits(v.imag, 25)] if isinstance(v, mp.mpc) else [digits(v, 25), "0"]}
        vals[name] = v
    return out, vals


# ----------------------------------------------------------------------------------------------- contraction
class Contractor:
    def __init__(self, data, cert, masters=None, sheet=1, phase=-1, swap_xy=False):
        self.cert = cert
        rows = sorted(int(r) for t in cert["targets"].values() for r in t["rows"])
        self.canon = masters or canonical_rows(data, rows)
        chart = [Q(x) for x in data["canonical"]["top_crossed_paper_chart"]]
        self.root = {n: principal_root(radicand_value(data["tables"], n, chart), sheet) for n in data["tables"]["radicands"]}
        self.phase, self.swap = phase, swap_xy
        self.norm = (16 * mp.pi ** 2) ** 2 * MT

    def series(self, T, rec, high=0):
        """{row: {k: complex}} T1 coefficients of A*X + B*Y (exact Laurent, then divided by the numeric root)."""
        out = {}
        rows = self.cert["targets"][T]["rows"]
        for row, r in rows.items():
            name = r["direction"]
            if self.swap:
                name = "Y" if name == "X" else "X"
            re_ = laurent(*rec[f"{name}_re"], shift=r["eps_power"], high=high)
            im_ = laurent(*rec[f"{name}_im"], shift=r["eps_power"], high=high)
            rv = self.root[r["root"]]
            out[int(row)] = {k: mp.mpc(mpq(re_.get(k, 0)), mpq(im_.get(k, 0))) / rv for k in sorted(set(re_) | set(im_))}
        return out

    def contract(self, series, high=0, keys=("s4", "s0")):
        tot, missing = {}, set()
        for row, ser in series.items():
            if not ser:
                continue
            canon = self.canon[row]
            wmax = max(canon)
            for k in range(min(ser), high + 1):
                acc = tot.setdefault(k, {**{b: mp.mpc(0) for b in keys}, "err": mp.mpf(0)})
                for n, c in ser.items():
                    w = k - n
                    if w < 0:
                        continue
                    if w > wmax:
                        missing.add((row, w))
                        continue
                    for b in keys:
                        acc[b] += c * canon[w][b]
                    acc["err"] += abs(c) * canon[w]["err"]
        return tot, missing

    def born(self, z):
        return 2 * mp.re(self.phase * mp.j * z) / self.norm


def with_exp(by_order):
    return mp.fsum(c * (2 * mp.euler) ** (-k) / mp.factorial(-k) for k, c in by_order.items() if k <= 0)


def sub_rec(a, b):
    """Exact difference of two (num, den) rational records, component-wise."""
    def mul(x, y):
        o = [Q(0)] * (len(x) + len(y) - 1)
        for i, p in enumerate(x):
            for j, q in enumerate(y):
                o[i + j] += Q(p) * Q(q)
        return o
    out = {}
    for k in a:
        (na, da), (nb, db) = a[k], b[k]
        n1, n2 = mul(na, db), mul(nb, da)
        n = [(n1[i] if i < len(n1) else 0) - (n2[i] if i < len(n2) else 0) for i in range(max(len(n1), len(n2)))]
        out[k] = (n, mul(da, db))
    return out


def physical_numbers(con, T, rec):
    """Unrounded Born Laurent orders (s4, s0) and the propagated transport-only radius per order."""
    tot, missing = con.contract(con.series(T, rec))
    check(not missing, f"native {T}: T1 weight beyond the transported range needed: {sorted(missing)}")
    s4 = {k: con.born(v["s4"]) for k, v in sorted(tot.items())}
    s0 = {k: con.born(v["s0"]) for k, v in sorted(tot.items())}
    radius = {k: 2 * v["err"] / con.norm for k, v in sorted(tot.items())}
    return s4, s0, radius


def physical(con, T, rec):
    ser = con.series(T, rec)
    tot, missing = con.contract(ser)
    check(not missing, f"native {T}: T1 weight beyond the transported range needed: {sorted(missing)}")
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
    out["per_row_finite_raw_s4"] = {}
    out["lowest_T1_coefficient_order"] = {}
    for row, s in ser.items():
        t1, _ = con.contract({row: s}, keys=("s4",))
        out["per_row_finite_raw_s4"][str(row)] = digits(con.born(t1[0]["s4"])) if 0 in t1 else "0"
        out["lowest_T1_coefficient_order"][str(row)] = min(s) if s else None
    return out, s4


# ----------------------------------------------------------------------------------------------- anchors
def s95_control(data, cert, sheet=1):
    """Released S95 exact raw weights of S86_5 (= X) and S86_2plus3 (= D7dot + D8dot) through the X/Y rotation and
    the literal T1[18], T1[19] factors vs the released S95 physical rows 18 and 19 (all orders)."""
    d = data["s95"]
    fit, ph = d["fit"], d["physical"]

    def term(lbl, comp):
        c = [t for t in fit["terms"] if t["raw_master"] == lbl and t["component"] == comp]
        check(len(c) == 1, f"S95 fixture: {lbl} {comp}")
        return [Q(x) for x in c[0]["numerator"]], [Q(x) for x in c[0]["denominator"]]

    def mul(a, b):
        o = [Q(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                o[i + j] += x * y
        return o

    def add(a, b):
        return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(max(len(a), len(b)))]
    rec = {}
    for comp, part in (("real", "re"), ("imaginary", "im")):
        n5, d5 = term("S86_5", comp)
        n23, d23 = term("S86_2plus3", comp)
        dB = mul(d23, [Q(1), Q(-2)])          # D7dot + D8dot = (Y + eps X)/(1 - 2 eps)
        rec[f"X_{part}"] = (add(mul(n5, dB), mul(mul(n23, [Q(0), Q(1)]), d5)), mul(d5, dB))
        rec[f"Y_{part}"] = (n23, dB)
    con = Contractor(data, cert, sheet=sheet)
    ser = con.series("212", rec)
    pub = {r["canonical"]: {c["epsilon"]: mp.mpc(*c["physical"]["decimal"]) for c in r["contributions"] if c["label"] == "complete"}
           for r in ph["canonical_rows"] if r["canonical"] in (18, 19)}
    worst, n = mp.mpf(0), 0
    for row in (18, 19):
        tot, _ = con.contract({row: ser[row]}, keys=("s4",))
        for k, ref in pub[row].items():
            if k in tot:
                worst = max(worst, abs(tot[k]["s4"] - ref) / max(abs(ref), mp.mpf("1e-30")))
                n += 1
    return {"rows": [18, 19], "values_compared": n, "max_relative_difference": digits(worst, 3)}, worst


def anchor_masters(data, event, sheet=1, swap_radicals=False):
    """Anchor T1 values {row: {w: complex}} at an event: Taylor coefficients times the principal roots."""
    an = data["anchor"]["events"][event]
    chart = [Q(x) for x in data["events"][event]["chart"]]
    root = {n: principal_root(radicand_value(data["tables"], n, chart), sheet) for n in data["tables"]["radicands"]}
    if swap_radicals:
        root["sqrtG5"], root["sqrtG2"] = root["sqrtG2"], root["sqrtG5"]
    out = {}
    for T, t in EXPECTED.items():
        rx, ry = t["rows"]
        for row, key, rn in ((rx, "eps3_X", "sqrtG5" if T == "212" else "sqrtG2"), (ry, "eps2_Y", "sqrtC1")):
            out[row] = {w: mp.mpc(*c) * root[rn] for w, c in enumerate(an[T][key])}
    return out


def anchor_validation(data, mutation=""):
    """Scalar-master validation at all three events (bank) and at the archived event (s4, s0)."""
    res, worst = {}, mp.mpf(0)
    rows = [18, 19, 25, 26]
    for event in BANKS:
        an = anchor_masters(data, event, sheet=-1 if mutation == "sheet" else 1, swap_radicals=mutation == "swap")
        tabs = {"bank": {r: {w: v["v"] for w, v in ws.items()} for r, ws in bank_rows(data, event, rows).items()}}
        if event == "archived":
            c = canonical_rows(data, rows)
            tabs["s4"] = {r: {w: v["s4"] for w, v in ws.items()} for r, ws in c.items()}
            tabs["s0"] = {r: {w: v["s0"] for w, v in ws.items()} for r, ws in c.items()}
        for src, tab in tabs.items():
            m = max(abs(an[r][w] - tab[r][w]) / max(abs(tab[r][w]), 1) for r in rows for w in range(5))
            res[f"{event}|{src}"] = digits(m, 3)
            worst = max(worst, m)
    return {"max_scaled_difference": res, "scaling": "|anchor - transported| / max(|transported|, 1) per weight 0..4"}, worst


# ----------------------------------------------------------------------------------------------- receipts
def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def receipt_checks(data):
    rv, pr = data["review"], data["producer"]
    ib = rv["ibp_rows"]
    check(ib["rows"] == ib["matched_exact"] and ib["plans"] == 28, f"review IBP receipt: {ib}")
    primes = rv["fresh_field_primes"]
    prod_primes = {int(p) for t in pr["targets"].values() for p in t["fit"]["fresh_primes"]}
    prod_primes |= {int(p) for t in pr["targets"].values() for p in t["fit"]["stability_primes_beyond_crt"]}
    check(len(set(primes)) == 5 and all(is_prime(p) and p.bit_length() == 62 for p in primes),
          "review fresh primes are not five distinct 62-bit primes")
    check(not set(primes) & prod_primes and max(primes) < min(prod_primes),
          "review fresh primes overlap the producer's stability/fresh primes")
    pos = {"212": [0, 0], "228": [0, 0]}
    neg = {}
    for name, runs in rv["fresh_field_runs"].items():
        T = name.split("-")[0]
        for r in runs:
            if r["variant"] == "none":
                check(r["equal_vs_fit"] == r["compared_vs_fit"] > 0 and not r["failing_functions"]
                      and r["completeness_failure"] is None and r["share_linearity_failures"] == 0,
                      f"review run {name} at p={r['p']} disagrees with the producer fit")
                pos[T][0] += r["equal_vs_fit"]
                pos[T][1] += 1
            else:
                detected = r["completeness_failure"] is not None or r["equal_vs_fit"] < r["compared_vs_fit"]
                check(detected, f"review negative {name}/{r['variant']} was not detected")
                neg[f"{T}|{r['variant']}"] = (f"completeness guard {r['completeness_failure']}" if r["completeness_failure"]
                                             else f"{r['equal_vs_fit']}/{r['compared_vs_fit']} equal")
    configs = sorted({n.split("-", 1)[1] for n in rv["fresh_field_runs"] if not n.endswith("neg")})
    elim = {}
    for k, pts in rv["different_elimination"].items():
        for p in pts:
            check(p["XY_rotation_det_nonzero"], f"review elimination {k}: singular X/Y rotation")
            if "compared" in p:
                check(p["compared"] == p["equal"] > 0, f"review elimination {k} disagrees")
        elim[k] = [f"{p['equal']}/{p['compared']}" if "compared" in p else "rotation regular" for p in pts]
    inv = {}
    for T, s in rv["share_invariance"].items():
        a, b = s["k_default_plans__vs__k_alt_plans"], s["k_default_plans__vs__kalt_rows_and_plans"]
        check(a["all"][0] == a["all"][1] and b["all"][0] == b["all"][1], f"{T}: grouped class not ordering-invariant")
        check(b["shares"][1] == 0 < b["shares"][0], f"{T}: shares unexpectedly ordering-invariant")
        inv[T] = {"grouped_equal_under_plans": f"{a['all'][1]}/{a['all'][0]}",
                  "grouped_equal_under_k_vs_k_alt": f"{b['all'][1]}/{b['all'][0]}",
                  "single_parent_shares_equal_under_k_vs_k_alt": f"{b['shares'][1]}/{b['shares'][0]}"}
    return {"ibp_plans": ib["plans"], "ibp_rows_matched": f"{ib['matched_exact']}/{ib['rows']}",
            "fresh_primes": [str(p) for p in primes],
            "fresh_points_agreeing_with_producer_fit": {T: f"{v[1]} points, {v[0]} cells" for T, v in pos.items()},
            "fresh_configurations": configs, "negatives_detected": dict(sorted(neg.items())),
            "different_elimination": elim, "ordering_invariance": inv}


# ----------------------------------------------------------------------------------------------- assembly
def target_projection(data, cert, T, con):
    rec = data["coefficients"]["targets"][T]["records"]
    phys, raw = {}, {}
    for f in FLAVOURS:
        recs = {"total": rec[f"{f}|16|total|combined"], "induced": rec[f"{f}|16|induced|combined"]}
        recs["direct"] = sub_rec(recs["total"], recs["induced"])
        phys[f] = {}
        for cl in CLASSES:
            phys[f][cl], raw[(f, cl)] = physical(con, T, recs[cl])
    return phys, raw


def anchor_born(data, cert):
    """Grouped Born at the 500 GeV event with the anchor masters instead of the transported ones."""
    an = anchor_masters(data, "archived")
    masters = {r: {w: {"a": v, "err": mp.mpf(0)} for w, v in ws.items()} for r, ws in an.items()}
    con = Contractor(data, cert, masters=masters)
    out = {}
    for T in data["coefficients"]["targets"]:
        rec = data["coefficients"]["targets"][T]["records"]
        for f in FLAVOURS:
            for cl in ("total", "induced"):
                tot, missing = con.contract(con.series(T, rec[f"{f}|16|{cl}|combined"]), keys=("a",))
                check(not missing, "anchor Born needs a weight beyond 4")
                out[f"{T}|{f}|{cl}"] = con.born(tot[0]["a"])
    return out


def compare_external(data, proj, anchor_vals, unrounded):
    worst_p, worst_r, worst_a, n_p, n_r, n_a = mp.mpf(0), mp.mpf(0), mp.mpf(0), 0, 0, 0
    for T, p in proj["targets"].items():
        ref = data["producer"]["targets"][T]["born_column16"]
        rows = p["certificate"]["rows"]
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
                for row, r in rows.items():
                    d = abs(mp.mpf(mine["per_row_finite_raw_s4"][row]) - mp.mpf(theirs["by_direction_s4"][r["direction"]]["0"])) / scale
                    worst_p, n_p = max(worst_p, d), n_p + 1
                rv = data["review"]["finite_born"][T][f"{f}|{cl}"]
                for src in ("s4", "s0", "bank", "anchor"):
                    b = "s0" if src == "s0" else "s4"
                    d = abs(mp.mpf(mine[b]["raw"]["0"]) - mp.mpf(rv[src]["raw"])) / scale
                    worst_r, n_r = max(worst_r, d), n_r + 1
                    if "exp" in rv[src]:
                        d = abs(mp.mpf(mine[b]["finite_with_exp"]) - mp.mpf(rv[src]["exp"])) / scale
                        worst_r, n_r = max(worst_r, d), n_r + 1
                if cl != "direct":
                    d = abs(anchor_vals[f"{T}|{f}|{cl}"] - unrounded[T][(f, cl)][0]) / scale
                    worst_a, n_a = max(worst_a, d), n_a + 1
    return {"producer_values_compared": n_p, "producer_max_difference_relative_to_largest_order": digits(worst_p, 3),
            "review_values_compared": n_r, "review_max_difference_relative_to_largest_order": digits(worst_r, 3),
            "anchor_born_values_compared": n_a,
            "anchor_born_max_difference_relative_to_largest_order": digits(worst_a, 3)}, worst_p, worst_r, worst_a



# ----------------------------------------------------------------------------------------------- numerator diagnostics
SPIN_COLUMNS = {"orientation": ("n_l^1", "19"), "packed": ("n_l^0", "19"), "cprime": ("cp^0", "1")}
SPIN_TOL = mp.mpf("1e-10")          # producer numbers are quoted to 12 significant digits
NORM_TOL = mp.mpf("2e-3")           # producer norms are quoted to 4 significant digits


def pmul(a, b):
    o = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            o[i + j] += Q(x) * Q(y)
    return o


def padd(a, b):
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(max(len(a), len(b)))]


def lin_rec(terms):
    """Exact sum over (polynomial in eps, rec) of poly * rec, component-wise on a common denominator."""
    out = {}
    for k in terms[0][1]:
        num, den = [Q(0)], [Q(1)]
        for poly, rec in terms:
            n, d = rec[k]
            num = padd(pmul(num, d), pmul(pmul(n, poly), den))
            den = pmul(den, d)
        out[k] = (num, den)
    return out


def spin_records(data, T):
    fns = data["spin"]["targets"][T]["functions"]
    recs = {}
    for name, (f, c) in SPIN_COLUMNS.items():
        recs[name] = {f"{d}_{part}": ([Q(x) for x in fns[f"{f}|{c}|total|{i}|all|{d}{T}"][0]],
                                      [Q(x) for x in fns[f"{f}|{c}|total|{i}|all|{d}{T}"][1]])
                      for d in ("X", "Y") for i, part in ((0, "re"), (1, "im"))}
    return recs


def smoke_check(data, T):
    """Every shipped function of the spin fit evaluated mod the producer's fresh prime at its eps points vs the
    producer's own engine values (chain evaluation, no reconstruction)."""
    t = data["spin"]["targets"][T]
    sm = t.get("smoke")
    if sm is None:
        return None
    p = int(sm["prime"])
    check(is_prime(p) and str(p) in t["fresh_primes"], f"spin {T}: smoke prime is not one of the fit's fresh primes")

    def ev(coeffs, e):
        return sum(Q(x).numerator * pow(Q(x).denominator, -1, p) * pow(e, j, p) for j, x in enumerate(coeffs)) % p
    n = ok = 0
    for e, vals in zip(sm["eps"], sm["values"], strict=True):
        check(set(vals) == set(t["functions"]), f"spin {T}: smoke cells do not cover every shipped function")
        for k, v in vals.items():
            num, den = t["functions"][k]
            n += 1
            ok += ev(num, e) * pow(ev(den, e), -1, p) % p == int(v)
    check(ok == n, f"spin {T}: {n - ok}/{n} shipped functions disagree with the fresh-prime engine values")
    return {"prime": sm["prime"], "eps": sm["eps"], "cells_equal": f"{ok}/{n}"}


def spin_diagnostics(data, con, col16):
    """Measured numerator diagnostics (grouped class 'all', total kind only), raw and exp, s4 and s0 masters."""
    out = {"identities": ("P - L68 = c'(eps+1)(eps+2) = (2c' + 3c' eps) + c' eps^2 for the quadratic spin fit "
                          "through D_s = 6, 7, 8; L67 - L68 = c'(1+eps)/2; L78 - L68 = -c'(1+eps/2); all formed "
                          "exactly on the Q(eps) coefficients before contraction"),
           "scope": ("total kind only: the induced/direct split of the spin and orientation effects is not computed; "
                     "these are measured diagnostics of single fit choices, not bounds"),
           "targets": {}}
    worst_v, worst_n, nv, nn = mp.mpf(0), mp.mpf(0), 0, 0
    for T in sorted(data["spin"]["targets"]):
        r = spin_records(data, T)
        one = [Q(1)]
        eff = {
            "n_l^1": {"orientation_D0939_minus_D0937_col19": r["orientation"]},
            "n_l^0": {
                "packed_col19_2cprime_plus_3cprime_eps": r["packed"],
                "cprime_eps2": lin_rec([([0, 0, 1], r["cprime"])]),
                "P_minus_L68_full_spin_shift": lin_rec([(one, r["packed"]), ([0, 0, 1], r["cprime"])]),
                "L67_minus_L68": lin_rec([([Q(1, 2), Q(1, 2)], r["cprime"])]),
                "L78_minus_L68": lin_rec([([-1, Q(-1, 2)], r["cprime"])]),
                "col19_minus_(2+3eps)cprime_quantization": lin_rec([(one, r["packed"]), ([-2, -3], r["cprime"])]),
            }}
        tgt = {"cross_check_fresh_prime": smoke_check(data, T)}
        ref = data["spin_ref"]["targets"][T]["result"]
        refname = {"orientation_D0939_minus_D0937_col19": "orientation_D0939_minus_D0937_col19|total",
                   "packed_col19_2cprime_plus_3cprime_eps": "packed_col19|total", "cprime_eps2": "cprime_eps2|total",
                   "P_minus_L68_full_spin_shift": "P_minus_L68_full_spin_shift|total"}
        for f, effs in eff.items():
            v16, rad16 = col16[(T, f)]
            tgt[f] = {"column16_total": {"finite_raw_s4": digits(v16[0]), "finite_exp_s4": digits(with_exp(v16))},
                      "column16_transport_only_radius": {"finite_raw": digits(rad16.get(0, 0), 4),
                                                         "finite_exp": digits(with_exp(rad16), 4),
                                                         "nature": "masters only (modelled T1 transport); NOT an "
                                                                   "uncertainty of the numerator or a total error"}}
            for name, rec in effs.items():
                s4, s0, rad = physical_numbers(con, T, rec)
                raw, ex = s4.get(0, mp.mpf(0)), with_exp(s4)
                e = {"laurent_raw_s4": {str(k): digits(v, 12) for k, v in s4.items()},
                     "finite_raw": digits(raw, 12), "finite_exp": digits(ex, 12),
                     "finite_raw_s4_minus_s0": digits(raw - s0.get(0, 0), 3),
                     "own_transport_only_radius_finite_raw": digits(rad.get(0, 0), 3),
                     "over_column16_transport_radius_raw": digits(abs(raw) / rad16[0], 4),
                     "over_column16_transport_radius_exp": digits(abs(ex) / with_exp(rad16), 4),
                     "relative_to_column16_total_raw": digits(abs(raw / v16[0]), 4),
                     "relative_to_column16_total_exp": digits(abs(ex / with_exp(v16)), 4)}
                tgt[f][name] = e
                if name in refname:
                    rr = ref[f][refname[name]]
                    for mine, theirs in ((raw, rr["finite_raw"]), (ex, rr["finite_exp"])):
                        d = abs(mine - mp.mpf(theirs)) / max(abs(mp.mpf(theirs)), mp.mpf("1e-40"))
                        worst_v, nv = max(worst_v, d), nv + 1
                    for mine, theirs in ((e["over_column16_transport_radius_raw"], rr["effect_over_radius_raw"]),
                                         (e["over_column16_transport_radius_exp"], rr["effect_over_radius_exp"]),
                                         (e["relative_to_column16_total_raw"], rr["effect_relative_to_subtotal_raw"]),
                                         (e["relative_to_column16_total_exp"], rr["effect_relative_to_subtotal_exp"])):
                        d = abs(mp.mpf(mine) - mp.mpf(theirs)) / mp.mpf(theirs)
                        worst_n, nn = max(worst_n, d), nn + 1
                if name in ("L67_minus_L68", "L78_minus_L68"):
                    cu = ref[f]["cprime_unshifted|total"]
                    for mine, theirs in ((raw, cu[f"{name}_finite_raw"]), (ex, cu[f"{name}_finite_exp"])):
                        d = abs(mine - mp.mpf(theirs)) / abs(mp.mpf(theirs))
                        worst_v, nv = max(worst_v, d), nv + 1
        out["targets"][T] = tgt
    check(worst_v < SPIN_TOL, f"spin diagnostics differ from the producer's numbers: {digits(worst_v, 3)}")
    check(worst_n < NORM_TOL, f"spin diagnostic norms differ from the producer's: {digits(worst_n, 3)}")
    out["comparison_with_producer"] = {"values_compared": nv, "max_relative_difference": digits(worst_v, 3),
                                       "norms_compared": nn, "norms_max_relative_difference": digits(worst_n, 3)}
    return out


def uncertainties(spin):
    out = {}
    for T, t in spin["targets"].items():
        out[T] = {
            "transport_only_radius_column16_total": {f: t[f]["column16_transport_only_radius"] for f in FLAVOURS},
            "measured_numerator_diagnostics": {
                "n_l^0": {"D0496_P_minus_L68": {k: t["n_l^0"]["P_minus_L68_full_spin_shift"][k] for k in ("finite_raw", "finite_exp")},
                          "meaning": ("one analytically zero quadratic c' mode of the binary64 D0496 spin fit; a "
                                      "measured diagnostic, NOT an upper bound and NOT a bound on the degree-0/1 "
                                      "numerator bias")},
                "n_l^1": {"D0939_minus_D0937": {k: t["n_l^1"]["orientation_D0939_minus_D0937_col19"][k] for k in ("finite_raw", "finite_exp")},
                          "meaning": "column-19 orientation difference; a measured diagnostic, NOT an upper bound"}},
            "unmeasured": ["induced/direct decomposition of the spin and orientation effects",
                           "common degree-0/1 binary64 bias of the upstream numerator fits",
                           "D0496 colour route C - A (column 17 - 16) and vanishing-colour fit (column 18) for these rows"]}
    return out


def overlap_statement():
    return {
        "released_247_to_215_whole_word_diagnostic": {
            "where": "reduction/sector247_feed/feed.json: ordering_dependent_diagnostics (proper_17_rows, whole_word_19_rows)",
            "rows_in_common": [18, 19],
            "direction": ("contained: that aggregate holds a 215-only, ordering-dependent share of rows 18/19; the grouped "
                          "values here SUPERSEDE that share and are never added to the whole-word value, to its "
                          "17-row part or to any full target total; the share is not numerically separable there"),
        },
        "rows_25_26": "contain rho8; no overlap with that or any earlier public release",
        "single_parent_shares": "ordering-dependent ledgers (0/48 components agree under k vs k-alt); never computed, shipped or added",
    }


def manifest_check(data):
    """The private replay/spin products are pinned by an immutable manifest whose own digest lives in provenance.json;
    the rolling summary that pins itself is excluded by construction."""
    m = data["manifest"]
    final = m["milestone"]["final_sha256"]
    check(all(v["sha256"] != final for v in m["files"].values()), "manifest pins a self-referential summary")
    check(set(m["self_excluded"]) == {"summary.json"} and m["self_excluded"]["summary.json"]["final_sha256"] == final
          and m["self_excluded"]["summary.json"]["pinned_in_milestone"] != final,
          "manifest: the self pin is not the (stale) summary.json")
    check(not m["mismatches"] and m["original_frozen_inputs"]["unchanged"] == "108/108",
          "manifest: private products or frozen inputs changed")
    n = m["milestone_sha_fields"]
    check(n["sha256_non_self_matching"] == f"{n['sha256'] - 1}/{n['sha256'] - 1}", "manifest: non-self pins do not all match")
    return {"manifest_sha256": data["provenance"]["replay_spin_manifest"]["sha256"],
            "milestone_final_sha256": final,
            "milestone_sha_fields": n, "self_excluded": {"summary.json": m["self_excluded"]["summary.json"]["pinned_in_milestone"]},
            "files_pinned": len(m["files"]), "original_frozen_inputs_unchanged": m["original_frozen_inputs"]["unchanged"],
            "timestamps": {"milestone_self_reported_utc": m["milestone"]["self_reported_utc"],
                           "milestone_observed_mtime_utc": m["milestone"]["observed_mtime_utc"],
                           "note": "self-reported timestamps are kept apart from observed modification times"}}


def replay_stage(data):
    """Portable run of the corrected final checking stage on the tracked evidence (with its mutations)."""
    sys.path.insert(0, str(HERE))
    import replay_check as RC
    try:
        res = RC.run_evidence(HERE / "replay-evidence.json.gz")
    except RC.ReplayCheckError as e:
        raise ReleaseError(f"replay final check: {e}") from None
    full = data["replay_check"]
    out = {"stage": full["stage"], "historical_failure_preserved": {}, "targets": {}}
    for Q_ in sorted(res["targets"]):
        t, f = res["targets"][Q_], full["targets"][Q_]
        check(f["passed"] and f["rational_functions"]["exact_fraction_comparison_equal"]
              and f["rational_functions"]["set_sha256"] == t["rational_functions"]["set_sha256"]
              and all(m["detected"] for m in f["mutations"].values()) and f["real_product_mutations"]
              and all(f["plan_pickles_logically_equal"].values()) and f["fixture_cmp_equal"],
              f"replay {Q_}: full-product receipt replay-check.json is not a pass or differs from the evidence")
        out["targets"][Q_] = {
            "rational_functions_identical": f"{t['rational_functions']['identical']}/{t['rational_functions']['original']}",
            "fixture_sha256": t["fixture_sha256"][0], "signed_column_fields_equal":
                f"{t['signed_column_fields_compared'] - t['signed_column_fields_differing']}/{t['signed_column_fields_compared']}",
            "metadata": t["metadata"], "crt_primes": t["crt_primes"],
            "mutations_detected_portable": f"{sum(m['detected'] for m in t['mutations'].values())}/{len(t['mutations'])}",
            "mutations_detected_full_products": f"{sum(m['detected'] for m in f['mutations'].values())}/{len(f['mutations'])}"
                                                + f" + {len(f['real_product_mutations'])} on the real products",
            "corrected_stage_exit": 0}
        out["historical_failure_preserved"][Q_] = {"replay_sh_exit": f["historical_replay_sh_rc"],
                                                   "strict_same_json_exit": t["historical_strict_same_json_exit"]}
    return out


def run(data, stages=None):
    stages = {} if stages is None else stages
    t0 = time.perf_counter()
    cert = certify(data)
    roots, _ = roots_check(data)
    stages["certify"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    s95, w = s95_control(data, cert)
    check(w < 1e-30, f"S95 convention control failed: {s95['max_relative_difference']}")
    s95_neg = {}
    for m in ("sheet", "swapXY"):
        bad_cert = json.loads(json.dumps(cert))
        _, wm = s95_control(data, cert, sheet=-1) if m == "sheet" else s95_control(data, swap_cert(bad_cert))
        check(wm > 1e-3, f"S95 negative control '{m}' was not detected")
        s95_neg[m] = digits(wm, 3)
    s95["negative_controls"] = s95_neg
    anc, wa = anchor_validation(data)
    check(wa < ANCHOR_TOL, f"parametric anchor validation failed: {anc['max_scaled_difference']}")
    anc_neg = {}
    for m in ("sheet", "swap"):
        r, wm = anchor_validation(data, m)
        check(wm > 1e-3, f"anchor negative control '{m}' was not detected")
        anc_neg[m] = digits(wm, 3)
    anc["negative_controls"] = anc_neg
    stages["anchors"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    con = Contractor(data, cert)
    targets, totals, unrounded = {}, {}, {}
    for T in sorted(data["coefficients"]["targets"]):
        phys, raw = target_projection(data, cert, T, con)
        targets[T] = {"certificate": cert["targets"][T], "born": phys}
        unrounded[T] = raw
        for k, v in raw.items():
            acc = totals.setdefault(k, {})
            for o, x in v.items():
                acc[o] = acc.get(o, 0) + x
    stages["projections"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    receipts = receipt_checks(data)
    ab = anchor_born(data, cert)
    stages["receipts"] = time.perf_counter() - t0
    sums = {f: {cl: {"raw_s4": {str(o): digits(v) for o, v in sorted(totals[(f, cl)].items())},
                     "finite_with_exp_s4": digits(with_exp(totals[(f, cl)]))} for cl in CLASSES} for f in FLAVOURS}
    proj = {
        "schema": "ttH-common247-four-line-projections-v1",
        "units": "GeV^-2",
        "observable": ("bare, unaveraged 2 Re sum_h B_h^dagger G M_h with g_s = |g_Htt| = 1, native phase "
                       "-i/[(16 pi^2)^2 m_t], m_t = mu = 173.3 GeV, raw measure d^Dk/(i pi^{D/2}) per loop, "
                       "D = 4 - 2 eps, fixed archived 500 GeV event, column 16 (Born route A); 'finite_with_exp' "
                       "multiplies the Laurent series by exp(2 gamma_E eps)"),
        "flavours": {"n_l^1": "D0937+D0939 per light flavour", "n_l^0": "D0496"},
        "classes": {"total": "all weighted native-247 words", "induced": "eight-line upper-row tails",
                    "direct": "native-direct words = total - induced (exact)"},
        "boundaries": {"s4": TABLE, "s0": ALT},
        "scope": ("grouped (all contributing parents) partial lower projections of the fixed native-247 row onto "
                  "T1[18,19] and T1[25,26] at the archived 500 GeV chart only; not physical parent totals; no "
                  "single-parent share is computed or published"),
        "certificate": {"native_247_six_line_daughters": cert["native_247_six_line_daughters"]},
        "roots_archived": roots,
        "S95_convention_control": s95,
        "parametric_anchor": {**anc, "scope": ("scalar-master validation of T1[18,19,25,26] at archived, fresh and "
                                                "paper1; the signed chart-specific reduction exists only at the "
                                                "archived 500 GeV event")},
        "targets": targets,
        "sum_of_four_rows_s4": sums,
        "review_receipts": receipts,
    }
    t0 = time.perf_counter()
    cmp, wp, wr, wab = compare_external(data, proj, ab, unrounded)
    check(wp < 1e-14, f"producer comparison failed: {cmp}")
    check(wr < 1e-14, f"review comparison failed: {cmp}")
    check(wab < 1e-18, f"anchor Born comparison failed: {cmp}")
    proj["comparisons"] = cmp
    stages["comparisons"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    col16 = {}
    for T in sorted(data["coefficients"]["targets"]):
        for f in FLAVOURS:
            s4, _, rad = physical_numbers(con, T, data["coefficients"]["targets"][T]["records"][f"{f}|16|total|combined"])
            col16[(T, f)] = (s4, rad)
    spin = spin_diagnostics(data, con, col16)
    stages["numerator_diagnostics"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    replay = replay_stage(data)
    stages["replay_final_check"] = time.perf_counter() - t0
    proj["spin_orientation_total_kind"] = spin
    proj["uncertainties_kept_separate"] = uncertainties(spin)
    proj["overlap"] = overlap_statement()
    proj["producer_clean_replay_final_check"] = replay
    proj["private_replay_spin_manifest"] = manifest_check(data)
    return proj


def swap_cert(cert):
    for t in cert["targets"].values():
        for r in t["rows"].values():
            r["direction"] = "Y" if r["direction"] == "X" else "X"
    return cert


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
