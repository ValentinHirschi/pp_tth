"""Native masks 94 (T1 sector 122) and 158 (T1 sector 124): exact eps-rational map onto literal T1 rows.

Both masks are five-line subsectors of native mask 222 (T1 sector 126).  Their
k-lines A=(k-l)^2, B=(k-l+p2)^2, C=(k-p1)^2 (slots 2,3,4) form the same
massless triangle with one light-like leg p2, so the analytic inner reduction of
reduction/NONPLANAR_S126.md applies unchanged: every word becomes

    G(eps) int d^Dl/(i pi^(D/2)) [cX(l) x^-eps + cY(l) y^-eps] * P1^-a1 P2^-a2 P3^-a3,

x=-(l-p1)^2, y=-(l-P)^2, P1=l^2 (slot 1), P2=d7 (slot 6), P3=d8 (slot 7).  The
only generalization over the sector-126 release code is that the outer powers
(a1,a2,a3) are taken from the word instead of being fixed to (1,1,1): mask 94
has a3<=0 (d8 numerator), mask 158 has a2<=0 (d7 numerator).  The tracked
release modules sector126_family/ibp/rows/pinned and reduce_s126_tensor_triangle
are imported read-only (their SHA-256 are recorded); the inner table rows are
generated here, from this sector's own inner keys, by the generic
reduce_s126_tensor_triangle.reduction.

Literal T1 rows: only the published rows whose propagators lie inside paper
sector 122 (resp. 124), i.e. 1,4,5,6,14,15,21,49,50 (resp. 2,3,4,7,8,16,51,52).
Each word is solved as word = sum_r b_r T1[r]/root_r in the X+Y master space;
the surplus master directions are exact pairing residuals that must vanish.

Commands (all modular arithmetic is mod the given prime; the map is exact over Q)
  inner     MASK WEIGHTS OUT.json.gz                    inner triangle table for the mask's words
  integrand MASK INNER                                  exact X/Y integrands vs the tracked numeric evaluator
  discover  MASK INNER OUT_PLAN [--chart --eps --prime] record a Laporta pivot plan (mod p)
  check     MASK INNER PLAN CHART EPS PRIME             pairing residuals + corner identities (mod p)
  structure MASK INNER PLAN CHART_NAME OUT [--points N] mod-p Thiele survey: denominators, degrees
  map       MASK INNER PLAN CHART_NAME OUT --den DEN.json [--workers N] [--timing T]
                                                        exact b_{w,r}(eps) over Q, universal denominator
  holdout   MASK INNER PLAN MAP EPS PRIME               another plan (e.g. S126_XY_ORDER=alternate)
                                                        at a fresh eps/prime vs the exact map

Standard library only; run with python -B.
"""

import argparse
import gzip
import hashlib
import json
import os
import sys
import time
from fractions import Fraction as Q
from math import gcd, lcm
from multiprocessing import get_context
from pathlib import Path

HERE = Path(__file__).resolve().parent
CLUSTER = HERE
sys.path.insert(0, str(CLUSTER))

import sector126_pinned  # noqa: E402
from reduce_s126_tensor_triangle import FACTORS, reduction  # noqa: E402
from sector126_family import Kinematics, Mod, kernel_poly, mono, padd, pmul, ppow, pscale  # noqa: E402
from sector126_ibp import Family, weight  # noqa: E402
from sector126_map import CHARTS, discover, newton, replay, to_index  # noqa: E402
from sector126_rows import published_rows, row_integrand  # noqa: E402

IMPORTED = ("sector126_pinned.py", "reduce_s126_tensor_triangle.py", "sector126_family.py",
            "sector126_ibp.py", "sector126_rows.py")  # recorded in every plan (unchanged campaign meta)
PAPER = {94: 122, 158: 124}
ROWS = {94: [1, 4, 5, 6, 14, 15, 21, 49, 50], 158: [2, 3, 4, 7, 8, 16, 51, 52]}
CORNER_ROWS = {94: (49, 50), 158: (51, 52)}
CORNERS = {
    94: ((0, 1, 1, 1, 1, 0, 1, 0, 0, 0, 0), (0, 1, 1, 1, 2, 0, 1, 0, 0, 0, 0)),
    158: ((0, 1, 1, 1, 1, 0, 0, 1, 0, 0, 0), (0, 1, 1, 1, 2, 0, 0, 1, 0, 0, 0)),
}
def mask(w):
    return sum(1 << i for i, v in enumerate(w[:8]) if v > 0)


def imported_sha():
    return {n: hashlib.sha256((CLUSTER / n).read_bytes()).hexdigest() for n in IMPORTED}


def words_of(weights_path, m):
    doc = json.loads(gzip.decompress(Path(weights_path).read_bytes()))
    return sorted(tuple(r[0]) for r in doc["rows"] if mask(r[0]) == m)


# ---------------------------------------------------------------- inner table
def inner_key(w):
    if min(w[2:5]) < 1 or max(w[5], w[8], w[9], w[0], w[10]) > 0:
        raise ValueError(f"unexpected inner or spectator power in {w}")
    return (w[2], w[3], w[4], -w[5], -w[8], -w[9])


def build_inner(words):
    targets = sorted({inner_key(w) for w in words})
    rows = [reduction(*k) for k in targets]
    kernels = sorted({kernel for row in rows for kernel, _, _ in row})
    ki = {k: i for i, k in enumerate(kernels)}
    ti = {k: i for i, k in enumerate(targets)}
    return {
        "schema": "ttH-sector94-158-inner-triangle-v1",
        "builder": "reduce_s126_tensor_triangle.reduction (generic in a,b,c,t,u,v), applied to this mask's keys",
        "factor_order": FACTORS,
        "kernel_order_a_b_c_metric_pairs_alphaA_alphaC": kernels,
        "row_order_a_b_c_power_k2_power_kpt_power_kptbar": targets,
        "entries_kernel_dot_factors_integer": [[[ki[k], dots, wt] for k, dots, wt in row] for row in rows],
        "words_with_row": [[list(w), ti[inner_key(w)]] for w in words],
    }


def load_inner(path):
    t = json.loads(gzip.decompress(Path(path).read_bytes()))
    return t, {tuple(w): r for w, r in t["words_with_row"]}


def word_integrand(word, row, table, e, outer, cache, dots):
    """X or Y integrand of one native word with arbitrary outer powers (slots 1, 6, 7)."""
    F = outer.F
    kernels = table["kernel_order_a_b_c_metric_pairs_alphaA_alphaC"]
    acc = {}
    for k, factors, wt in table["entries_kernel_dot_factors_integer"][row]:
        term = pscale(kernel_poly(tuple(kernels[k]), e, outer, cache), F(wt))
        for f in factors:
            term = pmul(term, dots[f])
        acc = padd(acc, term)
    minus_y = pscale(outer.y, F(-1))
    acc = pmul(acc, ppow(minus_y, -word[0], F(1)))
    acc = pmul(acc, ppow(outer.Z, -word[10], F(1)))
    acc = pmul(acc, mono((-word[1], -word[6], -word[7], 0, 0), F(1)))
    return acc


# ---------------------------------------------------------------- pipeline
def integrands(m, table, words, chart, e, field):
    kin = Kinematics(chart, field)
    rows, _ = published_rows(sector126_pinned.load(), chart, e, field)
    out, fams = {}, {}
    for fam in "XY":
        fa = Family(kin, fam, e)
        fams[fam] = fa
        o = fa.o
        dots = o.dot_factors()
        cache, items = {}, {}
        for w, r in words.items():
            items["w", w] = word_integrand(w, r, table, e, o, cache, dots)
        for r in ROWS[m]:
            data = rows[r]
            if data["mask"] & ~PAPER[m]:
                raise ValueError(f"row {r} leaves paper sector {PAPER[m]}")
            for root, poly in row_integrand(data["expr"], o, e).items():
                items["r", r, root] = poly
        out[fam] = items
    inside = sorted(r for r, d in rows.items() if not d["mask"] & ~PAPER[m])
    if inside != ROWS[m]:
        raise ValueError(f"rows inside paper sector {PAPER[m]}: {inside}")
    return out, fams


def reduce_items(lap, items, masters):
    memo, out = {}, {}
    for key, poly in items.items():
        vec = {}
        for idx, c in to_index(poly).items():
            for mm, v in lap.resolve(idx, memo).items():
                if mm not in masters:
                    raise ValueError(f"{key} reaches non-master {mm}")
                x = vec.get(mm)
                vec[mm] = c * v if x is None else x + c * v
        out[key] = vec
    return out


def solve_span(m, reduced, field):
    cols = [(fam, mm) for fam in "XY" for mm in sorted({mm for v in reduced[fam].values() for mm in v}, key=weight)]
    rowkeys = sorted({k[1:] for fam in "XY" for k in reduced[fam] if k[0] == "r"}, key=lambda k: (k[0], k[1] or ""))
    if [k[0] for k in rowkeys] != ROWS[m]:
        raise ValueError("each published row must carry exactly one root label")

    def vector(key):
        return [reduced[fam].get(key, {}).get(mm, field(0)) for fam, mm in cols]

    A = [vector(("r", *k)) for k in rowkeys]
    ncol, nrow = len(cols), len(A)
    # Factorize once: Gauss-Jordan on [M | I] gives the left inverse and the residual projector.
    M = [[A[r][c] for r in range(nrow)] + [field(int(i == c)) for i in range(ncol)] for c in range(ncol)]
    r0, piv = 0, []
    for c in range(nrow):
        r = next((i for i in range(r0, ncol) if M[i][c]), None)
        if r is None:
            raise ValueError("published rows are linearly dependent in the X+Y master space")
        M[r0], M[r] = M[r], M[r0]
        inv = 1 / M[r0][c]
        M[r0] = [v * inv for v in M[r0]]
        for i in range(ncol):
            if i != r0 and M[i][c]:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r0])]
        r0 += 1
    T = [row[nrow:] for row in M]  # T * t: first nrow entries = b, rest = residuals
    sol, residuals = {}, {}
    for key in reduced["X"]:
        if key[0] != "w":
            continue
        t = vector(key)
        nz = [(j, x) for j, x in enumerate(t) if x]
        y = [sum((T[i][j] * x for j, x in nz), field(0)) for i in range(ncol)]
        sol[key[1]] = {rowkeys[c][0]: y[c] for c in range(nrow)}
        residuals[key[1]] = y[nrow:]
    return sol, residuals, dict(rowkeys), cols


def evaluate_map(m, table, words, plans, chart, e, field):
    t0 = time.perf_counter()
    items, fams = integrands(m, table, words, chart, e, field)
    t1 = time.perf_counter()
    reduced = {}
    for fam in "XY":
        plan, masters = plans[fam]
        reduced[fam] = reduce_items(replay(fams[fam], plan), items[fam], set(masters))
    t2 = time.perf_counter()
    sol, res, roots, _ = solve_span(m, reduced, field)
    t3 = time.perf_counter()
    return sol, res, roots, {"integrands": t1 - t0, "replay": t2 - t1, "span": t3 - t2}


def save_plan(path, plans, meta):
    data = {f: {"plan": [[list(sd), g, list(p)] for sd, g, p in plans[f][0]],
                "masters": [list(mm) for mm in plans[f][1]]} for f in "XY"}
    data["meta"] = meta
    Path(path).write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


def load_plan(path):
    with gzip.open(path, "rt") as f:
        data = json.load(f)
    return {f: ([(tuple(sd), g, tuple(p)) for sd, g, p in data[f]["plan"]],
                [tuple(mm) for mm in data[f]["masters"]]) for f in "XY"}


def corner_expectation(m, sol, e, field):
    """Corners reduce to exactly their own literal row with unit coefficient (word = T1[r]/(eps^k N))."""
    out = {}
    for w, r in zip(CORNERS[m], CORNER_ROWS[m]):
        b = sol[w]
        others = [rr for rr, v in b.items() if rr != r and v]
        out[str(r)] = {"others_zero": not others, "own": b[r]}
    return out


# ---------------------------------------------------------------- commands
def cmd_integrand(a):
    """Exact X/Y integrands vs the tracked numeric inner evaluator at two outer samples."""
    from math import prod
    from reduce_s126_tensor_triangle import evaluate, kinematics
    from sector126_family import Outer
    table, words = load_inner(a.inner)
    H = Q(1562500, 3003289)
    samples = [(Q(1, 5), [Q(778, 21), -Q(376063, 14448), -Q(159, 25), -Q(103, 16), -Q(134237, 8925)],
                [-3, 2, -5, Q(3, 2), -Q(7, 3)]),
               (-Q(3, 11), [19, -4, -7, -8, -2], [5, -2, 13, 4, -6])]
    count = 0
    t = time.perf_counter()
    for e, inv, loop in samples:
        inv, loop = list(map(Q, inv)), list(map(Q, loop))
        kin = Kinematics([H, *inv], Q)
        x, y, dots = kinematics(inv, H, loop)
        ref = evaluate(table, e, x, y, dots)
        l2, _, lp2, lt, ltb = loop
        d7 = -y - (2 - inv[2] - inv[4]) + 2 * ltb
        d8 = l2 - 2 * lt
        for fam, idx in (("X", 0), ("Y", 1)):
            o = Outer(kin, fam)
            dt, cache = o.dot_factors(), {}
            vals = (l2, d7, d8, x if fam == "X" else y, x - y)
            for w, row in words.items():
                p = word_integrand(w, row, table, e, o, cache, dt)
                got = sum(c * prod(v ** k for v, k in zip(vals, ex)) for ex, c in p.items())
                want = (ref[row][idx] * (-y) ** (-w[0]) * lp2 ** (-w[10])
                        * l2 ** (-w[1]) * d7 ** (-w[6]) * d8 ** (-w[7]))
                if got != want:
                    sys.exit(f"integrand mismatch {fam} {w}")
                count += 1
    print(json.dumps({"mask": a.mask, "exact_integrand_comparisons": count, "seconds": time.perf_counter() - t}))


def cmd_inner(a):
    words = words_of(a.weights, a.mask)
    t = time.perf_counter()
    doc = build_inner(words)
    raw = json.dumps(doc, separators=(",", ":")).encode() + b"\n"
    Path(a.out).write_bytes(gzip.compress(raw, mtime=0))
    print(json.dumps({"mask": a.mask, "words": len(words), "inner_rules": len(doc["row_order_a_b_c_power_k2_power_kpt_power_kptbar"]),
                      "kernels": len(doc["kernel_order_a_b_c_metric_pairs_alphaA_alphaC"]),
                      "sparse_terms": sum(len(r) for r in doc["entries_kernel_dot_factors_integer"]),
                      "seconds": time.perf_counter() - t, "sha256": hashlib.sha256(raw).hexdigest()}))


def cmd_discover(a):
    chart = [Q(x) for x in (a.chart or CHARTS["fixed_mass_paper1"])]
    Mod.p = a.prime
    e = Mod(Q(a.eps))
    table, words = load_inner(a.inner)
    t0 = time.perf_counter()
    items, fams = integrands(a.mask, table, words, chart, e, Mod)
    t1 = time.perf_counter()
    plans, reduced, stats = {}, {}, {}
    for fam in "XY":
        targets = {i for poly in items[fam].values() for i in to_index(poly)}
        info, lap = discover(fams[fam], targets)
        plans[fam] = (info["plan"], info["masters"])
        reduced[fam] = reduce_items(lap, items[fam], set(info["masters"]))
        stats[fam] = {k: (len(v) if k in ("plan", "masters") else v) for k, v in info.items()}
        stats[fam]["targets"] = len(targets)
        stats[fam]["master_list"] = [list(x) for x in info["masters"]]
    t2 = time.perf_counter()
    sol, res, _, cols = solve_span(a.mask, reduced, Mod)
    bad = sum(any(r) for r in res.values())
    meta = {"mask": a.mask, "chart": [str(c) for c in chart], "eps": a.eps, "prime": a.prime,
            "ordering": "alternate" if os.environ.get("S126_XY_ORDER") == "alternate" else "default",
            "imported_sha256": imported_sha()}
    save_plan(a.out, plans, meta)
    print(json.dumps({"stats": stats, "columns": len(cols), "words": len(sol), "words_failing_pairing": bad,
                      "integrand_seconds": t1 - t0, "discovery_seconds": t2 - t1}))
    if bad:
        sys.exit("pairing failures in discovery")


def cmd_check(a):
    plans = load_plan(a.plan)
    Mod.p = a.prime
    e = Mod(Q(a.eps))
    chart = [Q(x) for x in (CHARTS[a.chart] if a.chart in CHARTS else a.chart.split(","))]
    table, words = load_inner(a.inner)
    sol, res, roots, timing = evaluate_map(a.mask, table, words, plans, chart, e, Mod)
    bad = sum(any(r) for r in res.values())
    corners = corner_expectation(a.mask, sol, e, Mod)
    print(json.dumps({"mask": a.mask, "pairing_failures": bad, "words": len(sol), "roots": roots,
                      "corners": {r: {"others_zero": v["others_zero"], "own_mod_p": v["own"].v} for r, v in corners.items()},
                      "timing": timing}))
    if bad or not all(v["others_zero"] for v in corners.values()):
        sys.exit("modular check failed")


# ---- mod-p Thiele structure survey
def _pmul(a, b, F):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] = out[i + j] + x * y
    return out


def _padd(a, b, F):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else F(0)) + (b[i] if i < len(b) else F(0)) for i in range(n)]


def _pev(c, x, F):
    v = F(0)
    for a_ in reversed(c):
        v = v * x + a_
    return v


def thiele_ratfun(xs, ys, F):
    """Thiele continued fraction through the points; (N, D) ascending, or None if not closed."""
    n = len(xs)
    coef = [ys[0]]
    prev, cur = None, list(ys)
    for k in range(1, n):
        row = []
        for i in range(n - k):
            d = cur[i] - cur[i + 1]
            if not d:
                row = None
                break
            v = (xs[i] - xs[i + k]) / d
            if prev is not None:
                v = v + prev[i + 1]
            row.append(v)
        if row is None:
            break
        coef.append(row[0] - (prev[0] if prev is not None else F(0)))
        prev, cur = cur, row
        # stop once the current interpolant reproduces three further points
        N, D = _cf_to_ratfun(coef, xs, F)
        used = len(coef)
        tail = list(zip(xs[used:], ys[used:]))
        if len(tail) >= 3 and all(_pev(N, x, F) == y * _pev(D, x, F) for x, y in tail[:3]):
            if all(_pev(N, x, F) == y * _pev(D, x, F) for x, y in tail):
                return N, D, used
            return None
    return None


def _cf_to_ratfun(coef, xs, F):
    N, D = [coef[-1]], [F(1)]
    for j in range(len(coef) - 2, -1, -1):
        # a_j + (x - x_j) / (N/D) = (a_j N + (x - x_j) D) / N
        N, D = _padd([coef[j] * c for c in N], _pmul([-xs[j], F(1)], D, F), F), N
    while len(N) > 1 and not N[-1]:
        N.pop()
    while len(D) > 1 and not D[-1]:
        D.pop()
    return N, D


_S = {}


def _init(m, inner, plan, chart, prime):
    Mod.p = prime
    _S.update(m=m, inner=load_inner(inner), plans=load_plan(plan), chart=chart)


def _sample_mod(eps):
    table, words = _S["inner"]
    sol, res, roots, timing = evaluate_map(_S["m"], table, words, _S["plans"], _S["chart"], Mod(eps), Mod)
    if any(any(r) for r in res.values()):
        raise ValueError(f"pairing failed at eps={eps}")
    return eps, {w: {r: v.v for r, v in b.items()} for w, b in sol.items()}, timing


def small_roots(den, F, bound=12):
    """Linear factors (a + b eps), |a|,b <= bound, dividing den (mod p), with multiplicity."""
    out = []
    poly = list(den)
    for b in range(1, bound + 1):
        for a_ in range(-bound, bound + 1):
            if gcd(a_, b) != 1:
                continue
            x = F(Q(-a_, b))
            while len(poly) > 1 and sum((c * x ** i for i, c in enumerate(poly)), F(0)) == 0:
                # synthetic division by (eps - x)
                q = [F(0)] * (len(poly) - 1)
                acc = F(0)
                for i in range(len(poly) - 1, 0, -1):
                    acc = poly[i] + acc * x if i == len(poly) - 1 else poly[i] + acc * x
                    q[i - 1] = acc
                poly = q
                out.append((a_, b))
    return out, len(poly) - 1


def cmd_structure(a):
    chart = [Q(x) for x in CHARTS[a.chart_name]]
    eps_pts = [Q(3 + 5 * i, 101 + 7 * i) for i in range(a.points)]
    t0 = time.perf_counter()
    with get_context("fork").Pool(a.workers, initializer=_init, initargs=(a.mask, a.inner, a.plan, chart, a.prime)) as pool:
        samples = pool.map(_sample_mod, eps_pts)
    t1 = time.perf_counter()
    Mod.p = a.prime
    xs = [Mod(e) for e, _, _ in samples]
    words = list(samples[0][1])
    factors, maxnum, maxden, vals, maxused = {}, 0, 0, {}, 0
    unresolved = []
    for w in words:
        for r in samples[0][1][w]:
            ys = [Mod(s[1][w][r]) for s in samples]
            if not any(ys):
                continue
            nd = thiele_ratfun(xs, ys, Mod)
            if nd is None:
                unresolved.append([list(w), r])
                continue
            N, D, used = nd
            maxused = max(maxused, used)
            lin, rest = small_roots(D, Mod)
            if rest:
                unresolved.append([list(w), r, "nonlinear denominator"])
            for f in set(lin):
                factors[f] = max(factors.get(f, 0), lin.count(f))
            maxnum, maxden = max(maxnum, len(N) - 1), max(maxden, len(D) - 1)
            vn = next(i for i, c in enumerate(N) if c)
            vd = lin.count((0, 1))
            vals[w] = min(vals.get(w, 99), vn - vd)
    t2 = time.perf_counter()
    doc = {"mask": a.mask, "chart": a.chart_name, "prime": a.prime, "points": a.points,
           "denominator_factors_a_plus_b_eps_with_max_multiplicity": sorted([[list(k), v] for k, v in factors.items()]),
           "max_numerator_degree": maxnum, "max_denominator_degree": maxden, "max_thiele_points_used": maxused,
           "valuation_histogram": {str(v): sum(1 for x in vals.values() if x == v) for v in sorted(set(vals.values()))},
           "unresolved": unresolved, "sample_seconds": t1 - t0, "fit_seconds": t2 - t1,
           "per_point": [s[2] for s in samples]}
    Path(a.out).write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: v for k, v in doc.items() if k != "per_point"}))


# ---- exact map over Q with a universal denominator
STATE = {}


def den_poly(factors):
    poly = [1]
    for (a_, b), n in factors:
        for _ in range(n):
            nxt = [0] * (len(poly) + 1)
            for k, c in enumerate(poly):
                nxt[k] += a_ * c
                nxt[k + 1] += b * c
            poly = nxt
    return poly


def peval(c, x):
    v = Q(0)
    for a_ in reversed(c):
        v = v * x + a_
    return v


def integer_form(num):
    while num and num[-1] == 0:
        num = num[:-1]
    if not num:
        return None
    d = lcm(*(c.denominator for c in num))
    ints = [c.numerator * (d // c.denominator) for c in num]
    g = gcd(d, *ints)
    return [i // g for i in ints], d // g


def _init_exact(m, inner, plan, chart):
    STATE.update(m=m, inner=load_inner(inner), plans=load_plan(plan), chart=chart)


def _sample_exact(eps):
    table, words = STATE["inner"]
    t = time.perf_counter()
    sol, res, roots, timing = evaluate_map(STATE["m"], table, words, STATE["plans"], STATE["chart"], eps, Q)
    if any(any(r) for r in res.values()):
        raise ValueError(f"pairing failed at eps={eps}")
    timing["total"] = time.perf_counter() - t
    return eps, sol, roots, timing


def _reconstruct(args):
    w, tab, checks, xs, nfit, den = args
    out = {}
    for r, ys in tab.items():
        if not any(ys) and not any(y for _, y in checks[r]):
            continue
        vals = [y * peval(den, x) for x, y in zip(xs, ys)]
        num = newton(xs[:nfit], vals[:nfit])
        if any(peval(num, x) != y * peval(den, x) for x, y in list(zip(xs[nfit:], ys[nfit:])) + checks[r]):
            return w, None
        out[r] = integer_form(num)
    return w, out


def cmd_map(a):
    chart = [Q(x) for x in CHARTS[a.chart_name]]
    den_doc = json.loads(Path(a.den).read_text())
    factors = [((x[0][0], x[0][1]), x[1]) for x in den_doc["denominator_factors_a_plus_b_eps_with_max_multiplicity"]]
    den = den_poly(factors)
    # Safe bound: deg(b * D) <= max deg N + deg D for every entry.
    nfit = den_doc["max_numerator_degree"] + len(den) - 1 + 1 + a.margin
    npts = nfit + a.extra
    xs = [Q(7 + 3 * i, 97 + 11 * i) for i in range(npts)]
    fresh = [Q(-5, 83), Q(31, 113), Q(-41, 127)]
    t0 = time.perf_counter()
    with get_context("fork").Pool(a.workers, initializer=_init_exact, initargs=(a.mask, a.inner, a.plan, chart)) as pool:
        samples = pool.map(_sample_exact, xs + fresh, chunksize=1)
        t1 = time.perf_counter()
        words = list(samples[0][1])
        rows = sorted(samples[0][1][words[0]])
        jobs = [(w, {r: [s[1][w][r] for s in samples[:npts]] for r in rows},
                 {r: [(s[0], s[1][w][r]) for s in samples[npts:]] for r in rows}, xs, nfit, den) for w in words]
        recon = dict(pool.map(_reconstruct, jobs, chunksize=8))
    t2 = time.perf_counter()
    failures = [list(w) for w, v in recon.items() if v is None]
    if failures:
        raise SystemExit(f"reconstruction failed for {len(failures)} words, e.g. {failures[:3]}")
    doc = {
        "schema": "ttH-sector94-158-rational-map-v1",
        "mask": a.mask, "paper_sector": PAPER[a.mask],
        "chart_name": a.chart_name, "chart_h_s_t13_t14_t23_t24": [str(c) for c in chart],
        "convention": "word = sum_r b_r T1[r]/root_r; b_r(eps) = (sum_k numerator[k] eps^k) / (scale * D(eps))",
        "rows_and_roots": {str(r): lab for r, lab in samples[0][2].items()},
        "universal_denominator_factors_a_plus_b_eps": [[list(f), n] for f, n in factors],
        "universal_denominator_ascending": [str(c) for c in den],
        "regulator_points": [str(e) for e in xs], "fresh_regulator_points": [str(e) for e in fresh],
        "newton_points": nfit, "verification_points": npts - nfit + len(fresh),
        "words": len(recon), "nonzero_entries": sum(len(v) for v in recon.values()),
        "max_numerator_degree": max(len(n) - 1 for v in recon.values() for n, _ in v.values()),
        "entries": [[list(w), r, str(d), [str(c) for c in n]] for w, v in recon.items() for r, (n, d) in sorted(v.items())],
    }
    if doc["max_numerator_degree"] >= nfit - 1:
        raise SystemExit("numerator degree reaches the Newton bound; increase --margin")
    raw = json.dumps(doc, separators=(",", ":")).encode() + b"\n"
    Path(a.out).write_bytes(gzip.compress(raw, mtime=0))
    timing = {"probe_seconds": t1 - t0, "reconstruction_seconds": t2 - t1, "workers": a.workers,
              "probe_points": len(samples), "newton_points": nfit, "per_point": [s[3] for s in samples],
              "logical_sha256": hashlib.sha256(raw).hexdigest()}
    if a.timing:
        Path(a.timing).write_text(json.dumps(timing, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("mask", "chart_name", "words", "nonzero_entries", "max_numerator_degree",
                                          "newton_points", "verification_points")}
                     | {k: timing[k] for k in ("probe_seconds", "reconstruction_seconds", "logical_sha256")}))


def cmd_holdout(a):
    """Evaluate the (e.g. alternate-ordering) plan mod p at a fresh eps and compare with the exact map."""
    plans = load_plan(a.plan)
    Mod.p = a.prime
    e = Mod(Q(a.eps))
    doc = json.loads(gzip.decompress(Path(a.map).read_bytes()))
    if doc["mask"] != a.mask:
        raise SystemExit("map of another mask")
    if a.eps in doc["regulator_points"] or a.eps in doc["fresh_regulator_points"]:
        raise SystemExit("holdout eps was used in the reconstruction")
    chart = [Q(x) for x in doc["chart_h_s_t13_t14_t23_t24"]]
    den = [int(c) for c in doc["universal_denominator_ascending"]]
    Dv = sum((Mod(c) * e ** k for k, c in enumerate(den)), Mod(0))
    exact = {}
    for w, r, d, n in doc["entries"]:
        exact.setdefault(tuple(w), {})[r] = sum((Mod(int(c)) * e ** k for k, c in enumerate(n)), Mod(0)) / (Mod(int(d)) * Dv)
    table, words = load_inner(a.inner)
    t = time.perf_counter()
    sol, res, roots, timing = evaluate_map(a.mask, table, words, plans, chart, e, Mod)
    bad = sum(any(r) for r in res.values())
    compared = mismatch = 0
    for w, b in sol.items():
        for r, v in b.items():
            compared += 1
            if v != exact.get(w, {}).get(r, Mod(0)):
                mismatch += 1
    meta = json.loads(gzip.decompress(Path(a.plan).read_bytes())).get("meta", {})
    print(json.dumps({"mask": a.mask, "plan_ordering": meta.get("ordering"), "plan_chart": meta.get("chart"),
                      "plan_prime": meta.get("prime"), "map_chart": a.map, "prime": a.prime, "eps": a.eps,
                      "pairing_failures": bad, "compared_coefficients": compared, "mismatches": mismatch,
                      "seconds": time.perf_counter() - t}))
    if bad or mismatch:
        sys.exit("holdout failed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    i = sub.add_parser("inner")
    i.add_argument("mask", type=int, choices=(94, 158))
    i.add_argument("weights")
    i.add_argument("out")
    g = sub.add_parser("integrand")
    g.add_argument("mask", type=int, choices=(94, 158))
    g.add_argument("inner")
    d = sub.add_parser("discover")
    d.add_argument("mask", type=int, choices=(94, 158))
    d.add_argument("inner")
    d.add_argument("out")
    d.add_argument("--chart", nargs=6)
    d.add_argument("--eps", default="13/41")
    d.add_argument("--prime", type=int, default=2305843009213693951)
    k = sub.add_parser("check")
    k.add_argument("mask", type=int, choices=(94, 158))
    k.add_argument("inner")
    k.add_argument("plan")
    k.add_argument("chart", help="chart name or comma-separated six rationals")
    k.add_argument("eps")
    k.add_argument("prime", type=int)
    s = sub.add_parser("structure")
    s.add_argument("mask", type=int, choices=(94, 158))
    s.add_argument("inner")
    s.add_argument("plan")
    s.add_argument("chart_name", choices=sorted(CHARTS))
    s.add_argument("out")
    s.add_argument("--points", type=int, default=44)
    s.add_argument("--prime", type=int, default=1152921504606846883)
    s.add_argument("--workers", type=int, default=12)
    m = sub.add_parser("map")
    m.add_argument("mask", type=int, choices=(94, 158))
    m.add_argument("inner")
    m.add_argument("plan")
    m.add_argument("chart_name", choices=sorted(CHARTS))
    m.add_argument("out")
    m.add_argument("--den", required=True)
    m.add_argument("--margin", type=int, default=2)
    m.add_argument("--extra", type=int, default=4)
    m.add_argument("--workers", type=int, default=12)
    m.add_argument("--timing")
    h = sub.add_parser("holdout")
    h.add_argument("mask", type=int, choices=(94, 158))
    h.add_argument("inner")
    h.add_argument("plan")
    h.add_argument("map")
    h.add_argument("eps")
    h.add_argument("prime", type=int)
    a = ap.parse_args()
    {"holdout": cmd_holdout, "inner": cmd_inner, "integrand": cmd_integrand, "discover": cmd_discover, "check": cmd_check, "structure": cmd_structure,
     "map": cmd_map}[a.cmd](a)


if __name__ == "__main__":
    main()
