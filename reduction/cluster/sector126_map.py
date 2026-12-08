"""Sector-126 (native mask 222) canonical T1 map: plan discovery, checks and the exact
lossless numerator/denominator map over Q at a fixed rational chart.

Release port of checks/native-campaign/s126-outer-next-xy/{s126_xy_map,exact_map,
check_known,check_integrand}.py; reads only tracked files (the inner triangle table,
the pinned T1 extract and the recorded pivot plan).  Standard library only.

  discover OUT_PLAN [chart.. eps p]   record the Laporta pivot plan (mod p)
  known PLAN chart(6) eps p           pairing conditions + unit/Z identities mod p
  integrand                           exact X/Y integrands vs the inner evaluator
  map PLAN OUT chart(6) [--workers N] [--timing T]
                                      exact b_{w,r}(eps) = N(eps)/(d D(eps)) over Q

Map file (.json.gz, gzip level 6, mtime 0, deterministic): integer numerator coefficients (ascending in eps,
decimal strings), a positive integer scale d and the universal denominator D(eps)
shared by all entries.  Reconstruction is univariate in eps at the fixed rational
chart: NFIT=16 Newton points times D(eps), checked at 4 further and 3 fresh points.
It is exact for every entry whose numerator degree is < 16 and whose denominator
divides D; no a-priori degree bound is proved (see reduction/NONPLANAR_SECTOR126.md).
"""

import argparse
import gzip
import hashlib
import json
import sys
import time
from fractions import Fraction as Q
from math import gcd, lcm
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import sector126_pinned  # noqa: E402
from sector126_family import Kinematics, Mod, Outer, word_integrand  # noqa: E402
from sector126_ibp import Family, Laporta, seeds_for, weight  # noqa: E402
from sector126_rows import ROWS_126, published_rows, row_integrand  # noqa: E402

INNER = ROOT / "reduction/fixtures/two-loop-gg-s126-complete-inner.json.gz"
PLAN = ROOT / "reduction/fixtures/two-loop-gg-sector126-plan.json.gz"
MAP_SCHEMA = "ttH-sector126-rational-map-v1"
CHARTS = {
    "500_GeV": ["2343056035488559/4503599627370496", "2343056035488559/281474976710656",
                "-3963452720962105/2251799813685248", "-2978458279212177/2251799813685248",
                "-4671626480743829/2251799813685248", "-6149756259985921/2251799813685248"],
    "fixed_mass_paper1": ["1562500/3003289", "778/21", "-376063/14448", "-159/25", "-103/16", "-134237/8925"],
}
UNIT = (0, 1, 1, 1, 1, 0, 1, 1, 0, 0, 0)
ZW = UNIT[:-1] + (-1,)
NPTS, NFIT = 20, 16
EPS = [Q(7 + 3 * i, 97 + 11 * i) for i in range(NPTS)]
FRESH = [Q(-5, 83), Q(31, 113), Q(-41, 127)]
# Universal denominator eps^4 (1-3e)(1-2e)^2(2-3e)(1-e)^2(3-2e)(4-3e)(1+e)(1+4e)(1+2e)(1+3e),
# as (a, b) for a + b*eps; from the campaign's modular Thiele fits at 500 GeV (denominators.py).
DEN_FACTORS = [(0, 1)] * 4 + [(1, -3), (1, -2), (1, -2), (2, -3), (1, -1), (1, -1), (3, -2), (4, -3),
                              (1, 1), (1, 4), (1, 2), (1, 3)]


# ---------------------------------------------------------------- pipeline at one point
def load_inner():
    with gzip.open(INNER, "rt") as f:
        table = json.load(f)
    words = {}
    for g in table["graph_sources"].values():
        for w, row in g["signed_targets_with_map_row"]:
            words[tuple(w)] = row
    return table, dict(sorted(words.items()))


def integrands(table, words, chart, e, field, pinned):
    kin = Kinematics(chart, field)
    rows, _ = published_rows(pinned, chart, e, field)
    out, fams = {}, {}
    for fam in "XY":
        fa = Family(kin, fam, e)
        fams[fam] = fa
        o = fa.o
        dots = o.dot_factors()
        cache, items = {}, {}
        for w, r in words.items():
            items["w", w] = word_integrand(w, r, table, e, o, cache, dots)
        for r, data in rows.items():
            for root, poly in row_integrand(data["expr"], o, e).items():
                items["r", r, root] = poly
        out[fam] = items
    return out, fams, rows


def to_index(poly):
    return {tuple(-x for x in k): v for k, v in poly.items()}


def discover(fa, targets):
    seeds = sorted(seeds_for(targets, 0, 0, (0, 0)), key=weight)
    lap = Laporta(record=True)
    log = []
    for sd in seeds:
        for g, eq in enumerate(fa.equations(sd)):
            p, used = lap.add(eq)
            if p is not None:
                log.append((sd, g, p, used))
    need, stack = set(), [t for t in targets if t in lap.pivots]
    by_pivot = {p: (sd, g, used) for sd, g, p, used in log}
    while stack:
        k = stack.pop()
        if k in need:
            continue
        need.add(k)
        stack.extend(j for j in lap.pivots[k] if j in lap.pivots and j not in need)
        stack.extend(u for u in by_pivot[k][2] if u not in need)
    plan = [(sd, g, p) for sd, g, p, _ in log if p in need]
    memo, masters = {}, set()
    for t in targets:
        masters.update(lap.resolve(t, memo))
    return {"seeds": len(seeds), "equations": 5 * len(seeds), "pivots": len(lap.pivots),
            "plan": plan, "masters": sorted(masters, key=weight)}, lap


def replay(fa, plan):
    lap = Laporta()
    for sd, g, p in plan:
        got, _ = lap.add(fa.equations(sd)[g])
        if got != p:
            raise ValueError(f"replay pivot changed at seed {sd}: {got} != {p}")
    return lap


def reduce_items(lap, items, masters):
    memo, out = {}, {}
    for key, poly in items.items():
        vec = {}
        for idx, c in to_index(poly).items():
            for m, v in lap.resolve(idx, memo).items():
                if m not in masters:
                    raise ValueError(f"{key} reaches non-master {m}")
                vec[m] = vec.get(m, 0) + c * v
        out[key] = vec
    return out


def solve_span(reduced, field):
    """word = sum_r b_r Int_r over the 28 published rows; the surplus rows are pairing residuals."""
    cols = [(fam, m) for fam in "XY"
            for m in sorted({m for v in reduced[fam].values() for m in v}, key=weight)]
    rowkeys = sorted({k[1:] for fam in "XY" for k in reduced[fam] if k[0] == "r"},
                     key=lambda k: (k[0], k[1] or ""))
    if [k[0] for k in rowkeys] != ROWS_126:
        raise ValueError("each published row must carry exactly one root label")

    def vector(key):
        return [reduced[fam].get(key, {}).get(m, field(0)) for fam, m in cols]

    A = [vector(("r", *k)) for k in rowkeys]
    ncol, nrow = len(cols), len(A)
    M = [[A[r][c] for r in range(nrow)] for c in range(ncol)]
    sol, residuals = {}, {}
    for key in reduced["X"]:
        if key[0] != "w":
            continue
        t = vector(key)
        aug = [M[i][:] + [t[i]] for i in range(ncol)]
        r0 = 0
        for c in range(nrow):
            r = next((i for i in range(r0, ncol) if aug[i][c]), None)
            if r is None:
                raise ValueError("published rows are linearly dependent in the X+Y master space")
            aug[r0], aug[r] = aug[r], aug[r0]
            inv = 1 / aug[r0][c]
            aug[r0] = [v * inv for v in aug[r0]]
            for i in range(ncol):
                if i != r0 and aug[i][c]:
                    f = aug[i][c]
                    aug[i] = [a - f * b for a, b in zip(aug[i], aug[r0])]
            r0 += 1
        sol[key[1]] = {rowkeys[c][0]: aug[c][-1] for c in range(nrow)}
        residuals[key[1]] = [aug[i][-1] for i in range(nrow, ncol)]
    return sol, residuals, dict(rowkeys), cols


def save_plan(path, plans):
    data = {f: {"plan": [[list(sd), g, list(p)] for sd, g, p in plans[f][0]],
                "masters": [list(m) for m in plans[f][1]]} for f in "XY"}
    Path(path).write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


def load_plan(path=PLAN):
    with gzip.open(path, "rt") as f:
        data = json.load(f)
    return {f: ([(tuple(sd), g, tuple(p)) for sd, g, p in data[f]["plan"]],
                [tuple(m) for m in data[f]["masters"]]) for f in "XY"}


def evaluate_map(table, words, pinned, plans, chart, e, field):
    t0 = time.perf_counter()
    items, fams, _ = integrands(table, words, chart, e, field, pinned)
    t1 = time.perf_counter()
    reduced = {}
    for fam in "XY":
        plan, masters = plans[fam]
        reduced[fam] = reduce_items(replay(fams[fam], plan), items[fam], set(masters))
    t2 = time.perf_counter()
    sol, res, roots, _ = solve_span(reduced, field)
    t3 = time.perf_counter()
    return sol, res, roots, {"integrands": t1 - t0, "replay": t2 - t1, "span": t3 - t2}


# ---------------------------------------------------------------- exact rational map
def den_poly():
    poly = [1]
    for a, b in DEN_FACTORS:
        nxt = [0] * (len(poly) + 1)
        for k, c in enumerate(poly):
            nxt[k] += a * c
            nxt[k + 1] += b * c
        poly = nxt
    return poly


def peval(c, x):
    v = Q(0)
    for a in reversed(c):
        v = v * x + a
    return v


def newton(xs, ys):
    n = len(xs)
    dd, coef = list(ys), [ys[0]]
    for k in range(1, n):
        dd = [(dd[i + 1] - dd[i]) / (xs[i + k] - xs[i]) for i in range(n - k)]
        coef.append(dd[0])
    poly, basis = [Q(0)] * n, [Q(1)]
    for k in range(n):
        for i, c in enumerate(basis):
            poly[i] += coef[k] * c
        nb = [Q(0)] * (len(basis) + 1)
        for i, c in enumerate(basis):
            nb[i] -= xs[k] * c
            nb[i + 1] += c
        basis = nb
    return poly


def integer_form(num):
    """Rational polynomial -> (integer coefficients, positive scale d) with num = ints/d, reduced."""
    while num and num[-1] == 0:
        num = num[:-1]
    if not num:
        return None
    d = lcm(*(c.denominator for c in num))
    ints = [c.numerator * (d // c.denominator) for c in num]
    g = gcd(d, *ints)
    return [i // g for i in ints], d // g


def reconstruct(xs, ys, checks, den):
    vals = [y * peval(den, x) for x, y in zip(xs, ys)]
    num = newton(xs[:NFIT], vals[:NFIT])
    if any(peval(num, x) != y * peval(den, x) for x, y in list(zip(xs[NFIT:], ys[NFIT:])) + checks):
        return None
    return integer_form(num)


STATE = {}


def init(chart):
    STATE.update(plans=load_plan(), chart=chart, inner=load_inner(), pinned=sector126_pinned.load())


def sample(eps):
    table, words = STATE["inner"]
    t = time.perf_counter()
    sol, res, roots, timing = evaluate_map(table, words, STATE["pinned"], STATE["plans"],
                                           STATE["chart"], eps, Q)
    if any(any(r) for r in res.values()):
        raise ValueError(f"pairing failed at eps={eps}")
    timing["total"] = time.perf_counter() - t
    return eps, sol, roots, timing


def reconstruct_word(args):
    w, tab, fresh = args
    den = den_poly()
    out = {}
    for r, ys in tab.items():
        if not any(ys) and not any(y for _, y in fresh[r]):
            continue
        got = reconstruct(EPS, ys, fresh[r], den)
        if got is None:
            return w, None
        out[r] = got
    return w, out


def build_map(chart_name, workers):
    chart = [Q(x) for x in CHARTS[chart_name]]
    t0 = time.perf_counter()
    with Pool(workers, initializer=init, initargs=(chart,)) as pool:
        samples = pool.map(sample, EPS + FRESH)
        t1 = time.perf_counter()
        words = list(samples[0][1])
        rows = sorted(samples[0][1][words[0]])
        jobs = [(w, {r: [s[1][w][r] for s in samples[:NPTS]] for r in rows},
                 {r: [(s[0], s[1][w][r]) for s in samples[NPTS:]] for r in rows}) for w in words]
        recon = dict(pool.map(reconstruct_word, jobs, chunksize=8))
    t2 = time.perf_counter()
    failures = [list(w) for w, v in recon.items() if v is None]
    if failures:
        raise ValueError(f"reconstruction failed for {len(failures)} words")
    doc = {
        "schema": MAP_SCHEMA,
        "chart_name": chart_name,
        "chart_h_s_t13_t14_t23_t24": [str(c) for c in chart],
        "convention": "word = sum_r b_r T1[r]/root_r; b_r(eps) = (sum_k numerator[k] eps^k) / (scale * D(eps))",
        "rows_and_roots": {str(r): lab for r, lab in samples[0][2].items()},
        "universal_denominator_factors_a_plus_b_eps": DEN_FACTORS,
        "universal_denominator_ascending": [str(c) for c in den_poly()],
        "regulator_points": [str(e) for e in EPS], "fresh_regulator_points": [str(e) for e in FRESH],
        "newton_points": NFIT, "verification_points": NPTS - NFIT + len(FRESH),
        "words": len(recon), "nonzero_entries": sum(len(v) for v in recon.values()),
        "max_numerator_degree": max(len(n) - 1 for v in recon.values() for n, _ in v.values()),
        "entries": [[list(w), r, str(d), [str(c) for c in n]]
                    for w, v in recon.items() for r, (n, d) in sorted(v.items())],
    }
    timing = {"probe_seconds": t1 - t0, "reconstruction_seconds": t2 - t1, "workers": workers,
              "probe_points": len(samples), "per_point": [s[3] for s in samples]}
    return doc, timing


def dump_map(doc):
    raw = json.dumps(doc, separators=(",", ":")).encode() + b"\n"
    return gzip.compress(raw, 6, mtime=0), raw


def read_map(path):
    """Parse a map file into {word: {row: (numerator ints, scale)}} plus its header."""
    doc = json.loads(gzip.decompress(Path(path).read_bytes()))
    if doc.get("schema") != MAP_SCHEMA:
        raise ValueError("not a sector-126 rational map")
    if [int(c) for c in doc["universal_denominator_ascending"]] != den_poly():
        raise ValueError("universal denominator differs from the declared factors")
    entries = {}
    for w, r, d, n in doc["entries"]:
        d = int(d)
        n = [int(c) for c in n]
        if d <= 0 or gcd(d, *n) != 1 or not n or n[-1] == 0:
            raise ValueError("entry is not in reduced integer form")
        entries.setdefault(tuple(w), {})[r] = (n, d)
    if len(entries) != doc["words"]:
        raise ValueError("some word has no nonzero entry")
    return doc, entries


# ---------------------------------------------------------------- Laurent expansion
def laurent(num, scale, low=-4, high=2):
    """Exact Laurent coefficients eps^low..eps^high of num/(scale*D) and the valuation."""
    den = den_poly()
    vd = next(i for i, c in enumerate(den) if c)
    vn = next(i for i, c in enumerate(num) if c)
    d, n = den[vd:], num[vn:]
    shift = vn - vd
    if shift < low:
        raise ValueError(f"pole order {shift} below {low}")
    out = []
    for k in range(high - shift + 1):
        c = Q(n[k] if k < len(n) else 0)
        for j in range(1, min(k, len(d) - 1) + 1):
            c -= d[j] * out[k - j]
        out.append(c / d[0])
    coeffs = {k: Q(0) for k in range(low, high + 1)}
    for k, c in enumerate(out):
        if shift + k <= high:
            coeffs[shift + k] = c / scale
    return coeffs, shift


def laurent_map(entries):
    return {w: {r: dict(zip(("laurent", "valuation"), laurent(n, d))) for r, (n, d) in v.items()}
            for w, v in entries.items()}


def value_at(entry, eps):
    n, d = entry
    return peval([Q(c) for c in n], eps) / (d * peval(den_poly(), eps))


# ---------------------------------------------------------------- commands
def cmd_discover(a):
    chart = a.chart or CHARTS["fixed_mass_paper1"]
    Mod.p = a.prime
    e = Mod(Q(a.eps))
    table, words = load_inner()
    pinned = sector126_pinned.load()
    t0 = time.perf_counter()
    items, fams, _ = integrands(table, words, chart, e, Mod, pinned)
    t1 = time.perf_counter()
    plans, reduced, stats = {}, {}, {}
    for fam in "XY":
        targets = {i for poly in items[fam].values() for i in to_index(poly)}
        info, lap = discover(fams[fam], targets)
        plans[fam] = (info["plan"], info["masters"])
        reduced[fam] = reduce_items(lap, items[fam], set(info["masters"]))
        stats[fam] = {k: (len(v) if k in ("plan", "masters") else v) for k, v in info.items()}
        stats[fam]["targets"] = len(targets)
    t2 = time.perf_counter()
    sol, res, _, cols = solve_span(reduced, Mod)
    bad = sum(any(r) for r in res.values())
    save_plan(a.out, plans)
    print(json.dumps({"stats": stats, "columns": len(cols), "words": len(sol), "words_failing_pairing": bad,
                      "integrand_seconds": t1 - t0, "discovery_seconds": t2 - t1}))
    if bad:
        sys.exit("pairing failures in discovery")


def cmd_known(a):
    plans = load_plan(a.plan)
    Mod.p = a.prime
    e = Mod(Q(a.eps))
    chart = [Q(x) for x in a.chart]
    table, words = load_inner()
    sol, res, _, timing = evaluate_map(table, words, sector126_pinned.load(), plans, chart, e, Mod)
    bad = sum(any(r) for r in res.values())
    e4, s = e ** 4, Mod(chart[1])
    want_unit, want_z = {80: 1 / e4}, {80: s / (2 * e4), 45: 1 / (2 * e4), 37: -1 / (2 * e4)}
    ok = all(sol[UNIT][r] == want_unit.get(r, Mod(0)) for r in sol[UNIT]) and \
        all(sol[ZW][r] == want_z.get(r, Mod(0)) for r in sol[ZW])
    print(json.dumps({"pairing_failures": bad, "unit_and_Z_identities": ok, "words": len(sol), "timing": timing}))
    if bad or not ok:
        sys.exit("modular identity check failed")


def cmd_integrand(a):
    from math import prod
    from reduce_s126_tensor_triangle import evaluate, kinematics  # tracked inner evaluator
    table, words = load_inner()
    H = Q(1562500, 3003289)
    samples = [(Q(1, 5), [Q(778, 21), -Q(376063, 14448), -Q(159, 25), -Q(103, 16), -Q(134237, 8925)],
                [-3, 2, -5, Q(3, 2), -Q(7, 3)]),
               (-Q(3, 11), [19, -4, -7, -8, -2], [5, -2, 13, 4, -6])]
    count = 0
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
                want = ref[row][idx] * (-y) ** (-w[0]) * lp2 ** (-w[10]) / (l2 * d7 * d8)
                if got != want:
                    sys.exit(f"integrand mismatch {fam} {w}")
                count += 1
    print(json.dumps({"exact_integrand_comparisons": count}))


def cmd_map(a):
    doc, timing = build_map(a.chart_name, a.workers)
    data, raw = dump_map(doc)
    Path(a.out).write_bytes(data)
    timing["json_sha256"] = hashlib.sha256(raw).hexdigest()
    timing["file_sha256"] = hashlib.sha256(data).hexdigest()
    if a.timing:
        Path(a.timing).write_text(json.dumps(timing, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("chart_name", "words", "nonzero_entries", "max_numerator_degree")}
                     | {k: timing[k] for k in ("probe_seconds", "reconstruction_seconds", "file_sha256")}))


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("discover")
    d.add_argument("out")
    d.add_argument("--chart", nargs=6)
    d.add_argument("--eps", default="13/41")
    d.add_argument("--prime", type=int, default=2305843009213693951)
    k = sub.add_parser("known")
    k.add_argument("plan")
    k.add_argument("chart", nargs=6)
    k.add_argument("eps")
    k.add_argument("prime", type=int)
    sub.add_parser("integrand")
    m = sub.add_parser("map")
    m.add_argument("chart_name", choices=sorted(CHARTS))
    m.add_argument("out")
    m.add_argument("--workers", type=int, default=16)
    m.add_argument("--timing")
    a = ap.parse_args()
    {"discover": cmd_discover, "known": cmd_known, "integrand": cmd_integrand, "map": cmd_map}[a.cmd](a)


if __name__ == "__main__":
    main()
