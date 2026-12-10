#!/usr/bin/env python3
"""Standard-library verifier of GG-NL1-MASSLESS72 (2<B|M_G> of 72 gg n_l^1 graphs with massless single-scale integrals).

Run from anywhere (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

What it does, from the shipped fixtures and pinned public files of this repository only:
  fixtures   sha256 of every fixture and public input against the pins below
  masters    the 97 producer masters (routes a and b) recomputed in closed form (nested Gamma functions, 80-digit
             decimal) and mapped onto the 3 distinct Laurent series of fixtures/masters.json
  forms      every form factor rebuilt as exp(2 pi i eps) sum_nu R_nu(D) E_nu(eps) from the exact rational reduction
             coefficients, compared with the producer's stored 32-digit (25-digit longitudinal) series
  C4a, C4b   Ward-type sums at series level (threshold 1e-40), Furry pairs exactly over Q(D), colour zeros and the
             f/d decomposition of every gg side by exact SU(3) trace algebra from the route records
  values     2<B|M_G> for 72 graphs x 8 charts x eps^-4..eps^1 from the rebuilt form factors and decimal helicity
             overlaps, against the published table (threshold 1e-13 relative per graph and chart); Born; public
             calibrations D0064/D0067 and reference zeros D0311/D0313; reference shift; public cross-references
  controls   six required negative controls, each checked for the failure it must produce
"""
import argparse
import gzip
import hashlib
import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))

import colour as CL  # noqa: E402
import decnum as N  # noqa: E402
import formfactors as F  # noqa: E402
import kinematics as K  # noqa: E402
import masters as M  # noqa: E402
from decnum import C, Ser  # noqa: E402

PINS = {  # package fixtures
    "fixtures/census.json": None, "fixtures/event.json": None, "fixtures/form-factors.json.gz": None,
    "fixtures/longitudinal-series.json": None, "fixtures/masters.json": None, "fixtures/reduction.json.gz": None,
    "fixtures/routes.json.gz": None, "fixtures/values.json.gz": None, "fixtures/review-agreement.json": None,
}
PUBLIC = {  # public inputs of this repository, read by path relative to the repository root
    "benchmarks/two-loop-complete-mixed-gg.json": None,
    "benchmarks/two-loop-gg-short-light-union.json.gz": None,
    "benchmarks/gg-factorized-top-current/summary.json": None,
    "benchmarks/two-loop-gg-mixed-parents.json": None,
    "benchmarks/two-loop-massless-a6-bindings.json": None,
    "reduction/fixtures/two-loop-nf-campaign.json": None,
    "reduction/fixtures/two-loop-nf-graph-bindings.json": None,
    "benchmarks/two-loop-family-inventory.json": None,
    "benchmarks/two-loop-planar-family-coverage.json": None,
}
PINS_FILE = HERE / "fixtures" / "pins.json"

CHARTS = [(r, sc, me) for r in ("beam", "top") for sc in ("mu=mt", "mu2=1") for me in ("raw", "exp")]
ORDERS = range(-4, 2)
SERIES_TOL = N.dec("1e-40")
VALUE_TOL = N.dec("1e-13")
PUBLIC_CAL_TOL = N.dec("1e-12")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load(p):
    b = Path(p).read_bytes()
    return json.loads(gzip.decompress(b) if str(p).endswith(".gz") else b)


def e3(x):
    return "%.3e" % float(x)


def mx(vals):
    m = N.D0
    for v in vals:
        if v > m:
            m = v
    return m


class Ctx:
    """all shared data of one verification run"""

    def __init__(self):
        self.census = load(HERE / "fixtures/census.json")
        self.event = load(HERE / "fixtures/event.json")
        self.ffp = load(HERE / "fixtures/form-factors.json.gz")["form_factors"]
        self.lser = load(HERE / "fixtures/longitudinal-series.json")["series"]
        self.mtab = load(HERE / "fixtures/masters.json")
        self.red = load(HERE / "fixtures/reduction.json.gz")["sides"]
        self.routes = {r["name"]: r for r in load(HERE / "fixtures/routes.json.gz")["routes"]}
        self.values = load(HERE / "fixtures/values.json.gz")
        self.review = load(HERE / "fixtures/review-agreement.json")
        self.graphs = {g["name"]: g for g in self.census["graphs"]}
        self.cal = {g["name"]: g for g in self.census["public_calibration_graphs"]}
        self.bank = F.MasterBank()
        self.ct = K.colour_table()
        self.ev = K.load_event(self.event)
        self._ff = {}
        self._w = {}

    def ff(self, side, sheet=+1):
        key = (side, sheet)
        if key not in self._ff:
            self._ff[key] = F.side_form_factors(self.red[side], self.bank, sheet=sheet)
        return self._ff[key]

    def weights(self, ref):
        if ref not in self._w:
            self._w[ref] = K.weights(self.ev, ref, self.ct)
        return self._w[ref]


# ====================================================================================================== checks
def check_pins(ctx, out):
    pins = load(PINS_FILE)
    bad = []
    n = 0
    for rel in PINS:
        n += 1
        if pins["fixtures"].get(rel) != sha(HERE / rel):
            bad.append(rel)
    for rel in PUBLIC:
        n += 1
        if pins["public"].get(rel) != sha(REPO / rel):
            bad.append(rel)
    out["fixture_and_public_pins"] = {"pass": not bad, "compared": n, "mismatches": bad,
                                      "threshold": "sha256 equal to fixtures/pins.json"}


def check_event(ctx, out):
    pub = load(REPO / "benchmarks/two-loop-complete-mixed-gg.json")
    pt = next(x for x in pub["points"] if x["point"] == "archived")
    same = [[repr(float(x)) for x in v] for v in pt["momenta_GeV"]] == \
           [[repr(float(x)) for x in v] for v in ctx.event["momenta_GeV"]]
    out["event_is_public_archived_point"] = {"pass": same and pt["mt_GeV"] == 173.3 and pt["mh_GeV"] == 125.0,
                                             "compared": 20, "threshold": "identical binary64 momenta, m_t, m_H"}


def check_masters(ctx, out):
    t = ctx.mtab
    series = {}
    worst_tab = N.D0
    for sid, e in t["series"].items():
        rep = [(tuple(r[:4]), (r[4], 0)) for r in e["representative_propagators"]]
        _, s = M.two_loop(rep)
        series[sid] = s
        for k, v in e["coefficients"].items():
            d = abs(s.c[int(k)].re - N.dec(v)) / abs(N.dec(v))
            worst_tab = max(worst_tab, d)
            assert s.c[int(k)].im == 0
    worst_map = N.D0
    used = set()
    for e in t["map"]:
        props = [(tuple(q), (p, 0)) for q, p in e["propagators"]]
        _, s = M.two_loop(props)
        ref = series[e["series"]]
        for k in range(-2, 9):
            d = (s.c.get(k, C()) - ref.c.get(k, C())).abs() / abs(ref.c[ref.lo].re)
            worst_map = max(worst_map, d)
        used.add(tuple(sorted((tuple(q), p) for q, p in e["propagators"])))
    # every master used by the shipped (route a) reduction is in the map
    missing = 0
    n_route_a = set()
    for side in ctx.red.values():
        for d in side["coeffs"].values():
            for nu in d:
                props = M.master_props(side["family_props"], [int(x) for x in nu.split(",")])
                key = tuple(sorted((q, p[0]) for q, p in props))
                n_route_a.add(key)
                if key not in used:
                    missing += 1
    counts = t["counts"]
    ok = (worst_tab < N.dec("1e-58") and worst_map < N.dec("1e-58") and missing == 0 and
          counts["distinct_masters_as_written_routes_a_and_b"] == len(t["map"]) == 97 and
          counts["uses_routes_a_and_b"] == sum(len(e["uses"]) for e in t["map"]) == 150 and len(series) == 3)
    out["masters_closed_form"] = {
        "pass": ok, "compared": len(t["map"]) * 11 + sum(len(e["coefficients"]) for e in t["series"].values()),
        "measured": {"table_vs_closed_form_rel": e3(worst_tab), "map_entries_vs_series_rel": e3(worst_map),
                     "distinct_masters": len(t["map"]), "uses": counts["uses_routes_a_and_b"], "distinct_series": len(series),
                     "route_a_masters_missing_from_map": missing,
                     "route_a_distinct_masters_used_by_shipped_reduction": len(n_route_a)},
        "threshold": "table: 1e-58 relative per coefficient (stored 61 digits); map: 1e-58 relative to the leading "
                     "coefficient; 97 masters, 150 uses, 3 series"}
    ctx.series = series


def check_forms(ctx, out):
    worst, worst_at, n = N.D0, None, 0
    worstL, nL = N.D0, 0
    for name, side in ctx.red.items():
        mine = ctx.ff(name)
        prod = ctx.ffp[name]["series"]
        scale = mx(abs(N.dec(v[0])) + abs(N.dec(v[1])) for s in prod.values() for v in s.values())
        keys = set(prod) | {"%s|%s" % k for k in mine if k[1] in F.PROJS}
        for k in sorted(keys):
            c, P = k.split("|")
            m = mine.get((c, P))
            for o in range(-4, 3):
                pv = prod.get(k, {}).get(str(o), ["0", "0"])
                mv = m.c.get(o, C()) if m else C()
                d = (mv - C(N.dec(pv[0]), N.dec(pv[1]))).abs() / scale
                n += 1
                if d > worst:
                    worst, worst_at = d, "%s %s eps^%d" % (name, k, o)
        for (c, P), m in mine.items():
            if P not in F.LONG:
                continue
            ps = ctx.lser["%s:%s:%s" % (name, c, P)]
            for o in range(-4, 3):
                pv = ps[str(o)]
                worstL = max(worstL, (m.c.get(o, C()) - C(N.dec(pv[0]), N.dec(pv[1]))).abs() / scale)
                nL += 1
    out["form_factors_rebuilt_vs_producer"] = {
        "pass": worst < N.dec("1e-30") and worstL < N.dec("1e-23"),
        "compared": n + nL,
        "measured": {"physical_6_projections_rel": e3(worst), "worst_at": worst_at, "longitudinal_rel": e3(worstL),
                     "sides": len(ctx.red)},
        "threshold": "1e-30 (stored 32 digits), longitudinal 1e-23 (stored 25 digits); relative to the side's largest coefficient"}


SE_SIDES = ["D0120", "D0121", "D0365", "D0366", "D0367", "D0064"]


def c4a(ctx, sides=SE_SIDES):
    """sum over the self-energy gg sides of L1 = E111 + E112 and L2 = E221 + E222 (f part; d part zero)"""
    res = {}
    for lab, pair in (("L1", ("E111", "E112")), ("L2", ("E221", "E222"))):
        for c in ("f", "d"):
            per = {}
            for s in sides:
                ff = ctx.ff(s)
                a, b = ff.get((c, pair[0])), ff.get((c, pair[1]))
                per[s] = {o: (a.c.get(o, C()) if a else C()) + (b.c.get(o, C()) if b else C()) for o in range(-4, 3)}
            ind = mx(v.abs() for p in per.values() for v in p.values())
            tot = mx(sum((per[s][o] for s in sides), C()).abs() for o in range(-4, 3))
            res["%s:%s" % (c, lab)] = (tot, ind, {s: mx(v.abs() for v in per[s].values()) for s in sides})
    return res


def check_c4a(ctx, out, sides=SE_SIDES, name="C4a_self_energy_longitudinal"):
    r = c4a(ctx, sides)
    rel = {k: (t / i if i else N.D0) for k, (t, i, _) in r.items()}
    f_ok = all(rel[k] < SERIES_TOL for k in ("f:L1", "f:L2"))
    nonzero = all(v > N.dec("1e-10") for v in r["f:L1"][2].values())
    d_zero = r["d:L1"][1] == 0 and r["d:L2"][1] == 0
    out[name] = {"pass": f_ok and nonzero and d_zero, "compared": 2 * 2 * len(sides) * 7,
                 "measured": {"f:L1_rel": e3(rel["f:L1"]), "f:L2_rel": e3(rel["f:L2"]),
                              "max_individual": e3(r["f:L1"][1]), "per_side_max_abs_L1": {k: e3(v) for k, v in r["f:L1"][2].items()},
                              "d_part": "identically zero" if d_zero else "non-zero"},
                 "threshold": "|sum| <= 1e-40 x max individual per order eps^-4..eps^2, every side non-zero",
                 "sides": sides}
    return rel


def planar_sides(ctx):
    return sorted({g["gg_side"] for g in ctx.graphs.values() if g["class"] == "planar_vertex"})


def c4b(ctx, sides, perturb=None):
    res = {}
    for lab, pair in (("W1=A1+A2", ("A1", "A2")), ("W2=E211+E212", ("E211", "E212"))):
        for c in ("f", "d"):
            per = {}
            for s in sides:
                ff = perturb.get(s) if perturb and s in perturb else ctx.ff(s)
                a, b = ff.get((c, pair[0])), ff.get((c, pair[1]))
                per[s] = {o: (a.c.get(o, C()) if a else C()) + (b.c.get(o, C()) if b else C()) for o in range(-4, 3)}
            ind = mx(v.abs() for p in per.values() for v in p.values())
            tot = mx(sum((per[s][o] for s in sides), C()).abs() for o in range(-4, 3))
            nz = sum(1 for s in sides if mx(v.abs() for v in per[s].values()) > N.dec("1e-30"))
            res["%s:%s" % (c, lab)] = (tot, ind, nz)
    return res


def check_c4b(ctx, out):
    sides = planar_sides(ctx)
    r = c4b(ctx, sides)
    rel = {k: t / i for k, (t, i, _) in r.items()}
    ok = len(sides) == 27 and all(v < SERIES_TOL for v in rel.values())
    # q-only sides (D0837 in the package, public D0311): own Ward combinations vanish
    q = c4b(ctx, ["D0837", "D0311"])
    qmax = mx(t for (t, i, nz) in q.values())
    out["C4b_vertex_ward_27_planar"] = {
        "pass": ok and qmax < N.dec("1e-60"),
        "compared": 2 * 2 * 27 * 7,
        "measured": {k: e3(v) for k, v in rel.items()} | {
            "max_individual": e3(mx(i for (_, i, _) in r.values())),
            "sides_with_nonzero_own_combination": {k: nz for k, (_, _, nz) in r.items()},
            "q_only_own_combinations_max_abs": e3(qmax)},
        "threshold": "|sum| <= 1e-40 x max individual per colour part and order eps^-4..eps^2",
        "sides": sides}
    return rel


def furry(ctx, flip_f=None):
    """sides with a d part; for each, the sides whose f parts are equal and d parts opposite, exactly over Q(D)"""
    smap = {tuple(sorted((tuple(q), p) for q, p in e["propagators"])): e["series"] for e in ctx.mtab["map"]}

    def sid(fp, nu):
        props = M.master_props(fp, nu)
        return smap[tuple(sorted((q, p[0]) for q, p in props))]

    groups = {}
    for name, side in ctx.red.items():
        g = {}
        for part in ("f", "d"):
            for P in F.PROJS:
                for reim in ("re", "im"):
                    sgn = -1 if (flip_f == name and part == "f") else 1
                    for s, (Pn, Qd) in F.ratfun_sum_by_series(side, sid, part, P, reim).items():
                        g[(part, P, reim, s)] = ([sgn * x for x in Pn], Qd)
        groups[name] = g
    with_d = [n for n, g in groups.items() if any(k[0] == "d" and any(x != 0 for x in v[0]) for k, v in g.items())]
    partners = {}
    for a in with_d:
        partners[a] = []
        for b in with_d:
            if a == b:
                continue
            ok = True
            for key in sorted(set(groups[a]) | set(groups[b])):
                fa = groups[a].get(key, ([Fr(0)], [Fr(1)]))
                fb = groups[b].get(key, ([Fr(0)], [Fr(1)]))
                if not F.ratfun_equal(fa, fb, -1 if key[0] == "d" else 1):
                    ok = False
                    break
            if ok:
                partners[a].append(b)
    return with_d, partners


def furry_mismatch(ctx, a, b, flip=False):
    """numerical f-part mismatch |F_f(a) - F_f(b)| / |F_f(b)| (for the orientation-flip control)"""
    fa, fb = ctx.ff(a), ctx.ff(b)
    num, den = N.D0, N.D0
    for (c, P), s in fb.items():
        if c != "f" or P not in F.PROJS:
            continue
        sa = fa.get((c, P))
        for o in range(-4, 3):
            va = (sa.c.get(o, C()) if sa else C()) * (-1 if flip else 1)
            vb = s.c.get(o, C())
            num = max(num, (va - vb).abs())
            den = max(den, vb.abs())
    return num / den


def check_furry(ctx, out):
    with_d, partners = furry(ctx)
    pairs = sorted({tuple(sorted((a, p[0]))) for a, p in partners.items() if len(p) == 1})
    ok = len(with_d) == 24 and all(len(p) == 1 for p in partners.values()) and len(pairs) == 12
    out["furry_pairs_exact"] = {"pass": ok, "compared": len(with_d) * (len(with_d) - 1),
                                "measured": {"sides_with_d_part": len(with_d), "pairs": ["-".join(p) for p in pairs],
                                             "each_has_exactly_one_partner": all(len(p) == 1 for p in partners.values())},
                                "threshold": "exact equality over Q(D) of sum_nu R_nu(D) grouped by master series: f equal, d opposite"}
    return pairs


def check_colour(ctx, out):
    zeros, rows, bad = [], 0, []
    for name, g in ctx.graphs.items():
        e = CL.route_colour(ctx.routes[name])
        if e is None:
            continue  # four-gluon vertex: colour not separable from the Lorentz structure (D0837/D0838)
        rows += 1
        cf, cd, norm, rest = CL.decompose(e, 3)
        if g["class"] == "nonplanar_vertex":
            # zero for every N, not only SU(3)
            allN = all(CL.decompose(e, n)[2] == (0, 0) for n in (2, 3, 4, 5, 6, 7, 8))
            zeros.append(name) if (norm == (0, 0) and allN) else bad.append(name)
            continue
        if norm == (0, 0) or rest != 0:
            bad.append(name)
            continue
        side = g["gg_side"]
        p = ctx.ffp[side]["colour_powers"]
        (_, v), = p.items()
        pf = (sum(Fr(x[0]) * Fr(3) ** int(k) for k, x in v["f"].items()), sum(Fr(x[1]) * Fr(3) ** int(k) for k, x in v["f"].items()))
        pd = (sum(Fr(x[0]) * Fr(3) ** int(k) for k, x in v["d"].items()), sum(Fr(x[1]) * Fr(3) ** int(k) for k, x in v["d"].items()))
        if pf[0] ** 2 + pf[1] ** 2 != cf[0] ** 2 + cf[1] ** 2 or pd[0] ** 2 + pd[1] ** 2 != cd[0] ** 2 + cd[1] ** 2:
            bad.append(name)
    out["colour_exact_su3"] = {"pass": not bad and len(zeros) == 6, "compared": rows,
                               "measured": {"nonplanar_exact_zeros": sorted(zeros), "failures": bad,
                                            "f_d_decomposition_exact_and_magnitudes_equal_producer": rows - 6 - len(bad)},
                               "threshold": "exact rational SU(N) trace algebra: sum_abc |C|^2 = 0 for the six (N = 2..8); "
                                            "C = c_f f + c_d d with zero remainder and |c_f|, |c_d| equal to the producer's "
                                            "for every other gg side without a four-gluon vertex"}


# ---------------------------------------------------------------------------------------------- values
def phys(s, mu2, meas, hi=8):
    L = (mu2 / s).ln()
    f = N.ser_exp(2 * L, hi)
    if meas == "exp":
        f = f * N.ser_exp(2 * N.euler_gamma(), hi)
    return f * (1 / (16 * N.pi() ** 2) ** 2)


def graph_series(ctx, side, born_side, ref, ffs=None):
    born, W, _, s = ctx.weights(ref)
    ffs = ffs or ctx.ff(side)
    acc = Ser({}, 2)
    for (c, P), f in ffs.items():
        if P not in F.PROJS:
            continue
        w = W[born_side][(c, P)]
        if w.is_zero():
            continue
        acc = acc + f * (w * (N.dec(-2) / s))
    return acc


def chart_values(ctx, name, g, chart, sheet=+1, ref_override=None, ffs=None):
    ref, scale, meas = chart
    ref = ref_override or ref
    if g.get("class") == "nonplanar_vertex":
        return {o: C() for o in ORDERS}
    born, W, _, s = ctx.weights(ref)
    mu2 = ctx.ev["mt"] ** 2 if scale == "mu=mt" else N.D1
    ffs = ffs if ffs is not None else ctx.ff(g["gg_side"], sheet)
    ser = graph_series(ctx, g["gg_side"], g["born_side"], ref, ffs) * phys(s, mu2, meas)
    return {o: ser.c.get(o, C()) for o in ORDERS}


def compare_table(ctx, compute, which="graphs"):
    """compute(name, g, chart) -> {order: C}; returns per (graph, chart) rel, and exact-zero bookkeeping"""
    rows = {}
    for name, ent in ctx.values[which].items():
        g = ctx.graphs.get(name) or ctx.cal[name]
        for chart in CHARTS:
            key = "|".join(chart)
            tab = ent["charts"][key]
            mine = compute(name, g, chart)
            scale = mx(abs(N.dec(x)) for o in ORDERS for x in tab[str(o)][:2])
            dev = mx((mine[o] - C(N.dec(tab[str(o)][0]), N.dec(tab[str(o)][1]))).abs() for o in ORDERS)
            zero_entries_ok = all(mine[o].is_zero() for o in ORDERS
                                  if tab[str(o)][0] == "0" and tab[str(o)][1] == "0")
            rows[(name, key)] = (dev / scale if scale else (N.D0 if dev == 0 else N.dec("Infinity")), dev, scale,
                                 zero_entries_ok)
    return rows


def check_values(ctx, out):
    rows = compare_table(ctx, lambda n, g, ch: chart_values(ctx, n, g, ch))
    worst = mx(r[0] for r in rows.values())
    by_class = {}
    for (name, key), r in rows.items():
        cls = ctx.graphs[name]["class"] + ("|top" if key.startswith("top") and ctx.graphs[name]["class"] == "q_only_vertex" else "")
        by_class[cls] = max(by_class.get(cls, N.D0), r[0])
    zero_ok = all(r[3] for r in rows.values())
    worst_at = max(rows, key=lambda k: rows[k][0])
    # structural zeros: q-only with the beam reference
    _, Wb, _, _ = ctx.weights("beam")
    beam_vanishing = all(Wb[side][(c, P)].is_zero() for side in Wb for c in ("f", "d") for P in ("B1", "C2", "E211", "E212"))
    q_no_A = all(all(v.is_zero() for v in ctx.ff("D0837").get((c, P), Ser({}, 2)).c.values())
                 for c in ("f", "d") for P in ("A1", "A2"))
    exact_zero_q_beam = all(chart_values(ctx, n, ctx.graphs[n], ch)[o].is_zero()
                            for n in ("D0837", "D0838") for ch in CHARTS if ch[0] == "beam" for o in ORDERS)
    n_values = len(rows) * len(ORDERS) * 2
    out["values_72_graphs_8_charts"] = {
        "pass": worst <= VALUE_TOL and zero_ok and beam_vanishing and q_no_A and exact_zero_q_beam,
        "compared": n_values,
        "measured": {"worst_rel": e3(worst), "worst_at": "%s %s" % worst_at,
                     "worst_rel_by_class": {k: e3(v) for k, v in sorted(by_class.items())},
                     "published_zero_entries_are_exact_zeros_of_the_rebuild": zero_ok,
                     "beam_reference_B1_C2_E211_E212_weights_exactly_zero": beam_vanishing,
                     "q_only_side_A1_A2_form_factors_identically_zero": q_no_A,
                     "D0837_D0838_beam_exactly_zero": exact_zero_q_beam},
        "threshold": "|rebuilt - table| <= 1e-13 x max over orders and components, per graph and chart"}
    ctx.value_rows = rows
    return rows


def check_review_agreement(ctx, out):
    """the independent review's measured agreement (fixture) covers every non-zero graph and chart"""
    rv = ctx.review["rows"]
    worst = {}
    for r in rv:
        cls = ctx.graphs[r["graph"]]["class"]
        if cls == "q_only_vertex" and r["chart"].startswith("beam"):
            continue
        k = cls + ("|top" if cls == "q_only_vertex" else "")
        worst[k] = max(worst.get(k, 0.0), r["rel"])
    covered = {(r["graph"], r["chart"]) for r in rv}
    need = {(n, "|".join(ch)) for n, g in ctx.graphs.items() if g["class"] != "nonplanar_vertex" for ch in CHARTS}
    ok = need <= covered and max(v for k, v in worst.items() if k != "q_only_vertex|top") <= 4.1e-15 and \
        worst.get("q_only_vertex|top", 0) <= 1.5e-13
    out["independent_reproduction_agreement"] = {
        "pass": ok, "compared": len(rv),
        "measured": {k: "%.2e" % v for k, v in sorted(worst.items())},
        "threshold": "review fixture covers all 66 non-zero graphs x 8 charts; <= 4.1e-15 (q-only top reference <= 1.5e-13)",
        "note": "measured by the independent review with its own code (binary64 overlaps); quoted, not recomputed"}


def check_born(ctx, out):
    bb, _, _, _ = ctx.weights("beam")
    bt, _, _, _ = ctx.weights("top")
    pub = N.dec(ctx.event["public_born_sum_abs_B_squared_GeV-2"])
    rel = abs(bb.re - pub) / pub
    rel_ref = abs(bb.re - bt.re) / bb.re
    out["born"] = {"pass": rel < VALUE_TOL and rel_ref < N.dec("1e-15") and abs(bb.im) < N.dec("1e-60"),
                   "compared": 2,
                   "measured": {"sum_abs_B_squared_GeV-2": format(bb.re, ".20e"), "rel_vs_public": e3(rel),
                                "rel_beam_vs_top_reference": e3(rel_ref)},
                   "threshold": "1e-13 vs the public binary64 value; reference independence 1e-15 (the binary64 event "
                                "conserves momentum only to rounding)"}


def check_calibration(ctx, out):
    pub = load(REPO / "benchmarks/two-loop-gg-short-light-union.json.gz")
    tab = {**pub["short"], **pub.get("factorized", {})}
    worst = N.D0
    n = 0
    for name in ("D0064", "D0067"):
        g = ctx.cal[name]
        e = tab[g["stable_id"]]
        for meas in ("raw", "exp"):
            mine = chart_values(ctx, name, g, ("beam", "mu=mt", meas))
            pv = [N.dec(x) for x in e[meas]]
            sc = mx(abs(x) for x in pv)
            for k, o in enumerate(range(-4, 1)):
                worst = max(worst, abs(mine[o].re - pv[k]) / sc)
                n += 1
    d64 = abs(chart_values(ctx, "D0064", ctx.cal["D0064"], ("beam", "mu=mt", "raw"))[0].re)
    zmax = N.D0
    for name in ("D0311", "D0313"):
        for ch in CHARTS:
            if ch[0] != "beam":
                continue
            v = chart_values(ctx, name, ctx.cal[name], ch)
            zmax = max(zmax, mx(x.abs() for x in v.values()))
            n += 1
    # the four calibration sides also against the producer's table
    rows = compare_table(ctx, lambda nm, g, ch: chart_values(ctx, nm, g, ch), which="public_calibration_graphs")
    wt = mx(r[0] for k, r in rows.items() if not (k[0] in ("D0311", "D0313") and k[1].startswith("beam")))
    out["public_calibration"] = {
        "pass": worst < PUBLIC_CAL_TOL and zmax < N.dec("1e-40") * d64 and wt < VALUE_TOL, "compared": n + len(rows),
        "measured": {"D0064_D0067_vs_public_rel": e3(worst), "D0311_D0313_beam_max_abs_over_D0064_eps0": e3(zmax / d64),
                     "calibration_sides_vs_producer_table_rel": e3(wt)},
        "threshold": "D0064/D0067: 1e-12 x max|public| per order (public 2Re, beam, mu = m_t, raw and exp, eps^-4..eps^0); "
                     "D0311/D0313 beam: |value| <= 1e-40 x |D0064 eps^0|"}


def all72_sum(ctx, ref, order=0, scale="mu=mt", meas="raw"):
    tot = C()
    for name, g in ctx.graphs.items():
        tot = tot + chart_values(ctx, name, g, (ref, scale, meas))[order]
    return tot


def check_reference_shift(ctx, out):
    b, t = all72_sum(ctx, "beam"), all72_sum(ctx, "top")
    rel = (t.re - b.re) / abs(b.re)
    out["reference_shift_all72_bookkeeping"] = {
        "pass": abs(rel - N.dec("0.0170")) < N.dec("0.0005"), "compared": 2,
        "measured": {"beam_2Re_eps0_raw_mu_mt": format(b.re, ".10e"), "top_2Re_eps0_raw_mu_mt": format(t.re, ".10e"),
                     "relative_shift": e3(rel)},
        "threshold": "the review's 1.700e-2 (bookkeeping sum of a gauge- and reference-dependent subset, not physical)"}


CROSSREF = {  # public files that name some of the 72 stable ids; none of them carries an amplitude value for them
    "benchmarks/two-loop-massless-a6-bindings.json": ["D0374", "D0377", "D0380", "D0383", "D0387", "D0390"],
    "reduction/fixtures/two-loop-nf-campaign.json": ["D0367", "D0370"],
    "reduction/fixtures/two-loop-nf-graph-bindings.json": ["D0367", "D0370"],
    "benchmarks/two-loop-family-inventory.json": ["D0367"],
    "benchmarks/two-loop-planar-family-coverage.json": ["D0069", "D0070", "D0124", "D0128"],
}


def check_crossrefs(ctx, out):
    ids = {g["stable_id"]: n for n, g in ctx.graphs.items()}
    summ = load(REPO / "benchmarks/gg-factorized-top-current/summary.json")["membership"]["unique101_ids"]
    mixed = {p["id"] for p in load(REPO / "benchmarks/two-loop-gg-mixed-parents.json")["parents"]}
    u70 = load(REPO / "benchmarks/two-loop-gg-short-light-union.json.gz")
    u70 = set(u70["short"]) | set(u70.get("factorized", {}))
    overl = sorted(ids[i] for i in ids if i in set(summ) | mixed | u70)
    found = {}
    for rel in CROSSREF:
        text = (REPO / rel).read_text()
        found[rel] = sorted(ids[i] for i in ids if i in text)
    ok = len(summ) == 101 and len(mixed) == 50 and not overl and found == CROSSREF
    out["public_cross_references"] = {
        "pass": ok, "compared": 72 * (3 + len(CROSSREF)),
        "measured": {"overlap_with_public_101_50_70": overl, "ids_named": found},
        "threshold": "disjoint from the public 101, the 50 mixed parents and the 70-set; the files naming some of the "
                     "72 ids are exactly those listed in the README (route inventories aside), with exactly these ids"}


def check_census(ctx, out):
    from collections import Counter
    cls = Counter(g["class"] for g in ctx.graphs.values())
    twins = all(ctx.graphs[g["twin"]]["twin"] == n and ctx.graphs[g["twin"]]["born_side"] != g["born_side"]
                for n, g in ctx.graphs.items())
    sides = {g["gg_side"] for g in ctx.graphs.values() if g["gg_side"]}
    ok = (len(ctx.graphs) == 72 and cls == Counter({"planar_vertex": 54, "self_energy": 10, "nonplanar_vertex": 6,
                                                    "q_only_vertex": 2}) and twins and len(sides) == 33
          and set(ctx.routes) == set(ctx.graphs) | set(ctx.cal))
    out["census"] = {"pass": ok, "compared": 72,
                     "measured": {"by_class": dict(sorted(cls.items())), "twin_pairs": 36 if twins else "broken",
                                  "distinct_gg_sides_with_form_factors": len(sides)},
                     "threshold": "54 planar + 10 self-energy + 6 nonplanar + 2 q-only; 36 twin pairs; 33 gg sides"}


def check_readme(ctx, out):
    """the eps^0 table in README.md is the published table (beam, mu = m_t, raw)"""
    text = (HERE / "README.md").read_text() if (HERE / "README.md").exists() else ""
    if "<!-- table:eps0 -->" not in text or "<!-- /table:eps0 -->" not in text:
        out["readme_table"] = {"pass": False, "compared": 0, "measured": {"mismatches": "README table markers missing"},
                               "threshold": "README eps^0 table equals fixtures/values.json.gz (beam, mu = m_t, raw)"}
        return
    a, b = text.index("<!-- table:eps0 -->"), text.index("<!-- /table:eps0 -->")
    rows = [l for l in text[a:b].splitlines() if l.startswith("| D")]
    bad = []
    for l in rows:
        cells = [c.strip() for c in l.strip("|").split("|")]
        name = cells[0]
        tab = ctx.values["graphs"][name]["charts"]["beam|mu=mt|raw"]
        want = [fmt_val(tab[str(o)][0]) for o in (-3, -2, -1, 0, 1)] + [fmt_val(tab["0"][1])]
        if cells[2:8] != want:
            bad.append(name)
    out["readme_table"] = {"pass": len(rows) == 72 and not bad, "compared": len(rows) * 6, "measured": {"mismatches": bad},
                           "threshold": "README eps^0 table equals fixtures/values.json.gz (beam, mu = m_t, raw)"}


def fmt_val(x):
    v = float(x)
    return "0" if v == 0 else "%.10e" % v


# ============================================================================================ negative controls
def controls(ctx, base):
    out = {}
    # 1 drop D0373 from the C4b sum
    sides = [s for s in planar_sides(ctx) if s != "D0373"]
    r = c4b(ctx, sides)
    m = max(t / i for (t, i, _) in r.values())
    out["drop_D0373_from_C4b"] = {"check_that_must_fail": "C4b_vertex_ward_27_planar", "measured_rel": e3(m),
                                  "threshold": "1e-40", "failed_for_stated_reason": m > N.dec("0.1"),
                                  "reason": "the 26 remaining planar sides do not close the vertex Ward identity"}
    # 2 drop D0064 from C4a
    r = c4a(ctx, SE_SIDES[:-1])
    m = max(r[k][0] / r[k][1] for k in ("f:L1", "f:L2"))
    out["drop_D0064_from_C4a"] = {"check_that_must_fail": "C4a_self_energy_longitudinal", "measured_rel": e3(m),
                                  "threshold": "1e-40", "failed_for_stated_reason": m > N.dec("0.1"),
                                  "reason": "Pi_L of the five private self-energy sides alone is not cancelled without public D0064"}
    # 3 wrong i0 sheet: exp(-2 pi i eps) in every master
    dev_re, dev_im = N.D0, N.D0
    for name, g in ctx.graphs.items():
        if g["class"] == "nonplanar_vertex":
            continue
        for ch in CHARTS:
            tab = ctx.values["graphs"][name]["charts"]["|".join(ch)]
            mine = chart_values(ctx, name, g, ch, sheet=-1)
            sc = mx(abs(N.dec(x)) for o in ORDERS for x in tab[str(o)][:2])
            if sc == 0:
                continue
            dev_re = max(dev_re, mx(abs(mine[o].re - N.dec(tab[str(o)][0])) for o in ORDERS) / sc)
            dev_im = max(dev_im, mx(abs(mine[o].im - N.dec(tab[str(o)][1])) for o in ORDERS) / sc)
    out["wrong_sheet_in_2Im"] = {"check_that_must_fail": "values_72_graphs_8_charts (2Im)", "measured_rel_2Im": e3(dev_im),
                                 "measured_rel_2Re": e3(dev_re), "threshold": "1e-13",
                                 "failed_for_stated_reason": dev_im > N.dec("1e-3"),
                                 "reason": "the -s + i0 sheet conjugates the time-like phase; the table's 2Im is on the "
                                           "physical sheet (2Re is reported to show whether it alone would detect it)"}
    # 4 flipped orientation colour of D0124 (f part conjugated)
    with_d, partners = furry(ctx, flip_f="D0124")
    mm = furry_mismatch(ctx, "D0124", "D0125", flip=True)
    rr = c4b(ctx, planar_sides(ctx), perturb={"D0124": {k: (v * -1 if k[0] == "f" else v) for k, v in ctx.ff("D0124").items()}})
    c4b_after = max(t / i for (t, i, _) in rr.values())
    out["flip_D0124_orientation_colour"] = {
        "check_that_must_fail": "furry_pairs_exact", "D0124_partners_after_flip": partners.get("D0124", []),
        "measured_f_mismatch_D0124_vs_D0125": e3(mm), "C4b_rel_after_flip": e3(c4b_after),
        "failed_for_stated_reason": partners.get("D0124") == [] and abs(mm - 2) < N.dec("1e-30"),
        "reason": "the reversed-orientation colour conjugates the trace (f -> -f): D0124 loses its Furry partner "
                  "(f-part mismatch 2); C4b is blind to it because D0124's own Ward combinations vanish"}
    # 5 swapped polarisation reference
    rows = compare_table(ctx, lambda n, g, ch: chart_values(ctx, n, g, ch, ref_override=("top" if ch[0] == "beam" else "beam")))
    m = mx(r[0] for k, r in rows.items() if ctx.graphs[k[0]]["class"] in ("planar_vertex", "self_energy"))
    b, t = all72_sum(ctx, "beam"), all72_sum(ctx, "top")
    out["swap_polarisation_reference"] = {
        "check_that_must_fail": "values_72_graphs_8_charts", "measured_worst_rel_planar_and_self_energy": e3(m),
        "all72_eps0_shift_rel": e3((t.re - b.re) / abs(b.re)), "threshold": "1e-13",
        "failed_for_stated_reason": m > N.dec("1e-4"),
        "reason": "the per-graph values depend on the gluon polarisation reference (a gauge- and reference-dependent subset)"}
    # 6 one form-factor coefficient perturbed by 1e-20
    pert = F.side_form_factors(ctx.red["D0373"], ctx.bank, perturb=("f", "A1", 0, Fr(1, 10 ** 20)))
    r = c4b(ctx, planar_sides(ctx), perturb={"D0373": pert})
    m = max(t / i for (t, i, _) in r.values())
    g = ctx.graphs["D0373"]
    vdev = N.D0
    for ch in CHARTS:
        tab = ctx.values["graphs"]["D0373"]["charts"]["|".join(ch)]
        mine = chart_values(ctx, "D0373", g, ch, ffs=pert)
        sc = mx(abs(N.dec(x)) for o in ORDERS for x in tab[str(o)][:2])
        vdev = max(vdev, mx((mine[o] - C(N.dec(tab[str(o)][0]), N.dec(tab[str(o)][1]))).abs() for o in ORDERS) / sc)
    out["perturb_one_form_factor_coefficient_1e-20"] = {
        "check_that_must_fail": "C4b_vertex_ward_27_planar", "mutation": "F_{f,A1}(D0373) eps^0 += 1e-20",
        "measured_C4b_rel": e3(m), "threshold": "1e-40", "values_check_rel_after_mutation": e3(vdev),
        "failed_for_stated_reason": m > N.dec("1e-25") and m < N.dec("1e-18"),
        "reason": "the series-level Ward sum resolves a 1e-20 change; the 1e-13 value comparison cannot (shown)"}
    return out


# ============================================================================================ main
def run():
    t0 = time.time()
    ctx = Ctx()
    out = {}
    check_pins(ctx, out)
    check_event(ctx, out)
    check_census(ctx, out)
    check_masters(ctx, out)
    check_forms(ctx, out)
    check_c4a(ctx, out)
    check_c4b(ctx, out)
    check_furry(ctx, out)
    check_colour(ctx, out)
    check_born(ctx, out)
    check_values(ctx, out)
    check_review_agreement(ctx, out)
    check_calibration(ctx, out)
    check_reference_shift(ctx, out)
    check_crossrefs(ctx, out)
    check_readme(ctx, out)
    t1 = time.time()
    ctl = controls(ctx, out)
    t2 = time.time()
    res = {"schema": "gg-light-massless72/results/1", "package": "GG-NL1-MASSLESS72",
           "checks": out, "controls": ctl,
           "summary": {"checks": len(out), "checks_passed": sum(1 for v in out.values() if v["pass"]),
                       "values_compared": sum(v["compared"] for v in out.values()),
                       "controls": len(ctl), "controls_failed_for_stated_reason": sum(1 for v in ctl.values() if v["failed_for_stated_reason"])}}
    return res, (t1 - t0, t2 - t1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="write results.json (release steward)")
    a = ap.parse_args()
    res, (tc, tn) = run()
    text = json.dumps(res, indent=1) + "\n"
    for k, v in res["checks"].items():
        print("%-40s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", json.dumps(v.get("measured", ""))[:160]))
    for k, v in res["controls"].items():
        print("control %-38s %s" % (k, "fails as required" if v["failed_for_stated_reason"] else "DID NOT FAIL AS REQUIRED"))
    s = res["summary"]
    print("checks %d/%d passed, %d values compared; controls %d/%d failed for the stated reason; wall %.1f s + %.1f s"
          % (s["checks_passed"], s["checks"], s["values_compared"], s["controls_failed_for_stated_reason"], s["controls"], tc, tn))
    ok = s["checks_passed"] == s["checks"] and s["controls_failed_for_stated_reason"] == s["controls"]
    path = HERE / "results.json"
    if a.write:
        path.write_text(text)
        print("wrote results.json")
    else:
        same = path.exists() and path.read_text() == text
        print("results.json regenerated identically" if same else "results.json DIFFERS from this run")
        ok = ok and same
    print("VERIFY: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
