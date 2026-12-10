#!/usr/bin/env python3
"""Standard-library verifier of gg-light-bubble-three-point26 (26 light-bubble three-point graphs, gg -> t tbar H,
n_l^1, bare, Feynman gauge, HV; a gauge- and polarisation-reference-dependent subset, per graph only).

    python3 -B verify.py            # all checks and negative controls; compares with results.json; VERIFY: PASS/FAIL
    python3 -B verify.py --write    # rewrite results.json

No third-party module, no network, no private path.  Reads the package fixtures and four public repository files,
all pinned by sha256 (fixtures/pins.json).

Checks
  pins                      sha256 of every fixture and public input
  census                    26 = 2 VH + 2 Vg + 12 Abelian beam-vertex + 6 Higgs-vertex + 4 four-gluon; disjoint from the
                            public 101-graph union; no number for the withheld boxes D0431, D0432
  assembly                  the released table (fixtures/values.json.gz) is re-assembled from the per-job Laurent tables
                            (fixtures/runs.json.gz): central t4, delta = max(ladder, contour) + extraction, total = metric
                            + long, exact transport to mu = m_t and the exp measure
  C1_calibration            14 public top self energies (closed form) vs the public 2Re, mu = m_t, raw and exp, eps^-2..0
  C3_integer_power          gluon power 1: the producer integral (integ_x0, t3 and t4) vs COLLIER, eps^-1 and eps^0
  C5_ward_pairs             X^L + (-1/8)^n_g SE^L = 0 for the 16 Ward pairs (released X^L vs closed-form SE^L)
  C5_ward_pairs_top_ref     the same relation in the top-momentum reference
  C6_laurent_zeros          |c_-4|, |c_-3| <= 1e-9 |c_-2| of the total (|c_-1| where c_-2 = 0)
  C7_causal_side            max Im F/|F| <= 0 over every integ_x0 run of every released number
  C8_reference_shift        the top-momentum reference moves every graph (per-graph values are reference dependent)
  review_agreement          the review's frozen blind predictions (8 graphs) vs the released table, with the review's
                            pre-registered tolerances: 960 numbers
  F4_d12_identity           the d12 = m_t^2 replacement fires on exactly D0846 (r1 - r2 = p4) and D0848 (r1 - r2 = p3)
                            by the momentum identity, as by the old 1e-12 tolerance rule, with the identical d12
  F5_integrator_control     the recorded integrator control (tests/run_tests.py): integ_x0 passes the
                            integer-power control on D1073 at 1e-15, the fixed rotation fails, the review's record of
                            the pointwise-rotation variant fails; on D0433 the fixed rotation passes (F1)
Negative controls (each must make the named check fail, for the stated reason)
  drop_ward_colour_factor, swap_polarisation_reference, flip_i0, perturb_one_value_1e-9
"""
import gzip, hashlib, json, math, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
FIX = HERE / "fixtures"
GAMMA_E = 0.57721566490153286          # as the producer's assembly (binary64)
MT = 173.3
ORD_RAW = list(range(-4, 3))
ORD_OUT = list(range(-3, 2))
CHARTS = ["raw_mu2=1", "raw_mu=mt", "exp_mu2=1", "exp_mu=mt"]
RATIO_MAX = 0.8
PUBLIC = {
    "union": "benchmarks/two-loop-gg-short-light-union.json.gz",
    "event": "benchmarks/two-loop-complete-mixed-gg.json",
    "native": "benchmarks/gg-factorized-top-current/fixtures/native-one.json.gz",
    "orbits": "benchmarks/two-loop-gg-flavour-orbits.json.gz",
}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load(p):
    p = Path(p)
    return json.load(gzip.open(p, "rt")) if p.suffix == ".gz" else json.loads(p.read_text())


def e3(x):
    return "%.3e" % x


# ============================================================================================= assembly (producer rules)
def C(x):
    return complex(x[0], x[1])


def tab(t):
    return {n: C(t[str(n)]) for n in ORD_RAW}


def d_quad(a, b, c):
    out, flags = {}, set()
    for n in ORD_RAW:
        pair = []
        for part in (lambda z: z.real, lambda z: z.imag):
            d1 = abs(part(a[n]) - part(b[n])); d2 = abs(part(b[n]) - part(c[n]))
            if d1 == 0 and d2 == 0:
                v = 0.0
            elif d1 > 0 and d2 / d1 < RATIO_MAX:
                r = d2 / d1
                v = d2 * max(1.0, r / (1 - r))
            else:
                v = 4 * max(d1, d2); flags.add(n)
            pair.append(v)
        out[n] = tuple(pair)
    return out, sorted(flags)


def absdiff(a, b):
    return {n: (abs(a[n].real - b[n].real), abs(a[n].imag - b[n].imag)) for n in ORD_RAW}


def comb(dq, dc, de):
    return {n: (max(dq[n][0], dc[n][0]) + de[n][0], max(dq[n][1], dc[n][1]) + de[n][1]) for n in ORD_RAW}


def addd(*ds):
    return {n: (sum(d[n][0] for d in ds), sum(d[n][1] for d in ds)) for n in ORD_RAW}


def zero_floor(c, d):
    for n in (-4, -3):
        d[n] = (max(d[n][0], abs(c[n].real)), max(d[n][1], abs(c[n].imag)))
    return d


def transport(c, d, l):
    co, do = {}, {}
    for n in ORD_RAW:
        acc = 0j; dr = 0.0; di = 0.0
        for k in range(0, n - ORD_RAW[0] + 1):
            a = l ** k / math.factorial(k)
            acc += a * c[n - k]; dr += abs(a) * d[n - k][0]; di += abs(a) * d[n - k][1]
        co[n] = acc; do[n] = (dr, di)
    return co, do


def chart_l(ch):
    l = 0.0
    if ch.endswith("mu=mt"):
        l += 2 * math.log(MT * MT)
    if ch.startswith("exp"):
        l += 2 * GAMMA_E
    return l


def tri_component(rec, kind):
    t = {k: tab(rec["%s_%s" % (kind, k)]) for k in ("t2", "t3", "t4", "t4_deform", "t3_K32")}
    dq, fl = d_quad(t["t2"], t["t3"], t["t4"])
    d = comb(dq, absdiff(t["t4_deform"], t["t4"]), absdiff(t["t3_K32"], t["t3"]))
    return t["t4"], zero_floor(t["t4"], d), fl


def se_component(rec, kind, closed="closed_K24"):
    c = tab(rec["%s_%s" % (kind, closed)])
    e = absdiff(tab(rec[kind + "_closed_K32"]), tab(rec[kind + "_closed_K24"]))
    q = absdiff(tab(rec["metric_quintic_n4" if kind == "metric" else "long_quintic_n3"]), tab(rec[kind + "_closed_K24"]))
    return c, zero_floor(c, addd(q, e))


def assemble(runs):
    """the released table: {name: {chart: {metric|long|total: {order: [Re, Im, dRe, dIm]}, total_ref_top, shift}}}"""
    G, REF = {}, {}
    for n, r in runs["triangles"].items():
        cm, dm, fm = tri_component(r["tri"], "metric")
        cl, dl, fl = tri_component(r["tri"], "long")
        G[n] = dict(metric=(cm, dm), long=(cl, dl), total=({k: cm[k] + cl[k] for k in ORD_RAW}, addd(dm, dl)),
                    flags=dict(metric=fm, long=fl))
        t = r["tric_ref_top"]
        REF[n] = {k: tab(t["metric_t4"])[k] + tab(t["long_t4"])[k] for k in ORD_RAW}
    out = {}
    z = {k: (0.0, 0.0) for k in ORD_RAW}
    for n, g in G.items():
        row = {}
        for ch in CHARTS:
            l = chart_l(ch)
            rc = {}
            for comp in ("metric", "long", "total"):
                c, d = transport(*g[comp], l)
                rc[comp] = {str(k): [c[k].real, c[k].imag, d[k][0], d[k][1]] for k in ORD_OUT}
            c2, _ = transport(REF[n], z, l)
            c1, _ = transport(g["total"][0], z, l)
            rc["total_ref_top"] = {str(k): [c2[k].real, c2[k].imag] for k in ORD_OUT}
            rc["shift_ref_top_minus_beam"] = {str(k): [(c2[k] - c1[k]).real, (c2[k] - c1[k]).imag] for k in ORD_OUT}
            row[ch] = rc
        out[n] = dict(charts=row, ladder_flags=g["flags"])
    return out


def self_energies(runs, key="se", closed="closed_K24"):
    S = {}
    for n, r in runs["self_energies"].items():
        rec = r[key]
        cm, dm = se_component(rec, "metric", closed)
        cl, dl = se_component(rec, "long", closed)
        S[n] = dict(metric=(cm, dm), long=(cl, dl), total=({k: cm[k] + cl[k] for k in ORD_RAW}, addd(dm, dl)))
    return S


def se_long_anticausal(runs):
    """the self energies' longitudinal closed form evaluated on the anti-causal sheet (i0 -> -i0), as stored"""
    S = {}
    for n, r in runs["self_energies"].items():
        c = tab(r["se"]["NEG_long_closed_K24_anticausal"])
        _, d = se_component(r["se"], "long")
        S[n] = dict(long=(c, d))
    return S


# ============================================================================================= context
class Ctx:
    def __init__(self):
        self.pins = load(FIX / "pins.json")
        self.census = load(FIX / "census.json")
        self.runs = load(FIX / "runs.json.gz")
        self.values = load(FIX / "values.json.gz")
        self.ip = load(FIX / "integer-power-control.json")
        self.wp = load(FIX / "ward-pairs.json")
        self.pred = load(FIX / "review-predictions-frozen.json")
        self.geom = load(FIX / "geometry.json")
        self.ictl = load(FIX / "integrator-control.json")
        self.union = load(REPO / PUBLIC["union"])["short"]
        self.se = self_energies(self.runs)


def table(ctx):
    return ctx.values["graphs"]


# ============================================================================================= checks
def check_pins(ctx, out):
    bad = []
    for rel, h in ctx.pins["fixtures"].items():
        if sha(FIX / rel) != h:
            bad.append(rel)
    for rel, h in ctx.pins["public"].items():
        if sha(REPO / rel) != h:
            bad.append(rel)
    out["pins"] = dict(passed=not bad, compared=len(ctx.pins["fixtures"]) + len(ctx.pins["public"]), mismatches=bad,
                       threshold="sha256 equal")


def check_census(ctx, out):
    rel = ctx.census["released"]
    cls = {}
    for r in rel:
        cls.setdefault("%s:%s" % (r["stage"], r["cls"]), []).append(r["name"])
    want = {"stage1:VH": 2, "stage1:Vg": 2, "stage2:abelian-beam-vertex": 12, "stage2:higgs-vertex-t-channel": 6,
            "stage2:four-gluon-vertex": 4}
    counts = {k: len(v) for k, v in cls.items()}
    ids = {r["native_id"] for r in rel}
    overlap = sorted(r["name"] for r in rel if r["native_id"] in ctx.union)
    cal_in_union = all(c["native_id"] in ctx.union for c in ctx.census["calibration_self_energies"])
    names = {r["name"] for r in rel}
    boxes = {b["name"] for b in ctx.census["withheld_boxes"]}
    no_box_numbers = (not boxes & set(table(ctx))) and (not boxes & set(ctx.runs["triangles"])) and \
        (not boxes & {p["triangle"] for p in ctx.wp["pairs"]})
    ok = (counts == want and len(ids) == 26 and not overlap and cal_in_union and names == set(table(ctx))
          and names == set(ctx.runs["triangles"]) and no_box_numbers)
    out["census"] = dict(passed=ok, compared=26, counts=counts, overlap_with_public_union=overlap,
                         calibration_graphs_in_public_union=cal_in_union, withheld_boxes_without_numbers=no_box_numbers,
                         threshold="counts %s; disjoint from the public union; no number for D0431, D0432" % want)


def check_assembly(ctx, out):
    A = assemble(ctx.runs)
    worst, n, at = 0.0, 0, None
    for g, row in A.items():
        for ch in CHARTS:
            for comp in ("metric", "long", "total", "total_ref_top", "shift_ref_top_minus_beam"):
                for o in map(str, ORD_OUT):
                    a = row["charts"][ch][comp][o]; b = table(ctx)[g]["charts"][ch][comp][o]
                    sc = max(abs(complex(a[0], a[1])), 1e-300)
                    for x, y in zip(a, b):
                        n += 1
                        d = abs(x - y) / (sc if abs(x) < sc else abs(x))
                        if d > worst:
                            worst, at = d, "%s %s %s eps^%s" % (g, ch, comp, o)
    out["assembly"] = dict(passed=worst <= 1e-15, compared=n, worst_rel=e3(worst), worst_at=at,
                           threshold="released table = assembly of the per-job Laurent tables, <= 1e-15 relative")


def check_c1(ctx, out):
    rows, worst = 0, 0.0
    for c in ctx.census["calibration_self_energies"]:
        n, nid = c["name"], c["native_id"]
        for ch, key in (("raw_mu=mt", "raw"), ("exp_mu=mt", "exp")):
            cc, _ = transport(*ctx.se[n]["total"], chart_l(ch))
            for k in (-2, -1, 0):
                p = float(ctx.union[nid][key][k + 4])
                rel = abs(cc[k].real - p) / abs(p)
                worst = max(worst, rel); rows += 1
    out["C1_calibration"] = dict(passed=worst <= 1e-9, compared=rows, worst_rel=e3(worst),
                                 threshold="<= 1e-9 relative (public 2Re; the public set gives 2Re only)")


def ward(ctx, values=None, se=None, colour=True, ref="beam", tol_rel=1e-11):
    """X^L + (c_X/c_SE) SE^L = 0, raw mu^2 = 1, eps^-2..eps^1, Re and Im; components below 1e-12 of the complex modulus
    (analytic zeros of real-valued pairs) set aside.  Returns rows."""
    values = values or table(ctx)
    rows = []
    for p in ctx.wp["pairs"]:
        a, b, ng = p["triangle"], p["self_energy"], p["n_g"]
        cr = (-1.0 / (2 * 3 * (4.0 / 3.0))) ** ng if colour else 1.0
        if ref == "beam":
            A = values[a]["charts"]["raw_mu2=1"]["long"]
            Sb = (se or ctx.se)[b]["long"]
            B = {str(k): [Sb[0][k].real, Sb[0][k].imag, Sb[1][k][0], Sb[1][k][1]] for k in ORD_OUT}
        else:
            t = tab(ctx.runs["triangles"][a]["tric_ref_top"]["long_t4"])
            A = {str(k): [t[k].real, t[k].imag, 0.0, 0.0] for k in ORD_OUT}
            s = tab(ctx.runs["self_energies"][b]["se_ref_top"]["long_closed_K24"])
            B = {str(k): [s[k].real, s[k].imag, 0.0, 0.0] for k in ORD_OUT}
        for k in (-2, -1, 0, 1):
            x = A[str(k)]; y = B[str(k)]
            mod = max(abs(complex(x[0], x[1])), abs(cr * complex(y[0], y[1])))
            for i in (0, 1):
                sz = max(abs(x[i]), abs(cr * y[i]))
                if sz <= 1e-12 * mod:
                    continue
                s_ = x[i] + cr * y[i]
                tol = max(tol_rel * sz, x[2 + i] + abs(cr) * y[2 + i])
                rows.append(dict(pair="%s+%s" % (a, b), n_g=ng, order=k, part="Re" if i == 0 else "Im",
                                 rel=abs(s_) / sz, ok=abs(s_) <= tol))
    return rows


def check_c5(ctx, out):
    rows = ward(ctx)
    ng1 = [r for r in rows if r["n_g"] == 1]
    out["C5_ward_pairs"] = dict(passed=all(r["ok"] for r in rows) and len(rows) == 88 and len(ng1) == 46,
                                compared=len(rows), compared_n_g_1=len(ng1),
                                worst_rel=e3(max(r["rel"] for r in rows)),
                                threshold="|X^L + (-1/8)^n_g SE^L| <= max(1e-11 x piece, combined delta); 88 values, "
                                          "46 of them in n_g = 1 pairs")
    rt = ward(ctx, ref="top")
    out["C5_ward_pairs_top_ref"] = dict(passed=all(r["ok"] for r in rt) and len(rt) > 0, compared=len(rt),
                                        worst_rel=e3(max(r["rel"] for r in rt)),
                                        threshold="same relation with the top-momentum reference, <= 1e-11 x piece "
                                                  "(central values only)")


def check_c3(ctx, out):
    worst = {"-1": 0.0, "0": 0.0}; n = 0
    for g, ent in ctx.ip["graphs"].items():
        V = {k: C(v) for k, v in ent["collier"].items()}
        for grid in ("int_t3", "int_t4"):
            P = {k: C(v) for k, v in ctx.runs["triangles"][g]["int"][grid].items()}
            for k in ("-1", "0"):
                den = abs(V["0"]) if (k == "-1" and abs(V["-1"]) < 1e-12 * abs(V["0"])) else abs(V[k])
                worst[k] = max(worst[k], abs(P[k] - V[k]) / den); n += 1
    out["C3_integer_power"] = dict(passed=worst["0"] <= 1e-7 and worst["-1"] <= 1e-9, compared=n,
                                   worst_rel_eps0=e3(worst["0"]), worst_rel_eps_minus1=e3(worst["-1"]),
                                   threshold="eps^0 <= 1e-7, eps^-1 <= 1e-9 (relative to |V_0| where COLLIER's pole is "
                                             "zero, the four-gluon triangles)")


def check_c6(ctx, out):
    """the producer's definition: central total (raw, mu^2 = 1) of every graph, max(|c_-4|, |c_-3|) relative to
    |c_-2|, or to |c_-1| where c_-2 itself vanishes (|c_-2| <= 1e-12 |c_-1|: the four-gluon triangles)"""
    rels = {}
    for g, r in ctx.runs["triangles"].items():
        m, l = tab(r["tri"]["metric_t4"]), tab(r["tri"]["long_t4"])
        rels[g] = {k: m[k] + l[k] for k in ORD_RAW}
    for n, s in ctx.se.items():
        rels[n] = s["total"][0]
    worst, at = 0.0, None
    for g, c in rels.items():
        ref = abs(c[-2]) if abs(c[-2]) > 1e-12 * abs(c[-1]) else abs(c[-1])
        x = max(abs(c[-4]), abs(c[-3])) / ref
        if x > worst:
            worst, at = x, g
    out["C6_laurent_zeros"] = dict(passed=worst <= 1e-9, compared=len(rels), worst_rel=e3(worst), worst_at=at,
                                   threshold="|c_-4|, |c_-3| <= 1e-9 |c_-2| of the central total (raw, mu^2 = 1), or "
                                             "1e-9 |c_-1| where c_-2 vanishes (four-gluon triangles); 26 triangles and "
                                             "the 14 calibration self energies (the producer's definition)")


def check_c7(ctx, out):
    mx, n = -1.0, 0
    for g, r in ctx.runs["triangles"].items():
        for run, v in r["C7_max_ImF_over_absF"].items():
            mx = max(mx, v); n += 1
    out["C7_causal_side"] = dict(passed=mx <= 1e-12, compared=n, max_ImF_over_absF=e3(mx),
                                 threshold="literal criterion Im F <= 0 at every point (max Im F/|F| <= 1e-12) for every "
                                           "integ_x0 run entering a released number; the producer's amended wording "
                                           "(Im Q <= 0 at y = 0, nothing swept) is superseded and not used")


def check_c8(ctx, out):
    rels = {}
    for g, row in table(ctx).items():
        b = row["charts"]["raw_mu2=1"]["total"]["0"]; t = row["charts"]["raw_mu2=1"]["total_ref_top"]["0"]
        rels[g] = abs(complex(t[0], t[1]) - complex(b[0], b[1])) / abs(complex(b[0], b[1]))
    out["C8_reference_shift"] = dict(passed=min(rels.values()) > 1e-6, compared=len(rels),
                                     min_rel=e3(min(rels.values())), max_rel=e3(max(rels.values())),
                                     threshold="every graph moves by more than 1e-6 (reported, demonstrates reference "
                                               "dependence)")


def review_rows(ctx, values=None, use_top_for_total=False):
    values = values or table(ctx)
    CH = {c: chart_l(c) if not c.startswith("exp") else chart_l(c) for c in CHARTS}
    CH["exp_mu2=1"] = 2 * GAMMA_E
    CH["exp_mu=mt"] = 2 * math.log(MT * MT) + 2 * GAMMA_E
    ORD = ["-3", "-2", "-1", "0", "1"]

    def tr(c, d, L):
        a = [L ** k / math.factorial(k) for k in range(6)]
        return ([sum(a[k] * c[n - k] for k in range(n + 1)) for n in range(5)],
                [sum(abs(a[k]) * d[n - k] for k in range(n + 1)) for n in range(5)])
    rows = []
    for g, ent in ctx.pred["graphs"].items():
        hv = values[g]["charts"]
        for comp in ("metric", "long", "total"):
            c0 = [complex(*x) for x in ent[comp]["coeffs"]]; d0 = ent[comp]["delta"]
            for ch, L in CH.items():
                c, d = tr(c0, d0, L)
                tot = hv[ch]["total"]; lo = hv[ch]["long"]; me = hv[ch]["metric"]
                for i, o in enumerate(ORD):
                    if comp == "total":
                        if use_top_for_total:
                            tt = hv[ch]["total_ref_top"][o]; t = complex(tt[0], tt[1]); dt = (tot[o][2], tot[o][3])
                        else:
                            t = complex(tot[o][0], tot[o][1]); dt = (tot[o][2], tot[o][3])
                    elif comp == "long":
                        t = complex(lo[o][0], lo[o][1]); dt = (lo[o][2], lo[o][3])
                    else:
                        t = complex(me[o][0], me[o][1]); dt = (me[o][2], me[o][3])
                    mod = max(abs(c[i]), abs(t))
                    c2 = max(abs(c[1]), abs(complex(tot["-2"][0], tot["-2"][1])), 1e-300)
                    for k, (a, b) in enumerate(((c[i].real, t.real), (c[i].imag, t.imag))):
                        diff = abs(a - b)
                        rel = 1e-6 if o == "1" else 1e-7
                        zero = mod < 1e-12 * c2 or o == "-3"
                        scale = 1e-12 * c2 if zero else mod
                        tol = max(rel * scale, 3 * (d[i] + dt[k]))
                        v = "AGREE" if diff <= tol else ("FAIL" if diff > 1e-4 * scale else "UNRESOLVED")
                        rows.append(dict(graph=g, comp=comp, chart=ch, order=int(o), verdict=v,
                                         rel=diff / scale if not zero else None))
    return rows


def check_review(ctx, out):
    ok_hash = sha(FIX / "review-predictions-frozen.json") == ctx.pins["review_predictions_frozen_sha256"]
    rows = review_rows(ctx)
    cnt = {v: sum(1 for r in rows if r["verdict"] == v) for v in ("AGREE", "UNRESOLVED", "FAIL")}
    by = {}
    for r in rows:
        # eps^-1..eps^1 (eps^-2 of the four-gluon graphs is an analytic zero at the noise level of both sides)
        if r["rel"] is None or r["chart"] != "raw_mu2=1" or r["order"] < -1:
            continue
        k = "%s eps^%d" % (r["comp"], r["order"])
        by[k] = max(by.get(k, 0.0), r["rel"])
    out["review_agreement"] = dict(passed=ok_hash and cnt["AGREE"] == 960 and len(rows) == 960, compared=len(rows),
                                   verdicts=cnt, frozen_predictions_hash_equal=ok_hash,
                                   worst_rel_raw_mu2_1={k: e3(by[k]) for k in sorted(by)},
                                   threshold="the review's pre-registered rule: AGREE if |diff| <= max(1e-7 |c| "
                                             "(1e-6 at eps^1), 3 (delta_review + delta_producer)); analytic zeros on "
                                             "1e-12 |c_-2|")


def check_f4(ctx, out):
    m2 = MT * MT
    old, new, same_d12, rows = set(), set(), True, {}
    for g, e in ctx.geom["graphs"].items():
        r1, r2 = e["rvecs"]
        d = [a - b for a, b in zip(r1, r2)]
        d12 = d[0] * d[0] - d[1] * d[1] - d[2] * d[2] - d[3] * d[3]
        fires_old = abs(d12 - m2) < 1e-12 * m2
        c1, c2 = e["rcoefs"]
        dc = [int(a) - int(b) for a, b in zip(c1, c2)]
        nz = [i for i, c in enumerate(dc) if c]
        fires_new = len(nz) == 1 and nz[0] in (4, 5) and abs(dc[nz[0]]) == 1
        if fires_old:
            old.add(g)
        if fires_new:
            new.add(g)
        prod = ctx.runs["triangles"][g]["d12_replacement_in_producer_runs"]
        used = prod["d12"] if prod else None
        if fires_new and used != float(MT) ** 2:
            same_d12 = False
        if bool(prod) != fires_new:
            same_d12 = False
        rows[g] = dict(d12_minus_mt2_rel=e3(abs(d12 - m2) / m2), tolerance_rule=fires_old, identity_rule=fires_new,
                       identity=("p3 (top)" if nz == [4] else "p4 (antitop)") if fires_new else None)
    ok = old == new == {"D0846", "D0848"} and same_d12 and ctx.geom["Q_coefficients_identical_old_vs_new_rule"]
    out["F4_d12_identity"] = dict(passed=ok, compared=len(rows), fires_tolerance_rule=sorted(old),
                                  fires_identity_rule=sorted(new),
                                  d12_used_in_released_runs_equals_identity_value=same_d12,
                                  rows={g: rows[g] for g in sorted(new)},
                                  threshold="identity fires on exactly D0846 and D0848; same set and the same d12 as the "
                                            "old rule, so Q(t) and every released number are unchanged")


def check_f5(ctx, out):
    c = ctx.ictl
    r = c["runs"]
    ok = (r["D1073"]["x0"]["rel_vs_collier"]["0"] <= 1e-15 and r["D1073"]["x0"]["rel_vs_collier"]["-1"] <= 1e-9
          and r["D1073"]["fixed_rotation"]["rel_vs_collier"]["0"] > 1e-7
          and c["review_record_pointwise_rotation"]["D1073"]["rel_vs_collier"]["0"] > 1e-7
          and r["D0433"]["fixed_rotation"]["rel_vs_collier"]["0"] <= 1e-13
          and r["D0433"]["x0"]["rel_vs_collier"]["0"] <= 1e-13
          and all(v["x0_equals_released_run_rel"] <= 1e-14 for v in r.values()))
    out["F5_integrator_control"] = dict(
        passed=ok, compared=6,
        D1073={"integ_x0": e3(r["D1073"]["x0"]["rel_vs_collier"]["0"]),
               "fixed_rotation": e3(r["D1073"]["fixed_rotation"]["rel_vs_collier"]["0"]),
               "pointwise_rotation_review_record": e3(c["review_record_pointwise_rotation"]["D1073"]["rel_vs_collier"]["0"])},
        D0433={"integ_x0": e3(r["D0433"]["x0"]["rel_vs_collier"]["0"]),
               "fixed_rotation": e3(r["D0433"]["fixed_rotation"]["rel_vs_collier"]["0"]),
               "pointwise_rotation_review_record": e3(c["review_record_pointwise_rotation"]["D0433"]["rel_vs_collier"]["0"])},
        threshold="integer-power control vs COLLIER at eps^0: integ_x0 <= 1e-15 on D1073; fixed rotation and the "
                  "pointwise-rotation variant fail (> 1e-7, the C3 threshold); D0433 fixed rotation <= 1e-13 (F1)")


# ============================================================================================= negative controls
def controls(ctx):
    out = {}
    rows = ward(ctx, colour=False)
    f1 = [r for r in rows if r["n_g"] == 1 and not r["ok"]]
    f0 = [r for r in rows if r["n_g"] == 0 and not r["ok"]]
    out["drop_ward_colour_factor"] = dict(
        check_that_must_fail="C5_ward_pairs", failing_n_g_1=len(f1), failing_n_g_0=len(f0),
        failed_for_stated_reason=len(f1) == 46 and not f0,
        reason="without (-1/8)^n_g every one of the 46 values of the n_g = 1 pairs fails (X^L/SE^L = 1/8, not -1); "
               "no n_g = 0 value is affected")
    rr = review_rows(ctx, use_top_for_total=True)
    bad = [r for r in rr if r["comp"] == "total" and r["verdict"] != "AGREE"]
    out["swap_polarisation_reference"] = dict(
        check_that_must_fail="review_agreement", non_agree_total_values=len(bad),
        failing_graphs=sorted({r["graph"] for r in bad}),
        failed_for_stated_reason=len({r["graph"] for r in bad}) == 8,
        reason="the released totals in the top-momentum reference disagree with the review's opposite-beam values for "
               "every one of the 8 sampled graphs: the per-graph values depend on the reference")
    anti = se_long_anticausal(ctx.runs)
    rows = ward(ctx, se=anti)
    bad = [r for r in rows if not r["ok"]]
    out["flip_i0"] = dict(
        check_that_must_fail="C5_ward_pairs", failing_values=len(bad), failing_parts=sorted({r["part"] for r in bad}),
        failing_pairs=sorted({r["pair"] for r in bad}),
        failed_for_stated_reason=bool(bad) and all(r["part"] == "Im" for r in bad),
        reason="the self energies' longitudinal closed form on the anti-causal sheet (i0 -> -i0) conjugates the loop "
               "function: the Im parts of the pairs whose self energy is above threshold no longer cancel; Re parts "
               "cannot see the sheet (the public calibration is 2Re only, so C1 cannot fail on it)")
    vals = json.loads(json.dumps(table(ctx)))
    x = vals["D0443"]["charts"]["raw_mu2=1"]["long"]["0"]
    x[0] = x[0] * (1 + 1e-9)
    rows = ward(ctx, values=vals)
    bad = [r for r in rows if not r["ok"]]
    out["perturb_one_value_1e-9"] = dict(
        check_that_must_fail="C5_ward_pairs", mutation="D0443 longitudinal, raw mu^2 = 1, eps^0, Re x (1 + 1e-9)",
        failing_values=[(r["pair"], r["order"], r["part"], e3(r["rel"])) for r in bad],
        failed_for_stated_reason=len(bad) == 1 and bad[0]["pair"] == "D0443+D0444",
        reason="the Ward relation holds to ~1e-13; a 1e-9 change of one released value breaks exactly that value")
    return out


# ============================================================================================= main
def run():
    ctx = Ctx()
    out = {}
    for f in (check_pins, check_census, check_assembly, check_c1, check_c3, check_c5, check_c6, check_c7, check_c8,
              check_review, check_f4, check_f5):
        f(ctx, out)
    ctl = controls(ctx)
    res = dict(schema="gg-light-bubble-three-point26/results/1", checks=out, negative_controls=ctl,
               summary=dict(checks=len(out), checks_passed=sum(1 for v in out.values() if v["passed"]),
                            values_compared=sum(v["compared"] for v in out.values()),
                            controls=len(ctl), controls_failed_for_stated_reason=sum(
                                1 for v in ctl.values() if v["failed_for_stated_reason"])))
    return res


def main():
    res = run()
    for k, v in res["checks"].items():
        print("%-28s %s  %s" % (k, "PASS" if v["passed"] else "FAIL",
                                json.dumps({a: b for a, b in v.items() if a not in ("passed", "threshold", "rows")})[:150]))
    for k, v in res["negative_controls"].items():
        print("control %-32s %s" % (k, "fails as required" if v["failed_for_stated_reason"] else "DID NOT FAIL AS REQUIRED"))
    s = res["summary"]
    print("checks %d/%d passed, %d values compared; controls %d/%d failed for the stated reason"
          % (s["checks_passed"], s["checks"], s["values_compared"], s["controls_failed_for_stated_reason"], s["controls"]))
    text = json.dumps(res, indent=1) + "\n"
    ok = s["checks_passed"] == s["checks"] and s["controls_failed_for_stated_reason"] == s["controls"]
    if "--write" in sys.argv:
        (HERE / "results.json").write_text(text)
        print("wrote results.json")
    else:
        same = (HERE / "results.json").exists() and (HERE / "results.json").read_text() == text
        print("results.json regenerated identically" if same else "results.json DIFFERS from this run")
        ok = ok and same
    print("VERIFY: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
