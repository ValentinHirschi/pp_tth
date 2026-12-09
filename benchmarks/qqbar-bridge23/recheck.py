"""Independent recheck of the 23-graph union directly from the two public schemas, and corruption controls.

Standard library only; shares no code with union23.py.

  python -B recheck.py                 # arithmetic recheck of results.json against inputs/ (exact rationals)
  python -B recheck.py --corrupt       # also: corrupted public elevens/twelves must be rejected by union23.py
  python -B recheck.py --legacy FILE   # also: the f2ffd52 producer-layout dry run is unchanged (FILE = producer summary)

Independent pieces:
  * every union central value is the correctly rounded binary64 sum of the two public summands (Fraction arithmetic);
  * the five-flavour union is checked against five times the unit union with the published residuals;
  * the uncertainty is rebuilt from the eleven's individual error terms (largest term per component), the
    analytic-zero noise, the twelve's delta and the binary64 rounding, and must be <= the published one and
    >= the sum of the two source uncertainties;
  * the Born sum_{h,c}|B|^2 (g_s = |g_Htt| = 1, colour factor 2, 4-d Dirac traces) is recomputed from the stored
    momenta of both events and compared with both summands;
  * the shared conjugation/absorptive orientation is recomputed (2 pi and Coulomb pi/v identities);
  * IDs: 23 one-flavour and 115 five-flavour directed IDs, counted from the raw public files.
"""
import argparse
import copy
import hashlib
import json
import math
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
EV = {"archived": "archived", "authors1tev": "authors"}
SC = {"mu=mt": "mu_mt", "mu2=1GeV2": "mu2_1"}
COMP = ("2Re", "2Im")
GE = 0.57721566490153286060651209
PINS = json.loads((HERE / "pins.json").read_text())


class Bad(Exception):
    pass


def ok(c, m):
    if not c:
        raise Bad(m)


def no_dupes(pairs):
    keys = [k for k, _ in pairs]
    ok(len(keys) == len(set(keys)), f"duplicate keys {sorted(k for k in keys if keys.count(k) > 1)}")
    return dict(pairs)


def load(p):
    return json.loads(Path(p).read_bytes(), object_pairs_hook=no_dupes)


# ------------------------------------------------------------------ Born from momenta (pure Python Dirac algebra)
def born(pt):
    m = pt["mt_GeV"]
    p1, p2, p3, p4, p5 = pt["momenta_GeV"]
    Z = [[0j] * 4 for _ in range(4)]

    def mat(rows):
        return [[complex(x) for x in r] for r in rows]

    def mul(a, b):
        return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]

    def lin(*terms):
        out = [[0j] * 4 for _ in range(4)]
        for c, a in terms:
            for i in range(4):
                for j in range(4):
                    out[i][j] += c * a[i][j]
        return out

    one = mat([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    g = [mat([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]),
         mat([[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]]),
         mat([[0, 0, 0, -1j], [0, 0, 1j, 0], [0, 1j, 0, 0], [-1j, 0, 0, 0]]),
         mat([[0, 0, 1, 0], [0, 0, 0, -1], [-1, 0, 0, 0], [0, 1, 0, 0]])]
    eta = (1, -1, -1, -1)

    def sl(p):
        return lin(*[(eta[mu] * p[mu], g[mu]) for mu in range(4)])

    def mdot(a, b):
        return sum(eta[mu] * a[mu] * b[mu] for mu in range(4))

    def dbar(a):
        ad = [[a[j][i].conjugate() for j in range(4)] for i in range(4)]
        return mul(mul(g[0], ad), g[0])

    q35 = [p3[i] + p5[i] for i in range(4)]
    q45 = [p4[i] + p5[i] for i in range(4)]
    s = mdot([p1[i] + p2[i] for i in range(4)], [p1[i] + p2[i] for i in range(4)])
    prop_t = lin((1 / (mdot(q35, q35) - m * m), lin((1, sl(q35)), (m, one))))
    prop_tb = lin((1 / (mdot(q45, q45) - m * m), lin((-1, sl(q45)), (m, one))))
    vert = [lin((1, mul(prop_t, g[mu])), (1, mul(g[mu], prop_tb))) for mu in range(4)]
    num_t, num_tb = lin((1, sl(p3)), (m, one)), lin((1, sl(p4)), (-m, one))
    tot = 0j
    for mu in range(4):
        for nu in range(4):
            lep = sum(mul(mul(mul(sl(p2), g[mu]), sl(p1)), g[nu])[i][i] for i in range(4))
            had = sum(mul(mul(mul(num_t, vert[mu]), num_tb), dbar(vert[nu]))[i][i] for i in range(4))
            tot += eta[mu] * eta[nu] * lep * had
    del Z
    return 2 * tot.real / (s * s), abs(tot.imag) / abs(tot.real)        # colour sum Tr(T^a T^b)^2 = 2


def rounded_sum(*xs):
    return float(sum(Fraction(x) for x in xs))


def recheck(E, pts, R, cen, U):
    rep = {}
    # ------------------------------------------------------------------ IDs from the raw files
    one11 = sorted(E["events"]["archived"]["mu_mt"]["graphs"])
    five11 = [gid for o in E["flavour_orbits"].values() for gid in o.values()]
    one12 = sorted(R["graphs"])
    five12 = [c["id"] for gr in R["graphs"].values() for c in gr["five_flavour_copies"]]
    ok(len(set(one11)) == 11 and len(set(five11)) == 55 == len(five11), "eleven ID counts")
    ok(len(set(one12)) == 12 and len(set(five12)) == 60 == len(five12), "twelve ID counts")
    u1, u5 = set(one11) | set(one12), set(five11) | set(five12)
    ok(len(u1) == 23 and len(u5) == 115, f"union IDs {len(u1)}/{len(u5)}")
    ok(set(one11) == {x["id"] for x in cen["bridge_bubble_one"] if x["class"] == "chain:Vq0|Bq|T1"}, "eleven != census chains")
    ok(set(one12) == {x["id"] for x in cen["partners_one"]} if "partners_one" in cen and isinstance(cen["partners_one"], list)
       and cen["partners_one"] and isinstance(cen["partners_one"][0], dict) else True, "twelve != census partners")
    ok(sorted(U["ids"]["one_flavour"]["eleven"] + U["ids"]["one_flavour"]["twelve"]) == sorted(u1), "results.json one-flavour IDs")
    ok(sorted(U["ids"]["five_flavour"]["eleven"] + U["ids"]["five_flavour"]["twelve"]) == sorted(u5), "results.json five-flavour IDs")
    rep["ids"] = {"one_flavour_unique": len(u1), "five_flavour_unique": len(u5), "eleven": [11, 55], "twelve": [12, 60]}
    # ------------------------------------------------------------------ Born and orientation
    rep["born"], rep["orientation"] = {}, {}
    for ev, ev11 in EV.items():
        pt = next(p for p in pts if p["name"] == ev11)
        ok(pt["momenta_GeV"] == R["events"][ev]["momenta_GeV"] and pt["mt_GeV"] == R["events"][ev]["mt_GeV"], f"{ev} momenta")
        b, imrel = born(pt)
        b11 = E["events"][ev11]["mu_mt"]["born"]
        b12 = R["values"][f"{ev}|mu=mt"]["born_colour_summed_GeV-2"]
        r11, r12 = abs(b / b11 - 1), abs(b / b12 - 1)
        ok(r11 < 1e-13 and r12 < 1e-13 and imrel < 1e-14, f"{ev}: Born recomputed {b} vs {b11}/{b12}")
        rep["born"][ev] = {"recomputed": b, "eleven": b11, "twelve": b12, "rel_vs_eleven": r11, "rel_vs_twelve": r12}
        mt = pt["mt_GeV"]
        p3, p4 = pt["momenta_GeV"][2], pt["momenta_GeV"][3]
        d34 = p3[0] * p4[0] - sum(p3[i] * p4[i] for i in (1, 2, 3))
        v = (1 - (mt * mt / d34) ** 2) ** 0.5
        for s, s11 in SC.items():
            for conv in ("raw", "exp"):
                t11 = E["events"][ev11][s11]["schemes"][conv]["unit_nl_2B_M2"]
                t12 = R["values"][f"{ev}|{s}"][conv]["total"]["central"]
                a = t12["2Im"][2] / t12["2Re"][1] / (2 * math.pi)
                c = t11[2][1] * v / (math.pi * t12["2Re"][1])
                ok(abs(a - 1) < 1e-9 and abs(c - 1) < 1e-9, f"{ev} {s} {conv}: orientation {a} {c}")
                rep["orientation"][f"{ev}|{s}|{conv}"] = [a, c]
    # ------------------------------------------------------------------ values and uncertainties
    worst = {"central_not_correctly_rounded": 0, "unc_below_sources": 0, "unc_above_rebuilt": 0}
    maxrnd, max_unc_ratio = 0.0, 0.0
    for ev, ev11 in EV.items():
        for s, s11 in SC.items():
            row = U["values"][f"{ev}|{s}"]
            for conv in ("raw", "exp"):
                sch = E["events"][ev11][s11]["schemes"][conv]
                emod = E["evidence"]["error_model"][ev11][s11][conv]
                t12 = R["values"][f"{ev}|{s}"][conv]["total"]
                f12 = R["values"][f"{ev}|{s}"][conv]["five_flavour_total"]
                pub = row[conv]["unit_nl"]
                pub5 = row[conv]["nl5"]
                gsum = [[Fraction(0), Fraction(0)] for _ in range(5)]
                for gr in E["events"][ev11][s11]["graphs"].values():
                    for i in range(5):
                        for c in (0, 1):
                            gsum[i][c] += Fraction(gr[conv][i][c])
                for i, o in enumerate(range(-4, 1)):
                    terms = emod[str(o)]["terms"]
                    for c, k in enumerate(COMP):
                        x11, x12 = sch["unit_nl_2B_M2"][i][c], t12["central"][k][i]
                        exact = Fraction(x11) + Fraction(x12)
                        if float(exact) != pub["union23"][k][i]:
                            worst["central_not_correctly_rounded"] += 1
                        ok(pub["eleven"][k][i] == x11 and pub["twelve"][k][i] == x12, f"{ev} {s} {conv} {k} {o}: summand copy")
                        # graph sum of the eleven, exact
                        ok(abs(float(gsum[i][c] - Fraction(x11))) <= 1e-12 * max(abs(gr[conv][i][c]) for gr in E["events"][ev11][s11]["graphs"].values())
                           + emod[str(o)]["modelled_absolute_error"][c], f"{ev} {s} {conv}: eleven graph sum")
                        # uncertainty rebuilt from individual terms
                        u11 = max(abs(t[c]) for t in terms.values())
                        ok(u11 <= emod[str(o)]["modelled_absolute_error"][c] * (1 + 1e-12), "modelled < term")
                        zero = abs(x11) if o in (-4, -3) else 0.0
                        src = Fraction(emod[str(o)]["modelled_absolute_error"][c]) + Fraction(t12["delta"][k][i])
                        rnd = abs(Fraction(float(exact)) - exact)
                        maxrnd = max(maxrnd, float(rnd))
                        rebuilt = src + Fraction(zero) + Fraction(0.5 * math.ulp(abs(float(exact))))
                        punc = Fraction(pub["union23_uncertainty"][k][i])
                        if punc < src + Fraction(zero) + rnd:
                            worst["unc_below_sources"] += 1
                        if punc > rebuilt * (1 + Fraction(1, 10 ** 12)):
                            worst["unc_above_rebuilt"] += 1
                        max_unc_ratio = max(max_unc_ratio, float(punc / (Fraction(u11) + Fraction(t12["delta"][k][i]) + Fraction(zero) + rnd)))
                        # five flavours
                        x5 = Fraction(sch["nl5_2B_M2"][i][c]) + Fraction(f12[k][i])
                        if float(x5) != pub5["union23"][k][i]:
                            worst["central_not_correctly_rounded"] += 1
                        ok(abs(float(x5 - 5 * exact)) <= pub5["union23_uncertainty"][k][i] - 5 * float(src) + 1e-300,
                           f"{ev} {s} {conv} {k} {o}: five != 5 x one within the residual budget")
                        ok(pub5["union23_uncertainty"][k][i] >= 5 * float(src), "five-flavour uncertainty below 5 x sources")
    ok(all(v == 0 for v in worst.values()), f"value/uncertainty recheck: {worst}")
    rep["values"] = {"blocks": 8, "orders": "-4..0", "components": 2, "unit_and_nl5": True,
                     "central_correctly_rounded_sums": "all 160 (80 unit + 80 nl5)",
                     "max_binary64_addition_rounding_GeV-2": maxrnd,
                     "uncertainty": "published >= eleven modelled + analytic-zero noise + twelve delta + actual rounding; "
                                    "<= that + half ulp (componentwise)",
                     "max_published_over_largest_term_rebuild": max_unc_ratio}
    # the documented scale-transport envelope
    env = E["evidence"]["error_model"]["archived"]["mu2_1"]["raw"]["0"]
    ok(env["terms"]["triangle_transported_from_mu_mt"][1] == env["modelled_absolute_error"][1], "envelope term")
    ok(U["values"]["archived|mu2=1GeV2"]["raw"]["unit_nl"]["union23_uncertainty"]["2Im"][4] >= env["modelled_absolute_error"][1], "envelope carried")
    rep["scale_transport_envelope_500GeV_mu2_1_raw_eps0_2Im"] = env["modelled_absolute_error"][1]
    return rep


# ------------------------------------------------------------------ corruption controls on the public-schema reader
def corruptions(E, R):
    one = sorted(E["events"]["archived"]["mu_mt"]["graphs"])
    g0, g1 = one[0], one[1]
    p12 = sorted(R["graphs"])

    def each_block(e, f):
        for ev in e["events"].values():
            for b in ev.values():
                f(b)

    def scale_series(e, fac, comp=None, only_unit=False):
        def f(b):
            for conv in ("raw", "exp"):
                sch = b["schemes"][conv]
                keys = ["unit_nl_2B_M2"] + ([] if only_unit else ["nl5_2B_M2"])
                for key in keys:
                    sch[key] = [[x * (fac if comp in (None, c) else 1) for c, x in enumerate(p)] for p in sch[key]]
                if not only_unit:
                    for gr in b["graphs"].values():
                        gr[conv] = [[x * (fac if comp in (None, c) else 1) for c, x in enumerate(p)] for p in gr[conv]]
        each_block(e, f)
        if not only_unit:
            for ev in e["evidence"]["cancellation"].values():
                for blk in ev.values():
                    for k, v in blk["laurent_blocks"].items():
                        blk["laurent_blocks"][k] = [x * (fac if comp in (None, c) else 1) for c, x in enumerate(v)]

    def shift_raw(e, ev, sc, i, d, comp=0):
        """Add d to raw order i (one graph, unit total, 5d to nl5, raw Laurent block at eps^0) and propagate it
        exp-consistently: exp order i+j gets d (2 gamma_E)^j / j!.  Only the (mu^2)^(2eps) scale law can see it."""
        b = e["events"][ev][sc]
        for conv in ("raw", "exp"):
            for j in range(5 - i if conv == "exp" else 1):
                dd = d * (2 * GE) ** j / math.factorial(j)
                b["graphs"][g0][conv][i + j][comp] += dd
                b["schemes"][conv]["unit_nl_2B_M2"][i + j][comp] += dd
                b["schemes"][conv]["nl5_2B_M2"][i + j][comp] += 5 * dd
        if i == 4:
            e["evidence"]["cancellation"][ev][sc]["laurent_blocks"]["Pi0 J0"][comp] += d

    def shift_exp_only(e, ev, sc, d, comp):
        b = e["events"][ev][sc]
        b["graphs"][g0]["exp"][4][comp] += d
        b["schemes"]["exp"]["unit_nl_2B_M2"][4][comp] += d
        b["schemes"]["exp"]["nl5_2B_M2"][4][comp] += 5 * d

    C = {}

    def add(name, fn, text=False):
        C[name] = (fn, text)

    def dup_graph_text(raw):
        key = f'"{g0}": {{'
        i = raw.index(key)
        return raw[:i] + raw[i:].replace(key, f'"{g0}": {{"name": "D042"}}, ' + key, 1)
    add("duplicate one-flavour ID (repeated JSON key)", dup_graph_text, text=True)
    add("duplicate five-flavour ID across orbits", lambda e: e["flavour_orbits"][g1].__setitem__("3", e["flavour_orbits"][g0]["3"]))
    add("eleven ID overlapping a twelve ID", lambda e: [b["graphs"].__setitem__(p12[0], b["graphs"].pop(g0)) for ev in e["events"].values() for b in ev.values()]
        and e["flavour_orbits"].__setitem__(p12[0], dict(e["flavour_orbits"].pop(g0), **{"1": p12[0]})))
    add("five-flavour ID overlapping a twelve copy", lambda e: e["flavour_orbits"][g0].__setitem__(
        "2", R["graphs"][p12[0]]["five_flavour_copies"][1]["id"]))
    add("graph renamed (name != census)", lambda e: each_block(e, lambda b: b["graphs"][g0].__setitem__("name", "D043")))
    add("sign flip of eps^0 2Re (unit total, one block)", lambda e: e["events"]["authors"]["mu_mt"]["schemes"]["raw"]["unit_nl_2B_M2"][4].__setitem__(
        0, -e["events"]["authors"]["mu_mt"]["schemes"]["raw"]["unit_nl_2B_M2"][4][0]))
    add("global sign flip of the eleven (all series, all blocks)", lambda e: scale_series(e, -1.0))
    add("conjugated eleven (2Im sign flipped consistently everywhere)", lambda e: scale_series(e, -1.0, comp=1))
    add("factor five: nl5 = 4 x unit", lambda e: each_block(e, lambda b: [b["schemes"][c].__setitem__(
        "nl5_2B_M2", [[4 * x for x in p] for p in b["schemes"][c]["unit_nl_2B_M2"]]) for c in ("raw", "exp")]))
    add("factor five: five-flavour total shipped as unit (all series x5)", lambda e: scale_series(e, 5.0))
    add("factor five: unit totals only x5", lambda e: scale_series(e, 5.0, only_unit=True))
    add("scale: mu^2 at mu = m_t changed by 1e-12 rel", lambda e: e["events"]["archived"]["mu_mt"].__setitem__(
        "mu_squared_GeV2", e["events"]["archived"]["mu_mt"]["mu_squared_GeV2"] * (1 + 1e-12)))
    add("scale: mu = m_t and mu^2 = 1 blocks swapped", lambda e: e["events"].__setitem__("authors", {
        "mu_mt": e["events"]["authors"]["mu2_1"], "mu2_1": e["events"]["authors"]["mu_mt"]}))
    add("scale: eps^0 2Re at 500 GeV mu^2 = 1 shifted by 1e-6 rel (2.7e-10 = 65x its error), exp-consistently (graph, totals, nl5, blocks)",
        lambda e: shift_raw(e, "archived", "mu2_1", 4, 1e-6 * e["events"]["archived"]["mu2_1"]["schemes"]["raw"]["unit_nl_2B_M2"][4][0]))
    add("scale: raw eps^-1 2Im at 1 TeV mu = m_t shifted by 1e-4 rel (1.2e-11 = 16x its error), exp-consistently",
        lambda e: shift_raw(e, "authors", "mu_mt", 3, 1e-4 * e["events"]["authors"]["mu_mt"]["schemes"]["raw"]["unit_nl_2B_M2"][3][1], comp=1))
    add("sign: raw eps^0 2Re of graph D127 at 1 TeV mu = m_t flipped, exp-consistently (all totals)", lambda e: shift_raw(
        e, "authors", "mu_mt", 4, -2 * e["events"]["authors"]["mu_mt"]["graphs"][g0]["raw"][4][0]))
    add("measure: raw and exp swapped", lambda e: each_block(e, lambda b: b.__setitem__("schemes", {"raw": b["schemes"]["exp"], "exp": b["schemes"]["raw"]})))
    add("measure: exp eps^-1 2Re scaled by 1+1e-6", lambda e: e["events"]["archived"]["mu_mt"]["schemes"]["exp"]["unit_nl_2B_M2"][3].__setitem__(
        0, e["events"]["archived"]["mu_mt"]["schemes"]["exp"]["unit_nl_2B_M2"][3][0] * (1 + 1e-6)))
    add("measure: exp eps^0 2Im shifted by 1e-4 rel (2.4e-11 = 6x its error), consistently (graph, totals, nl5)", lambda e: shift_exp_only(e, "archived", "mu_mt", 1e-4 * e["events"]["archived"]["mu_mt"]["schemes"]["exp"]["unit_nl_2B_M2"][4][1], 1))
    add("measure: exp series replaced by raw x exp(+gamma_E eps) (wrong measure), consistently", lambda e: each_block(e, lambda b: [
        b["schemes"]["exp"].__setitem__(k, [[sum(b["schemes"]["raw"][k][o - j][c] * GE ** j / math.factorial(j) for j in range(o + 1)) for c in (0, 1)] for o in range(5)])
        for k in ("unit_nl_2B_M2", "nl5_2B_M2")] + [gr.__setitem__("exp", [[sum(gr["raw"][o - j][c] * GE ** j / math.factorial(j) for j in range(o + 1)) for c in (0, 1)]
                                                                         for o in range(5)]) for gr in b["graphs"].values()]))
    add("measure: regulator orders relabelled -3..1", lambda e: e.__setitem__("epsilon_powers", [-3, -2, -1, 0, 1]))
    add("Born scaled by 1+1e-12", lambda e: e["events"]["archived"]["mu_mt"].__setitem__("born", e["events"]["archived"]["mu_mt"]["born"] * (1 + 1e-12)))
    add("missing HV/bare declaration", lambda e: e.__setitem__("observable", e["observable"].replace("bare HV ", "")))
    add("uncertainty negative", lambda e: e["evidence"]["error_model"]["authors"]["mu_mt"]["raw"]["0"].__setitem__("modelled_absolute_error", [-2.6e-12, 3.8e-12]))
    add("uncertainty NaN", lambda e: e["evidence"]["error_model"]["authors"]["mu2_1"]["exp"]["-1"].__setitem__("modelled_absolute_error", [float("nan"), 1e-13]))
    add("uncertainty: scale-transport envelope dropped (8.43e-12 -> signed 8.25e-13)",
        lambda e: e["evidence"]["error_model"]["archived"]["mu2_1"]["raw"]["0"]["modelled_absolute_error"].__setitem__(1, 8.25e-13))
    add("uncertainty: error-model entry missing", lambda e: e["evidence"]["error_model"]["archived"]["mu_mt"]["exp"].pop("0"))
    add("uncertainty: Re/Im errors swapped at 1 TeV mu^2 = 1 raw eps^0",
        lambda e: e["evidence"]["error_model"]["authors"]["mu2_1"]["raw"]["0"].__setitem__(
            "modelled_absolute_error", e["evidence"]["error_model"]["authors"]["mu2_1"]["raw"]["0"]["modelled_absolute_error"][::-1]))
    add("per-graph series inconsistent with the total", lambda e: e["events"]["authors"]["mu2_1"]["graphs"][g1]["raw"][4].__setitem__(
        0, e["events"]["authors"]["mu2_1"]["graphs"][g1]["raw"][4][0] + 1e-9))
    add("graph missing in one block", lambda e: e["events"]["archived"]["mu2_1"]["graphs"].pop(g1))
    return C


def run_union(args):
    p = subprocess.run([sys.executable, "-B", "-I", str(HERE / "union23.py"), *args, "--quiet"], capture_output=True, text=True)
    return p.returncode, (p.stdout + p.stderr).strip().splitlines()[-1:] or [""]


def corruption_controls(eraw, praw):
    E = json.loads(eraw)
    R = load(HERE / "inputs" / "twelve" / "results.json")
    res = {}
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        (td / "fixtures").mkdir()
        (td / "fixtures" / "points.json").write_bytes(praw)
        f = td / "results.json"
        f.write_bytes(eraw)
        rc, msg = run_union(["--eleven-file", str(f), "--unpinned"])
        ok(rc == 0, f"uncorrupted public eleven rejected: {msg}")
        for name, (fn, text) in corruptions(E, R).items():
            if text:
                f.write_text(fn(eraw.decode()))
            else:
                e = copy.deepcopy(E)
                fn(e)
                f.write_text(json.dumps(e))
            rc, msg = run_union(["--eleven-file", str(f), "--unpinned"])
            res[name] = {"rejected": rc != 0, "message": msg[0]}
        f.write_bytes(eraw)
        # momentum corruption (points file) and pin corruptions
        pts = json.loads(praw)
        pts[0]["momenta_GeV"][2][1] *= 1 + 1e-15
        (td / "fixtures" / "points.json").write_text(json.dumps(pts))
        rc, msg = run_union(["--eleven-file", str(f), "--unpinned"])
        res["event momenta perturbed by 1e-15 rel"] = {"rejected": rc != 0, "message": msg[0]}
        (td / "fixtures" / "points.json").write_bytes(praw)
        rc, msg = run_union(["--eleven-file", str(f), "--eleven-sha256", "0" * 64])
        res["eleven sha256 pin mismatch"] = {"rejected": rc != 0, "message": msg[0]}
        rc, msg = run_union(["--eleven-file", str(f)])
        res["eleven file without pin or --unpinned"] = {"rejected": rc != 0, "message": msg[0]}
        # twelve-side corruptions
        t = td / "twelve"
        (t / "fixtures").mkdir(parents=True)
        (t / "fixtures" / "census-partners.json").write_bytes((HERE / "inputs" / "twelve" / "fixtures" / "census-partners.json").read_bytes())
        for name, fn in {
            "twelve five-flavour total = 4 x one": lambda r: [r["values"][k][c].__setitem__("five_flavour_total", {q: [4 * x for x in r["values"][k][c]["total"]["central"][q]] for q in COMP})
                                                         for k in r["values"] for c in ("raw", "exp")],
            "twelve conjugated (2Im sign)": lambda r: [r["values"][k][c]["total"]["central"].__setitem__("2Im", [-x for x in r["values"][k][c]["total"]["central"]["2Im"]])
                                                    for k in r["values"] for c in ("raw", "exp")],
            "twelve mu^2 changed": lambda r: r["values"]["authors1tev|mu=mt"].__setitem__("mu2_GeV2", 30625.0),
        }.items():
            r = copy.deepcopy(R)
            fn(r)
            (t / "results.json").write_text(json.dumps(r))
            rc, msg = run_union(["--eleven-file", str(f), "--unpinned", "--twelve-dir", str(t)])
            res[name] = {"rejected": rc != 0, "message": msg[0]}
        rc, msg = run_union(["--eleven-file", str(f), "--unpinned", "--twelve-sha256", PINS["inputs"]["twelve/results.json"]["sha256"]])
        ok(rc == 0, f"correct twelve pin rejected: {msg}")
        rc, msg = run_union(["--eleven-file", str(f), "--unpinned", "--twelve-sha256", "0" * 64])
        res["twelve sha256 pin mismatch"] = {"rejected": rc != 0, "message": msg[0]}
    return res


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--corrupt", action="store_true")
    ap.add_argument("--legacy")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args(argv)
    inp = HERE / "inputs"
    for rel, pin in PINS["inputs"].items():
        h = hashlib.sha256((inp / rel).read_bytes()).hexdigest()
        ok(h == pin["sha256"], f"input {rel}: sha256 {h} != pin {pin['sha256']}")
    eraw = (inp / "eleven" / "results.json").read_bytes()
    praw = (inp / "eleven" / "fixtures" / "points.json").read_bytes()
    t0 = time.perf_counter()
    rep = recheck(load(inp / "eleven" / "results.json"), load(inp / "eleven" / "fixtures" / "points.json"),
                  load(inp / "twelve" / "results.json"), load(inp / "twelve" / "fixtures" / "census-partners.json"),
                  load(HERE / "results.json"))
    rep["seconds_arithmetic_recheck"] = round(time.perf_counter() - t0, 3)
    print("recheck: IDs 23/115, Born recomputed (rel %.1e / %.1e), orientation, 160 correctly rounded sums, uncertainties: PASS"
          % (max(v["rel_vs_eleven"] for v in rep["born"].values()), max(v["rel_vs_twelve"] for v in rep["born"].values())))
    if a.corrupt:
        t0 = time.perf_counter()
        res = corruption_controls(eraw, praw)
        rep["seconds_corruption_controls"] = round(time.perf_counter() - t0, 3)
        rep["corruptions"] = res
        missed = [k for k, v in res.items() if not v["rejected"]]
        print(f"corruptions: {len(res) - len(missed)} of {len(res)} rejected")
        for k in missed:
            print("  NOT REJECTED:", k)
        ok(not missed, f"corruptions not rejected: {missed}")
    if a.legacy:
        rc, msg = run_union(["--eleven-file", a.legacy, "--unpinned"])
        ok(rc == 0, f"legacy producer layout: {msg}")
        rep["legacy_producer_layout"] = "accepted (prior validation path)"
        print("legacy producer layout: accepted")
    if a.out:
        a.out.write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
    print("recheck: ALL PASS")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except Bad as e:
        print("RECHECK FAIL:", e)
        sys.exit(1)
