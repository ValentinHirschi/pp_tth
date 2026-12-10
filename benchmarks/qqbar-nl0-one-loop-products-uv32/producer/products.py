"""Two-route values of the factorised q qbar n_l^0 products X x T1 (44 graphs) and X x T_H (12 graphs).

Per graph value (bare, HV, Feynman gauge, raw measure, GeV^-2):  V = 2 sum_{h,c} B^* G = 2 F_X(eps) * M(eps)
  F_X : one-loop scalar factor of the light side (closed forms of chains.py: gluon / ghost bubble at s or K,
        Abelian / non-Abelian incoming vertex), all verified against native siblings in chains.py and the
        masters against oneloopmaster (cmp_olm.py);
  M   : the heavy side, undoubled sum_{h,c} B^* M1 including its native colour factor:
        T1 word w (open top current) or T_H (closed top Higgs triangle, one orientation).
Route A:  M from the public native engine (native_currents.py) or the public double-heavy fixture (closed_higgs_A.py).
Route B:  M from the first-principles eps circle (routeB.py; 8 UV-only words, T_H); for the finite non-Abelian box
          eps^0, eps^1 from the public independent review (deps cube) and eps^2 from the eps circle;
          and for the two soft boxes the public independent values (500 GeV: radial circle, mu^2 = 1, through eps^1;
          1 TeV: qqbar-bridge-soft-box-check independent integrator, mu = m_t, through eps^1).
A graph counts as two-route when route B covers every order of M that enters its eps^0 coefficient.
exp measure = raw x exp(2 gamma_E eps).  Orders reported from the leading pole through eps^0.

fix32 (2026-12-10, review R1): the leading order is taken from the series themselves, lead = lead(F_X) + lead(M),
each the lowest order whose coefficient is not zero to 1e-10 of the largest coefficient of that series at orders <= 1
(route A series; route B must agree).  Stage 1 used lead = LEAD[X] + (-1 if soft word else 0), which treated the 8
UV-divergent words as starting at eps^0 and dropped the true leading pole of 32 graphs (and, through the exp shift,
corrupted every exp-measure order of those graphs).  The expected table (UV words and soft boxes -1, finite box and
T_H 0; Vq1-A -2, other factors -1) is asserted, not used.

  run.sh products.py PUB_ROOT INDIR OUTDIR   (reads INDIR/{census,word-map,native-currents-*,closed-higgs-A}.json, INDIR/rb;
                                              writes OUTDIR/products.json)
"""
import glob
import gzip
import json
import sys
import time
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).parent))
from chains import factors, laurent  # noqa: E402

mp.mp.dps = 30
CF = 4 / 3
EVS = {"archived": "archived", "authors": "authors1tev"}
SCALES = ("mu_mt", "mu2_1")
FACTOR_OF = {"F2eaa8458": ("Bg", "s"), "F8ea4b583": ("Bgh", "s"), "F7195c533": ("Bg", "K2"), "Fc415e3ee": ("Bgh", "K2"),
             "F1835fd68": ("Vq1-NA", "s"), "F0cfcd1d0": ("Vq1-A", "s")}
LEAD = {"Bg": -1, "Bgh": -1, "Vq1-NA": -1, "Vq1-A": -2}
SOFT = {"ta~G~H~atb", "ta~H~G~atb"}


def conv(a, b, o):
    return sum(a[i] * b[o - i] for i in a if (o - i) in b)


def shift(ser, L, lo, hi):
    """multiply a series by exp(eps L)"""
    e = {k: L ** k / mp.factorial(k) for k in range(0, 8)}
    return {o: conv(ser, e, o) for o in range(lo, hi + 1)}


def cser(d):
    return {int(k): mp.mpc(*v) for k, v in d.items()}


def series_lead(ser, rel=mp.mpf("1e-10")):
    """lowest order whose coefficient is not zero to `rel` of the largest coefficient at orders <= 1"""
    ref = max(abs(v) for k, v in ser.items() if k <= 1)
    return min(k for k, v in ser.items() if k <= 1 and abs(v) > rel * ref)


UV_WORDS = {"ta~H~a-Gtb", "tH-n~ntb", "tn~n-Htb", "tG-a~a-Htb", "ta~G~a-Htb", "tH-a~a-Gtb", "tH-a~G~atb", "tG-a~H~atb"}
EXPECTED_LEAD_M = dict([(w, -1) for w in UV_WORDS] + [(w, -1) for w in SOFT] + [("tn~H~ntb", 0), ("TH", 0)])


def main(pub, od, odout):
    t0 = time.perf_counter()
    pub, od, odout = Path(pub), Path(od), Path(odout)
    C = json.load(open(od / "census.json"))
    WM = json.load(open(od / "word-map.json"))
    inv = json.load(open(od / "invariants.json"))
    NA = {ev: json.load(open(od / f"native-currents-{ev}.json")) for ev in EVS}
    TA = json.load(open(od / "closed-higgs-A.json"))
    xc = json.load(gzip.open(pub / "benchmarks/qqbar-bridge-top-current/fixtures/external-controls.json.gz"))
    sb = json.load(open(pub / "benchmarks/qqbar-bridge-soft-box-check/results.json"))
    collier = xc["collier-qq.json"]
    indep = json.load(gzip.open(pub / "benchmarks/qqbar-bridge-top-current/fixtures/independent-eps1.json.gz"))

    # ---- heavy-side series M per (event, scale) ----
    MA, MB, MBinfo = {}, {}, {}
    checks = {"soft_box_routeB_vs_native": {}, "eps_circle_N_vs_N": {}, "collier_vs_routeB": {}, "TH_furry_A_vs_B": {}}
    for ev in EVS:
        mt2 = mp.mpf(inv[ev]["mt"]) ** 2
        for sc in SCALES:
            words = NA[ev]["scales"][sc]["words"]
            for w, v in words.items():
                MA[(ev, sc, w)] = cser(v["M1"])
            MA[(ev, sc, "TH")] = cser(TA["events"][ev]["scales"][sc]["M_TH"])
        # eps circle: highest N is the value, the next N the internal check
        for obj in list(words) + ["TH:A", "TH:B"]:
            tag = obj.replace(":", "_").replace("~", "x")
            pre = "word_" + tag if not obj.startswith("TH") else tag
            fs = sorted(glob.glob(str(od / "rb" / f"{ev}-{pre}-N*.json")), key=lambda f: int(f.rsplit("-N", 1)[1][:-5]))
            if not fs:
                continue
            runs = [json.load(open(f)) for f in fs]
            key = obj if not obj.startswith("TH") else obj.replace(":", "")
            for sc in SCALES:
                MB[(ev, sc, key)] = cser(runs[-1]["scales"][sc]["laurent"])
            MBinfo[(ev, key)] = {"file": str(Path(fs[-1]).relative_to(od.parent)), "N": runs[-1]["settings"]["N"],
                                 "method": "eps circle (routeB.py)", "orders": [-2, 3]}
            if len(runs) > 1:
                a, b = runs[-1]["scales"]["mu_mt"]["laurent"], runs[-2]["scales"]["mu_mt"]["laurent"]
                ref = max(abs(complex(*a[k])) for k in ("-2", "-1", "0"))
                checks["eps_circle_N_vs_N"][f"{ev}|{key}|N{runs[-1]['settings']['N']}-N{runs[-2]['settings']['N']}"] = {
                    k: abs(complex(*a[k]) - complex(*b[k])) / ref for k in ("-1", "0", "1", "2")}
        for sc in SCALES:
            MB[(ev, sc, "TH")] = MB.get((ev, sc, "THA"))
            if (ev, sc, "THB") in MB:
                a, b = MB[(ev, sc, "THA")], MB[(ev, sc, "THB")]
                ref = max(abs(a[k]) for k in (0, 1, 2))
                checks["TH_furry_A_vs_B"][f"{ev}|{sc}"] = float(max(abs(a[k] - b[k]) for k in range(0, 3)) / ref)
        MBinfo[(ev, "TH")] = MBinfo.get((ev, "THA"))
        # soft boxes
        for w in SOFT:
            if ev == "archived":
                row = [r for r in xc["radial-projective-eps1.json"]["rows"].values() if r["word"] == w][0]
                kap = complex(*row["kappa_native"])
                s1 = {o: mp.mpc(*row[str(o)]["radial"]) * kap / (2 * CF) for o in range(-2, 2)}
                ser = {"mu2_1": s1, "mu_mt": shift(s1, mp.log(mt2), -2, 1)}
                MBinfo[(ev, w)] = {"source": "qqbar-bridge-top-current/fixtures/external-controls.json.gz:radial-projective-eps1.json (radial circle, mu^2=1, C_F part doubled -> x kappa/(2 C_F))",
                                   "orders": [-2, 1]}
            else:
                v = sb["one_loop_per_graph"][w]["independent_BstarM1_raw_mu_mt"]
                s1 = {o: mp.mpc(*v[str(o)]) for o in range(-1, 2)}
                s1[-2] = mp.mpc(0)
                mu2 = mp.mpf(30625.00000000006)
                ser = {"mu_mt": s1, "mu2_1": shift(s1, mp.log(1 / mu2), -2, 1)}
                MBinfo[(ev, w)] = {"source": "qqbar-bridge-soft-box-check/results.json one_loop_per_graph[w].independent_BstarM1_raw_mu_mt (independent Feynman-parameter integrator with soft subtraction, through eps^1)",
                                   "orders": [-2, 1]}
            for sc in SCALES:
                MB[(ev, sc, w)] = ser[sc]
                a = MA[(ev, sc, w)]
                ref = max(abs(a[k]) for k in (-1, 0, 1))
                checks["soft_box_routeB_vs_native"][f"{ev}|{sc}|{w}"] = {str(k): float(abs(a[k] - ser[sc][k]) / ref) for k in (-1, 0, 1)}
        # finite non-Abelian box: eps^0, eps^1 from the public independent review (deps cube, mu = m_t; eps^-1 = 0 exactly),
        # eps^2 from the own eps circle (highest N).  The circle-only series stays as a check.
        if (ev, "mu_mt", "tn~H~ntb") in MB:
            dc = indep["sources"]["review_exact_deps_cube"]["events"][ev]["tn~H~ntb"]["central"]
            circ = {sc: MB[(ev, sc, "tn~H~ntb")] for sc in SCALES}
            s1 = {-2: mp.mpc(0), -1: mp.mpc(0), 0: mp.mpc(*dc["0"]), 1: mp.mpc(*dc["1"]), 2: circ["mu_mt"][2]}
            ser = {"mu_mt": s1, "mu2_1": shift({k: v for k, v in s1.items() if k <= 1}, mp.log(1 / mt2), -2, 1)}
            ser["mu2_1"][2] = circ["mu2_1"][2]
            for sc in SCALES:
                ref = max(abs(circ[sc][k]) for k in (0, 1))
                checks.setdefault("box_deps_cube_vs_eps_circle", {})[f"{ev}|{sc}"] = {str(k): float(abs(circ[sc][k] - ser[sc][k]) / ref) for k in (0, 1)}
                MB[(ev, sc, "tn~H~ntb")] = ser[sc]
            MBinfo[(ev, "tn~H~ntb")] = dict(MBinfo[(ev, "tn~H~ntb")], method="eps^0, eps^1: public review_exact_deps_cube (qqbar-bridge-top-current/fixtures/independent-eps1.json.gz, independent of native); eps^2: own eps circle at the highest N",
                                            orders=[-2, 2])
        # COLLIER (mu = m_t) vs route B at eps^-1, eps^0
        for w, cw in collier[EVS[ev]]["per_word"].items():
            b = MB.get((ev, "mu_mt", w))
            if b is None:
                continue
            ref = max(abs(complex(*cw[k]["collier"])) for k in ("-1", "0"))
            checks["collier_vs_routeB"][f"{ev}|{w}"] = {k: float(abs(complex(*cw[k]["collier"]) - b[int(k)]) / ref) for k in ("-1", "0")}

    # ---- factor series ----
    FS = {}
    for ev in EVS:
        for sc in SCALES:
            mu2 = mp.mpf(inv[ev]["mt"]) ** 2 if sc == "mu_mt" else mp.mpf(1)
            for arg in ("s", "K2"):
                F = factors(mp.mpf(inv[ev][arg]), mu2)
                for k in ("Bg", "Bgh", "Vq1-A", "Vq1-NA", "q"):
                    FS[(ev, sc, k, arg)] = laurent(F[k], -2, 5)

    # ---- graphs ----
    out = {"schema": "qq-nl0-products/products/1", "observable": "2 sum_{h,c} B^* G, bare, HV, Feynman gauge, g_s = |g_Htt| = 1, GeV^-2; [2Re, 2Im] per order",
           "measures": {"raw": "(mu^2)^eps d^Dl/(i pi^{D/2})/(16 pi^2) per loop", "exp": "raw x exp(2 gamma_E eps)"},
           "graphs": {}, "routeB_sources": {f"{k[0]}|{k[1]}": v for k, v in MBinfo.items() if v}, "checks": checks}
    worst = {"rel": 0.0, "graph": None}
    for gid, g in sorted(C["graphs"].items(), key=lambda kv: kv[1]["name"]):
        fids = [f["factor"] for f in g["factors"]]
        light = [f for f in fids if f in FACTOR_OF]
        heavy = [f for f in fids if f in WM or f == "F5c708637"]
        if len(light) != 1 or len(heavy) != 1:
            continue
        X, arg = FACTOR_OF[light[0]]
        hk = "TH" if heavy[0] == "F5c708637" else WM[heavy[0]]["word"]
        if hk != "TH":
            assert arg == "s"
        rec = {"name": g["name"], "family": g["inventory_family"], "factors": {"light": [light[0], X, arg], "heavy": [heavy[0], hk]},
               "values": {}}
        # leading order from the series (R1): every event and scale, route A and (where present) route B must agree
        leads = set()
        for ev in EVS:
            for sc in SCALES:
                lF = series_lead(FS[(ev, sc, X, arg)])
                lM = series_lead(MA[(ev, sc, hk)])
                if (ev, sc, hk) in MB:
                    lMB = series_lead({k: v for k, v in MB[(ev, sc, hk)].items()})
                    assert lMB == lM, (g["name"], ev, sc, hk, lM, lMB)
                leads.add((lF, lM))
        assert len(leads) == 1, (g["name"], leads)
        lF, lM = leads.pop()
        assert lF == LEAD[X] and lM == EXPECTED_LEAD_M[hk], (g["name"], X, hk, lF, lM)
        lead = lF + lM
        rec["lead_from_series"] = {"F": lF, "M": lM}
        need_hi = -lF                            # highest order of M entering eps^0
        two_route = True
        for ev in EVS:
            for sc in SCALES:
                F = FS[(ev, sc, X, arg)]
                a_m, b_m = MA[(ev, sc, hk)], MB.get((ev, sc, hk))
                cover = b_m is not None and all(k in b_m for k in range(-2, need_hi + 1))
                two_route &= cover
                orders = list(range(lead, 1))
                A = {o: 2 * conv(F, a_m, o) for o in orders}
                blk = {}
                for meas, L in (("raw", 0), ("exp", 2 * mp.euler)):
                    Am = shift(A, L, lead, 0) if L else A
                    blk[meas] = {"A": {str(o): [float(Am[o].real), float(Am[o].imag)] for o in orders}}
                    if b_m is not None:
                        bb = {k: v for k, v in b_m.items() if k <= need_hi}
                        Bv = {o: 2 * conv(F, bb, o) for o in orders}
                        Bm = shift(Bv, L, lead, 0) if L else Bv
                        ok = {o: all(k in b_m for k in range(-2, -lF + o + 1)) for o in orders}
                        blk[meas]["B"] = {str(o): [float(Bm[o].real), float(Bm[o].imag)] for o in orders if ok[o]}
                        ref = max(abs(Am[o]) for o in orders)
                        d = {str(o): float(abs(Am[o] - Bm[o]) / ref) for o in orders if ok[o]}
                        blk[meas]["max_rel_A_minus_B_to_largest_coefficient"] = max(d.values()) if d else None
                        blk[meas]["rel_A_minus_B_by_order"] = d
                        if cover and max(d.values()) > worst["rel"]:
                            worst = {"rel": max(d.values()), "graph": g["name"], "block": f"{ev}|{sc}|{meas}", "heavy": hk, "light": X}
                rec["values"][f"{ev}|{sc}"] = blk
        rec["two_route_through_eps0"] = bool(two_route)
        rec["orders"] = [lead, 0]
        out["graphs"][gid] = rec
    out["worst_two_route"] = worst
    out["counts"] = {"graphs": len(out["graphs"]), "two_route": sum(r["two_route_through_eps0"] for r in out["graphs"].values())}
    out["seconds"] = time.perf_counter() - t0
    out["fix32"] = "leading order from the series (R1); see the module docstring"
    json.dump(out, open(odout / "products.json", "w"), indent=1)
    print(json.dumps(out["counts"]), "worst", json.dumps(worst))
    for gid, r in sorted(out["graphs"].items(), key=lambda kv: kv[1]["name"]):
        v = r["values"]["archived|mu_mt"]["raw"]
        print(r["name"], r["factors"]["light"][1], r["factors"]["light"][2], r["factors"]["heavy"][1], "2R" if r["two_route_through_eps0"] else "1R",
              "eps0 2Re %.10e" % v["A"]["0"][0], "maxrel %s" % ("%.1e" % v["max_rel_A_minus_B_to_largest_coefficient"] if v.get("max_rel_A_minus_B_to_largest_coefficient") is not None else "-"))
    print("seconds", out["seconds"])


if __name__ == "__main__":
    main(*sys.argv[1:4])
