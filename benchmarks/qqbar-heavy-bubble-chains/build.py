"""Build results.json of the 23 q qbar top-bubble chains from the shipped fixtures and pinned public files.
Standard library only (decimal arithmetic at 60 digits); no numpy, mpmath, uv or private state.

  python -B build.py            write results.json (refuses to overwrite)
  python -B build.py --check    rebuild in memory and compare byte for byte with results.json

What it computes (every number in results.json and in the README tables comes from here):
  - census of the 156 single-heavy routes and the 23 chains (census.py)
  - pi_t, pi_l and R = pi_t/pi_l (decnum.py) and their checks (quadrature, poles, Im part, massless limit,
    public P_h_s, the public double-heavy two-bubble class, the producer's values)
  - route B = R x public light sibling, per graph, compared with the producer's route A (the central values)
  - selections, exp measure, scale transport
  - class (a) allowances with the error-doubling defect of the producer's assembly corrected, per total and per graph,
    and a second, per-graph-sum path for the same variation terms
  - class (b) uncertainty, the 1 TeV soft-box propagation with pi_t, pole and Coulomb-phase identities
  - native cross-check summary (from fixtures/native-crosscheck.json.gz), with and without the causal-log fix
"""
import gzip
import hashlib
import json
import sys
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import census as CEN  # noqa: E402
import decnum as N  # noqa: E402
from decnum import C, D0, D1  # noqa: E402

OUT = HERE / "results.json"
EVENTS = ("archived", "authors")
SCALES = ("mu_mt", "mu2_1")
BLOCKS = [(e, s) for e in EVENTS for s in SCALES]
ORD_A = list(range(-4, 1))      # released orders, class (a) and any selection containing it
ORD_B = list(range(-4, 2))      # released orders, class (b)
MEAS = ("raw", "exp")
B_FLOOR_REL = Decimal("3e-15")  # class (b) precision floor (binary64 Born overlaps), relative to the largest physical coefficient

PUBLIC = {
    "tc_results": "benchmarks/qqbar-bridge-top-current/results.json",
    "tc_production": "benchmarks/qqbar-bridge-top-current/fixtures/production-and-refinements.json.gz",
    "tc_points": "benchmarks/qqbar-bridge-top-current/fixtures/points.json",
    "partners_run_archived": "benchmarks/qqbar-bridge-partners/fixtures/run-archived-one.json.gz",
    "partners_run_authors": "benchmarks/qqbar-bridge-partners/fixtures/run-authors1tev-one.json.gz",
    "partners_run_analytic": "benchmarks/qqbar-bridge-partners/fixtures/run-analytic.json.gz",
    "partners_results": "benchmarks/qqbar-bridge-partners/results.json",
    "partners_census_module": "benchmarks/qqbar-bridge-partners/census_partners.py",
    "light_routes_87": "benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz",
    "double_heavy_fixed_events": "double_heavy_double_virtual/fixtures/fixed_events.json.gz",
    "double_heavy_census": "double_heavy_double_virtual/fixtures/census.json",
    "soft_box_results": "benchmarks/qqbar-bridge-soft-box-check/results.json",
    "public_sectors_py": "benchmarks/gg-factorized-top-current/sectors.py",
}
FIXTURES = ["fixtures/routes-single-heavy.json.gz", "fixtures/producer-values.json.gz",
            "fixtures/native-crosscheck.json.gz", "fixtures/review-findings.json"]


def raw_bytes(p):
    return gzip.open(p, "rb").read() if str(p).endswith(".gz") else open(p, "rb").read()


def load(p):
    return json.loads(raw_bytes(p))


def sha_uncompressed(p):
    return hashlib.sha256(raw_bytes(p)).hexdigest()


def F(x):
    return float(x)


def pair2(z):
    """doubled [2Re, 2Im] floats of an undoubled C"""
    return [F(2 * z.re), F(2 * z.im)]


def ser_from_pairs(pairs, lo=-4, half=True):
    """{order: C} from binary64 [Re, Im] pairs; half=True divides doubled values by 2 (exact in decimal)"""
    out = {}
    for k, z in enumerate(pairs):
        c = C.of(z)
        out[lo + k] = c / 2 if half else c
    return out


def conv(R, L, orders):
    return {o: sum((R[j] * L[o - j] for j in R if (o - j) in L), C()) for o in orders}


def to_exp(v, orders):
    E = N.exp_measure_factor(8)
    return conv(E, v, orders)


def transport(v, L, orders):
    """multiply by exp(L eps) (scale change (mu'^2/mu^2)^{2 eps}, L = 2 ln(mu'^2/mu^2))"""
    S = N.scale_factor(L, 12)
    return conv(S, v, orders)


def relmax(a, b, orders):
    """max_o |a_o - b_o| / max_o |b_o|"""
    den = max(b[o].abs() for o in orders)
    return max((a[o] - b[o]).abs() for o in orders) / den


def comp_abs(z):
    return [abs(z.re), abs(z.im)]


def cmax(*vs):
    return [max(v[i] for v in vs) for i in (0, 1)]


def check(name, ok, compared, measured, threshold, statement, **kw):
    return name, {"pass": bool(ok), "compared": compared, "measured": measured, "threshold": threshold,
                  "statement": statement, **kw}


# ===================================================================================== core computation
def compute(variant=None):
    """variant: None for the release; otherwise a negative-control mutation name (see verify.py)."""
    v = variant or ""
    pv = load(HERE / "fixtures/producer-values.json.gz")
    tc = load(ROOT / PUBLIC["tc_results"])
    prod = load(ROOT / PUBLIC["tc_production"])
    pts = {p["name"]: p for p in load(ROOT / PUBLIC["tc_points"])}
    prun = {"archived": load(ROOT / PUBLIC["partners_run_archived"]), "authors": load(ROOT / PUBLIC["partners_run_authors"])}
    pan = load(ROOT / PUBLIC["partners_run_analytic"])["events"]
    psens = load(ROOT / PUBLIC["partners_results"])["input_sensitivity_not_in_delta"]
    dhx = load(ROOT / PUBLIC["double_heavy_fixed_events"])
    sb = load(ROOT / PUBLIC["soft_box_results"])
    nat = load(HERE / "fixtures/native-crosscheck.json.gz")
    rev = load(HERE / "fixtures/review-findings.json")

    checks, notes = {}, {}

    def add(item):
        checks[item[0]] = item[1]

    # ------------------------------------------------------------------ census
    inject = {"census_inject_closed_higgs": ["D074"], "census_inject_coupled": ["D185"],
              "census_inject_double_heavy": ["D680"]}.get(v, [])
    try:
        cen = CEN.run(inject)
        cen_err = None
    except CEN.CensusError as e:
        cen, cen_err = None, str(e)
    if cen is None:
        add(check("K_census", False, 156, cen_err, "class of 23 with unique light siblings", "census rejected the class"))
        return {"checks": checks}
    cls = {x["id"]: x for x in cen["class"]}
    A_IDS = sorted([i for i, x in cls.items() if x["group"] == "a_top_current"], key=lambda i: cls[i]["name"])
    B_IDS = sorted([i for i, x in cls.items() if x["group"] != "a_top_current"], key=lambda i: cls[i]["name"])
    pub11 = set(tc["events"]["archived"]["mu_mt"]["graphs"])
    pub12 = set(prun["archived"]["scales"][next(iter(prun["archived"]["scales"]))]["graphs"])
    pvg = pv["events"]["archived"]["scales"]["mu_mt"]["graphs"]
    same_as_producer = all(pvg[i]["light_sibling"] == cls[i]["light_id"] and pvg[i]["name"] == cls[i]["name"] for i in cls) and set(pvg) == set(cls)
    add(check("K_census", cen["single_heavy_total"] == 156 and cen["class_size"] == 23 and len(A_IDS) == 11 and len(B_IDS) == 12
              and cen["partition_of_156"] == {"closed-Higgs": 77, "coupled": 56, CEN.CHAIN_BUCKET: 23}
              and {cls[i]["light_id"] for i in A_IDS} == pub11 and {cls[i]["light_id"] for i in B_IDS} == pub12 and same_as_producer,
              156, "%d routes: %s" % (cen["single_heavy_total"], cen["partition_of_156"]),
              "156 = 23 chains + 77 closed-Higgs + 56 coupled; siblings = public 11 + 12; ids = producer's",
              "classification of the 156 shipped route records; one-to-one light-sibling map onto the public 11 and 12; "
              "same 23 ids and siblings as the producer"))
    if v == "swap_light_siblings":       # negative control: exchange the siblings of two class-(b) graphs with different Born diagrams
        i, j = [x for x in B_IDS if cls[x]["spine"][0] == "Vq1-A"]
        cls[i]["light_id"], cls[j]["light_id"] = cls[j]["light_id"], cls[i]["light_id"]

    # ------------------------------------------------------------------ pi_t, pi_l, R
    loop_sign = -1 if v == "pi_loop_sign" else 1
    i0_sign = 1 if v == "pi_wrong_i0" else -1
    ev_par, pis, moms = {}, {}, {}
    for ev in EVENTS:
        e = pv["events"][ev]
        mt = Decimal(e["mt_GeV"])
        m2 = mt * mt
        s = Decimal(pv["events"][ev]["scales"]["mu_mt"]["s_GeV2"])
        assert all(Decimal(pv["events"][ev]["scales"][sc]["s_GeV2"]) == s for sc in SCALES)
        m2_bubble = s * Decimal("1e-40") if v == "pi_massless" else m2
        moms[ev] = {"h64": N.moments(s, m2_bubble, 9, h=Decimal(1) / 64, i0_sign=i0_sign),
                    "h32": N.moments(s, m2_bubble, 9, h=Decimal(1) / (2 if v == "coarse_quadrature" else 32), i0_sign=i0_sign)}
        ev_par[ev] = {"mt": mt, "m2": m2, "s": s}
        for sc in SCALES:
            mu2 = Decimal(pv["events"][ev]["scales"][sc]["mu2_GeV2"])
            pt = N.pi_top(s, m2_bubble, mu2, hi=7, loop_sign=loop_sign, mom=moms[ev]["h64"])
            pt32 = N.pi_top(s, m2_bubble, mu2, hi=7, loop_sign=loop_sign, mom=moms[ev]["h32"])
            pl = N.pi_light(s, mu2, hi=7)
            pis[(ev, sc)] = {"pt": pt, "pt32": pt32, "pl": pl, "R": N.ratio(pt, pl, hi=7), "mu2": mu2}
    # checks on pi_t
    q = max((pis[b]["pt"][k] - pis[b]["pt32"][k]).abs() / pis[b]["pt"][k].abs() for b in BLOCKS for k in range(-1, 8))
    add(check("P1_pi_t_quadrature", q < Decimal("1e-40"), 4 * 9, F(q), 1e-40,
              "tanh-sinh step 1/32 vs 1/64, every Laurent coefficient eps^-1..eps^7, 4 blocks (relative)"))
    pole = -Decimal(2) / 3 / (16 * N.PI * N.PI)
    q = max(max((pis[b]["pt"][-1] - C(pole)).abs(), (pis[b]["pl"][-1] - C(pole)).abs()) / abs(pole) for b in BLOCKS)
    add(check("P2_pi_poles", q < Decimal("1e-45"), 8, F(q), 1e-45,
              "pi_t[-1] = pi_l[-1] = -(4/3) T_F/(16 pi^2) exactly (UV pole is mass independent)"))
    worst = D0
    for b in BLOCKS:
        par = ev_par[b[0]]
        beta = (1 - 4 * par["m2"] / par["s"]).sqrt()
        im_exact = -N.PI * beta * (3 - beta * beta) / 3 / (16 * N.PI * N.PI)     # T_F = 1/2, Feynman sheet
        worst = max(worst, abs(pis[b]["pt"][0].im - im_exact) / abs(im_exact))
    add(check("P3_pi_t_absorptive_part", worst < Decimal("1e-45"), 4, F(worst), 1e-45,
              "Im pi_t[0] = -pi beta (3 - beta^2)/(3 (16 pi^2)) (optical theorem, T_F = 1/2)"))
    worst = D0
    for ev in EVENTS:
        s = ev_par[ev]["s"]
        lim = N.pi_top(s, s * Decimal("1e-36"), D1, hi=3, i0_sign=i0_sign)
        ref = N.pi_light(s, D1, hi=3)
        worst = max(worst, max((lim[k] - ref[k]).abs() / ref[k].abs() for k in range(-1, 4)))
    add(check("P4_pi_t_massless_limit", worst < Decimal("1e-30"), 8, F(worst), 1e-30,
              "pi_t(m^2 = 1e-36 s) reproduces the closed-form massless pi_l, eps^-1..eps^3, mu^2 = 1 (tests Gamma expansions and i0 together)"))
    worst = D0
    for b in BLOCKS:
        prp = pv["events"][b[0]]["scales"][b[1]]["producer_pi_top_raw"]
        for k in range(-1, 4):
            ref = C.of(prp[str(k)])
            worst = max(worst, (pis[b]["pt"][k] - ref).abs() / ref.abs())
    add(check("P5_pi_t_vs_producer", worst < Decimal("2e-15"), 20, F(worst), 2e-15,
              "this package's pi_t vs the producer's (mpmath, hypergeometric form), eps^-1..eps^3, 4 blocks (binary64 storage)"))
    worst, rows = D0, {}
    for x in dhx["events"]:
        ev = x["event"]
        mu2 = Decimal(x["mu_squared_GeV2"])
        assert Decimal(x["top_mass_GeV"]) == ev_par[ev]["mt"]
        pt = N.pi_top(ev_par[ev]["s"], ev_par[ev]["m2"] if v != "pi_massless" else ev_par[ev]["s"] * Decimal("1e-40"), mu2, hi=4,
                      loop_sign=loop_sign, mom=moms[ev]["h64"])
        eg = {j: C(N.GAMMA_E ** j / _fact(j)) for j in range(8)}      # exp(gamma_E eps): one loop
        mine = conv(eg, pt, range(-1, 3))
        pub = {r["power"]: C.of([r["re"], r["im"]]) for r in x["qqbar"]["polarizations"]["P_h_s"]}
        rr = {k: F((mine[k] - pub[k]).abs() / pub[k].abs()) for k in range(-1, 3)}
        rows[ev] = rr
        worst = max(worst, max(Decimal(r) for r in rr.values()))
    add(check("C1_pi_t_vs_public_P_h_s", worst < Decimal("1e-12"), 8, F(worst), 1e-12,
              "pi_t x exp(gamma_E eps) vs the public massive vacuum polarisation P_h_s (double_heavy_double_virtual), "
              "eps^-1..eps^2, both events at the fixture's mu^2", rows=rows))
    worst, rows = D0, {}
    for x in dhx["events"]:
        ev = x["event"]
        mu2 = Decimal(x["mu_squared_GeV2"])
        pt = N.pi_top(ev_par[ev]["s"], ev_par[ev]["m2"] if v != "pi_massless" else ev_par[ev]["s"] * Decimal("1e-40"), mu2, hi=4,
                      loop_sign=loop_sign, mom=moms[ev]["h64"])
        born = Decimal(pv["events"][ev]["scales"]["mu_mt"]["born_colour_summed"])
        two = N.smul(pt, pt, -2, 0)
        mine = conv(N.exp_measure_factor(4), two, range(-2, 1))
        mine = {o: mine[o] * born * 2 for o in mine}
        pub = {r["power"]: C.of([r["re"], r["im"]]) for r in x["qqbar"]["spin_colour_sum"]["bare_interference_by_class"]["two_vacuum_chain_open_H_2_graphs"]}
        sc = max(z.abs() for z in pub.values())
        rows[ev] = {o: F((mine[o] - pub[o]).abs() / sc) for o in range(-2, 1)}
        worst = max(worst, max((mine[o] - pub[o]).abs() / sc for o in range(-2, 1)))
    add(check("C2_two_top_bubbles_vs_public", worst < Decimal("1e-10"), 6, F(worst), 1e-10,
              "2 pi_t^2 Born x exp(2 gamma_E eps) vs the public double-heavy class two_vacuum_chain_open_H_2_graphs, "
              "eps^-2..eps^0, both events (relative to the largest public coefficient)", rows=rows))

    # ------------------------------------------------------------------ graph values: route A (central), route B (check)
    G = {}          # (block, gid) -> {"A": ser, "B": ser, "L": ser}
    rel_ab = {"a": D0, "b": D0, "b_native_light": D0}
    n_ab = {"a": 0, "b": 0, "b_native_light": 0}
    per_graph_ab = {}
    for (ev, sc) in BLOCKS:
        R = pis[(ev, sc)]["R"]
        pvs = pv["events"][ev]["scales"][sc]
        tcg = tc["events"][ev][sc]["graphs"]
        pkey = [k for k in prun[ev]["scales"] if abs(Decimal(k) - pis[(ev, sc)]["mu2"]) < Decimal("1e-9") * pis[(ev, sc)]["mu2"]][0]
        prg = prun[ev]["scales"][pkey]["graphs"]
        akey = [k for k in pan[{"archived": "archived", "authors": "authors1tev"}[ev]]["scales"]
                if abs(Decimal(k) - pis[(ev, sc)]["mu2"]) < Decimal("1e-9") * pis[(ev, sc)]["mu2"]][0]
        ang = pan[{"archived": "archived", "authors": "authors1tev"}[ev]]["scales"][akey]["graphs"]
        for gid in A_IDS + B_IDS:
            part = "a" if gid in A_IDS else "b"
            orders = ORD_A if part == "a" else ORD_B
            A = ser_from_pairs(pvs["graphs"][gid]["raw"])
            lid = cls[gid]["light_id"]
            if part == "a":
                L = ser_from_pairs(tcg[lid]["raw"])
            else:   # public closed form (analytic.py, 40 digits) of the light sibling; the native light run as a second input
                an = ang[prg[lid]["name"]]      # the light sibling's native name keys the closed-form run
                L = ser_from_pairs([[an["two_re_raw"][k], an["two_im_raw"][k]] for k in range(6)])
                Ln = ser_from_pairs(prg[lid]["complex_raw"], half=False)
                rn = relmax(conv(R, Ln, orders), A, orders)
                rel_ab["b_native_light"] = max(rel_ab["b_native_light"], rn)
                n_ab["b_native_light"] += len(orders)
            B = conv(R, L, orders)
            r = relmax(B, A, orders)
            rel_ab[part] = max(rel_ab[part], r)
            n_ab[part] += len(orders)
            per_graph_ab[(ev, sc, gid)] = r
            G[((ev, sc), gid)] = {"A": A, "B": B, "L": L}
    add(check("V1a_route_B_vs_A_class_a", rel_ab["a"] < Decimal("1e-12"), n_ab["a"], F(rel_ab["a"]), 1e-12,
              "class (a): R x public light per-graph value vs the producer's pi_t x re-sewn current, eps^-4..eps^0, "
              "11 graphs x 4 blocks (relative to the graph's largest coefficient)"))
    add(check("V1b_route_B_vs_A_class_b", rel_ab["b"] < Decimal("1e-14"), n_ab["b"], F(rel_ab["b"]), 1e-14,
              "class (b): R x public light closed form (qqbar-bridge-partners run-analytic) vs the producer's pi_t x closed-form "
              "factor, eps^-4..eps^1, 12 graphs x 4 blocks; tests pi_t, R, the sibling map and the Born assignment"))
    add(check("V1c_route_B_native_light_vs_A_class_b", rel_ab["b_native_light"] < Decimal("1e-13"), n_ab["b_native_light"],
              F(rel_ab["b_native_light"]), 1e-13,
              "class (b): the same with the public NATIVE light per-graph values (limited by their own binary64 precision)"))

    # ------------------------------------------------------------------ selections
    SEL = {"a_top_current_11": A_IDS,
           "b_partners_12": B_IDS,
           "b_incoming_vertex_abelian": [i for i in B_IDS if cls[i]["group"] == "b_incoming_vertex_abelian"],
           "b_incoming_vertex_nonabelian": [i for i in B_IDS if cls[i]["group"] == "b_incoming_vertex_nonabelian"],
           "b_gluon_plus_ghost_bubbles": [i for i in B_IDS if cls[i]["group"] in ("b_gluon_bubble", "b_ghost_bubble")],
           "all_23": A_IDS + B_IDS}
    assert [len(SEL[k]) for k in SEL] == [11, 12, 2, 2, 8, 23]
    if v == "gluon_without_ghost":      # negative control: the gluon-bubble chains without their ghost partners
        SEL["b_gluon_plus_ghost_bubbles"] = [i for i in B_IDS if cls[i]["group"] == "b_gluon_bubble"]

    def sel_orders(ids):
        return ORD_A if any(i in A_IDS for i in ids) else ORD_B

    tot = {}
    for b in BLOCKS:
        for nm, ids in SEL.items():
            o = sel_orders(ids)
            tot[(b, nm)] = {k: sum((G[(b, i)]["A"][k] for i in ids), C()) for k in o}
            tot[(b, nm, "B")] = {k: sum((G[(b, i)]["B"][k] for i in ids), C()) for k in o}

    # ------------------------------------------------------------------ class (a): corrected error model
    lightEM = tc["evidence"]["error_model"]
    PRODKEY = {"archived": ("archived-one-flavour", "archived-N34-prod", "archived-N34-lam4", "archived-N52-lam6", "archived-N44-boxu3p6"),
               "authors": ("authors1tev-N44-prod", "authors1tev-N34-prod", "authors1tev-N34-lam4", "authors1tev-N52-lam6", "authors1tev-N44-boxu3p6")}
    dbl = D1 if v == "undoubled_error_terms" else Decimal(2)     # the producer's defect: variation terms not doubled
    em, em_pg, em_check = {}, {}, D0
    e1_rows = []
    pg_allow = {}
    for ev in EVENTS:
        for sc in ("mu_mt", "mu2_1"):
            b = (ev, sc)
            R = pis[b]["R"]
            mu2 = pis[b]["mu2"]
            runs = {}
            runs_pg = {}
            for k in PRODKEY[ev]:
                skey = [x for x in prod[k]["scales"] if abs(Decimal(x) - mu2) < Decimal("1e-9") * mu2][0]
                scx = prod[k]["scales"][skey]
                runs[k] = conv(R, ser_from_pairs(scx["total"], half=False), ORD_A)
                src = scx["graphs"] if k == PRODKEY[ev][0] else scx["per_graph_refinement"]
                runs_pg[k] = {lid: conv(R, ser_from_pairs(val["raw_BM2"][:5], half=False), ORD_A) for lid, val in src.items()}
            em[b], em_pg[b] = {}, {}
            for meas in MEAS:
                H = {k: (x if meas == "raw" else to_exp(x, ORD_A)) for k, x in runs.items()}
                c, a_, b_, h52, r36 = (H[k] for k in PRODKEY[ev])
                cA = tot[(b, "a_top_current_11")] if meas == "raw" else to_exp(tot[(b, "a_top_current_11")], ORD_A)
                # second path: the same variation terms from the per-graph refinement runs, doubled per graph and summed
                Hpg = {k: {lid: (x if meas == "raw" else to_exp(x, ORD_A)) for lid, x in d.items()} for k, d in runs_pg.items()}
                rows = {}
                for o in ORD_A:
                    gc = [dbl * (abs((c[o] - a_[o]).re) + abs((b_[o] - a_[o]).re)), dbl * (abs((c[o] - a_[o]).im) + abs((b_[o] - a_[o]).im))]
                    d52 = [x * dbl for x in comp_abs(h52[o] - c[o])]
                    d36 = [x * dbl for x in comp_abs(r36[o] - c[o])]
                    dAB = [x * dbl for x in comp_abs(cA[o] - c[o])]
                    le = lightEM[ev][sc][meas]
                    imp = [D0, D0]
                    for j, Rj in R.items():
                        p = o - j
                        if str(p) in le:
                            tt = le[str(p)]["terms"]
                            for i in (0, 1):
                                imp[i] += Rj.abs() * (Decimal(tt["COLLIER_propagated"][i]) + Decimal(tt["independent_eps1_propagated"][i]))
                    rows[o] = {"signed_grid_plus_contour": gc, "N52_lambda6_displacement": d52, "box_range_3p6_displacement": d36,
                               "light_COLLIER_and_independent_eps1_through_R": imp, "route_A_minus_N44_route_B": dAB}
                    # per-graph-sum path (each per-graph difference doubled, then summed)
                    sm = {k: sum((Hpg[k][lid][o] * 2 for lid in Hpg[k]), C()) for k in Hpg}
                    gc2 = [abs((sm[PRODKEY[ev][0]] - sm[PRODKEY[ev][1]]).re) + abs((sm[PRODKEY[ev][2]] - sm[PRODKEY[ev][1]]).re),
                           abs((sm[PRODKEY[ev][0]] - sm[PRODKEY[ev][1]]).im) + abs((sm[PRODKEY[ev][2]] - sm[PRODKEY[ev][1]]).im)]
                    e1_rows.append((b, meas, o, gc, gc2))
                if sc == "mu2_1":
                    Lg = 2 * (mu2 / pis[(ev, "mu_mt")]["mu2"]).ln()
                    for o in ORD_A:
                        tri = [D0, D0]
                        for i in ORD_A:
                            if i <= o:
                                f = abs(Lg) ** (o - i) / _fact(o - i)
                                for cc in (0, 1):
                                    tri[cc] += em[(ev, "mu_mt")][meas][i]["terms"]["signed_grid_plus_contour"][cc] * f
                        rows[o]["triangle_transported_from_mu_mt"] = tri
                em[b][meas] = {}
                for o in ORD_A:
                    t = rows[o]
                    model = [max(x[i] for x in t.values()) for i in (0, 1)]
                    dom = [max(t, key=lambda k: t[k][i]) for i in (0, 1)]
                    em[b][meas][o] = {"modelled_absolute_error": model, "dominant_term": dom, "terms": t}
                # per graph (each graph's own refinement runs, through R; doubled)
                for gid in A_IDS:
                    lid = cls[gid]["light_id"]
                    out = {}
                    for o in ORD_A:
                        hh = {k: Hpg[k][lid][o] for k in PRODKEY[ev]}
                        c1, a1, b1, h1, r1 = (hh[k] for k in PRODKEY[ev])
                        comp = []
                        for i, f in enumerate((lambda z: z.re, lambda z: z.im)):
                            gcx = abs(f(c1 - a1)) + abs(f(b1 - a1))
                            cand = [gcx, abs(f(h1 - c1)), abs(f(r1 - c1))]
                            if sc == "mu2_1":
                                Lg = 2 * (mu2 / pis[(ev, "mu_mt")]["mu2"]).ln()
                                cand.append(sum((em_pg[(ev, "mu_mt")][meas][gid][j]["gc"][i] * abs(Lg) ** (o - j) / _fact(o - j)
                                                 for j in ORD_A if j <= o), D0))
                            comp.append({"gc": gcx, "allow": 2 * max(cand)})
                        out[o] = {"gc": [comp[0]["gc"], comp[1]["gc"]], "allow": [comp[0]["allow"], comp[1]["allow"]]}
                    em_pg[b].setdefault(meas, {})[gid] = out
                    pg_allow[(b, meas, gid)] = {o: out[o]["allow"] for o in ORD_A}
    for (b, meas, o, gc, gc2) in e1_rows:
        scale_ = [max(r[4][i] for r in e1_rows if r[0] == b and r[1] == meas) for i in (0, 1)]
        for i in (0, 1):
            em_check = max(em_check, abs(gc[i] - gc2[i]) / scale_[i])
    add(check("E1_allowance_two_paths", em_check < Decimal("1e-6"), 4 * 2 * 5 * 2, F(em_check), 1e-6,
              "class (a) total allowance: signed grid+contour term from the run totals (x2) equals the same term from the "
              "per-graph refinement runs doubled graph by graph and summed, eps^-4..eps^0 (relative to the block's largest term; "
              "binary64 run totals limit the agreement to ~1e-8; fails by a factor 2 with the producer's defect)"))
    quoted = {}
    ratio_q = []
    for b in BLOCKS:
        for meas in MEAS:
            pq = pv["events"][b[0]]["scales"][b[1]]["producer_a11_total_error_as_quoted"][meas]
            for o in (-1, 0):
                for i in (0, 1):
                    mine = em[b][meas][o]["modelled_absolute_error"][i]
                    ratio_q.append(mine / Decimal(pq[str(o)][i]))
            quoted[b] = pv["events"][b[0]]["scales"][b[1]]["producer_a11_total_error_as_quoted"]
    rq_min, rq_max = min(ratio_q), max(ratio_q)
    add(check("E2_correction_is_exactly_2", abs(rq_min - 2) < Decimal("1e-8") and abs(rq_max - 2) < Decimal("1e-8"), len(ratio_q),
              [F(rq_min), F(rq_max)], [2 - 1e-8, 2 + 1e-8],
              "corrected / producer-quoted class (a) total allowance at eps^-1 and eps^0, 2Re and 2Im, 8 blocks: the defect "
              "is a pure factor 2 (dominant terms are the doubled variations); the producer formed the variations as binary64 "
              "differences of ~1e-6 numbers, so agreement is ~1e-9, not 1e-16"))
    worst = D0
    rv = rev["corrected_class_a_total_allowance_eps0"]
    for b in BLOCKS:
        for meas in MEAS:
            for i in (0, 1):
                ref = Decimal(rv["%s_%s" % b][meas][i])
                worst = max(worst, abs(em[b][meas][0]["modelled_absolute_error"][i] - ref) / ref)
    add(check("E3_allowance_vs_review", worst < Decimal("1e-8"), 16, F(worst), 1e-8,
              "corrected class (a) eps^0 total allowances equal the independent review's corrected values (8 blocks x 2 components)"))
    # total allowance vs the largest per-graph allowance (the symptom the review noticed)
    mx_ratio = D0
    for b in BLOCKS:
        for meas in MEAS:
            for i in (0, 1):
                tot_a = em[b][meas][0]["modelled_absolute_error"][i]
                big = max(pg_allow[(b, meas, g)][0][i] for g in A_IDS)
                mx_ratio = max(mx_ratio, big / tot_a)
    notes["largest_single_graph_allowance_over_total_allowance_eps0"] = F(mx_ratio)

    # ------------------------------------------------------------------ class (b) uncertainty
    def b_delta(ids, b, meas):
        A = tot[(b, ids)] if isinstance(ids, str) else None
        Bv = tot[(b, ids, "B")]
        if meas == "exp":
            A, Bv = to_exp(A, ORD_B), to_exp(Bv, ORD_B)
        phys = max(2 * A[o].abs() for o in range(-3, 1))
        allp = max(2 * A[o].abs() for o in range(-3, 2))
        out = {}
        for o in ORD_B:
            fl = B_FLOOR_REL * (phys if o <= 0 else allp)
            d = [2 * x for x in comp_abs(A[o] - Bv[o])]
            out[o] = [max(d[0], fl), max(d[1], fl)]
        return out

    # ------------------------------------------------------------------ soft-box propagation at 1 TeV (pi_t and pi_l)
    sbw = {g["graph"]: g for g in sb["one_loop_per_graph"].values()}
    soft = {}
    soft_max = D0
    light_vs_public = D0
    sb_ids = {sib: gid for gid in A_IDS for sib in [cls[gid]["light_name"]] if sib in ("D125", "D126")}
    assert sorted(sb_ids) == ["D125", "D126"]
    dM1 = {}
    for name, g in sbw.items():
        dM1[name] = {int(k): C.of(g["native"]["N44-prod"][k]["native"]) - C.of(g["independent_BstarM1_raw_mu_mt"][k]) for k in ("-1", "0", "1")}
    tot_dM1 = {k: dM1["D125"][k] + dM1["D126"][k] for k in (-1, 0, 1)}
    for sc in SCALES:
        b = ("authors", sc)
        out = {}
        for meas in MEAS:
            res = {}
            pp_ = (pis[("authors", "mu_mt")]["pt"], pis[("authors", "mu_mt")]["pl"])
            if v == "soft_box_pi_swapped":  # negative control: pi_t where pi_l belongs
                pp_ = pp_[::-1]
            for lab, P in (("heavy", pp_[0]), ("light", pp_[1])):
                M2 = conv(P, tot_dM1, range(-2, 1))
                if sc == "mu2_1":
                    M2 = transport(M2, 2 * (pis[b]["mu2"] / pis[("authors", "mu_mt")]["mu2"]).ln(), range(-2, 1))
                if meas == "exp":
                    M2 = to_exp(M2, range(-2, 1))
                res[lab] = M2[0]
            allow = em[b][meas][0]["modelled_absolute_error"]
            ratio = [abs(2 * res["heavy"].re) / allow[0], abs(2 * res["heavy"].im) / allow[1]]
            soft_max = max(soft_max, *ratio)
            pubk = sb["two_loop"]["eleven_graph_total"][sc]["N44_vs_published_error"]
            for i, comp in enumerate(("two_re", "two_im")):
                ref = Decimal(pubk["%s_%s" % (comp, meas)]["native_minus_substituted"])
                light_vs_public = max(light_vs_public, abs([2 * res["light"].re, 2 * res["light"].im][i] - ref) / abs(ref))
            out[meas] = {"heavy_shift_eps0_2Re_2Im": [F(2 * res["heavy"].re), F(2 * res["heavy"].im)],
                         "light_shift_eps0_2Re_2Im": [F(2 * res["light"].re), F(2 * res["light"].im)],
                         "corrected_allowance_eps0": [F(x) for x in allow], "ratio_heavy_shift_to_allowance": [F(x) for x in ratio]}
        soft[sc] = out
    add(check("S1_soft_box_light_shift_vs_public", light_vs_public < Decimal("1e-6"), 8, F(light_vs_public), 1e-6,
              "the same propagation with pi_l reproduces the public soft-box check's 'native - substituted' shifts "
              "(2 scales x 2 measures x 2 components; validates the propagation code)"))
    add(check("S2_soft_box_heavy_shift_inside_allowance", soft_max < 1, 8, F(soft_max), 1.0,
              "exact pi_t x (native N44 - independent) one-loop difference of the two 1 TeV soft boxes (heavy D613, D621), "
              "eps^0, as a fraction of the corrected class (a) total allowance"))

    # ------------------------------------------------------------------ identities: poles and Coulomb phase
    worst_uv = D0
    for b in BLOCKS:
        born = Decimal(pv["events"][b[0]]["scales"][b[1]]["born_colour_summed"])
        k2 = (16 * N.PI * N.PI) ** 2
        p3 = 2 * tot[(b, "b_partners_12")][-3].re
        pg = 2 * tot[(b, "b_gluon_plus_ghost_bubbles")][-2].re
        worst_uv = max(worst_uv, abs(p3 - (-Decimal(4) / 9 * born / k2)) / abs(Decimal(4) / 9 * born / k2),
                       abs(pg - (-Decimal(40) / 3 * born / k2)) / abs(Decimal(40) / 3 * born / k2))
    add(check("I1_uv_ir_pole_identities", worst_uv < Decimal("1e-14"), 8, F(worst_uv), 1e-14,
              "2Re eps^-3 of the 12 = -(4/9) Born/(16pi^2)^2 (Abelian vertex double pole x top-bubble UV pole) and "
              "2Re eps^-2 of the 8 gluon+ghost chains = -(40/3) Born/(16pi^2)^2 (Z3 poles), 4 blocks"))
    worst_c, rows = D0, {}
    for b in BLOCKS:
        p = pts[b[0]]["momenta_GeV"]
        K = [Decimal(p[2][i]) + Decimal(p[3][i]) for i in range(4)]
        K2 = K[0] * K[0] - K[1] * K[1] - K[2] * K[2] - K[3] * K[3]
        beta = (1 - 4 * ev_par[b[0]]["m2"] / K2).sqrt()            # top velocity in the t tbar rest frame
        vrel = 2 * beta / (1 + beta * beta)                         # relative velocity of t and tbar
        if v == "coulomb_with_beta":                                # negative control: the top velocity instead of v_rel
            vrel = beta
        for meas in MEAS:
            a = tot[(b, "a_top_current_11")] if meas == "raw" else to_exp(tot[(b, "a_top_current_11")], ORD_A)
            bb = tot[(b, "b_partners_12")] if meas == "raw" else to_exp(tot[(b, "b_partners_12")], ORD_B)
            rat = a[-2].im / bb[-3].re
            r = abs(rat - N.PI / vrel) / (N.PI / vrel)
            rows["%s_%s_%s" % (b[0], b[1], meas)] = F(r)
            worst_c = max(worst_c, r)
    add(check("I2_coulomb_phase_identity", worst_c < Decimal("5e-12"), 8, F(worst_c), 5e-12,
              "2Im eps^-2 of the 11 / 2Re eps^-3 of the 12 = pi / v_rel, v_rel = 2 beta/(1 + beta^2) the t tbar relative velocity "
              "(colour-octet Coulomb phase), "
              "2 events x 2 scales x 2 measures", rows=rows))

    # ------------------------------------------------------------------ scale transport (decimal, of the stored values)
    trans = {}
    worst_b, worst_a9, worst_a_soft = D0, D0, D0
    for ev in EVENTS:
        L = 2 * (pis[(ev, "mu2_1")]["mu2"] / pis[(ev, "mu_mt")]["mu2"]).ln()
        for gid in A_IDS + B_IDS:
            o = ORD_A if gid in A_IDS else ORD_B
            for meas in MEAS:
                hi_, lo_ = G[((ev, "mu_mt"), gid)]["A"], G[((ev, "mu2_1"), gid)]["A"]
                if meas == "exp":
                    hi_, lo_ = to_exp(hi_, o), to_exp(lo_, o)
                sgn = -1 if v == "transport_wrong_sign" else 1
                r = relmax(transport(hi_, L * sgn, o), lo_, o)
                trans[(ev, gid, meas)] = r
                if gid in B_IDS:
                    worst_b = max(worst_b, r)
                elif ev == "authors" and cls[gid]["light_name"] in ("D125", "D126"):
                    worst_a_soft = max(worst_a_soft, r)
                else:
                    worst_a9 = max(worst_a9, r)
    add(check("T1_scale_transport_class_b", worst_b < Decimal("1e-14"), 12 * 2 * 2 * 6, F(worst_b), 1e-14,
              "class (b): mu = m_t values x (1/m_t^2)^{2 eps} = mu^2 = 1 values, 12 graphs x 2 events x 2 measures, eps^-4..eps^1"))
    add(check("T2_scale_transport_class_a_except_1TeV_soft_boxes", worst_a9 < Decimal("1e-14"), (11 * 2 - 2) * 2 * 5, F(worst_a9), 1e-14,
              "class (a): the same test for the 11 graphs at 500 GeV and 9 at 1 TeV, eps^-4..eps^0"))
    # the two 1 TeV soft boxes: report, and trace the failure to the stored public light values
    # the eps^-2 pole of a class (a) graph is scale independent (its eps^-4 and eps^-3 vanish analytically), so the
    # stored public light values at mu = m_t and mu^2 = 1 must agree there; the heavy graphs inherit any mismatch via R
    pole_mis, others = {}, D0
    n_pole = 0
    for ev in EVENTS:
        for g in A_IDS:
            nm = cls[g]["light_name"]
            lid = cls[g]["light_id"]
            hi_ = ser_from_pairs(tc["events"][ev]["mu_mt"]["graphs"][lid]["raw"])
            lo_ = ser_from_pairs(tc["events"][ev]["mu2_1"]["graphs"][lid]["raw"])
            if lo_[-2].abs() < Decimal("1e-6") * max(lo_[o].abs() for o in ORD_A):
                continue        # D042: its eps^-2 coefficient vanishes (round-off level), no relative test
            n_pole += 1
            r = (hi_[-2] - lo_[-2]).abs() / lo_[-2].abs()
            if ev == "authors" and nm in ("D125", "D126"):
                pole_mis[nm] = {"public_light_eps-2_mu_mt_minus_mu2_1_abs_doubled": F(2 * (hi_[-2] - lo_[-2]).abs()), "relative": F(r),
                                "heavy_sibling": cls[g]["name"]}
            else:
                others = max(others, r)
    soft_min = min(Decimal(repr(x["relative"])) for x in pole_mis.values())
    add(check("T3_1TeV_soft_boxes_traced_to_stored_light_values", worst_a_soft > Decimal("1e-14") and soft_min > 100 * others,
              n_pole, {"heavy_D613_D621_transport_max_rel": F(worst_a_soft), "light_D125_D126_eps-2_min_rel": F(soft_min),
                       "other_light_graphs_eps-2_max_rel": F(others)}, "soft boxes > 100 x others",
              "heavy D613/D621 at 1 TeV miss the transport test (T2 threshold 1e-14); the stored public light siblings D125/D126 at "
              "1 TeV already differ between the two scales at the scale-independent eps^-2 pole, > 100 times more than the other "
              "light graphs (D042 skipped: its eps^-2 vanishes)", public_light_eps_m2=pole_mis))
    notes_t = {"light_eps-2_other_graphs_max_rel": F(others)}

    # ------------------------------------------------------------------ native cross-check (from the shipped runs)
    nsum = {}
    nruns = dict(nat["runs"])
    if v == "native_without_fix":       # negative control: the public-logarithm runs in place of the corrected ones
        nruns = {k: (nat["runs"][k.replace("causal", "public")] if k.endswith("causal") else r) for k, r in nruns.items()}
    if v == "native_fix_in_both":       # negative control: the corrected runs in place of the public-logarithm ones
        nruns = {k: (nat["runs"][k.replace("public", "causal")] if k.endswith("public") else r) for k, r in nruns.items()}
    for key, run in nruns.items():
        part, ev, fx = key.split("-")
        worst_by_order = {}
        n = 0
        for mu, scx in run["scales"].items():
            sc = "mu_mt" if Decimal(mu) > Decimal("1.5") else "mu2_1"
            for gid, g in scx["graphs"].items():
                o = ORD_A if part == "a" else ORD_B
                A = G[((ev, sc), gid)]["A"]
                Cn = ser_from_pairs(g["complex_raw"][:len(o)], half=False)
                den = max(A[k].abs() for k in o)
                for k in o:
                    worst_by_order[k] = max(worst_by_order.get(k, D0), (Cn[k] - A[k]).abs() / den)
                    n += 1
        nsum[key] = {"max_rel_by_order": {str(k): F(x) for k, x in sorted(worst_by_order.items())},
                     "max_rel": F(max(worst_by_order.values())), "compared": n,
                     "affected_nodes": run.get("causal_log_nodes_re_negative_im_nonnegative"),
                     "heavy_blocks_relabelled": run["heavy_blocks_relabelled"], "wall_s": run["seconds"]["wall"]}
    fixed = max(nsum[k]["max_rel"] for k in nsum if k.endswith("causal"))
    unfixed_min = min(nsum[k]["max_rel"] for k in nsum if k.endswith("public"))
    add(check("X1_native_with_causal_log_fix", fixed < 1e-12, sum(nsum[k]["compared"] for k in nsum if k.endswith("causal")), fixed, 1e-12,
              "native route C (public block drivers, fresh massive-bubble kernel N = 80, corrected logarithm) vs route A, "
              "23 graphs x 4 blocks (class a eps^-4..eps^0, class b eps^-4..eps^1)"))
    add(check("X2_native_without_fix_shows_the_defect", unfixed_min > 1e-9, sum(nsum[k]["compared"] for k in nsum if k.endswith("public")),
              unfixed_min, ">1e-9 expected",
              "the same runs with the public sectors.py: every run misses route A by > 1e-9 (largest 2e-8), the branch-cut defect"))

    # ------------------------------------------------------------------ input-mass sensitivity at 1 TeV (bubble part)
    s = ev_par["authors"]["s"]
    m175 = Decimal(175) * Decimal(175)
    mu2_1t = pis[("authors", "mu_mt")]["mu2"]
    R175 = N.ratio(N.pi_top(s, m175, mu2_1t, hi=7), N.pi_light(s, mu2_1t, hi=7), hi=7)
    dR = {k: R175[k] - pis[("authors", "mu_mt")]["R"][k] for k in R175}
    mass_sens = {}
    for nm in ("a_top_current_11", "b_partners_12"):
        o = ORD_A if nm.startswith("a") else ORD_B
        Lsum = {k: sum((G[(("authors", "mu_mt"), i)]["L"][k] for i in SEL[nm]), C()) for k in range(-4, 1)}
        d = conv(dR, Lsum, [0])
        mass_sens[nm] = [F(2 * abs(d[0].re)), F(2 * abs(d[0].im))]
    ps = psens["authors1tev_mu=mt_raw"]["authors1tev_exact_mt175_and_mu2_30625_raw"]["abs_diff"]["0"]

    # ------------------------------------------------------------------ assemble the document
    def block_name(b):
        return "%s_%s" % b

    graphs = {}
    for gid in A_IDS + B_IDS:
        x = cls[gid]
        part = "a" if gid in A_IDS else "b"
        o = ORD_A if part == "a" else ORD_B
        row = {"name": x["name"], "class": part, "group": x["group"], "spine": x["spine"], "weight": x["weight"],
               "light_sibling": x["light_id"], "light_sibling_name": x["light_name"], "values": {}}
        pvg = pv["events"]["archived"]["scales"]["mu_mt"]["graphs"][gid]
        if part == "a":
            row["top_word"] = pvg["top_word"]
            row["kappa"] = pvg["kappa"]
        else:
            row["born_diagram"] = pvg["born_diagram"]
        for b in BLOCKS:
            A = G[(b, gid)]["A"]
            ent = {"raw": [pair2(A[k]) for k in o], "exp": [pair2(z) for z in (to_exp(A, o)[k] for k in o)],
                   "route_B_minus_A_rel": F(per_graph_ab[(b[0], b[1], gid)])}
            if part == "a":
                ent["allowance"] = {meas: [[F(y) for y in pg_allow[(b, meas, gid)][k]] for k in o] for meas in MEAS}
            row["values"][block_name(b)] = ent
        graphs[gid] = row

    selections = {}
    for b in BLOCKS:
        sb_ = {}
        for nm, ids in SEL.items():
            o = sel_orders(ids)
            T = tot[(b, nm)]
            ent = {"graphs": len(ids), "orders": o, "raw": [pair2(T[k]) for k in o],
                   "exp": [pair2(z) for z in (to_exp(T, o)[k] for k in o)]}
            if nm == "a_top_current_11":
                ent["allowance"] = {meas: [[F(y) for y in em[b][meas][k]["modelled_absolute_error"]] for k in o] for meas in MEAS}
                ent["allowance_kind"] = "empirical internal-convergence allowance (corrected), not a rigorous bound"
            elif nm.startswith("b_"):
                ent["delta"] = {meas: [[F(y) for y in b_delta(nm, b, meas)[k]] for k in o] for meas in MEAS}
                ent["delta_kind"] = "max(|route A - route B|, 3e-15 x largest physical coefficient), componentwise"
            else:   # all_23: the class (a) allowance plus the class (b) delta, componentwise and linearly
                ent["allowance"] = {meas: [[F(em[b][meas][k]["modelled_absolute_error"][i] + b_delta("b_partners_12", b, meas)[k][i]) for i in (0, 1)] for k in o] for meas in MEAS}
                ent["allowance_kind"] = "class (a) allowance + class (b) delta, componentwise"
            ent["route_B_minus_A_abs_eps0_raw"] = [F(2 * abs((tot[(b, nm, "B")][0] - T[0]).re)), F(2 * abs((tot[(b, nm, "B")][0] - T[0]).im))]
            sb_[nm] = ent
        selections[block_name(b)] = sb_

    error_model = {}
    for b in BLOCKS:
        error_model[block_name(b)] = {meas: {str(o): {"modelled_absolute_error": [F(y) for y in em[b][meas][o]["modelled_absolute_error"]],
                                                     "dominant_term": em[b][meas][o]["dominant_term"],
                                                     "terms": {k: [F(y) for y in t] for k, t in em[b][meas][o]["terms"].items()},
                                                     "producer_quoted": quoted[b][meas][str(o)]}
                                              for o in ORD_A} for meas in MEAS}

    events = {}
    for ev in EVENTS:
        e = pv["events"][ev]
        events[ev] = {"sqrt_s_GeV": F(ev_par[ev]["s"].sqrt()), "s_GeV2": F(ev_par[ev]["s"]), "mt_GeV": e["mt_GeV"], "mh_GeV": e["mh_GeV"],
                      "momenta_GeV": e["momenta_GeV"], "born_colour_summed_GeV-2": e["scales"]["mu_mt"]["born_colour_summed"],
                      "mu2_GeV2": {sc: e["scales"][sc]["mu2_GeV2"] for sc in SCALES},
                      "beta_top": F((1 - 4 * ev_par[ev]["m2"] / ev_par[ev]["s"]).sqrt())}
    events["authors"]["mass_convention"] = ("binary64 values stored with the event: m_t = 175.00000000000017 GeV, "
                                            "m_H = 124.99999999999945 GeV, mu^2 = m_t^2 = 30625.00000000006 GeV^2 (not rounded)")
    pi_out = {block_name(b): {"pi_top_raw": {str(k): pis[b]["pt"][k].pair() for k in range(-1, 4)},
                              "pi_light_raw": {str(k): pis[b]["pl"][k].pair() for k in range(-1, 4)},
                              "R_top_over_light": {str(k): pis[b]["R"][k].pair() for k in range(0, 6)}} for b in BLOCKS}

    doc = {
        "schema": "qqbar-heavy-bubble-chains/results/1",
        "title": "q qbar -> t tbar H, two loops, n_l^0 cell: the 23 single-heavy top-bubble chains (bare, Feynman gauge)",
        "status": "first bare two-loop values in the quark-channel n_l^0 cell; a Feynman-gauge, gauge-dependent subset of "
                  "23 graphs; added to nothing; the cell stays open",
        "observable": "bare 2 sum_{h,c} B^* M_G as [2Re, 2Im] in GeV^-2; 16 four-dimensional external helicities and explicit "
                      "SU(3) colours summed, no initial-state average; one closed top quark (n_h = 1), no closed light quark",
        "conventions": {"scheme": "'t Hooft-Veltman, D = 4 - 2 eps inside loops", "gauge": "Feynman gauge with Faddeev-Popov ghosts",
                        "couplings": "g_s = |g_Htt| = 1, i M = sum of diagrams, +i0",
                        "renormalisation": "bare: no counterterm, no LSZ factor, no IR subtraction",
                        "raw_measure": "(mu^2)^eps/(16 pi^2) d^Dk/(i pi^{D/2}) per loop (no (4 pi)^eps)",
                        "exp_measure": "raw x exp(2 gamma_E eps)",
                        "top_mass": "on-shell m_t of the event in the bubble and on the open line (bare)",
                        "released_orders": {"class_a_and_all_23": "eps^-4..eps^0", "class_b": "eps^-4..eps^1"},
                        "withheld": "eps^1 of all 11 class (a) graphs and of every selection containing them"},
        "events": events,
        "census": {k: cen[k] for k in ("single_heavy_total", "partition_of_156", "class_size", "class_spines", "public_light_siblings",
                                       "full_inventory", "inputs_sha256_uncompressed")},
        "census_all_156": cen["all_156"],
        "vacuum_polarisation": pi_out,
        "graphs": graphs,
        "selections": selections,
        "class_a_error_model": error_model,
        "class_a_error_model_notes": {
            "definition": "componentwise max over: signed grid (N44 - N34) + contour (N34 lam4 - N34) variation; N52 lam6 and box-range 3.6 "
                          "displacements; route A minus N44 route B; the light release's COLLIER and independent-eps^1 terms through |R_j|; "
                          "at mu^2 = 1 the triangle transport of the mu = m_t grid+contour term. Heavy variations = R x light variations "
                          "(R common to all 11 graphs). All terms in units of 2<B|M2>.",
            "correction": "the producer's assembly formed the variation terms from un-doubled <B|M2> run totals and mixed them with doubled "
                          "light terms; here every term is doubled; the quoted totals at eps^-1..eps^0 grow by exactly 2",
            **notes},
        "class_b_precision": {
            "route_B_vs_A_max_rel_per_graph": F(rel_ab["b"]),
            "review_feynman_rules_max_rel_per_graph": rev["class_b_feynman_rules_max_rel_per_graph_eps_m4_to_1"],
            "floor_rel": F(B_FLOOR_REL),
            "input_mass_sensitivity_1TeV_mu_mt_raw_eps0": {
                "bubble_part_exact_mt_175_2Re_2Im": mass_sens["b_partners_12"],
                "born_and_kinematics_part_of_light_siblings_2Re_2Im_from_partner_package": ps,
                "class_a_bubble_part_2Re_2Im": mass_sens["a_top_current_11"],
                "note": "shift of eps^0 (raw, mu = m_t) if m_t = 175 GeV exactly; not part of delta or of the allowance"}},
        "soft_box_1TeV": {"method": "one-loop difference (native N44 - independent) of the two soft boxes D125, D126 at 1 TeV, mu = m_t, eps^-1..eps^1, "
                                    "from benchmarks/qqbar-bridge-soft-box-check; times pi_t (heavy D613, D621) and pi_l (light check); "
                                    "transported exactly to mu^2 = 1; exp by exp(2 gamma_E eps)",
                          "blocks": soft, "max_ratio_heavy_shift_to_allowance": F(soft_max)},
        "scale_transport": {"class_b_max_rel": F(worst_b), "class_a_9_plus_11_max_rel": F(worst_a9),
                            "class_a_1TeV_soft_boxes_D613_D621_max_rel": F(worst_a_soft),
                            "per_graph_1TeV_soft_boxes": {cls[g]["name"]: max(F(trans[("authors", g, m)]) for m in MEAS)
                                                          for g in A_IDS if cls[g]["light_name"] in ("D125", "D126")},
                            "public_light_eps-2": pole_mis, **notes_t},
        "native_crosscheck": {"used_for_central_values": False, "runs": nsum,
                              "statement": "route C evaluates the 23 heavy routes with the public block drivers; it needs the block-label patch "
                                           "native/heavy_blocks.py; the fresh massive-bubble kernel of the public sectors.py has a branch-cut defect "
                                           "(native/causal_log.py); no central value uses route C"},
        "review": {"verdict": rev["verdict"], "review_file_sha256": rev["review_file_sha256"],
                   "class_a_ratio_route_max_rel_eps_m4_to_0": rev["class_a_ratio_route_max_rel_eps_m4_to_0"],
                   "class_b_feynman_rules_max_rel": rev["class_b_feynman_rules_max_rel_per_graph_eps_m4_to_1"],
                   "class_a_direct_D700_D722_eps1_rel_raw": rev["class_a_direct_D700_D722_eps1_rel_raw"]},
        "checks": checks,
    }
    return doc


def _fact(n):
    f = D1
    for i in range(2, n + 1):
        f *= i
    return f


def dumps(doc):
    return json.dumps(doc, indent=1, ensure_ascii=False) + "\n"


if __name__ == "__main__":
    doc = compute()
    bad = [k for k, c in doc["checks"].items() if not c["pass"]]
    text = dumps(doc)
    if "--check" in sys.argv:
        same = OUT.read_text() == text
        print("results.json rebuilt byte for byte:", same, "| failed checks:", bad)
        sys.exit(0 if same and not bad else 1)
    if OUT.exists():
        raise SystemExit("results.json exists; use --check")
    OUT.write_text(text)
    print("wrote results.json; failed checks:", bad)
