"""Release analysis of the 24 class-D boxes, Python standard library only (shared by build.py and verify.py).

Everything in results.json is a deterministic function of the shipped runs (fixtures/runs), the producer's original
files (fixtures/legacy) and the review's raw tables (fixtures/review), plus three binary64 constants stored in
results.json (2 gamma_E and 2 ln(mu^2/m_t^2) per event) so that no libm difference can change a bit.

Published numbers ("values"): [2Re, 2Im] := [Re, Im] of 2<B|M2> (16 helicities, unaveraged, GeV^-2), per Laurent
order eps^-2, eps^-1, eps^0, for raw|exp x mu=m_t|mu^2=1 GeV^2.  The central is the mu = m_t raw production run
(calibrated numerator probe m_t); the other three are exact real-linear maps of it:
    scale  (mu^2/m_t^2)^{2 eps}:  c'_-2 = c_-2,  c'_-1 = c_-1 + a c_-2,  c'_0 = c_0 + a c_-1 + a^2/2 c_-2,  a = 2 ln(mu^2/m_t^2)
    measure e^{2 gamma_E eps}:   the same with a -> b = 2 gamma_E.
Allowances (componentwise, never complex moduli, never cancelling): at raw mu = m_t the linear sum of
    reroute |k->k+p3 - central|, quadrature_n56, numerator_step |2 m_t probe - central|, numerator_direction |rotated
    probe - central|, scalar_pv (max |COLLIER COLI or DD - central|), numerical_stack |same job under an alternate
    Python/numpy/mpmath stack - central|, rounding 64 u sum_h |helicity term|, and for an
    analytic-zero cell zero_dust = |computed value|;
propagated with |M| (absolute matrix entries) plus 8 u |M| |c| for the map's own rounding.  Subsets add values and
allowances linearly in census order (shared inputs: no cancellation).
"""
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"
POINTS = ("archived", "authors1TeV")
ORD = ("-2", "-1", "0")
COMB = ("raw_mu_mt", "exp_mu_mt", "raw_mu2_1", "exp_mu2_1")
CMP = ("2Re", "2Im")
U = 2.0 ** -53
FAMILIES = ("1t3g", "2t2g_div", "2t2g_fin", "3t1g")
# analytic zeros at raw mu = m_t per family and order: (2Re, 2Im)
ZERO_RULES = {
    "1t3g": {"-2": (False, True), "-1": (False, False), "0": (False, False)},
    "2t2g_div": {"-2": (False, True), "-1": (False, True), "0": (False, True)},
    "2t2g_fin": {"-2": (True, True), "-1": (True, True), "0": (False, True)},
    "3t1g": {"-2": (True, True), "-1": (False, False), "0": (False, False)},
}
ZERO_REASONS = {
    "1t3g eps^-2 2Im": "the soft-collinear double pole is the real eikonal C0 pole -1/(2(m^2-Q^2)) times a tree with the "
                       "real closed-top current; no absorptive part at eps^-2",
    "2t2g all 2Im": "no s34 cut through the box (one massive and one massless line in every channel cut above "
                    "threshold is absent) and the closed top has Delta > 0: every integral is real",
    "2t2g_fin eps^-2, eps^-1": "q attaches at the three-gluon vertex: no soft or collinear region, UV finite (rank <= 3, "
                               "4 propagators)",
    "3t1g eps^-2": "one massless gluon between two massive tops: soft-massive single pole only",
}
COMPONENTS = ("reroute", "quadrature_n56", "numerator_step", "numerator_direction", "scalar_pv", "numerical_stack",
              "rounding", "zero_dust")
REFTOP_COMPONENTS = ("reroute", "numerator_step", "rounding", "zero_dust", "quadrature_n56", "numerator_direction",
                     "scalar_pv", "numerical_stack")   # the last four are the primary gauge's absolute values (borrowed)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def gz(path):
    return json.loads(gzip.decompress(Path(path).read_bytes()))


def run(name, store=None):
    if store is not None and name in store:
        return store[name]
    return gz(FIX / "runs" / f"{name}.json.gz")


# ------------------------------------------------------------------------------------------------ linear maps
def lmat(a):
    return [[1.0, 0.0, 0.0], [a, 1.0, 0.0], [a * a / 2, a, 1.0]]


def mmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def mabs(A):
    return [[abs(x) for x in r] for r in A]


def apply(M, v):
    return [sum(M[i][j] * v[j] for j in range(3)) for i in range(3)]


def maps(consts, point):
    """(M, |M|-propagator) per combination; |M| for the composite exp o scale is |E| |T| (no cancellation)."""
    b = consts["two_gamma_E"]
    a = consts["two_ln_mu2_over_mt2"][point]
    I = lmat(0.0)
    E, T = lmat(b), lmat(a)
    return {"raw_mu_mt": (I, I), "exp_mu_mt": (E, mabs(E)), "raw_mu2_1": (T, mabs(T)),
            "exp_mu2_1": (mmul(E, T), mmul(mabs(E), mabs(T)))}


# ------------------------------------------------------------------------------------------------ helpers
def family(g):
    c = g["class"]
    if c == "D_box_1t3g":
        return "1t3g"
    if c == "D_box_3t1g":
        return "3t1g"
    return "2t2g_fin" if g["q_attaches_box_at"] == "V_36" else "2t2g_div"


def cvec(rec, tag="raw"):
    """{'2Re': [c-2, c-1, c0], '2Im': [...]} from a run graph/subset record."""
    return {"2Re": [rec[tag][o][0] for o in ORD], "2Im": [rec[tag][o][1] for o in ORD]}


def absdiff(a, b):
    return {c: [abs(x - y) for x, y in zip(a[c], b[c])] for c in CMP}


def vmax(*vs):
    return {c: [max(v[c][i] for v in vs) for i in range(3)] for c in CMP}


def vadd(*vs):
    return {c: [sum(v[c][i] for v in vs) for i in range(3)] for c in CMP}


def rounding_floor(rec, tag="raw"):
    hel = rec["helicity_" + tag]
    return {c: [64 * U * sum(abs(h[o][k]) for h in hel) for o in ORD] for k, c in enumerate(CMP)}


def zero_mask(fam):
    return {c: [ZERO_RULES[fam][o][k] for o in ORD] for k, c in enumerate(CMP)}


def mask_through(M, mask):
    """A transported cell is an analytic zero iff every order feeding it (nonzero M entry) is."""
    return {c: [all(mask[c][j] for j in range(3) if M[i][j] != 0.0) for i in range(3)] for c in CMP}


def census():
    return json.loads((FIX / "census24.json").read_text())["routes"]


def furry_pairs():
    groups = {}
    for r in census():
        k = (r["class"], json.dumps(r["second_loop_legs"]), json.dumps(r["second_loop_vertices"]),
             json.dumps(r["closed_top_externals"]), json.dumps(r["closed_top_gluon_lines"]))
        groups.setdefault(k, []).append(r["name"])
    return [v for v in groups.values()]


# ------------------------------------------------------------------------------------------------ per event
def event(point, consts, store=None):
    R = {t: run(f"production-{point}-{t}", store) for t in
         ("mt", "mt-shiftp3", "mt-n56", "mt-step2mt", "mt-skew", "mt-coli", "mt-dd", "mt-reftop",
          "mt-reftop-shiftp3", "mt-reftop-step2mt", "mt-altstack")}
    mp = maps(consts, point)
    names = [r["name"] for r in census()]
    graphs, out = {}, {}
    for nm in names:
        g = R["mt"]["graphs"][nm]
        fam = family(g)
        c = cvec(g)
        comp = {"reroute": absdiff(cvec(R["mt-shiftp3"]["graphs"][nm]), c),
                "quadrature_n56": absdiff(cvec(R["mt-n56"]["graphs"][nm]), c),
                "numerator_step": absdiff(cvec(R["mt-step2mt"]["graphs"][nm]), c),
                "numerator_direction": absdiff(cvec(R["mt-skew"]["graphs"][nm]), c),
                "scalar_pv": vmax(absdiff(cvec(R["mt-coli"]["graphs"][nm]), c), absdiff(cvec(R["mt-dd"]["graphs"][nm]), c)),
                "numerical_stack": absdiff(cvec(R["mt-altstack"]["graphs"][nm]), c),
                "rounding": rounding_floor(g)}
        zm = zero_mask(fam)
        comp["zero_dust"] = {cc: [abs(c[cc][i]) if zm[cc][i] else 0.0 for i in range(3)] for cc in CMP}
        tot = vadd(*[comp[k] for k in COMPONENTS])
        # reference-dependence diagnostic block (explicit top-momentum reference)
        gr = R["mt-reftop"]["graphs"][nm]
        cr = cvec(gr)
        compr = {"reroute": absdiff(cvec(R["mt-reftop-shiftp3"]["graphs"][nm]), cr),
                 "numerator_step": absdiff(cvec(R["mt-reftop-step2mt"]["graphs"][nm]), cr),
                 "rounding": rounding_floor(gr),
                 "zero_dust": {cc: [abs(cr[cc][i]) if zm[cc][i] else 0.0 for i in range(3)] for cc in CMP},
                 "quadrature_n56": comp["quadrature_n56"], "numerator_direction": comp["numerator_direction"],
                 "scalar_pv": comp["scalar_pv"], "numerical_stack": comp["numerical_stack"]}
        totr = vadd(*[compr[k] for k in REFTOP_COMPONENTS])
        rec = {"id": g["id"], "class": g["class"], "family": fam, "open_line_gluon": g["j_open_line_gluon"],
               "q_attaches_box_at": "ggg" if g["q_attaches_box_at"] == "V_36" else "ttg",
               "values": {}, "allowance": {}, "exact_zero": {}, "allowance_components_raw_mu_mt": comp,
               "ref_top": {"values": {}, "allowance": {}, "allowance_components_raw_mu_mt": compr}}
        for cb in COMB:
            M, A = mp[cb]
            rec["values"][cb] = {cc: apply(M, c[cc]) for cc in CMP}
            rec["allowance"][cb] = {cc: [x + 8 * U * y for x, y in zip(apply(A, tot[cc]), apply(A, [abs(v) for v in c[cc]]))]
                                    for cc in CMP}
            rec["exact_zero"][cb] = mask_through(M, zm)
            rec["ref_top"]["values"][cb] = {cc: apply(M, cr[cc]) for cc in CMP}
            rec["ref_top"]["allowance"][cb] = {cc: [x + 8 * U * y for x, y in zip(apply(A, totr[cc]), apply(A, [abs(v) for v in cr[cc]]))]
                                               for cc in CMP}
        graphs[nm] = rec
    out["graphs"] = graphs
    # subsets (bookkeeping only; none is gauge invariant)
    subs = {"all24": names}
    for nm in names:
        fam = graphs[nm]["family"]
        subs.setdefault(fam, []).append(nm)
        if fam.startswith("2t2g"):
            subs.setdefault("2t2g", []).append(nm)
        subs.setdefault("open_" + graphs[nm]["open_line_gluon"], []).append(nm)
    S = {}
    for s, mem in subs.items():
        rec = {"graphs": mem, "values": {}, "allowance": {}, "exact_zero": {}, "ref_top": {"values": {}, "allowance": {}}}
        for cb in COMB:
            for key in ("values", "allowance"):
                rec[key][cb] = {cc: [sum(graphs[n][key][cb][cc][i] for n in mem) for i in range(3)] for cc in CMP}
                rec["ref_top"][key][cb] = {cc: [sum(graphs[n]["ref_top"][key][cb][cc][i] for n in mem) for i in range(3)]
                                           for cc in CMP}
            rec["exact_zero"][cb] = {cc: [all(graphs[n]["exact_zero"][cb][cc][i] for n in mem) for i in range(3)] for cc in CMP}
        S[s] = rec
    out["subsets"] = S
    return out, R


# ------------------------------------------------------------------------------------------------ checks
def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def cell_iter():
    for cb in COMB:
        for cc in CMP:
            for i, o in enumerate(ORD):
                yield cb, cc, i, o


def check_event(point, ev, R, consts, store=None):
    """Numerical cross-checks that are not used to build the allowances; each returns worst ratios."""
    mp = maps(consts, point)
    C = {}
    G = ev["graphs"]
    # fresh mu^2 = 1 runs and the in-run exp measure against the exact maps of the central.  The fresh mu^2 = 1 run is
    # a second, independently rounded computation (log-enhanced PV coefficients, Gram-amplified at 1 TeV): it carries
    # its own empirical allowance (rerouting, COLLIER COLI/DD, rounding), measured exactly like the central's; the
    # test is |fresh - mapped| <= allowance(mapped) + allowance(fresh).  The ratio against allowance(mapped) alone is
    # reported too.  The in-run exp at mu = m_t is the same computation times exact series: allowance(mapped) only.
    mu1 = run(f"production-{point}-mu1", store)
    mu1v = {t: run(f"production-{point}-mu1-{t}", store) for t in ("shiftp3", "coli", "dd")}

    def fresh_allowance(nm, tag):
        c = cvec(mu1["graphs"][nm], tag)
        comp = [absdiff(cvec(mu1v["shiftp3"]["graphs"][nm], tag), c),
                vmax(absdiff(cvec(mu1v["coli"]["graphs"][nm], tag), c), absdiff(cvec(mu1v["dd"]["graphs"][nm], tag), c)),
                rounding_floor(mu1["graphs"][nm], tag)]
        return vadd(*comp)

    fresh = {"raw_mu2_1": (mu1, "raw", True), "exp_mu2_1": (mu1, "exp", True), "exp_mu_mt": (R["mt"], "exp", False)}
    for cb, (rr, tag, own) in fresh.items():
        worst, worst_alone = (0.0, None), (0.0, None)
        for nm, g in G.items():
            fv = cvec(rr["graphs"][nm], tag)
            fa = fresh_allowance(nm, tag) if own else None
            for cc in CMP:
                for i in range(3):
                    d = abs(fv[cc][i] - g["values"][cb][cc][i])
                    a = g["allowance"][cb][cc][i]
                    r1 = d / a if a > 0 else (0.0 if d == 0 else float("inf"))
                    if r1 > worst_alone[0]:
                        worst_alone = (r1, [nm, cc, ORD[i], d, a])
                    a2 = a + (fa[cc][i] if own else 0.0)
                    r = d / a2 if a2 > 0 else (0.0 if d == 0 else float("inf"))
                    if r > worst[0]:
                        worst = (r, [nm, cc, ORD[i], d, a, a2 - a])
        C[f"fresh_{cb}_vs_mapped_central_over_allowance"] = worst
        C[f"fresh_{cb}_vs_mapped_central_over_mapped_allowance_alone"] = worst_alone
    # explicit top-momentum reference: fresh mu^2 = 1 against its own map (fresh-run allowance borrowed from the primary
    # gauge's fresh run: rerouting/COLLIER at mu^2 = 1 were run for the primary reference only)
    rr = run(f"production-{point}-mu1-reftop", store)
    worst = (0.0, None)
    for nm, g in G.items():
        fv = cvec(rr["graphs"][nm])
        fa = fresh_allowance(nm, "raw")
        for cc in CMP:
            for i in range(3):
                d = abs(fv[cc][i] - g["ref_top"]["values"]["raw_mu2_1"][cc][i])
                a = g["ref_top"]["allowance"]["raw_mu2_1"][cc][i] + fa[cc][i]
                r = d / a if a > 0 else (0.0 if d == 0 else float("inf"))
                if r > worst[0]:
                    worst = (r, [nm, cc, ORD[i], d, a])
    C["fresh_ref_top_raw_mu2_1_vs_mapped_over_allowance"] = worst
    # precision: allowance relative to the modulus of the complex coefficient (non-zero cells, raw mu = m_t)
    worst = (0.0, None)
    for nm, g in G.items():
        for i in range(3):
            re, im = g["values"]["raw_mu_mt"]["2Re"][i], g["values"]["raw_mu_mt"]["2Im"][i]
            mod = (re * re + im * im) ** 0.5
            for cc in CMP:
                if g["exact_zero"]["raw_mu_mt"][cc][i]:
                    continue
                r = g["allowance"]["raw_mu_mt"][cc][i] / mod
                if r > worst[0]:
                    worst = (r, [nm, cc, ORD[i]])
    C["worst_allowance_over_complex_modulus_raw_mu_mt"] = worst
    # analytic-zero cells: computed dust in units of u x the graph's largest helicity-summed |term| (any order)
    worst = (0.0, None)
    for nm, g in G.items():
        hel = R["mt"]["graphs"][nm]["helicity_raw"]
        scale = max(sum(abs(h[o][k]) for h in hel) for o in ORD for k in (0, 1))
        for cc in CMP:
            for i in range(3):
                if g["exact_zero"]["raw_mu_mt"][cc][i]:
                    d = abs(g["values"]["raw_mu_mt"][cc][i])
                    r = d / (U * scale)
                    if r > worst[0]:
                        worst = (r, [nm, cc, ORD[i], d, scale])
    C["worst_zero_dust_in_u_of_graph_scale"] = worst
    # Furry partners
    worst = (0.0, None)
    groups = furry_pairs()
    C["furry_group_sizes"] = sorted(len(g) for g in groups)
    for grp in groups:
        if len(grp) != 2:
            continue
        a, b = grp
        for cc in CMP:
            for i in range(3):
                x, y = G[a]["values"]["raw_mu_mt"][cc][i], G[b]["values"]["raw_mu_mt"][cc][i]
                al = G[a]["allowance"]["raw_mu_mt"][cc][i] + G[b]["allowance"]["raw_mu_mt"][cc][i]
                r = abs(x - y) / al if al > 0 else (0.0 if x == y else float("inf"))
                if r > worst[0]:
                    worst = (r, [a, b, cc, ORD[i], abs(x - y)])
    C["furry_partner_difference_over_allowance"] = worst
    # closed current, Born, doubled convention
    C["closed_current"] = R["mt"]["checks"]["closed_current"]
    C["born_sum_h_BdagGB"] = R["mt"]["born_sum_h_BdagGB"]
    doubled = all(2 * rr2["graphs"][nm]["undoubled_" + t][o][k] == rr2["graphs"][nm][t][o][k]
                  for rr2 in list(R.values()) + [run(f"production-{point}-mu1", store)]
                  for nm in rr2["graphs"] for t in ("raw", "exp") for o in ORD for k in (0, 1))
    C["published_pair_is_exactly_twice_undoubled_interference"] = doubled
    return C


def consts_from(results):
    return results["conventions"]["constants"]
