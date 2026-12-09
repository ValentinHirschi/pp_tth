"""Independent non-transport scalar anchor of the masters T1[23], T1[24] at the archived, fresh and paper1 events.

Portable copy of the independent reviewer's step4_scalar_anchor.py (credit: the independent review of the native-165
release; original pinned in evidence.json.gz).  The algorithm is unchanged; only the input paths are repository
relative and the output path is an argument.  It integrates the massless k-loop bubble analytically and evaluates
the remaining massive-triangle Feynman-parameter integral via an exact 2F1 (verified against a direct complex-contour
r-quadrature) along the smooth upper-half-plane t-contour t(u) = u + i*eta*u*(1-u), then extracts the eps expansion
with a Cauchy circle (N = 32, radius 0.04).  No IBP, no differential equation and no T1 transport is used.  It compares
with s4/s0 at the archived event (the only event where they exist) and with the e951f88 native planar bank at all three.

    python -B -I reduction/sector247_common_native165/scalar_anchor.py --output OUT_DIR/scalar-anchor.json [--events archived]

About 3.5 min per event on one core.  release.py re-scores the reviewer's recorded anchor values; verify_archive.py
--with-scalar-anchor reruns this script and compares its values with the recorded ones.
"""
import argparse, gzip, json, time
from fractions import Fraction as Q
from pathlib import Path
import mpmath as mp

mp.mp.dps = 40
P = Path(__file__).resolve().parents[2]
OUT = None
EVENTS = ("archived", "fresh", "paper1")

def mpq(x):
    q = Q(x)
    return mp.mpf(q.numerator) / q.denominator

def r_integral_2f1_complex(alpha, beta, gamma, A, C):
    """Exact int_0^1 dr r^{alpha-1} (1-r)^{beta-1} [(1-r)A + r C]^{-gamma}
    for complex A, C with Im(A) < 0 and z = 1 - C/A not on [1, inf).
    Uses exact analytic 1/z (large |B/A|) and 1-z (small |C/A|) formulas so A^{-gamma}
    cancels analytically near t->0 and t->1 with zero overflow/NaN at tanh-sinh nodes."""
    B = C - A
    # When |B| > 2 |A| (near t -> 0): use exact 1/z connection with (-z) = B/A, canceling A^{-gamma}!
    # Careful with branch of (-z)^{-gamma} vs A^{-gamma} B^{-gamma}:
    # Since Im(A) < 0 and Re(B) > 0 (near t->0, B ~ 1, A ~ -t*s with arg(A) in (-pi, 0)):
    # arg(B) ~ 0, arg(A) in (-pi, 0) => arg(B/A) = arg(B) - arg(A) in (0, pi), which is PRINCIPAL!
    # Therefore (B/A)^{-p} = B^{-p} / A^{-p} holds EXACTLY on the principal branch!
    if abs(B) > 2 * abs(A):
        invz = -A / B  # small!
        g1 = mp.gamma(alpha - gamma) * mp.gamma(beta) / mp.gamma(alpha + beta - gamma)
        g2 = mp.gamma(gamma - alpha) * mp.gamma(alpha) / mp.gamma(gamma)
        t1 = g1 * (B ** (-gamma)) * mp.hyp2f1(gamma, gamma - alpha - beta + 1, gamma - alpha + 1, invz)
        t2 = g2 * (A ** (alpha - gamma)) * (B ** (-alpha)) * mp.hyp2f1(alpha, 1 - beta, alpha - gamma + 1, invz)
        return t1 + t2
    # When |C| < 0.25 |A| (near t -> 1): use exact (1-z) = C/A connection!
    # Near t -> 1, A ~ -s (arg ~ -pi) and C ~ -(a-1)(1-t) (arg ~ +pi - eta):
    # ratio C/A has Re(C/A) > 0 (near +0), so arg(C/A) in (-pi/2, pi/2)!
    # Check: A^{-gamma} * (C/A)^{beta-gamma} = A^{-beta} * C^{beta-gamma}? Only if arg(C/A) = arg(C)-arg(A)!
    # Safer: keep A^{-gamma} * (C/A)^{beta-gamma} directly (since C/A is near positive real axis!).
    if abs(C) < mp.mpf("0.25") * abs(A):
        omz = C / A
        g1 = mp.gamma(alpha) * mp.gamma(beta - gamma) / mp.gamma(alpha + beta - gamma)
        g2 = mp.gamma(gamma - beta) * mp.gamma(beta) / mp.gamma(gamma)
        prefA = A ** (-gamma)
        t1 = g1 * prefA * mp.hyp2f1(gamma, alpha, 1 + gamma - beta, omz)
        t2 = g2 * prefA * (omz ** (beta - gamma)) * mp.hyp2f1(alpha + beta - gamma, beta, 1 + beta - gamma, omz)
        return t1 + t2
    z = -B / A
    pref = mp.gamma(alpha) * mp.gamma(beta) / mp.gamma(alpha + beta) * (A ** (-gamma))
    return pref * mp.hyp2f1(gamma, alpha, alpha + beta, z)

def r_integral_contour_direct(alpha, beta, gamma, A, C, lam=mp.mpf("0.25")):
    """Independent verification of r_integral_2f1_complex via direct complex contour r(u) = u - i*lam*u*(1-u).
    Factors out A^{-gamma} so (1 - r*z)^{-gamma} never crosses the negative real axis when z not in [1, inf)."""
    z = 1 - C / A
    pref = A ** (-gamma)
    def integrand_u(u):
        r = u - mp.j * lam * u * (1 - u)
        dr = 1 - mp.j * lam * (1 - 2 * u)
        return (r ** (alpha - 1)) * ((1 - r) ** (beta - 1)) * ((1 - r * z) ** (-gamma)) * dr
    if mp.re(beta) >= mp.mpf("0.5"):
        return pref * mp.quad(integrand_u, [0, mp.mpf("0.5"), 1])
    K = 25
    half = mp.mpf("0.5")
    def integrand_right(y):
        om_u = half * (y ** K)
        u = 1 - om_u
        r = u - mp.j * lam * u * om_u
        dr = 1 - mp.j * lam * (1 - 2 * u)
        return (r ** (alpha - 1)) * K * (half ** beta) * (y ** (K * beta - 1)) * ((1 + mp.j * lam * u) ** (beta - 1)) * ((1 - r * z) ** (-gamma)) * dr
    return pref * (mp.quad(integrand_u, [0, half]) + mp.quad(integrand_right, [0, 1], maxdegree=8))

def eval_sector165_at_eps(eps, s, a, b, sqrtG4, eta=mp.mpf("0.2")):
    """Evaluate raw D3dot, raw D8dot, T1[23], T1[24] at complex eps directly from bubble+triangle representation.
    Uses smooth deformed contour t(u) = u + i*eta*u*(1-u) (with u = v^2 on [0, 0.5] to resolve t^{-4*eps} at u=0)."""
    a_3, b_3, g_3 = 1 - 2 * eps, 1 + eps, 1 + 2 * eps
    pref_3 = (1 / eps) * (mp.gamma(1 - eps) ** 2) * mp.gamma(1 + 2 * eps) / mp.gamma(1 - 2 * eps)

    a_8, b_8, g_8 = 2 - 2 * eps, eps, 1 + 2 * eps
    pref_8 = -(mp.gamma(1 - eps) ** 2) * mp.gamma(1 + 2 * eps) / mp.gamma(2 - 2 * eps)

    # Along t(u) = u + i*eta*u*(1-u), dt/du = 1 + i*eta*(1 - 2*u).
    # Split u in [0, 1] into [0, 0.5] (substitute u = 0.5*v^2, du = v dv) and [0.5, 1] (substitute 1-u = 0.5*v^2, du = -v dv)
    # so both endpoint algebraic behaviors t^{-4eps} and (1-t)^{-eps} are completely smooth!
    half = mp.mpf("0.5")

    def kern_from_u_omu(u, om_u, is_d8):
        t = u + mp.j * eta * u * om_u
        om_t = om_u * (1 - mp.j * eta * u)
        dt = 1 + mp.j * eta * (om_u - u)
        A = -t * s
        C = om_t * (1 - a * t)
        if not is_d8:
            return r_integral_2f1_complex(a_3, b_3, g_3, A, C) * dt
        else:
            return om_t * r_integral_2f1_complex(a_8, b_8, g_8, A, C) * dt

    def left(v, is_d8):
        u = half * v * v
        return kern_from_u_omu(u, 1 - u, is_d8) * v

    def right(v, is_d8):
        om_u = half * v * v
        return kern_from_u_omu(1 - om_u, om_u, is_d8) * v

    I3 = pref_3 * (mp.quad(lambda v: left(v, False), [0, 1]) + mp.quad(lambda v: right(v, False), [0, 1]))
    I8 = pref_8 * (mp.quad(lambda v: left(v, True), [0, 1]) + mp.quad(lambda v: right(v, True), [0, 1]))

    T23 = (eps ** 3) * sqrtG4 * I3
    T24 = (eps ** 2) * ((1 - 2 * eps) * a * I8 - eps * (b / 2) * I3)
    return I3, I8, T23, T24

def cauchy_coeffs(eval_fn, radius=mp.mpf("0.04"), N=32, max_w=4):
    pts = [radius * mp.exp(2 * mp.j * mp.pi * k / N) for k in range(N)]
    vals23, vals24 = [], []
    for e in pts:
        _, _, t23, t24 = eval_fn(e)
        vals23.append(t23)
        vals24.append(t24)
    c23, c24 = {}, {}
    for w in range(max_w + 1):
        c23[w] = mp.fsum(vals23[k] * (pts[k] ** (-w)) for k in range(N)) / N
        c24[w] = mp.fsum(vals24[k] * (pts[k] ** (-w)) for k in range(N)) / N
    c23_neg = {w: abs(mp.fsum(vals23[k] * (pts[k] ** (-w)) for k in range(N)) / N) for w in (-2, -1)}
    c24_neg = {w: abs(mp.fsum(vals24[k] * (pts[k] ** (-w)) for k in range(N)) / N) for w in (-2, -1)}
    return c23, c24, c23_neg, c24_neg

def main():
    t0 = time.perf_counter()
    events = json.loads((P / "benchmarks/oracle/native_planar/events.json").read_text())
    ch_arch = [mpq(x) for x in events["archived"]["chart"]]
    v12, v23, v34, v45, v15, mt2, q2 = ch_arch
    s_a, a_a = v45, q2 + mt2 + v12
    e_test = mp.mpc("0.03", "0.02")
    eta = mp.mpf("0.2")
    contour_checks = []
    for label, al, be, ga in [("D3dot", 1 - 2*e_test, 1 + e_test, 1 + 2*e_test),
                              ("D8dot", 2 - 2*e_test, e_test, 1 + 2*e_test)]:
        for u_val in (mp.mpf("0.1"), mp.mpf("0.28"), mp.mpf("0.5"), mp.mpf("0.8")):
            t_val = u_val + mp.j * eta * u_val * (1 - u_val)
            A = -t_val * s_a
            C = (1 - t_val) * (1 - a_a * t_val)
            v1 = r_integral_2f1_complex(al, be, ga, A, C)
            v2 = r_integral_contour_direct(al, be, ga, A, C)
            rel = abs(v1 - v2) / max(abs(v2), mp.mpf("1e-30"))
            contour_checks.append({"kind": label, "u": float(u_val), "rel_diff": mp.nstr(rel, 5)})
            assert rel < mp.mpf("1e-25"), (label, u_val, rel, v1, v2)
    print("2F1 vs direct contour quadrature verified:", len(contour_checks), "points, max rel <",
          max(float(x["rel_diff"]) for x in contour_checks), flush=True)

    # Also verify contour-deformation invariance (eta=0.2 vs eta=0.35) at one eps point!
    b_a = q2 + v12 + v45
    g4_a = mp.sqrt((q2 + v12 - v45)**2 - 4 * mt2 * v45)
    _, _, t23_e1, t24_e1 = eval_sector165_at_eps(e_test, s_a, a_a, b_a, g4_a, eta=mp.mpf("0.2"))
    _, _, t23_e2, t24_e2 = eval_sector165_at_eps(e_test, s_a, a_a, b_a, g4_a, eta=mp.mpf("0.35"))
    eta_inv = {
        "T1_23_eta02_vs_035_rel": mp.nstr(abs(t23_e1 - t23_e2) / abs(t23_e1), 5),
        "T1_24_eta02_vs_035_rel": mp.nstr(abs(t24_e1 - t24_e2) / abs(t24_e1), 5),
    }
    print("Contour invariance (eta 0.2 vs 0.35):", eta_inv, flush=True)
    assert float(eta_inv["T1_23_eta02_vs_035_rel"]) < 1e-25
    assert float(eta_inv["T1_24_eta02_vs_035_rel"]) < 1e-25

    s4_doc = json.loads((P / "benchmarks/two-loop-D0409-matched-masters.json").read_text())
    s0_doc = json.loads((P / "benchmarks/two-loop-D0409-independent-sources.json").read_text())
    s4_rows = {r["published_row"]: {c["weight"]: mp.mpc(mp.mpf(c["re"]), mp.mpf(c["im"])) for c in r["coefficients"]}
               for r in s4_doc["canonical"] if r["published_row"] in (23, 24)}
    s0_rows = {r["published_row"]: {c["weight"]: mp.mpc(mp.mpf(c["alternate_re"]), mp.mpf(c["alternate_im"])) for c in r["coefficients"]}
               for r in s0_doc["canonical"] if r["published_row"] in (23, 24)}

    results = {"contour_2f1_checks": contour_checks, "contour_invariance": eta_inv, "events": {}}
    for ev in EVENTS:
        te = time.perf_counter()
        v12, v23, v34, v45, v15, mt2, q2 = [mpq(x) for x in events[ev]["chart"]]
        s = v45
        a = q2 + mt2 + v12
        b = q2 + v12 + v45
        sqrtG4 = mp.sqrt((q2 + v12 - v45)**2 - 4 * mt2 * v45)

        c23, c24, neg23, neg24 = cauchy_coeffs(lambda e: eval_sector165_at_eps(e, s, a, b, sqrtG4),
                                               radius=mp.mpf("0.04"), N=32, max_w=4)
        bdoc = json.loads(gzip.decompress((P / f"benchmarks/oracle/native_planar/bank-{ev}.json.gz").read_bytes()))
        blab = {x["label"]: {w["weight"]: mp.mpc(mp.mpf(w["re"]), mp.mpf(w["im"])) for w in x["weights"]}
                for x in bdoc["labels"]}
        ev_res = {"seconds": round(time.perf_counter() - te, 2),
                  "neg_weights_max": {"23": {str(k): mp.nstr(v, 4) for k, v in neg23.items()},
                                      "24": {str(k): mp.nstr(v, 4) for k, v in neg24.items()}},
                  "rows": {}}
        for row_id, mine in ((23, c23), (24, c24)):
            ref_bank = blab[f"T1[{row_id}]"]
            per_w = {}
            max_scaled_bank = mp.mpf(0)
            max_scaled_s4 = mp.mpf(0)
            for w in range(5):
                diff_b = abs(mine[w] - ref_bank[w])
                sc_b = diff_b / max(mp.mpf(1), abs(ref_bank[w]))
                max_scaled_bank = max(max_scaled_bank, sc_b)
                ent = {
                    "anchor_re": mp.nstr(mine[w].real, 30),
                    "anchor_im": mp.nstr(mine[w].imag, 30),
                    "bank_re": mp.nstr(ref_bank[w].real, 30),
                    "bank_im": mp.nstr(ref_bank[w].imag, 30),
                    "abs_diff_bank": mp.nstr(diff_b, 5),
                    "scaled_diff_bank": mp.nstr(sc_b, 5),
                }
                if ev == "archived":
                    diff_s4 = abs(mine[w] - s4_rows[row_id][w])
                    diff_s0 = abs(mine[w] - s0_rows[row_id][w])
                    sc_s4 = diff_s4 / max(mp.mpf(1), abs(s4_rows[row_id][w]))
                    max_scaled_s4 = max(max_scaled_s4, sc_s4)
                    ent["abs_diff_s4"] = mp.nstr(diff_s4, 5)
                    ent["abs_diff_s0"] = mp.nstr(diff_s0, 5)
                per_w[str(w)] = ent
            ev_res["rows"][str(row_id)] = {
                "max_scaled_diff_bank": mp.nstr(max_scaled_bank, 5),
                "max_scaled_diff_s4": mp.nstr(max_scaled_s4, 5) if ev == "archived" else None,
                "weights": per_w,
            }
            print(f"{ev} T1[{row_id}]: max_scaled_diff_bank = {mp.nstr(max_scaled_bank, 5)}", flush=True)
        results["events"][ev] = ev_res

    # Negative controls at archived event (uncrossed chart a,b in T1[24], sign flip of -eps(b/2)D3dot, flip sqrtG4)
    v12, v23, v34, v45, v15, mt2, q2 = [mpq(x) for x in events["archived"]["chart"]]
    v12u, v23u, v34u, v45u, v15u, mt2u, q2u = [mpq(x) for x in events["archived"]["crossed_family_chart"]]
    s = v45
    a, b = q2 + mt2 + v12, q2 + v12 + v45
    au, bu = q2u + mt2u + v12u, q2u + v12u + v45u
    sqrtG4 = mp.sqrt((q2 + v12 - v45)**2 - 4 * mt2 * v45)
    e0 = mp.mpc("0.04", "0.0")
    I3, I8, T23_ok, T24_ok = eval_sector165_at_eps(e0, s, a, b, sqrtG4)
    T23_flip = -T23_ok
    T24_uncrossed = (e0 ** 2) * ((1 - 2 * e0) * au * I8 - e0 * (bu / 2) * I3)
    T24_plus_b = (e0 ** 2) * ((1 - 2 * e0) * a * I8 + e0 * (b / 2) * I3)
    T24_no_b = (e0 ** 2) * ((1 - 2 * e0) * a * I8)
    s4_23_e0 = sum(s4_rows[23][w] * (e0 ** w) for w in range(5))
    s4_24_e0 = sum(s4_rows[24][w] * (e0 ** w) for w in range(5))
    results["anchor_negative_controls_at_eps_0.04"] = {
        "T1_23_correct_rel_vs_w04": mp.nstr(abs(T23_ok - s4_23_e0) / abs(s4_23_e0), 4),
        "T1_23_flip_sqrtG4_rel": mp.nstr(abs(T23_flip - s4_23_e0) / abs(s4_23_e0), 4),
        "T1_24_correct_rel_vs_w04": mp.nstr(abs(T24_ok - s4_24_e0) / abs(s4_24_e0), 4),
        "T1_24_uncrossed_ab_rel": mp.nstr(abs(T24_uncrossed - s4_24_e0) / abs(s4_24_e0), 4),
        "T1_24_flip_b_sign_rel": mp.nstr(abs(T24_plus_b - s4_24_e0) / abs(s4_24_e0), 4),
        "T1_24_drop_b_term_rel": mp.nstr(abs(T24_no_b - s4_24_e0) / abs(s4_24_e0), 4),
    }
    results["total_seconds"] = round(time.perf_counter() - t0, 2)
    OUT.write_text(json.dumps(results, indent=1) + "\n")
    print("Anchor negative controls:", json.dumps(results["anchor_negative_controls_at_eps_0.04"], indent=1))
    print("Done in", results["total_seconds"], "s")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--events", nargs="+", default=list(EVENTS), choices=EVENTS)
    a = ap.parse_args()
    OUT, EVENTS = a.output, tuple(a.events)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    main()
