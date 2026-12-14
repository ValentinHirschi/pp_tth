"""n_l^1 double-virtual assembly at the archived 500 GeV event, q qbar and g g -> t tbar H.

Table arithmetic on existing, pinned HEPKit outputs only (no solver, no reduction, no new integral):
  * one-loop colour/helicity-resolved M1 = A + n_l L (one_loop_squared 500gev-positive fixtures),
  * two-loop 2<M0|M2>_{n_l^1} Laurent series, UV counterterms and Becher-Neubert IR operators from the
    released packages benchmarks/qqbar-nl1-87-finite-remainder (8d06f8e5) and
    benchmarks/gg-nl1-443-finite-remainder (ebfed050), imported unchanged from the pinned copies.

Quantities (per light flavour = coefficient of n_l^1, n_h = 1, tHV, exp measure, 16 helicities and colours
summed, no initial-state average, g_s = y_t = 1, (16 pi^2)^-2 included, GeV^-2):
  laurent[scheme][k] = Re 2<M0|M2>_{nl1,k} + [|M1|^2]_{nl1,k}       (bare and UV-renormalized, k = -4..0)
  hard_BN            = Re 2<H0|H2>_{nl1} + 2 Re <H1_const|H1_light>  (minimal Becher-Neubert, eps -> 0)
with H1 = eps^0 of (M1_ren - Z1 M0) = M1_ren[eps^0] (Z1 pure poles, M0 eps-independent in tHV with 4D externals).
"""
import gzip
import hashlib
import importlib.util
import json
import math
import sys
from decimal import Decimal
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parents[0]
PIN = HERE / "pinned"
NL = 5
LOOP = 1.0 / (16.0 * math.pi ** 2)
MT = 173.3
M2T = MT * MT
CF, CA, TF = 4.0 / 3.0, 3.0, 0.5
CUSP0 = 4.0
BETA0_PURE = 11.0 / 3.0 * CA      # 11
BETA0_NL = -4.0 / 3.0 * TF        # -2/3 per light flavour
SCALES = {"mu2=1GeV2": 1.0, "mu=mt": M2T}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def modules():
    sys.path.insert(0, str(PIN / "one_loop_squared"))
    rs = load_module("replay_squared", PIN / "one_loop_squared/replay_squared.py")
    qv = load_module("qqbar_nl1_verify", PIN / "benchmarks/qqbar-nl1-87-finite-remainder/verify.py")
    gv = load_module("gg_nl1_verify", PIN / "benchmarks/gg-nl1-443-finite-remainder/verify.py")
    return rs, qv, gv


# ----------------------------------------------------------------------------- colour operators
def colour_ops(rs, ch):
    """T_i.T_j as matrices K on the ordered basis (T_i.T_j C_m = sum_n K[n, m] C_n), built from explicit
    SU(3) tensors. The representation of every leg (fundamental / conjugate, adjoint sign) is not assumed:
    it is the unique choice (up to a global sign) for which sum_i T_i^a C_m = 0 for every basis tensor."""
    import itertools
    t = rs.gell_mann()
    f = np.zeros((8, 8, 8))
    for a, b, c in itertools.product(range(8), repeat=3):
        f[a, b, c] = (-2j * np.trace(t[a] @ t[b] @ t[c] - t[b] @ t[a] @ t[c])).real
    C = rs.colour_tensors(ch)
    G = np.array([[np.vdot(C[m], C[n]) for n in range(len(C))] for m in range(len(C))])
    nleg = 4

    def act(leg, a, X, choice):
        # X indexed [leg0, leg1, leg2, leg3]; gluon legs (gg legs 0, 1) carry adjoint indices
        adj = ch == "gg" and leg in (0, 1)
        if adj:
            M = -1j * f[a] if choice else 1j * f[a]     # (T^a)_{bc} = -/+ i f^{abc}; sign fixed by conservation
        else:
            M = t[a] if choice else -t[a].T
        return np.moveaxis(np.tensordot(M, X, axes=([1], [leg])), 0, leg)

    best = None
    for choice in itertools.product((True, False), repeat=nleg):
        worst = 0.0
        for X in C:
            for a in range(8):
                s = sum(act(l, a, X, choice[l]) for l in range(nleg))
                worst = max(worst, float(np.max(np.abs(s))))
        if best is None or worst < best[0]:
            best = (worst, choice)
    cons, choice = best
    Ginv = np.linalg.inv(G)
    K = {}
    closure = 0.0
    for i in range(nleg):
        for j in range(nleg):
            Km = np.zeros((len(C), len(C)), complex)
            for m, X in enumerate(C):
                Y = sum(act(i, a, act(j, a, X, choice[j]), choice[i]) for a in range(8))
                proj = Ginv @ np.array([np.vdot(C[n], Y) for n in range(len(C))])
                closure = max(closure, float(np.max(np.abs(Y - np.tensordot(proj, C, axes=1)))))
                Km[:, m] = proj
            K[(i + 1, j + 1)] = Km
    cas = {i + 1: K[(i + 1, i + 1)] for i in range(nleg)}
    expect = {"qqbar": [CF] * 4, "gg": [CA, CA, CF, CF]}[ch]
    cas_dev = max(float(np.max(np.abs(cas[i + 1] - expect[i] * np.eye(len(C))))) for i in range(nleg))
    return K, {"conservation_max": cons, "basis_closure_max": closure, "casimir_max_dev": cas_dev,
               "gram_vs_rs_max": float(np.max(np.abs(G - rs.gram(ch)))), "leg_rep_choice": list(choice)}


def mdot(p, q):
    return p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3]


def gamma0_matrix(ch, K, mom, mu2):
    """Becher-Neubert one-loop anomalous-dimension matrix (light part of gamma^g excluded), legs 1,2 incoming
    massless, 3 = t, 4 = tbar outgoing; same formula as the released verifiers (gamma_born / gamma_me)."""
    p = [np.array(x, float) for x in mom]
    s12 = 2 * mdot(p[0], p[1])
    G0 = K[(1, 2)] * CUSP0 * complex(math.log(mu2 / s12), math.pi)
    beta = math.acosh(mdot(p[2], p[3]) / M2T)
    G0 = G0 - K[(3, 4)] * CUSP0 * (complex(beta, -math.pi) / math.tanh(beta))
    for I in (3, 4):
        for j in (1, 2):
            G0 = G0 + K[(I, j)] * CUSP0 * math.log(MT * math.sqrt(mu2) / (2 * mdot(p[I - 1], p[j - 1])))
    n = K[(1, 1)].shape[0]
    g_light = -BETA0_PURE if ch == "gg" else -3 * CF
    G0 = G0 + (2 * g_light + 2 * (-2 * CF)) * np.eye(n)
    G0p = -CUSP0 * 2 * (CA if ch == "gg" else CF)
    G0_nl = (2 * (-BETA0_NL) if ch == "gg" else 0.0) * np.eye(n)
    return G0, G0p, G0_nl


# ----------------------------------------------------------------------------- one-loop vectors
def transport(series, ell, kmax=2):
    """(mu^2)^eps x series, series = {k: vec}, ell = ln(mu^2 / 1 GeV^2); coefficientwise exact."""
    lo = min(series)
    return {k: sum((ell ** j / math.factorial(j)) * series[k - j] for j in range(k - lo + 1)) for k in range(lo, kmax + 1)}


def transport_err(err, ell, kmax=2):
    lo = min(err)
    return {k: sum((abs(ell) ** j / math.factorial(j)) * err[k - j] for j in range(k - lo + 1)) for k in range(lo, kmax + 1)}


def one_loop_vectors(rs, doc, ch, mu2, variant_doc=None):
    """Per helicity: M0, and for bare/renormalized: A, L (dicts eps^k -> colour vector) with modelled errors."""
    d = rs.channel_data(variant_doc or doc, ch)
    ell = math.log(mu2)
    out = []
    for r in d["rows"]:
        M0 = r["born"]
        mE = rs.m_error(r, "scalar+round+numer")
        parts = {"scalar": r["err_scalar"], "round": r["err_round"], "numer": r["err_numer"]}
        lerr = {s: rs.l_error(r, s, "reported+ulp") for s in rs.SCHEMES}
        row = {"helicity": r["helicity"], "M0": M0, "bare": {}, "renormalized": {}}
        for s in rs.SCHEMES:
            M = {k - 2: v for k, v in enumerate(r["amps"][s])}
            L = {k - 2: v for k, v in enumerate(r["light"][s])}
            eM = {k - 2: v for k, v in enumerate(mE)}
            eMp = {name: {k - 2: v for k, v in enumerate(arr)} for name, arr in parts.items()}
            eL = {k - 2: v for k, v in enumerate(lerr[s])}
            A = {k: M[k] - NL * L[k] for k in M}
            # MS-bar pure-pole counterterms (do not carry (mu^2)^eps); everything else does
            if s == "renormalized":
                zA = {-1: -BETA0_PURE * LOOP * M0}
                zL = {-1: -BETA0_NL * LOOP * M0}
            else:
                zA = {-1: 0 * M0}
                zL = {-1: 0 * M0}
            def sub(X, z, sign):
                return {k: X[k] + sign * z.get(k, 0 * M0) for k in X}
            At = sub(transport(sub(A, zA, -1), ell), zA, +1)
            Lt = sub(transport(sub(L, zL, -1), ell), zL, +1)
            eA = {k: eM[k] + NL * eL[k] for k in eM}
            row[s] = {"A": At, "L": Lt, "eA": transport_err(eA, ell), "eL": transport_err(eL, ell),
                      "eA_parts": {name: transport_err({k: v[k] + 0 for k in v}, ell) for name, v in eMp.items()},
                      "eL_part": transport_err(eL, ell), "eA_light": transport_err({k: NL * eL[k] for k in eL}, ell)}
        out.append(row)
    return out


def herm(x, G, y):
    return np.conj(x) @ G @ y


def nl1_laurent_sq(rows, G, scheme):
    """[|M1|^2]_{nl1, k} = sum_h sum_{i+j=k} 2 Re <A_i|L_j>, k = -4..0, with the linear modelled error."""
    aG = np.abs(G)
    out = {}
    for k in range(-4, 1):
        v = e = 0.0
        for r in rows:
            s = r[scheme]
            for i in range(-2, 3):
                j = k - i
                if j < -2 or j > 2:
                    continue
                v += 2 * herm(s["A"][i], G, s["L"][j]).real
                e += 2 * (s["eA"][i] @ aG @ np.abs(s["L"][j]) + np.abs(s["A"][i]) @ aG @ s["eL"][j] + s["eA"][i] @ aG @ s["eL"][j])
        out[k] = (v, e)
    return out


def hard_cross(rows, G, conj=True, gram=True, scheme="renormalized"):
    """2 Re sum_h <H1_const|H1_light>, H1 = M1_ren[eps^0]; error split by source."""
    aG = np.abs(G)
    Gm = G if gram else np.eye(len(G))
    v = 0.0
    err = {"scalar_sources": 0.0, "projection_roundoff": 0.0, "numerator_roundoff": 0.0, "light_source": 0.0}
    for r in rows:
        s = r[scheme]
        a, l = s["A"][0], s["L"][0]
        v += 2 * ((np.conj(a) if conj else a) @ Gm @ l).real
        err["scalar_sources"] += 2 * s["eA_parts"]["scalar"][0] @ aG @ np.abs(l)
        err["projection_roundoff"] += 2 * s["eA_parts"]["round"][0] @ aG @ np.abs(l)
        err["numerator_roundoff"] += 2 * s["eA_parts"]["numer"][0] @ aG @ np.abs(l)
        err["light_source"] += 2 * (s["eA_light"][0] @ aG @ np.abs(l) + np.abs(a) @ aG @ s["eL_part"][0] + s["eA"][0] @ aG @ s["eL_part"][0])
    return v, err


def born_projection(rows, G, scheme, piece, k):
    return sum(2 * herm(r["M0"], G, r[scheme][piece][k]) for r in rows)


def pole_test(rows, G, Gam, scheme="renormalized"):
    """Minimal-H1 relation, colour-vector-wise per helicity: A_ren poles = Z1_const M0, L_ren poles = Z1_nl M0."""
    G0, G0p, G0nl = Gam
    worst = {"A_-2": 0.0, "A_-1": 0.0, "L_-2": 0.0, "L_-1": 0.0}
    for r in rows:
        M0 = r["M0"]
        nb = max(np.linalg.norm(M0), 1e-300)
        if np.linalg.norm(M0) == 0:
            continue
        s = r[scheme]
        worst["A_-2"] = max(worst["A_-2"], np.linalg.norm(s["A"][-2] - LOOP * G0p / 4 * M0) / (LOOP * nb))
        worst["A_-1"] = max(worst["A_-1"], np.linalg.norm(s["A"][-1] - LOOP * (G0 @ M0) / 2) / (LOOP * nb))
        worst["L_-2"] = max(worst["L_-2"], np.linalg.norm(s["L"][-2]) / (LOOP * nb))
        worst["L_-1"] = max(worst["L_-1"], np.linalg.norm(s["L"][-1] - LOOP * (G0nl @ M0) / 2) / (LOOP * nb))
        for key, res, e in (("A_-2", s["A"][-2] - LOOP * G0p / 4 * M0, s["eA"][-2]), ("A_-1", s["A"][-1] - LOOP * (G0 @ M0) / 2, s["eA"][-1])):
            worst["over_modelled_" + key] = max(worst.get("over_modelled_" + key, 0.0), float(np.max(np.abs(res) / np.maximum(e, 1e-300))))
    return {k: float(v) for k, v in worst.items()}


# ----------------------------------------------------------------------------- two-loop inputs (released engines)
def two_loop_qqbar(qv):
    """2<M0|M2>_{nl1} bare and UV-renormalized Laurent and H^(2,nl1) from the released q qbar engine."""
    ctx = qv.Ctx()
    out = {}
    for sc, mu2 in SCALES.items():
        chart = qv.CHX[sc]
        pc = qv.pieces(ctx, mu2)
        a2 = qv.a2_sum(ctx, chart)
        a2r, hs = qv.two_loop(pc, a2)
        sig = qv.sigma_model(ctx, sc)
        a1r = qv.one_loop_closure(pc) + pc["Z1"] * (qv.A * pc["P0"])   # 2<M0|A_ren>, nl^0 incl. n_h
        lren = pc["L"] + pc["z1l"] * qv.A                               # L_ren / M0 (per flavour, incl. a)
        out[sc] = {"bare": {k: a2[k] for k in range(-4, 1)}, "ren": {k: a2r[k] for k in range(-4, 1)}, "H": hs[0],
                   "IR0": (a2r - hs)[0], "sigma_lin_re": sig["lin_re"], "sigma_lin_im": sig["lin_im"],
                   "residual": {k: hs[k] for k in (-4, -3, -2, -1)},
                   "published_H": complex(*ctx.res["H2_nl1"][sc]["producer"]),
                   "two_M0_A_ren": {k: a1r[k] for k in (-2, -1, 0)}, "light_ratio_ren": {k: lren[k] for k in (-1, 0)},
                   "two_M0_L_ren": {k: (lren * pc["P0"])[k] for k in (-1, 0)},
                   # n_l n_h subset of the cross term: heavy (closed top loop + decoupling) one-loop projection
                   "cross_nl_nh_subset": (lren[0] * np.conj((pc["A1h"] + pc["zeta1"] * (qv.A * pc["P0"]))[0])).real}
    return out, ctx


def two_loop_gg(gv):
    """Same for g g, from the released gg engine (Decimal arithmetic), budget A (upgraded M1(eps^1) packet)."""
    files = gv.load(gv.HERE)
    res = json.loads(files["results.json"])
    env = gv.Env()
    mom = [[gv.dec(x) for x in row] for row in res["one_loop_inputs"]["momenta_GeV"]]
    tree = gv.tree_gg_tth(env, mom)
    ol = res["one_loop_inputs"]
    up = {k: v["value"] for k, v in res["m1_eps1_upgrade"]["packet_exp_mu_mt"].items()}
    S, UL, UQ = gv.ledger_sums(res["ledger"]["graphs"])
    gB = float(tree["gate_B"])
    hl = res["headline"]["scales"]
    out = {}
    for sc, gsc in (("mu2=1GeV2", "exp|mu2=1"), ("mu=mt", "exp|mu=mt")):
        mu2 = Decimal(1) if sc == "mu2=1GeV2" else env.m2
        ev = gv.evaluate(env, tree, ol, mu2, full_override=up)
        duv = {k: ev["Delta_UV"][k].re for k in range(-4, 1)}
        bare = {k: S[gsc][k] for k in range(-4, 1)}
        ren = {k: bare[k] + duv[k] for k in range(-4, 1)}
        H = bare[0] + duv[0] - ev["IR_BN"][0].re
        out[sc] = {"bare": {k: float(v) for k, v in bare.items()}, "ren": {k: float(v) for k, v in ren.items()},
                   "H": float(H), "H_decimal": str(H), "IR0": float(ev["IR_BN"][0].re),
                   "u_lin_bare": {k: float(UL[gsc][k]) for k in range(-4, 1)},
                   "u_H_budgetA_floor": float(hl[gsc]["u_A_with_binary64_floor_over_gate_B"]) * gB,
                   "u_H_budgetA_baseline": float(hl[gsc]["u_A_baseline_over_gate_B"]) * gB,
                   "residual_BN": {k: float(S[gsc][k] - ev["pred_BN"][k].re) for k in (-4, -3, -2, -1)},
                   "published_H": float(hl[gsc]["H2_BN_upgraded_M1_eps1"]),
                   "two_M0_H1_nl0": complex(float(ev["H1_nl0"].re), float(ev["H1_nl0"].im)),
                   "two_M0_H1_nl1": complex(float(ev["H1_nl1"].re), float(ev["H1_nl1"].im))}
    return out, gB


# ----------------------------------------------------------------------------- assembly
def load_inputs(rs):
    doc = json.loads((PIN / "one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json").read_text())
    ctrl = json.loads(gzip.decompress((PIN / "one_loop_squared/fixtures/squared_controls_500gev_positive.json.gz").read_bytes()))
    expected = json.loads((PIN / "one_loop_squared/fixtures/squared_expected_500gev_positive.json").read_text())
    return doc, ctrl, expected


def predicted_pole_squares(rows, G, Gam, scheme="renormalized"):
    """nl1 poles of |M1|^2 with the pole coefficients of A and L replaced by the Becher-Neubert prediction
    Z1 M0 (colour matrices of this file) and the finite/positive orders kept: a pole target for the squared piece."""
    G0, G0p, G0nl = Gam
    pred = []
    for r in rows:
        M0 = r["M0"]
        s = r[scheme]
        A = dict(s["A"])
        L = dict(s["L"])
        A[-2], A[-1] = LOOP * G0p / 4 * M0, LOOP * (G0 @ M0) / 2
        L[-2], L[-1] = 0 * M0, LOOP * (G0nl @ M0) / 2
        pred.append({"M0": M0, scheme: {"A": A, "L": L, "eA": s["eA"], "eL": s["eL"]}})
    return nl1_laurent_sq(pred, G, scheme)


def fnum(x):
    return float(np.real(x))


def build(variant=None, mutate=None):
    """Assemble everything. mutate: name of a negative control (tests only)."""
    import time
    timing = {}
    w0, c0 = time.perf_counter(), time.process_time()
    rs, qv, gv = modules()
    doc, ctrl, expected = load_inputs(rs)
    timing["input_read"] = (time.perf_counter() - w0, time.process_time() - c0)
    w1, c1 = time.perf_counter(), time.process_time()
    tl = {"qqbar": two_loop_qqbar(qv)[0]}
    tl["gg"], gate_B = two_loop_gg(gv)
    timing["two_loop_engines"] = (time.perf_counter() - w1, time.process_time() - c1)
    w2, c2 = time.perf_counter(), time.process_time()
    mom = doc["kinematics"]["momenta"]
    out = {"channels": {}, "checks": {}}
    for ch in ("qqbar", "gg"):
        G = rs.gram(ch)
        K, cinfo = colour_ops(rs, ch)
        born_sum = doc["channels"][ch]["born_spin_colour_sum"]
        chan = {"colour_operator_checks": cinfo, "scales": {}}
        # q qbar colour correlators against the exact values of the released engine
        if ch == "qqbar":
            rows1 = one_loop_vectors(rs, doc, ch, 1.0)
            num = {k: sum(herm(r["M0"], G, K[k] @ r["M0"]).real for r in rows1) / born_sum for k in ((1, 2), (1, 3), (1, 4), (3, 4))}
            exact = {(1, 2): 1 / 6, (1, 3): -7 / 6, (1, 4): -1 / 3, (3, 4): 1 / 6}
            cinfo["born_colour_correlators_vs_exact_max"] = max(abs(num[k] - exact[k]) for k in exact)
        for sc, mu2 in SCALES.items():
            rows = one_loop_vectors(rs, doc, ch, mu2, variant_doc=variant)
            if mutate == "drop_helicity":
                rows = rows[1:] if np.linalg.norm(rows[0]["M0"]) > 0 else rows[2:]
            if mutate == "flip_light_sign":
                for r in rows:
                    for s in ("bare", "renormalized"):
                        r[s]["L"] = {k: -v for k, v in r[s]["L"].items()}
            if mutate == "use_total_M_for_A":
                for r in rows:
                    for s in ("bare", "renormalized"):
                        r[s]["A"] = {k: r[s]["A"][k] + NL * r[s]["L"][k] for k in r[s]["A"]}
            if mutate == "scale_mixup" and sc == "mu=mt":
                rows = one_loop_vectors(rs, doc, ch, 1.0)
            Gam = gamma0_matrix(ch, K, mom, mu2)
            sq = {s: nl1_laurent_sq(rows, G, s) for s in ("bare", "renormalized")}
            sqp = predicted_pole_squares(rows, G, Gam)
            cross, cerr = hard_cross(rows, G, conj=(mutate != "no_conjugation"), gram=(mutate != "identity_gram"))
            if mutate == "nl_factor_in_cross":
                cross *= NL
            cu = sum(cerr.values())
            t = tl[ch][sc]
            if ch == "qqbar":
                tw_b = {k: t["bare"][k].real for k in range(-4, 1)}
                tw_r = {k: t["ren"][k].real for k in range(-4, 1)}
                u_tw = {k: t["sigma_lin_re"][k + 4] for k in range(-4, 1)}
                u_tw_r = u_tw
                H2, uH2 = t["H"].real, t["sigma_lin_re"][4]
                H2_pub = t["published_H"].real
                pole_res = {k: t["residual"][k].real for k in (-4, -3, -2, -1)}
                IR0 = t["IR0"].real
            else:
                tw_b, tw_r = t["bare"], t["ren"]
                u_tw = t["u_lin_bare"]
                u_tw_r = dict(u_tw)
                u_tw_r[0] = t["u_H_budgetA_floor"]
                H2, uH2 = t["H"], t["u_H_budgetA_floor"]
                H2_pub = t["published_H"]
                pole_res = t["residual_BN"]
                IR0 = t["IR0"]
            hard_total = H2 + cross
            if mutate == "add_uv_squared_finite":
                hard_total = H2 + sq["renormalized"][0][0]
            lau = {}
            for s, tw, ut in (("bare", tw_b, u_tw), ("renormalized", tw_r, u_tw_r)):
                lau[s] = {str(k): {"two_loop_2Re_M0_M2_nl1": tw[k], "u_two_loop": ut[k],
                                   "one_loop_squared_nl1": sq[s][k][0], "u_one_loop_squared": sq[s][k][1],
                                   "sum": tw[k] + sq[s][k][0], "u_sum_linear": ut[k] + sq[s][k][1]} for k in range(-4, 1)}
            bscale = born_sum * LOOP ** 2
            sq_res = {k: sq["renormalized"][k][0] - sqp[k][0] for k in (-4, -3, -2, -1)}
            # route checks of the H1 vectors (Born projections) against the released one-loop engines
            pA = {k: born_projection(rows, G, "renormalized", "A", k) for k in (-2, -1, 0)}
            pL = {k: born_projection(rows, G, "renormalized", "L", k) for k in (-2, -1, 0)}
            route = {}
            if ch == "qqbar":
                route["two_M0_A_ren_rel_dev"] = max(abs(pA[k] - t["two_M0_A_ren"][k]) / abs(t["two_M0_A_ren"][k]) for k in (-2, -1, 0))
                route["two_M0_L_ren_eps0_rel_dev"] = abs(pL[0] - t["two_M0_L_ren"][0]) / abs(t["two_M0_L_ren"][0])
                route["two_M0_L_ren_eps-1_abs"] = abs(pL[-1]) + abs(t["two_M0_L_ren"][-1])
                lr0 = t["light_ratio_ren"][0]
                route["L_proportional_to_M0_max"] = max(float(np.linalg.norm(r["renormalized"]["L"][0] - lr0 * r["M0"])) for r in rows) / (LOOP * math.sqrt(born_sum))
                cr2 = (lr0 * np.conj(t["two_M0_A_ren"][0])).real
                route["cross_route2_born_projected"] = cr2
                route["cross_route2_abs_dev"] = abs(cr2 - cross)
                route["cross_route2_dev_over_modelled_u"] = abs(cr2 - cross) / cu
                if sc == "mu2=1GeV2":
                    mx = json.loads((PIN / "mixed_light_heavy_double_virtual/fixtures/results.json").read_text())
                    pub = mx["results"]["archived/qqbar"]["schemes"]["hard"]["one_loop_cross_2L_H"]["0"][0]
                    route["nl_nh_subset_cross_route2"] = t["cross_nl_nh_subset"]
                    route["nl_nh_subset_published_mixed_light_heavy"] = pub
                    route["nl_nh_subset_rel_dev"] = abs(t["cross_nl_nh_subset"] - pub) / abs(pub)
            else:
                route["two_M0_H1_nl0_rel_dev"] = abs(pA[0] - t["two_M0_H1_nl0"]) / abs(t["two_M0_H1_nl0"])
                route["two_M0_H1_nl1_rel_dev"] = abs(pL[0] - t["two_M0_H1_nl1"]) / abs(t["two_M0_H1_nl1"])
            # observed variation: transport-only master variant of the same fixture
            rows_tv = one_loop_vectors(rs, doc, ch, mu2, variant_doc=ctrl["transport_variant"])
            cross_tv, _ = hard_cross(rows_tv, G)
            chan["scales"][sc] = {
                "mu_squared_GeV2": mu2,
                "hard_BN_minimal": {
                    "two_Re_H0_H2_nl1": H2, "u_two_Re_H0_H2_nl1": uH2,
                    "two_Re_H1const_H1light": cross, "u_two_Re_H1const_H1light_modelled": cu,
                    "u_cross_breakdown": cerr,
                    "sum": hard_total, "u_sum_linear": uH2 + cu,
                    "H2_recomputed_minus_published": H2 - H2_pub},
                "laurent": lau,
                "not_to_add": {"uv_renormalized_one_loop_squared_nl1_eps0": sq["renormalized"][0][0],
                               "minus_hard_cross_term": sq["renormalized"][0][0] - cross,
                               "ir_subtraction_eps0_of_two_loop": IR0},
                "poles": {"two_loop_closure_residual": pole_res,
                          "one_loop_squared_residual_vs_BN_prediction": sq_res,
                          "double_virtual_residual": {k: pole_res[k] + sq_res[k] for k in pole_res},
                          "double_virtual_residual_over_born_scale": {k: abs(pole_res[k] + sq_res[k]) / bscale for k in pole_res},
                          "born_scale_B_over_16pi2_sq": bscale},
                "minimal_H1_relation": {"pole_residual_over_loop_norm_M0": pole_test(rows, G, Gam),
                                        "Z1_M0_eps0": 0.0,
                                        "statement": "H1 = eps^0 of (M1_ren - Z1 M0) = M1_ren[eps^0]: Z1 has only eps^-2, eps^-1 and M0 has no eps dependence (tHV, 4D external states)"},
                "route_checks": route,
                "observed_variation": {"cross_transport_only_variant": cross_tv, "abs_dev": abs(cross_tv - cross),
                                       "dev_over_modelled_u": abs(cross_tv - cross) / cu},
            }
            if sc == "mu2=1GeV2":
                rel = {}
                for s in ("bare", "renormalized"):
                    for k in range(-4, 1):
                        e = expected[f"archived_positive/{ch}/{s}/nl1/{k}"][0]
                        rel[f"{s}/{k}"] = abs(sq[s][k][0] - e) / max(abs(e), 1e-300) if abs(e) > 1e-100 else abs(sq[s][k][0])
                chan["scales"][sc]["release_nl1_reproduction_rel"] = rel
        chan["born_spin_colour_sum"] = born_sum
        out["channels"][ch] = chan
    timing["assembly"] = (time.perf_counter() - w2, time.process_time() - c2)
    out["gate_B_gg"] = gate_B
    out["timing_s"] = {k: {"wall": v[0], "cpu": v[1]} for k, v in timing.items()}
    out["_ctx"] = {"doc": doc}
    return out


# ----------------------------------------------------------------------------- extra physics controls
def positive_order_consistency(rs, qv, gv, doc):
    """The O(eps) parts of M1 that the released H^(2) used vs the colour vectors used here (Born projections)."""
    out = {}
    ctx = qv.Ctx()
    nf, hv = qv.one_loop_series(ctx)
    G = rs.gram("qqbar")
    rows = one_loop_vectors(rs, doc, "qqbar", 1.0)
    meta = doc["channels"]["qqbar"]["spin_summed_interference_error"]
    res = {}
    for k in (-2, -1, 0, 1):
        mine = born_projection(rows, G, "bare", "A", k)
        pkg = nf[k] + hv[k]
        u = sum(meta[p][k + 2] for p in ("master_abs_error", "projection_roundoff_estimate", "numerator_roundoff_sensitivity"))
        res[str(k)] = {"fixture": [mine.real, mine.imag], "package": [pkg.real, pkg.imag], "abs_dev": abs(mine - pkg),
                       "fixture_modelled_u": u, "dev_over_u": abs(mine - pkg) / u if u else None}
    out["qqbar_two_M0_A_bare_mu2=1"] = res
    gres = json.loads((PIN / "benchmarks/gg-nl1-443-finite-remainder/results.json").read_text())
    pk = gres["m1_eps1_upgrade"]["packet_exp_mu_mt"]
    G = rs.gram("gg")
    rows = one_loop_vectors(rs, doc, "gg", M2T)
    meta = doc["channels"]["gg"]["spin_summed_interference_error"]
    ell = math.log(M2T)
    uu = {k: sum(meta[p][k + 2] for p in ("master_abs_error", "projection_roundoff_estimate", "numerator_roundoff_sensitivity")) for k in (-2, -1, 0, 1, 2)}
    ut = transport_err(uu, ell, 1)
    res = {}
    for k in (-2, -1, 0, 1):
        mine = sum(born_projection(rows, G, "bare", p, k) * (1 if p == "A" else NL) for p in ("A", "L"))
        v = complex(float(pk[str(k)]["value"][0]), float(pk[str(k)]["value"][1]))
        u = ut[k] + float(pk[str(k)]["u_abs"])
        res[str(k)] = {"fixture": [mine.real, mine.imag], "package_upgraded_packet": [v.real, v.imag], "abs_dev": abs(mine - v),
                       "combined_u": u, "dev_over_u": abs(mine - v) / u}
    out["gg_two_M0_M_bare_mu=mt"] = res
    return out


def h1_rge_check(rs, doc, ch, K, mom, mu_lo=1.0, mu_hi=M2T, n=8):
    """d H1/d ln(mu) = (Gamma0 + 2 beta0) H0 (colour matrices, per helicity), integrated by Gauss-Legendre in
    ln mu from mu^2 = 1 GeV^2 to mu = m_t, vs the direct transported H1(m_t) - H1(1); for A (n_l^0) and L (n_l^1)."""
    xs, ws = np.polynomial.legendre.leggauss(n)
    lo, hi = 0.5 * math.log(mu_lo), 0.5 * math.log(mu_hi)
    r_lo = one_loop_vectors(rs, doc, ch, mu_lo)
    r_hi = one_loop_vectors(rs, doc, ch, mu_hi)
    worst = {"A": 0.0, "L": 0.0}
    for h, (a, b) in enumerate(zip(r_lo, r_hi)):
        M0 = a["M0"]
        if np.linalg.norm(M0) == 0:
            continue
        integ = {"A": 0 * M0, "L": 0 * M0}
        for x, w in zip(xs, ws):
            lnmu = 0.5 * (hi + lo) + 0.5 * (hi - lo) * x
            G0, G0p, G0nl = gamma0_matrix(ch, K, mom, math.exp(2 * lnmu))
            integ["A"] = integ["A"] + 0.5 * (hi - lo) * w * LOOP * ((G0 @ M0) + 2 * BETA0_PURE * M0)
            integ["L"] = integ["L"] + 0.5 * (hi - lo) * w * LOOP * ((G0nl @ M0) + 2 * BETA0_NL * M0)
        for p in ("A", "L"):
            direct = b["renormalized"][p][0] - a["renormalized"][p][0]
            worst[p] = max(worst[p], float(np.linalg.norm(direct - integ[p]) / (LOOP * np.linalg.norm(M0))))
    return {"max_rel_mismatch_over_loop_norm_M0": worst, "gauss_legendre_nodes": n}


# ----------------------------------------------------------------------------- pins, checks, CLI
PINS = HERE / "pins.json"
RESULTS = HERE / "results.json"


def verify_pins():
    pins = json.loads(PINS.read_text())
    bad = [f for f, d in pins["files_sha256"].items() if sha(PIN / f) != d]
    return {"files": len(pins["files_sha256"]), "mismatches": bad}


def cross_term00(rows, G):
    return sum(2 * herm(r["renormalized"]["A"][0], G, r["renormalized"]["L"][0]).real for r in rows)


GATES = {"pole_A_-2": 1e-9, "pole_A_-1": 1e-8, "pole_L": 1e-12, "route_rel_qqbar_A": 1e-11, "route_rel_L": 1e-12,
         "route_rel_gg_H1": 1e-12, "cross_route2_over_u": 1.0, "transport_variant_over_u": 1.0, "colour": 1e-13,
         "release_rel": 1e-12, "H2_recomputed_over_u": 1e-6, "dv_pole_qqbar_born": 1e-6, "dv_pole_gg_born": 1.5e-10,
         "positive_order_over_u": 1.0, "h1_rge": 1e-8, "frozen_rel": 1e-12}


def run_checks(r, extra):
    fails, n = [], 0

    def chk(name, ok, val):
        nonlocal n
        n += 1
        if not ok:
            fails.append((name, val))

    for ch, c in r["channels"].items():
        ci = c["colour_operator_checks"]
        chk(f"{ch}/colour", max(ci["conservation_max"], ci["basis_closure_max"], ci["casimir_max_dev"], ci["gram_vs_rs_max"],
                                ci.get("born_colour_correlators_vs_exact_max", 0.0)) < GATES["colour"], ci)
        for sc, v in c["scales"].items():
            k = f"{ch}/{sc}"
            h = v["hard_BN_minimal"]
            chk(k + "/H2_recomputed_equals_published", abs(h["H2_recomputed_minus_published"]) <= GATES["H2_recomputed_over_u"] * h["u_two_Re_H0_H2_nl1"], h["H2_recomputed_minus_published"])
            chk(k + "/hard_sum_is_H2_plus_cross_once", abs(h["sum"] - h["two_Re_H0_H2_nl1"] - h["cross_term00_from_laurent_decomposition"]) <= 1e-15 * abs(h["sum"]), h["sum"])
            chk(k + "/cross_equals_eps0xeps0_term", abs(h["two_Re_H1const_H1light"] - h["cross_term00_from_laurent_decomposition"]) <= 1e-15 * abs(h["two_Re_H1const_H1light"]), h["two_Re_H1const_H1light"])
            pt = v["minimal_H1_relation"]["pole_residual_over_loop_norm_M0"]
            chk(k + "/minimal_H1_poles", pt["A_-2"] < GATES["pole_A_-2"] and pt["A_-1"] < GATES["pole_A_-1"] and pt["L_-2"] < GATES["pole_L"] and pt["L_-1"] < GATES["pole_L"], pt)
            rc = v["route_checks"]
            if ch == "qqbar":
                chk(k + "/route_A", rc["two_M0_A_ren_rel_dev"] < GATES["route_rel_qqbar_A"], rc["two_M0_A_ren_rel_dev"])
                chk(k + "/route_L", rc["two_M0_L_ren_eps0_rel_dev"] < GATES["route_rel_L"] and rc["L_proportional_to_M0_max"] < 1e-12, rc)
                chk(k + "/route2_cross", rc["cross_route2_dev_over_modelled_u"] < GATES["cross_route2_over_u"], rc["cross_route2_dev_over_modelled_u"])
                if "nl_nh_subset_rel_dev" in rc:
                    chk(k + "/nl_nh_subset_vs_mixed_package", rc["nl_nh_subset_rel_dev"] < 1e-9, rc["nl_nh_subset_rel_dev"])
            else:
                chk(k + "/route_H1", rc["two_M0_H1_nl0_rel_dev"] < GATES["route_rel_gg_H1"] * 100 and rc["two_M0_H1_nl1_rel_dev"] < GATES["route_rel_gg_H1"], rc)
            chk(k + "/transport_variant", v["observed_variation"]["dev_over_modelled_u"] < GATES["transport_variant_over_u"], v["observed_variation"])
            g = GATES["dv_pole_qqbar_born" if ch == "qqbar" else "dv_pole_gg_born"]
            chk(k + "/dv_poles", max(v["poles"]["double_virtual_residual_over_born_scale"].values()) < g, v["poles"]["double_virtual_residual_over_born_scale"])
            if "release_nl1_reproduction_rel" in v:
                chk(k + "/release_nl1", max(v["release_nl1_reproduction_rel"].values()) < GATES["release_rel"], max(v["release_nl1_reproduction_rel"].values()))
    for key, rows in extra["positive_order_consistency"].items():
        worst = max(x["dev_over_u"] for x in rows.values())
        chk("positive_order/" + key, worst < GATES["positive_order_over_u"], worst)
    for ch, h in extra["h1_rge"].items():
        worst = max(h["max_rel_mismatch_over_loop_norm_M0"].values())
        chk("h1_rge/" + ch, worst < GATES["h1_rge"], worst)
    return {"checks": n, "failed": fails}


def to_json(x):
    if isinstance(x, dict):
        return {str(k): to_json(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [to_json(v) for v in x]
    if isinstance(x, (complex, np.complexfloating)):
        return [float(x.real), float(x.imag)]
    if isinstance(x, (np.floating, np.integer)):
        return float(x)
    if isinstance(x, np.ndarray):
        return to_json(x.tolist())
    return x


def full_run(mutate=None):
    import time
    r = build(mutate=mutate)
    doc = r.pop("_ctx")["doc"]
    w, c = time.perf_counter(), time.process_time()
    rs, qv, gv = modules()
    for ch, cc in r["channels"].items():
        G = rs.gram(ch)
        for sc, v in cc["scales"].items():
            rows = one_loop_vectors(rs, doc, ch, SCALES[sc])
            v["hard_BN_minimal"]["cross_term00_from_laurent_decomposition"] = cross_term00(rows, G)
    extra = {"positive_order_consistency": positive_order_consistency(rs, qv, gv, doc), "h1_rge": {}}
    for ch in ("qqbar", "gg"):
        K, _ = colour_ops(rs, ch)
        extra["h1_rge"][ch] = h1_rge_check(rs, doc, ch, K, doc["kinematics"]["momenta"])
    pins = verify_pins()
    chk = run_checks(r, extra)
    if pins["mismatches"]:
        chk["failed"].append(("pins", pins["mismatches"]))
    r["timing_s"]["verifier_checks"] = {"wall": time.perf_counter() - w, "cpu": time.process_time() - c}
    return r, extra, pins, chk


def headline(r):
    out = {}
    for ch, c in r["channels"].items():
        for sc, v in c["scales"].items():
            h = v["hard_BN_minimal"]
            out[f"{ch}/{sc}"] = {"hard_BN_nl1": h["sum"], "u_linear": h["u_sum_linear"],
                                 "two_Re_H0_H2_nl1": h["two_Re_H0_H2_nl1"], "two_Re_H1const_H1light": h["two_Re_H1const_H1light"],
                                 "laurent_renormalized": {k: x["sum"] for k, x in v["laurent"]["renormalized"].items()},
                                 "laurent_bare": {k: x["sum"] for k, x in v["laurent"]["bare"].items()}}
    return out


def compare_frozen(r):
    frozen = json.loads(RESULTS.read_text())["headline"]
    now = to_json(headline(r))
    bad = []

    def walk(a, b, path):
        if isinstance(a, dict):
            for k in a:
                walk(a[k], b.get(k) if isinstance(b, dict) else None, path + "/" + k)
        elif isinstance(a, float):
            if b is None or abs(a - b) > GATES["frozen_rel"] * max(abs(a), 1e-30):
                bad.append((path, a, b))
    walk(frozen, now, "")
    return bad


def main(argv):
    r, extra, pins, chk = full_run()
    if "--write" in argv:
        meta = json.loads((HERE / "meta.json").read_text())
        doc = {"schema": "nl1-archived500-double-virtual/results/1", **meta, "headline": to_json(headline(r)),
               "detail": to_json(r), "controls": to_json(extra), "pins_verified": pins,
               "checks": {"count": chk["checks"], "failed": to_json(chk["failed"])}, "gates": GATES}
        RESULTS.write_text(json.dumps(doc, indent=1) + "\n")
    frozen_bad = compare_frozen(r) if RESULTS.exists() else [("results.json", "missing")]
    ok = not chk["failed"] and not frozen_bad
    rep = {"verdict": "PASS" if ok else "FAIL", "checks": chk["checks"], "failed": to_json(chk["failed"]),
           "frozen_mismatches": to_json(frozen_bad), "pins": pins, "timing_s": r["timing_s"], "headline": to_json(headline(r))}
    if "--json" in argv:
        print(json.dumps(rep, indent=1))
    else:
        for k, v in rep["headline"].items():
            print(f"{k:18s} hard_BN_nl1 = {v['hard_BN_nl1']:+.12e} +- {v['u_linear']:.2e}   "
                  f"[2Re<H0|H2> {v['two_Re_H0_H2_nl1']:+.12e}, 2Re<H1c|H1l> {v['two_Re_H1const_H1light']:+.12e}]")
        print(f"checks {chk['checks']}, failed {len(chk['failed'])}, frozen mismatches {len(frozen_bad)}, pins {pins['files']} files / {len(pins['mismatches'])} mismatches")
        print("VERDICT:", rep["verdict"])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
