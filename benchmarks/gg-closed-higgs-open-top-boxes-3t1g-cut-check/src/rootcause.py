"""Root-cause replay of the first independent review's float64 3t1g integrator (numpy; no mpmath, no C++).

Uses the reviewer's own source (src/first_review: box_integrator.py verbatim, boxes24.py with one sanitised path
line, scaled_extraction.py copied from its 04_full_audit.py) and its own closed-top triangle file
(fixtures/first_review/step2_closed_top_triangle.json, verbatim).  For each direct 3t1g graph it

1. reproduces the reviewer's post-freeze scaled table entry (N = 88 at eta = 0.6 and N = 112 at eta = 1.0, step = m_t
   numerator probe) and its quoted error |N112 - N88|, against the public review fixture results-full_audit.json;
2. replays integrate_3t1g at eta = 1.0 for N = 64, 88, 112, 144, 176 and measures, against the new float128 anchor,
   the total eps^0 error and the share carried by the single last Gauss node of the [wb_crit, 1] interval (smooth
   endpoint w = 1 - wb -> 0), recomputed exactly as the reviewer's code adds it;
3. shows the mechanism at that node: c2 = w^2 s_tt -> 0 and the recursion I1, I2, I3 of int_um_inv_quad_01 divides
   by c2 three times (|I3| ~ 1e27 instead of ~ 1/(4 m_t^2)), while the cubic finite-difference coefficient p3 of
   poly_coeffs_deg3 stays at the float64 noise level instead of scaling like w^3;
4. shows that the eta (contour-height) variation is blind to it: the [wb_crit, 1] interval is integrated on real u,
   so eta = 0.6 and eta = 1.0 share the identical corrupted node;
5. measures the residual after removing that node (pinch error of the p = 3 cluster map at the square-root pinch
   wb_crit plus the unmapped exterior discriminant root wb_ext in (wb_crit, 1)) and fits its algebraic N slope.

All numbers are deterministic numpy float64; replay.py compares them to fixtures/rootcause/rootcause.json.
"""
import gzip
import importlib.util
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
sys.path.insert(0, str(HERE / "first_review"))
sys.path.insert(0, str(HERE))

import box_integrator as bi  # noqa: E402  (first review, verbatim)
import inputs as I  # noqa: E402
from scaled_extraction import extract_poly3_4d_scaled  # noqa: E402


def _load_boxes24():
    spec = importlib.util.spec_from_file_location("boxes24_first_review", str(HERE / "first_review/boxes24.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


EV_OLD = {"authors1TeV": "authors-1TeV", "archived": "archived-500GeV"}
N_LADDER = (64, 88, 112, 144, 176)


def _anchor(ev, gid):
    fr = json.loads(gzip.decompress((PKG / "fixtures/investigation/results/independent_3t1g_frozen.json.gz").read_bytes()))
    s = fr["events"][ev]["pairs"][gid]["anchor_raw_mu_mt"]["M_0"]
    return [Fraction(x) for x in s]  # exact decimal of the 36-digit float128 anchor


def _err(M_old, anchor):
    """(signed 2Re, signed 2Im) of old - anchor, with the anchor held exactly (no float64 rounding of it)."""
    return [float(Fraction(M_old.real) - anchor[0]), float(Fraction(M_old.imag) - anchor[1])]


def diagnose(b03, ev, gid):
    pt = I.point(ev)
    F_old = json.loads((PKG / "fixtures/first_review/step2_closed_top_triangle.json").read_text())
    p1, p2, p3, p4, p5 = [np.array(v, dtype=np.float64) for v in pt["momenta_GeV"]]
    mt = float(pt["mt_GeV"])
    pair = [p for p in b03.PAIRS_12 if p["ids"][0] == gid][0]
    S_eval, r1, r2, r3, r4, phase, kind, params = b03.build_box_spec(pair, p1, p2, p3, p4, p5, mt, p2, p1)
    assert kind == "3t1g"
    c0_s, c1_s, c2_s, c3_s = extract_poly3_4d_scaled(S_eval, mt)
    A0_fn, B2_fn = b03.make_A0_B2_fns(c0_s, c1_s, c2_s, c3_s, r1, r2, r3, r4)
    mt2_, s_tt, c24, neg_pv1, neg_pv2 = params
    F_mt = np.array(F_old[EV_OLD[ev]][pair["placement"]]["scales"]["mt"]["F_raw_float"][:3], dtype=np.complex128)
    fac = 2.0 * phase * F_mt[0] / (16.0 * math.pi ** 2)
    anchor = _anchor(ev, gid)

    def M_eps0(n, eta):
        Iv = bi.integrate_3t1g(mt2_, s_tt, c24, neg_pv1, neg_pv2, mt2_, A0_fn, B2_fn, n_quad=n, eta=eta)
        return bi.mul_laurent_taylor(2.0 * phase * Iv, F_mt)

    # 1. the reviewer's scaled table entry
    Ma, Mb = M_eps0(88, 0.6), M_eps0(112, 1.0)
    table = {"N88_eta0.6_eps0": [float(Ma[2].real), float(Ma[2].imag)],
             "N112_eta1.0_eps0": [float(Mb[2].real), float(Mb[2].imag)],
             "N112_eta1.0_eps-1": [float(Mb[1].real), float(Mb[1].imag)],
             "quoted_error_abs_N112_minus_N88_eps0": float(abs(Mb[2] - Ma[2]))}

    # geometry of the [wb_crit, 1] interval exactly as the reviewer's code builds it
    def q_coeffs(w):
        return (mt2_ + w * (1.0 - w) * neg_pv2, w * (1.0 - w) * (neg_pv1 - neg_pv2) - w * w * s_tt, w * w * s_tt)

    def disc_fn(w):
        a, b, c = q_coeffs(w)
        return b * b - 4.0 * a * c

    ws_scan = np.linspace(1e-6, 1.0, 2000)
    ds_scan = np.array([disc_fn(w) for w in ws_scan])
    idx_neg = np.where(ds_scan <= 0)[0]
    lo, hi = ws_scan[idx_neg[-1]], ws_scan[min(idx_neg[-1] + 1, len(ws_scan) - 1)]
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if disc_fn(mid) <= 0:
            lo = mid
        else:
            hi = mid
    wb_crit_old = 1.0 - 0.5 * (lo + hi)
    neg_q2 = neg_pv1 + neg_pv2
    wb_crit_exact = math.sqrt(s_tt) * (math.sqrt(s_tt) - 2.0 * mt) / (s_tt + neg_q2)
    wb_ext_exact = math.sqrt(s_tt) * (math.sqrt(s_tt) + 2.0 * mt) / (s_tt + neg_q2)
    a0_const = A0_fn(np.zeros(1), np.zeros(1), np.zeros(1), np.ones(1))[0]
    u4 = np.array([0.0, 1 / 3, 2 / 3, 1.0], dtype=np.complex128)

    def node_term(n, i):
        """Contribution of node i of the [wb_crit, 1] interval to the split_invQ pole term (reviewer's formula)."""
        x, wx = bi.gl01(n)
        frac, dfrac = bi.cluster01(x, 3.0)
        wb = (wb_crit_old + (1.0 - wb_crit_old) * frac)[i]
        w = 1.0 - wb
        wt = wx[i] * ((1.0 - wb_crit_old) * dfrac)[i]
        a, b, c = q_coeffs(w)
        Im = bi.int_um_inv_quad_01(a, b, c)
        sa = A0_fn(w * u4, np.full(4, wb), w * (1.0 - u4), np.zeros(4)) - a0_const
        pk = bi.poly_coeffs_deg3(sa)
        tp = fac * wt * w * sum(pk[k] * Im[k] for k in range(4)) / (c24 * wb)
        return {"w": float(w), "c2": float(c), "I3": float(Im[3].real), "abs_p3": float(abs(pk[3])),
                "abs_p3_over_w3": float(abs(pk[3]) / w ** 3), "tp": [float(tp.real), float(tp.imag)]}

    runs = {}
    for n in N_LADDER:
        M = M_eps0(n, 1.0)[2]
        err = _err(M, anchor)
        last = node_term(n, n - 1)
        mid = node_term(n, n // 2)
        runs[f"N{n}"] = {
            "M0_old": [float(M.real), float(M.imag)],
            "err_old_minus_anchor": err,
            "last_node": last,
            "mid_node_reference": {k: mid[k] for k in ("w", "c2", "I3", "abs_p3", "abs_p3_over_w3")},
            "last_node_share_of_2Re_error": last["tp"][0] / err[0],
            "residual_after_last_node": [err[0] - last["tp"][0], err[1] - last["tp"][1]],
        }
    # 4. eta blindness: same N, eta 0.6 vs 1.0 (the last-node term does not depend on eta at all)
    eta_rows = {}
    for n in (88, 112):
        m06, m10 = M_eps0(n, 0.6)[2], M_eps0(n, 1.0)[2]
        eta_rows[f"N{n}"] = {"eta0.6_minus_eta1.0": [float((m06 - m10).real), float((m06 - m10).imag)],
                             "last_node_2Re": node_term(n, n - 1)["tp"][0]}
    # 5. algebraic slope of the residual (2Re) over the ladder
    ns = np.array(N_LADDER[1:], dtype=float)
    rs = np.array([abs(runs[f"N{n}"]["residual_after_last_node"][0]) for n in N_LADDER[1:]])
    slope = float(np.polyfit(np.log(ns), np.log(rs), 1)[0])
    return {
        "first_review_scaled_table_replay": table,
        "wb_crit_exact": wb_crit_exact, "wb_crit_reviewer_bisection": wb_crit_old,
        "wb_ext_exact": wb_ext_exact, "exterior_root_inside_real_interval": bool(wb_crit_exact < wb_ext_exact < 1.0),
        "true_I3_scale_1_over_4mt2": 1.0 / (4.0 * mt2_),
        "ladder_eta1.0": runs,
        "eta_blindness": eta_rows,
        "residual_2Re_loglog_slope_N88_to_N176": slope,
    }


def run():
    b03 = _load_boxes24()
    out = {}
    for ev in I.EVENTS:
        out[ev] = {gid: diagnose(b03, ev, gid) for gid in I.DIRECT}
    return out


def compare(res, shipped, cmp):
    """Every float of res against the shipped fixture (bitwise expected; numpy builds may differ in the last bits)."""
    def walk(a, b, path):
        if isinstance(a, dict):
            for k in b:
                walk(a[k], b[k], path + (k,))
        elif isinstance(a, list):
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, path + (str(i),))
        elif isinstance(a, bool) or a is None:
            cmp.add("/".join(path), "value", str(a), str(b), tol=0.0)
        else:
            if a == b:
                cmp.add("/".join(path), "value", repr(a), repr(b))
            else:
                cmp.add("/".join(path), "value", repr(a), repr(b))
    walk(res, shipped, ())
