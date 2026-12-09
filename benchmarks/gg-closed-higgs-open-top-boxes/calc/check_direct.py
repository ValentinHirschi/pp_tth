"""Independent integration check of the box currents (no PV, no OneLOop, no n-interpolation).

For an IR- and UV-finite box the eps^0 coefficient is the 4D integral, evaluated here directly:
  J = int d^4k/(i pi^2) N(k)/prod_i D_i = int_simplex dx [ N(-R)/Delta^2 - sum_mu eta_mumu Q_mu(R)/(2 Delta) ],
  R = sum x_i r_i,  Delta = sum x_i m_i^2 - sum_{i<j} x_i x_j (r_i - r_j)^2 - i0,  Q(l) = quadratic-in-l part of N(-R + l),
with a complex contour deformation of the cube variables t -> t - i lambda t(1-t) dDelta/dt (Im Delta <= 0: the causal
-i0 sheet).  The numerator enters through its exact 4D polynomial coefficients (n = 0).  Compared, per graph and per
(h3, h4, sigma, lambda) component, with the production PV + OneLOop current at eps^0 (whose poles must vanish here).

Configurations:
  'deformed': physical momenta with p3^2 = p4^2 = 0.55 m^2, p_j^2 = -(40 GeV)^2 (IR finite, s34 > 4 m^2 kept,
              so the 3t1g (tt cut) and 1t3g (gg cut) boxes keep an absorptive part: causal-sheet sensitive);
  'physical': the event itself, only for graphs that are IR finite there (2t2g with q at the ggg vertex).
Controls: deformation sign flipped (anti-causal sheet), lambda halved, quadrature order raised.
"""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss as roots_legendre   # the producer used scipy's; same nodes to rounding

import common
import boxes
import dirac
import pv
import run_d


def simplex_map(t):
    t1, t2, t3 = t[..., 0], t[..., 1], t[..., 2]
    x = np.stack([1 - t1, t1 * (1 - t2), t1 * t2 * (1 - t3), t1 * t2 * t3], axis=-1)
    jac = t1 ** 2 * t2
    return x, jac


def deform_integral(box, coef, nq=40, lam=0.5, sign=1.0, chunk=4096, diag=None):
    props = box.props
    r = np.array([p[0] for p in props])
    m2 = np.array([p[1] for p in props])
    S = np.array([[pv.mdot(a - b, a - b) for b in r] for a in r])
    scale = max(abs(S).max(), m2.max())
    u, w = roots_legendre(nq)
    u = (u + 1) / 2
    w = w / 2
    # sigmoidal endpoint smoothing t = u^3/(u^3 + (1-u)^3)
    den = u ** 3 + (1 - u) ** 3
    w = w * 3 * u ** 2 * (1 - u) ** 2 / den ** 2
    u = u ** 3 / den
    T = np.array(np.meshgrid(u, u, u, indexing="ij")).reshape(3, -1).T
    W = np.einsum("i,j,k->ijk", w, w, w).reshape(-1)
    # deformation normalisation: largest |dDelta/dt| on the real grid (so kappa <= lam/4)
    def Delta_r(tt):
        x, _ = simplex_map(tt)
        return np.einsum("pi,i->p", x, m2) - 0.5 * np.einsum("pi,pj,ij->p", x, x, S)
    hh = 1e-6
    gmax = 0.0
    for a in range(3):
        da = np.zeros(3)
        da[a] = hh
        gmax = max(gmax, float(np.max(np.abs((Delta_r(T + da) - Delta_r(T - da)) / (2 * hh)))))
    scale = gmax
    N0, C1, C2, C3 = coef["T0"], coef["T1"], coef["t2"], coef["t3"]
    eta = np.array([1.0, -1, -1, -1])
    trC2 = np.einsum("m,mm...->...", eta, C2)
    trC3 = np.einsum("m,mmr...->r...", eta, C3)        # sum_mu eta C3_{mu mu rho}
    out = 0
    for s0 in range(0, len(W), chunk):
        t = T[s0:s0 + chunk].astype(complex)
        wt = W[s0:s0 + chunk]

        def Delta(tt):
            x, _ = simplex_map(tt)
            return np.einsum("pi,i->p", x, m2) - 0.5 * np.einsum("pi,pj,ij->p", x, x, S)
        # gradient by complex-safe central differences of the polynomial (exact to rounding for quadratics in x)
        h = 1e-6
        g = np.zeros_like(t)
        for a in range(3):
            dt = np.zeros(3)
            dt[a] = h
            g[:, a] = (Delta(t + dt) - Delta(t - dt)) / (2 * h)
        g = g.real
        kappa = -sign * lam / scale * t.real * (1 - t.real) * g
        z = t + 1j * kappa
        # Jacobian of z(t): dz_a/dt_b = delta_ab + i dkappa_a/dt_b (numerical)
        Jm = np.zeros((len(wt), 3, 3), complex)
        for b in range(3):
            dt = np.zeros(3)
            dt[b] = h
            gp = np.zeros_like(t)
            gm = np.zeros_like(t)
            for a in range(3):
                da = np.zeros(3)
                da[a] = h
                gp[:, a] = ((Delta(t + dt + da) - Delta(t + dt - da)) / (2 * h)).real
                gm[:, a] = ((Delta(t - dt + da) - Delta(t - dt - da)) / (2 * h)).real
            tp, tm = (t + dt).real, (t - dt).real
            kp = -sign * lam / scale * tp * (1 - tp) * gp
            km = -sign * lam / scale * tm * (1 - tm) * gm
            Jm[:, :, b] = np.eye(3)[:, b] + 1j * (kp - km) / (2 * h)
        detJ = np.linalg.det(Jm)
        x, jac = simplex_map(z)
        D = np.einsum("pi,i->p", x, m2) - 0.5 * np.einsum("pi,pj,ij->p", x, x, S)
        if diag is not None:
            diag["max_im_delta_over_scale"] = max(diag.get("max_im_delta_over_scale", -1e300), float(np.max(sign * D.imag)) / scale)
            diag["min_abs_delta_over_scale"] = min(diag.get("min_abs_delta_over_scale", 1e300), float(np.min(np.abs(D))) / scale)
        R = np.einsum("pi,im->pm", x, r)
        mR = -R
        val = (N0[None] + np.einsum("pm,m...->p...", mR, C1) + np.einsum("pm,pn,mn...->p...", mR, mR, C2)
               + np.einsum("pm,pn,pr,mnr...->p...", mR, mR, mR, C3))
        trQ = trC2[None] + 3 * np.einsum("pr,r...->p...", mR, trC3)
        integrand = val / D[:, None, None, None, None] ** 2 - trQ / (2 * D[:, None, None, None, None])
        fac = wt * jac * detJ
        out = out + np.einsum("p,p...->...", fac, integrand)
    return out


def deformed_P(P, j, mt):
    """p3 -> p3 + d, p4 -> p4 - d (spatial, d = 150 GeV along x; total momentum kept), p3^2 = p4^2 = 0.55 m^2,
    p_j^2 = -(40 GeV)^2.  s34 stays well above 4 m^2 (tt and gg cuts open)."""
    Q = {k: v.copy() for k, v in P.items()}
    d = np.array([0.0, 150.0, 0.0, 0.0])
    Q["p3"] = Q["p3"] + d
    Q["p4"] = Q["p4"] - d
    for key, m2 in (("p3", 0.55 * mt ** 2), ("p4", 0.55 * mt ** 2)):
        v = Q[key]
        v[0] = math.sqrt(m2 + v[1] ** 2 + v[2] ** 2 + v[3] ** 2)
    kj = "p1" if j == 1 else "p2"
    v = Q[kj]
    v[0] = math.sqrt(max(v[1] ** 2 + v[2] ** 2 + v[3] ** 2 - 40.0 ** 2, 0))
    return Q


def run(a):
    mem, byid = common.members()
    pt, P = common.point(a.point)
    mt = float(common.kin.MT)
    mu2 = mt ** 2
    pv.reset()
    pv.configure(mt)
    pv.set_snap([mt ** 2], float(2 * common.kin.mdot(pt["momenta"][0], pt["momenta"][1])))
    C0 = dirac.Cliff(0)
    rows4, cols4 = run_d.spinor_rows_cols(C0, pt)
    step = boxes.parse_step(a.step, mt)
    res = {"point": a.point, "nq": a.nq, "step_GeV": step, "graphs": {}}
    for c in mem:
        if c["name"] not in a.graphs.split(","):
            continue
        r = byid[c["id"]]
        b0 = boxes.Box(r, P, mt)
        configs = [("deformed", deformed_P(P, b0.j, mt))]
        if b0.vtype[b0.q_vertex] == "V_36" and b0.content["t"] == 2:
            configs.append(("physical", P))
        for cname, PP in configs:
            t0 = time.perf_counter()
            bx = boxes.Box(r, PP, mt)
            # production path (PV + OneLOop + n-interpolation), generic external rows/cols
            J, info = run_d.box_current(bx, pt, mu2, rows_cols=lambda C: (np.array([C.ext_row(x) for x in rows4]),
                                                                          np.array([C.ext_col(x) for x in cols4.T]).T), step=step)
            coef = boxes.contraction_coefficients(bx, C0, rows4, cols4, step=step)
            Jd = deform_integral(bx, coef, nq=a.nq)
            t_dir = time.perf_counter() - t0
            sc = np.max(np.abs(Jd))
            rec = {"class": c["class"], "config": cname,
                   "props_m2": [p[1] for p in bx.props],
                   "invariants": {"s34": pv.mdot(PP["p3"] + PP["p4"], PP["p3"] + PP["p4"]), "p3sq": pv.mdot(PP["p3"], PP["p3"]),
                                  "pjsq": pv.mdot(bx.pj, bx.pj), "q2": pv.mdot(bx.q_in, bx.q_in)},
                   "pv_poles_max_abs": float(max(np.max(np.abs(J[..., 0])), np.max(np.abs(J[..., 1])))),
                   "max_abs_direct": float(sc), "max_abs_im_direct": float(np.max(np.abs(Jd.imag))),
                   "max_abs_diff": float(np.max(np.abs(J[..., 2] - Jd))), "rel_diff": float(np.max(np.abs(J[..., 2] - Jd)) / sc),
                   "seconds": t_dir}
            if cname == "deformed" or a.nq:
                Jflip = deform_integral(bx, coef, nq=a.nq, sign=-1.0)
                Jlam = deform_integral(bx, coef, nq=a.nq, lam=0.25)
                rec["control_anticausal_rel_diff"] = float(np.max(np.abs(J[..., 2] - Jflip)) / sc)
                rec["control_conj_pv_rel_diff"] = float(np.max(np.abs(np.conj(J[..., 2]) - Jd)) / sc)
                rec["lambda_half_rel_change"] = float(np.max(np.abs(Jlam - Jd)) / sc)
                Jhi = deform_integral(bx, coef, nq=a.nq + 16)
                rec["nq_plus16_rel_change"] = float(np.max(np.abs(Jhi - Jd)) / sc)
                rec["control_sign_flip_rel_diff"] = float(np.max(np.abs(-J[..., 2] - Jd)) / sc)
                rec["control_drop_pi2_norm_rel_diff"] = float(np.max(np.abs(J[..., 2] * math.pi ** 2 - Jd)) / sc)
            res["graphs"][f"{c['name']}|{cname}"] = rec
            print(c["name"], cname, {k: (f"{v:.3e}" if isinstance(v, float) else v) for k, v in rec.items() if k not in ("invariants", "props_m2")}, flush=True)
    return res


def sector_integral(box, coef, nq=24, lam=1.0, sign=1.0, chunk=8192, diag=None):
    """Projective primary (x_l = 1) x secondary (x_k = t largest, others t y) sector decomposition of the simplex,
    each sector a cube (t, y_a, y_b) with Jacobian t^2; homogeneous integrand
        N(-R)/Dh^2 - trQ(R)/(2 U^2 Dh),  U = sum x,  R = sum x r / U,  Dh = U sum x m^2 - sum_{i<j} x_i x_j s_ij;
    contour deformation v -> v - i lam v(1-v) dDh/dv / gmax per cube variable (causal for sign=+1)."""
    props = box.props
    r = np.array([p[0] for p in props])
    m2 = np.array([p[1] for p in props])
    S = np.array([[pv.mdot(a - b, a - b) for b in r] for a in r])
    u, w = roots_legendre(nq)
    u = (u + 1) / 2
    w = w / 2
    den = u ** 3 + (1 - u) ** 3
    w = w * 3 * u ** 2 * (1 - u) ** 2 / den ** 2
    u = u ** 3 / den
    V = np.array(np.meshgrid(u, u, u, indexing="ij")).reshape(3, -1).T
    W = np.einsum("i,j,k->ijk", w, w, w).reshape(-1)
    N0, C1, C2, C3 = coef["T0"], coef["T1"], coef["t2"], coef["t3"]
    eta = np.array([1.0, -1, -1, -1])
    trC2 = np.einsum("m,mm...->...", eta, C2)
    trC3 = np.einsum("m,mmr...->r...", eta, C3)
    out = 0
    for l in range(4):
        for k in range(4):
            if k == l:
                continue
            ab = [i for i in range(4) if i not in (l, k)]

            def xmap(v):
                x = np.zeros(v.shape[:-1] + (4,), dtype=v.dtype)
                x[..., l] = 1
                x[..., k] = v[..., 0]
                x[..., ab[0]] = v[..., 0] * v[..., 1]
                x[..., ab[1]] = v[..., 0] * v[..., 2]
                return x

            def Dh(v):
                x = xmap(v)
                U = x.sum(-1)
                return U * np.einsum("pi,i->p", x, m2) - 0.5 * np.einsum("pi,pj,ij->p", x, x, S)
            h = 1e-6
            E = np.eye(3) * h
            grads = np.array([((Dh(V + E[a]) - Dh(V - E[a])) / (2 * h)) for a in range(3)]).T
            gmax = float(np.max(np.abs(grads)))
            for s0 in range(0, len(W), chunk):
                v = V[s0:s0 + chunk]
                wt = W[s0:s0 + chunk]

                def kap(vv):
                    g = np.array([((Dh(vv + E[a]) - Dh(vv - E[a])) / (2 * h)).real for a in range(3)]).T
                    return -sign * lam / gmax * vv * (1 - vv) * g
                kv = kap(v)
                z = v + 1j * kv
                Jm = np.zeros((len(wt), 3, 3), complex)
                for b in range(3):
                    Jm[:, :, b] = np.eye(3)[:, b] + 1j * (kap(v + E[b]) - kap(v - E[b])) / (2 * h)
                detJ = np.linalg.det(Jm)
                x = xmap(z)
                U = x.sum(-1)
                D = U * np.einsum("pi,i->p", x, m2) - 0.5 * np.einsum("pi,pj,ij->p", x, x, S)
                if diag is not None:
                    diag["max_im_Dh_over_gmax"] = max(diag.get("max_im_Dh_over_gmax", -1e300), float(np.max(sign * D.imag)) / gmax)
                mR = -np.einsum("pi,im->pm", x, r) / U[:, None]
                val = (N0[None] + np.einsum("pm,m...->p...", mR, C1) + np.einsum("pm,pn,mn...->p...", mR, mR, C2)
                       + np.einsum("pm,pn,pr,mnr...->p...", mR, mR, mR, C3))
                trQ = trC2[None] + 3 * np.einsum("pr,r...->p...", mR, trC3)
                sh = (slice(None),) + (None,) * (val.ndim - 1)
                integrand = val / D[sh] ** 2 - trQ / (2 * (U ** 2 * D)[sh])
                fac = wt * z[:, 0] ** 2 * detJ
                out = out + np.einsum("p,p...->...", fac, integrand)
    return out
