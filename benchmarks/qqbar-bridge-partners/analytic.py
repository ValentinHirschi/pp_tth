"""Independent analytic route for the twelve s-channel light-bubble partners (per unit n_l).

No native code, no kin.py: only numpy, mpmath and the event momenta (read from the fixture files).

Every partner graph G equals c_G(eps) times one colour-octet Born diagram B_k (k = Higgs next to t /
next to tbar), exactly in D = 4 - 2 eps, because each one-loop factor is a scalar multiple of gamma^mu
(massless on-shell vertex) or of g^{mu nu} (bubble) once contracted with conserved four-dimensional
currents and the transverse light bubble.  Derivation (Peskin-Schroeder rules, g_s = 1, Feynman gauge,
raw measure m = (mu^2)^eps/(16 pi^2) per loop after int d^Dk/(2pi)^D -> i m int d^Dk/(i pi^{D/2})):

  B0  = int 1/(k^2 (k+q)^2)            = r_G (-s-i0)^-eps / (eps (1-2eps)),  r_G = G(1+e)G(1-e)^2/G(1-2e)
  sC0 = s int 1/(k^2 (k-p1)^2 (k+p2)^2) = r_G (-s-i0)^-eps / eps^2

  light bubble    pi_q  = -T_F 2(D-2)/(D-1) B0 m        (closed loop -1, Tr T^aT^b = T_F)
  gluon bubble    pi_gl = +C_A (6D-5)/(4(D-1)) B0 m     (symmetry 1/2; g^{mu nu} part only)
  ghost bubble    pi_gh = +C_A 1/(4(D-1)) B0 m          (closed ghost loop -1; g^{mu nu} part only)
  Abelian vertex  F_A   = (C_F - C_A/2) [-2 sC0 - (3+2eps) B0] m      (T^b T^a T^b)
  g g g vertex    F_NA  = -(C_A/2) B0 m                               (T^c T^d f^{dca} = -i C_A/2 T^a)

The insertion of i Pi^{mu nu} = i (A g + B q q) between two -i g/s propagators multiplies the bare
propagator by A/s (the q q parts vanish against the conserved currents / transverse light bubble).
The vertex form factor is extracted with the D-dimensional projector Tr[p2 Gamma^mu p1 gamma_mu].

  graph value 2<B|M_G> = 2 c_G <B|B_k>,   c_G = pi_q * {F_A, F_NA, pi_gl, pi_gh}

<B|B_k> = sum_{spins, colours} B^* B_k is computed here from Dirac traces with explicit matrices
(colour factor Tr(T^aT^b)Tr(T^aT^b) = 2).

  python -B analytic.py OUT.json
"""
import json
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CF, CA, TF = mp.mpf(4) / 3, mp.mpf(3), mp.mpf(1) / 2
ORD = list(range(-4, 2))

# ------------------------------------------------------------------ events (momenta only)
def load_events():
    ev = {}
    # archived 500 GeV event exported from kin.load_point() (provenance inside the fixture)
    a = json.loads((HERE / "fixtures" / "archived-point.json").read_text())
    ev["archived"] = a
    b = json.loads((HERE / "fixtures" / "authors1tev-point.json").read_text())
    ev["authors1tev"] = {"name": b["name"], "mt_GeV": b["mt_GeV"], "mh_GeV": b["mh_GeV"], "momenta_GeV": b["momenta_GeV"]}
    return ev


# ------------------------------------------------------------------ own Dirac algebra (Dirac representation)
I2, Z2 = np.eye(2), np.zeros((2, 2))
SIG = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])]
GAM = [np.block([[I2, Z2], [Z2, -I2]]).astype(complex)] + [np.block([[Z2, s], [-s, Z2]]).astype(complex) for s in SIG]
MET = np.diag([1.0, -1, -1, -1])
ONE = np.eye(4, dtype=complex)


def sl(p):
    return sum(MET[m, m] * p[m] * GAM[m] for m in range(4))


def bar(M):
    return GAM[0] @ M.conj().T @ GAM[0]


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def born_overlaps(e):
    """<B|B_k> (colour and spin summed, unaveraged, GeV^-2), k = 0: H next to t, 1: H next to tbar."""
    p1, p2, p3, p4, p5 = [np.asarray(p, dtype=float) for p in e["momenta_GeV"]]
    m = e["mt_GeV"]
    s = mdot(p1 + p2, p1 + p2)
    P = [p3 + p5, -(p4 + p5)]
    D = [mdot(x, x) - m * m for x in P]
    # colour-stripped diagram k:  (1/s) [vbar2 gamma_mu u1] [ubar3 N_k^mu v4] / D_k, common phase dropped
    def N(k, mu):
        return (sl(P[0]) + m * ONE) @ GAM[mu] / D[0] if k == 0 else GAM[mu] @ (sl(P[1]) + m * ONE) / D[1]
    L = np.array([[np.trace(sl(p2) @ GAM[a] @ sl(p1) @ GAM[b]) for b in range(4)] for a in range(4)])
    out = []
    for k in (0, 1):
        tot = 0j
        for kk in (0, 1):
            for a in range(4):
                for b in range(4):
                    H = np.trace((sl(p3) + m * ONE) @ N(k, a) @ (sl(p4) - m * ONE) @ bar(N(kk, b)))
                    tot += MET[a, a] * MET[b, b] * np.conj(L[a, b]) * H
        out.append(2.0 * tot / s ** 2)   # colour sum 2; |coupling and propagator phases| = 1
    return complex(out[0]), complex(out[1]), float(s)


# ------------------------------------------------------------------ exact eps functions
def factors(s, mu2):
    def rG(e):
        return mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e)

    def ms(e):  # (-s - i0)^-eps with s > 0, times (mu^2)^eps / 16 pi^2
        return mp.power(s, -e) * mp.expj(mp.pi * e) * mp.power(mu2, e) / (16 * mp.pi ** 2)

    def B0(e):
        return rG(e) / (e * (1 - 2 * e)) * ms(e)

    def sC0(e):
        return rG(e) / e ** 2 * ms(e)

    def D(e):
        return 4 - 2 * e
    return {
        "pi_q": lambda e: -TF * 2 * (D(e) - 2) / (D(e) - 1) * B0(e),
        "pi_gl": lambda e: CA * (6 * D(e) - 5) / (4 * (D(e) - 1)) * B0(e),
        "pi_gh": lambda e: CA / (4 * (D(e) - 1)) * B0(e),
        "F_A": lambda e: (CF - CA / 2) * (-2 * sC0(e) - (3 + 2 * e) * B0(e)),
        "F_NA": lambda e: -(CA / 2) * B0(e),
    }


def laurent(f, lo, hi, rho=mp.mpf("0.2"), M=96):
    pts = [rho * mp.expj(2 * mp.pi * j / M) for j in range(M)]
    vals = [f(z) for z in pts]
    return {k: sum(v * mp.expj(-2 * mp.pi * j * k / M) for j, v in enumerate(vals)) / M / rho ** k for k in range(lo, hi + 1)}


GRAPHS = {  # name: (factor, Born diagram k) -- assignments re-derived from the census spine
    "D094": ("F_A", 0), "D102": ("F_A", 1), "D030": ("F_NA", 0), "D035": ("F_NA", 1),
    "D012": ("pi_gl", 0), "D013": ("pi_gl", 0), "D015": ("pi_gl", 1), "D016": ("pi_gl", 1),
    "D000": ("pi_gh", 0), "D001": ("pi_gh", 0), "D002": ("pi_gh", 1), "D003": ("pi_gh", 1),
}


def main(outp):
    t0 = time.perf_counter()
    mp.mp.dps = 40
    res = {"schema": "qqbar-bridge-partners-analytic/1", "orders": ORD, "events": {}}
    for name, e in load_events().items():
        tb = time.perf_counter()
        b0, b1, s = born_overlaps(e)
        t_born = time.perf_counter() - tb
        ev = {"s_GeV2": s, "born_overlap": [[b0.real, b0.imag], [b1.real, b1.imag]], "born_sum": (b0 + b1).real,
              "born_seconds": t_born, "scales": {}}
        for mu2 in (e["mt_GeV"] ** 2, 1.0):
            F = factors(mp.mpf(s), mp.mpf(mu2))
            ser = {}
            for key in ("F_A", "F_NA", "pi_gl", "pi_gh"):
                ser[key] = laurent(lambda z, key=key: F["pi_q"](z) * F[key](z), -4, 1)
            single = {k: {str(o): [float(mp.re(v)), float(mp.im(v))] for o, v in laurent(F[k], -2, 3).items()}
                      for k in F}
            gr, tot = {}, {o: mp.mpc(0) for o in ORD}
            groups = {"vertex_A": {o: mp.mpc(0) for o in ORD}, "vertex_NA": {o: mp.mpc(0) for o in ORD},
                      "gluon_bubble": {o: mp.mpc(0) for o in ORD}, "ghost_bubble": {o: mp.mpc(0) for o in ORD}}
            gname = {"F_A": "vertex_A", "F_NA": "vertex_NA", "pi_gl": "gluon_bubble", "pi_gh": "ghost_bubble"}
            for g, (key, k) in GRAPHS.items():
                ov = (b0, b1)[k]
                vals = {o: 2 * ser[key][o] * mp.mpc(ov.real, ov.imag) for o in ORD}
                gr[g] = {"two_re_raw": [float(mp.re(vals[o])) for o in ORD], "two_im_raw": [float(mp.im(vals[o])) for o in ORD]}
                for o in ORD:
                    tot[o] += vals[o]
                    groups[gname[key]][o] += vals[o]

            def proj(v):
                ex = laurent(lambda z: mp.exp(2 * mp.euler * z), 0, 6)
                vexp = {o: sum(v[o - j] * ex[j] for j in range(0, 6) if (o - j) in v) for o in ORD}
                return {"two_re_raw": [float(mp.re(v[o])) for o in ORD], "two_im_raw": [float(mp.im(v[o])) for o in ORD],
                        "two_re_exp": [float(mp.re(vexp[o])) for o in ORD], "two_im_exp": [float(mp.im(vexp[o])) for o in ORD]}
            ev["scales"][repr(float(mu2))] = {"mu2_GeV2": float(mu2), "single_factors_laurent": single, "graphs": gr,
                                              "groups": {k: proj(v) for k, v in groups.items()}, "total": proj(tot)}
        res["events"][name] = ev
    # literature check of the Abelian form factor (Gehrmann-Huber-Maitre 2005, C_F part, through eps^1)
    z2, z3 = mp.zeta(2), mp.zeta(3)
    lit = {-2: -2, -1: -3, 0: -8 + z2, 1: -16 + 3 * z2 / 2 + 14 * z3 / 3}
    mine = laurent(lambda e: 16 * mp.pi ** 2 * (-2 * mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e) / e ** 2
                                                - (3 + 2 * e) * mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e) / (e * (1 - 2 * e)))
                   / (16 * mp.pi ** 2) * mp.exp(mp.euler * e), -2, 1)
    res["literature_form_factor"] = {str(k): {"mine": float(mp.re(mine[k])), "GHM2005": float(lit[k]),
                                              "diff": float(abs(mine[k] - lit[k]))} for k in lit}
    # Feynman-gauge Z3 pole coefficients at D = 4 (per g^2/16pi^2 eps): gluon 19/12 C_A, ghost 1/12 C_A, quark -4/3 T_F
    res["z3_poles"] = {"gluon": float(CA * 19 / 12), "ghost": float(CA / 12), "quark": float(-TF * 4 / 3),
                       "formula_gluon": float(CA * 19 / 12), "formula_ghost": float(CA * (1 / mp.mpf(12)))}
    res["seconds"] = time.perf_counter() - t0
    Path(outp).write_text(json.dumps(res, indent=1) + "\n")
    for n, ev in res["events"].items():
        for k, sc in ev["scales"].items():
            print(n, k, "2Re", ["%.10e" % x for x in sc["total"]["two_re_raw"]])
            print(n, k, "2Im", ["%.10e" % x for x in sc["total"]["two_im_raw"]])
    print(json.dumps(res["literature_form_factor"]))


if __name__ == "__main__":
    main(sys.argv[1])
