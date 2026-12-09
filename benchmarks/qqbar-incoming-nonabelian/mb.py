"""Independent finite two-fold Mellin-Barnes anchors for the six-line light-triangle top sector.

  python -B mb.py OUT.json

No IBP, no Gamma masters, no producer numbers: only numpy.  Euclidean region s = -1, propagators
1/(-q^2), measure d^Dk/(i pi^{D/2}) per loop.  Momenta (hand routing of the light-triangle graphs):
  outer loop l:  l^2, g1^2 = (l-p1)^2, g2^2 = (l+p2)^2           (two on-shell legs p1, p2; p_i^2 = 0)
  inner loop r:  r^2, (r+g1)^2, (r+q)^2,  q = p1 + p2            (off-shell massless triangle)
Native D096 family (asserted against coeffs.json by anchors.py): l = k2 + p1, r = k1 + k2, so the
family ISP  k1.p1 = r.p1 - l.p1.

Inner triangle, unit powers, lambda = 3 - D/2 (Feynman parameters, two MB splittings of F^-lambda):
  T = 1/G(D-3) (2 pi i)^-2 int dz1 dz2 G(-z1) G(-z2) G(lambda+z1+z2) G(1-lambda-z2) G(1+z1+z2) G(1-lambda-z1)
      (-g1^2)^z1 (-g2^2)^z2 (-s)^(-lambda-z1-z2)
Outer triangle with powers nu1 (g1), nu2 (l), nu3 (g2), nu = sum:
  G(nu-D/2) G(D/2-nu+nu1) G(D/2-nu+nu3) / (G(nu1) G(nu3) G(D-nu)) (-s)^(D/2-nu)
Numerator: shift r -> r - (x2 g1 + x3 q) gives r.p1 -> -(x2 g1.p1 + x3 q.p1); an inserted Feynman
parameter x_j multiplies the inner MB integrand by a_j/(D-3) (a_2 = 1+z1+z2, a_3 = 1-lambda-z1).
With g1.p1 = (E_l - E_g1)/2, l.p1 = -(E_l - E_g1)/2, q.p1 = s/2 = -1/2 (E_x = -x^2):
  k1.p1 = -x2 (E_l - E_g1)/2 + x3/2 + (E_l - E_g1)/2,
and E_l, E_g1 lower the outer powers nu2 -> 0 or nu1 -> -z1.  Each of the five terms is a separate
MB integral on its own straight contour (all Gamma arguments with positive real part).  A term without
such a contour is reported, not continued (no residues are taken here).
Quadrature: trapezoid rule on Re z = c, |Im z| <= Y, two step sizes; complex log-Gamma by reflection,
upward recurrence by 12 and the Stirling series through B_16 (checked against mpmath where available).
In binary64 the summed log-Gamma phases limit the anchors to ~1e-13 relative; the step difference is
at that floor (the trapezoid discretisation error, ~exp(-2 pi d / h) with d >= 0.13, is far below it).
"""
import hashlib
import itertools
import json
import math
import sys
import time

import numpy as np

# ------------------------------------------------------------------ complex log Gamma (Stirling)

_B = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6, -3617 / 510]   # B_2 .. B_16
_SHIFT = 12


def lgamma(z):
    """complex log Gamma (any branch: only exp(sum) is used): reflection for Re z < 1/2, recurrence
    z -> z + 12, Stirling series through B_16 (|w| >= 12.5: truncation < 1e-17)"""
    z = np.asarray(z, dtype=complex)
    refl = z.real < 0.5
    zr = np.where(refl, 1 - z, z)
    w = zr + _SHIFT
    lg = (w - 0.5) * np.log(w) - w + 0.5 * np.log(2 * np.pi)
    wi = 1 / w
    w2 = wi * wi
    term = wi
    for k, b in enumerate(_B, start=1):
        lg = lg + b / (2 * k * (2 * k - 1)) * term
        term = term * w2
    for j in range(_SHIFT):
        lg = lg - np.log(zr + j)
    return np.where(refl, np.log(np.pi) - np.log(np.sin(np.pi * z)) - lg, lg)


# ------------------------------------------------------------------ MB terms
# a Gamma argument is (c0, c1, c2) = c0 + c1 z1 + c2 z2
def inner_args(D):
    lam = 3 - D / 2
    num = [(0, -1, 0), (0, 0, -1), (lam, 1, 1), (1 - lam, 0, -1), (1, 1, 1), (1 - lam, -1, 0)]
    den = [(D - 3, 0, 0)]
    return num, den


def outer_args(D, nu1, nu2, nu3):
    """nu_i as (c0, c1, c2)"""
    nu = tuple(a + b + c for a, b, c in zip(nu1, nu2, nu3))
    h = D / 2
    num = [(nu[0] - h, nu[1], nu[2]), (h - nu[0] + nu1[0], -nu[1] + nu1[1], -nu[2] + nu1[2]),
           (h - nu[0] + nu3[0], -nu[1] + nu3[1], -nu[2] + nu3[2])]
    den = [nu1, nu3, (D - nu[0], -nu[1], -nu[2])]
    return num, den


def cancel(num, den):
    num, den = list(num), list(den)
    for d in list(den):
        for n in num:
            if all(abs(a - b) < 1e-15 for a, b in zip(n, d)):
                num.remove(n)
                den.remove(d)
                break
    return num, den


def terms(D, kind):
    """list of (label, coefficient, num_args, den_args, poly) with poly(z1, z2) the inserted factor"""
    lam = 3 - D / 2
    one = (1, 0, 0)
    g1 = (1, -1, 0)   # outer power of g1: 1 - z1
    g2 = (1, 0, -1)   # outer power of g2: 1 - z2
    zero = (0, 0, 0)
    g1m = (0, -1, 0)  # E_g1 cancels one power: -z1
    inner_num, inner_den = inner_args(D)
    x2 = lambda z1, z2: (1 + z1 + z2) / (D - 3)
    x3 = lambda z1, z2: (1 - lam - z1) / (D - 3)
    unit = lambda z1, z2: 1.0
    spec = []
    if kind == "scalar":
        spec = [("scalar", 1.0, g1, one, g2, unit)]
    elif kind == "k1p1":
        spec = [("-1/2 x2 E_l", -0.5, g1, zero, g2, x2), ("+1/2 x2 E_g1", 0.5, g1m, one, g2, x2),
                ("+1/2 x3", 0.5, g1, one, g2, x3), ("+1/2 E_l", 0.5, g1, zero, g2, unit),
                ("-1/2 E_g1", -0.5, g1m, one, g2, unit)]
    out = []
    for label, c, n1, n2, n3, poly in spec:
        on, od = outer_args(D, n1, n2, n3)
        num, den = cancel(inner_num + on, inner_den + od)
        out.append((label, c, num, den, poly))
    return out


def best_contour(num, step=0.005, lo=-1.5, hi=1.5):
    """straight contour maximising the smallest real part of the numerator Gamma arguments"""
    grid = np.arange(lo, hi + 1e-12, step)
    c1, c2 = np.meshgrid(grid, grid, indexing="ij")
    m = np.full(c1.shape, np.inf)
    for a0, a1, a2 in num:
        m = np.minimum(m, a0 + a1 * c1 + a2 * c2)
    i = np.unravel_index(np.argmax(m), m.shape)
    return float(c1[i]), float(c2[i]), float(m[i])


def integrate(num, den, poly, c, h, Y):
    y = np.arange(-Y, Y + h / 2, h)
    tot = 0j
    # chunks of <= ~40k points: large temporaries fall out of cache and run ~10x slower per point
    for chunk in np.array_split(y, max(1, len(y) * len(y) // 40000)):
        y1, y2 = np.meshgrid(chunk, y, indexing="ij")
        z1, z2 = c[0] + 1j * y1, c[1] + 1j * y2
        lg = np.zeros(z1.shape, dtype=complex)
        for a0, a1, a2 in num:
            lg += lgamma(a0 + a1 * z1 + a2 * z2)
        for a0, a1, a2 in den:
            lg -= lgamma(a0 + a1 * z1 + a2 * z2)
        f = np.exp(lg) * poly(z1, z2)
        tot += f.sum()
    return tot * h * h / (2 * np.pi) ** 2


def anchor(D, kind, hs=(0.02, 0.0125), Y=10.0, margin=0.05):
    rows = []
    total = {h: 0j for h in hs}
    ok = True
    for label, coef, num, den, poly in terms(D, kind):
        c1, c2, m = best_contour(num)
        row = {"term": label, "coefficient": coef, "contour": [c1, c2], "min_gamma_arg_real_part": m,
               "n_num_gammas": len(num), "n_den_gammas": len(den)}
        if m < margin:
            row["status"] = "no straight contour with all Gamma arguments >= %.2f: residues needed, not evaluated" % margin
            ok = False
            rows.append(row)
            continue
        vals = {}
        for h in hs:
            v = integrate(num, den, poly, (c1, c2), h, Y)
            vals[h] = v
            total[h] += coef * v
        # contour-shift self-check (no pole crossed): move towards the centre of the allowed region
        c_alt = best_contour(num, step=0.01)
        row.update({"values": {str(h): [vals[h].real, vals[h].imag] for h in hs},
                    "step_difference_rel": abs(vals[hs[0]] - vals[hs[1]]) / abs(vals[hs[1]]),
                    "tail_check_Y_half_rel": abs(integrate(num, den, poly, (c1, c2), hs[0], Y / 2) - vals[hs[0]]) / abs(vals[hs[0]])})
        shifted = (c1 + 0.3 * (c_alt[0] - c1) + 0.02, c2 + 0.3 * (c_alt[1] - c2) - 0.02)
        mshift = min(a0 + a1 * shifted[0] + a2 * shifted[1] for a0, a1, a2 in num)
        if mshift > margin / 2:
            vs = integrate(num, den, poly, shifted, hs[0], Y)
            row["shifted_contour"] = list(shifted)
            row["shifted_contour_rel"] = abs(vs - vals[hs[0]]) / abs(vals[hs[0]])
        row["status"] = "evaluated"
        rows.append(row)
    res = {"D": D, "kind": kind, "terms": rows, "complete": ok}
    if ok:
        res["value"] = {str(h): [total[h].real, total[h].imag] for h in hs}
        res["step_difference_rel"] = abs(total[hs[0]] - total[hs[1]]) / abs(total[hs[1]])
    return res


def lgamma_check():
    try:
        import mpmath as mp
    except ImportError:
        return None
    rng = np.random.default_rng(11)
    z = rng.uniform(-3, 4, 400) + 1j * rng.uniform(-15, 15, 400)
    mine = lgamma(z)
    worst = 0.0
    for zi, mi in zip(z, mine):
        ref = complex(mp.loggamma(mp.mpc(zi.real, zi.imag)))
        worst = max(worst, abs(np.exp(mi - ref) - 1))
    return worst


def main(outp):
    t0 = time.perf_counter()
    out = {"schema": "qqbar-incoming-nonabelian-mb/1", "method": __doc__.strip(),
           "lgamma_vs_mpmath_max_rel": lgamma_check(), "anchors": {}}
    tim = {}
    for Dq, Dv in (("26/5", 26 / 5), ("23/5", 23 / 5)):
        for kind in ("scalar", "k1p1"):
            ta = time.perf_counter()
            r = anchor(Dv, kind)
            tim["%s|%s" % (Dq, kind)] = time.perf_counter() - ta
            out["anchors"]["%s|%s" % (Dq, kind)] = r
            print(Dq, kind, r.get("value"), "complete" if r["complete"] else "INCOMPLETE",
                  "%.1fs" % tim["%s|%s" % (Dq, kind)], flush=True)
    tim["total"] = time.perf_counter() - t0
    payload = json.dumps(out["anchors"], sort_keys=True)
    out["predictions_sha256"] = hashlib.sha256(payload.encode()).hexdigest()
    with open(outp, "w") as fh:
        fh.write(json.dumps(out, indent=1) + "\n")
    with open(outp + ".timings.json", "w") as fh:
        fh.write(json.dumps(tim, indent=1) + "\n")
    print("predictions sha256", out["predictions_sha256"])


if __name__ == "__main__":
    main(sys.argv[1])
