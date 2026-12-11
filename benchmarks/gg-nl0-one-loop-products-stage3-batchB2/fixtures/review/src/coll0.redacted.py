# redacted copy (sha256 of the original: bee140e4134ec9b8924dd06b2ffd2bb88d4a8895d5f62555e154bfb7316b4459); redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | a quota-receipt file name -> '<quota receipt>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'producer', also inside notation (u_<label> -> u_producer, |<reviewer label>-<producer label>| -> |reviewer-producer|; possessive -> "producer's"); the reviewer's -> 'reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at '
"""Reviewer's own integrator for the degenerate collinear triangle (a3 = 0): two massless propagators g, g' meeting an
on-shell massless leg, one top propagator (m = 1), and the leg between g' and the top on shell (R_{g',t} = m^2).
Then Delta = x_t (x_t + c x_g), c = 1 - R_{g,t}, exactly, and every tensor moment is analytic:
  M(al_t, al_g, al_g'; A) = int_simplex x_t^al_t x_g^al_g x_g'^al_g' (Delta - i0)^(-A)
    = B(2 + al_t + al_g - 2A, al_g' + 1) * B(al_t - A + 1, al_g + 1) * (c - i0)^(-A) * 2F1(A, al_t - A + 1; al_t + al_g - A + 2; 1 - 1/(c - i0))
(x_t = rho xi, x_g = rho (1 - xi), x_g' = 1 - rho). I(eps) = sum_j (-1)^(n+j) Gamma(A_j) int Qt_j Delta^(-A_j), A_j = 1 - j + eps,
with Qt_j the same fitted shifted numerator as the stage-3 engine (Numerator.qtilde, dpoly_to_eps). Laurent coefficients
from a Cauchy circle |eps| = r (exact function, mpmath)."""
import numpy as np, mpmath as mp
from engine import monos, evalmonos, dpoly_to_eps

def classify(loop, tol=1e-9):
    m2 = loop.m2; it = int(np.argmax(m2)); ig = [i for i in range(3) if i != it]
    R = loop.Rij; sc = max(1.0, np.max(np.abs(R)))
    if not (loop.n == 3 and m2[it] == 1.0 and m2[ig[0]] == 0 and m2[ig[1]] == 0 and abs(R[ig[0], ig[1]]) < tol * sc): return None
    cs = {i: 1.0 - R[i, it] for i in ig}
    z = [i for i in ig if abs(cs[i]) < tol * sc]
    if len(z) != 1: return None
    gp = z[0]; g = [i for i in ig if i != gp][0]
    return dict(it=it, g=g, gp=gp, c=float(cs[g]), c_gp=float(cs[gp]))

def moment(al, A, c, dps=40):
    """al = (al_t, al_g, al_gp) ints, A mp complex, c real (c - i0)"""
    at, ag, agp = al
    cc = mp.mpc(c, -mp.mpf(10) ** (-dps + 5))
    B1 = mp.beta(2 + at + ag - 2 * A, agp + 1)
    B2 = mp.beta(at - A + 1, ag + 1)
    return B1 * B2 * mp.exp(-A * mp.log(cc)) * mp.hyp2f1(A, at - A + 1, at + ag - A + 2, 1 - 1 / cc)

def integrate_coll0(loop, num, omax, omin=-2, r=0.2, N=96, dps=40, seed=7):
    info = classify(loop); assert info is not None
    it, g, gp, c = info['it'], info['g'], info['gp'], info['c']
    n = 3; ms = monos(2, num.R)
    rng = np.random.default_rng(seed); M = 3 * len(ms) + 5
    Zf = rng.uniform(-1, 1, (M, 2)) + 1j * rng.uniform(-1, 1, (M, 2))
    Q = num.qtilde(np.column_stack([1 - Zf.sum(1), Zf])  at  loop.r)
    A_ = evalmonos(ms, Zf); C = {}
    for j in range(3):
        Qe = dpoly_to_eps({D: Q[D][j] for D in num.Ds}, num.Ds)
        for oq in range(Qe.shape[0]): C[(j, oq)] = np.linalg.lstsq(A_, Qe[oq].T, rcond=None)[0]   # (len(ms), m)
    noq = Qe.shape[0]
    role = {it: 0, g: 1, gp: 2}            # propagator index -> position in (al_t, al_g, al_gp)
    def al_of(mono):                       # mono exponents of (x_1, x_2); x_0 exponent 0
        al = [0, 0, 0]
        for p, e in zip((1, 2), mono): al[role[p]] += e
        return tuple(al)
    mp.mp.dps = dps
    pts = [r * mp.expj(2 * mp.pi * k / N) for k in range(N)]
    vals = np.zeros((N, num.m), dtype=complex)
    for k, e in enumerate(pts):
        tot = np.zeros(num.m, dtype=complex)
        for j in range(3):
            A = 1 - j + e; pref = (-1) ** (n + j) * mp.gamma(A)
            mom = np.array([complex(pref * moment(al_of(mo), A, c, dps)) for mo in ms])
            for oq in range(noq):
                tot += complex(e ** oq) * (mom  at  C[(j, oq)])
        vals[k] = tot
    ph = np.array([complex(mp.expj(-2 * mp.pi * k / N)) for k in range(N)])
    res = {}
    for o in range(omin, omax + 1):
        res[o] = (vals * (ph ** o)[:, None]).sum(0) / N / complex(r) ** o
    return res, dict(info, r=r, N=N, dps=dps)

def check_moment(al, eps, c, dps=30):
    """direct numerical xi integral (rho part analytic) at a convergent eps (Re eps < 0), for calibration"""
    mp.mp.dps = dps; at, ag, agp = al; A = 1 + eps
    B1 = mp.beta(2 + at + ag - 2 * A, agp + 1)
    def w_pow(xi):
        w = xi + c * (1 - xi)
        return mp.exp(-A * (mp.log(abs(w)) + (1j * mp.pi if w < 0 else 0)))   # (w - i0)^(-A)
    f = lambda xi: xi ** (at - A) * (1 - xi) ** ag * w_pow(xi)
    pts = [0, 1]
    if c < 0: pts = [0, c / (c - 1), 1]
    return B1 * mp.quad(f, pts)
