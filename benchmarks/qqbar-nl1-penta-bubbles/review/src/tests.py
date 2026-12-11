"""Unit tests of the reviewer route: Clifford, b', analytic triangles (QMC), colour, Ward pointwise."""
import json
import os
import sys
import time

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import model as Mo  # noqa: E402
import secdec as SD  # noqa: E402
import qmc as Q  # noqa: E402

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EV = os.path.join(HERE, 'out', 'archived-point.copy.json')
RT = os.path.join(HERE, 'out', 'qqbar-native-one.copy.json.gz')
out = {}

Mo.check_clifford(); out['clifford'] = 'ok'
b1, b2 = Q.b_series(6), Q.b_readme_series(6)
out['b_vs_readme_maxdiff'] = max(abs(b1[k] - b2[k]) for k in b1)
out['b_m1'] = b1[-1].real

P, mt, mh = Mo.load_event(EV)
p1, p2, p3, p4, pH = P
s = Mo.mdot(p1 + p2, p1 + p2)


def integrate(I, N, R, seed=1):
    n = I.n
    Np = Q.next_prime(N)
    z = Q.korobov_vector(n, Np)
    rng = np.random.default_rng(seed)
    for S in I.secs:
        I.choose_lambda_x(S, rng)
    ests = []
    k = np.arange(Np)
    for r in range(R):
        sh = rng.random(n)
        u = ((k[None, :] * z[:, None]) % Np / Np + sh[:, None]) % 1.0
        tot = {}
        for S in I.secs:
            res, _, _ = I.sector_series(S, u)
            for j, arr in res.items():
                pre = I.prefactor(j)
                v = arr.mean(1)
                ser = {o: v[o - SD.ORD_MIN] for o in range(SD.ORD_MIN, SD.ORD_MAX + 1)}
                for o, x in Q.smul(pre, ser, -3, 1).items():
                    tot[o] = tot.get(o, 0) + x
        ests.append(tot)
    keys = sorted(ests[0])
    mean = {o: np.mean([e[o] for e in ests]) for o in keys}
    err = {o: np.std([e[o] for e in ests], ddof=1) / np.sqrt(R) if R > 1 else 0 for o in keys}
    return mean, err


def mkprops(qs, m2s, cidx=0):
    pr = []
    for i, (q, m2) in enumerate(zip(qs, m2s)):
        pr.append(dict(q=np.array(q, float), m2=m2, kind='C' if i == cidx else 'S', key=str(i)))
    return pr


t0 = time.time()
# (a) massless one-mass triangle, integer powers
props = mkprops([np.zeros(4), p1, p1 + p2], [0, 0, 0])
I = SD.Integral(props, 1, {0: {(0, 0, 0): np.array([1.0])}}, 0, s, eps_power=False)
mean, err = integrate(I, 20000, 8)
f = lambda e: mp.gamma(1 + e) * mp.gamma(-e) ** 2 / mp.gamma(1 - 2 * e) * mp.power(-s - 1j * mp.mpf(10) ** -30, -1 - e)
an = SD.laurent(f, 2, 5)
out['tri_int'] = {o: dict(num=[mean[o].real, mean[o].imag], err=[err[o].real, err[o].imag], an=[an[o + 2].real, an[o + 2].imag]) for o in (-2, -1, 0, 1)}
# (b) nu_1 = 1+eps
I = SD.Integral(props, 1, {0: {(0, 0, 0): np.array([1.0])}}, 0, s, eps_power=True)
mean, err = integrate(I, 20000, 8)
f = lambda e: mp.gamma(1 + 2 * e) / mp.gamma(1 + e) * mp.gamma(-e) * mp.gamma(-2 * e) / mp.gamma(1 - 3 * e) * mp.power(-s - 1j * mp.mpf(10) ** -30, -1 - 2 * e)
an = SD.laurent(f, 2, 5)
out['tri_eps'] = {o: dict(num=[mean[o].real, mean[o].imag], err=[err[o].real, err[o].imag], an=[an[o + 2].real, an[o + 2].imag]) for o in (-2, -1, 0, 1)}
out['tri_secs'] = len(I.secs)
out['tri_cpu_wall'] = time.time() - t0

# (c) colour
R = Mo.load_routes(RT, ['D107', 'D108', 'D109', 'D110', 'D113', 'D115'])
out['colour'] = {}
for nm, r in R.items():
    g = Mo.Graph(r)
    c = Mo.colour_factor(g)
    L, T = g.strings()
    out['colour'][nm] = dict(value=[c.real, c.imag], light=[f[1] for f in L if f[0] == 'V'], top=[f[1] for f in T if f[0] == 'V'],
                             vertices=sorted(set(r['vertices'].values())), weight=r['weight'], id=r['id'])
for k in ('tri_int','tri_eps'):
    for o,v in out[k].items():
        print(k, o, 'num', v['num'], 'an', v['an'], 'err', v['err'])
json.dump(out, open(os.path.join(HERE,'out','tests.json'),'w'), indent=1, default=str)
