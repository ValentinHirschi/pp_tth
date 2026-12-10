"""Integer-power controls per fixed-label host family (dressed line at power exactly 1; no eps on it).
Scalar integral int d^Dk/(i pi^{D/2}) 1/prod_i A_i, A_i = m_i^2 - (k+q_i)^2, raw measure, mu^2 = 1, from
  (1) engine B (global contour deformation; flag integer_power, control only),
  (2) engine 2 (analytic t-integral via 2F1, y-quadrature, no contour),
  (3) oneloopmaster (Rust, Python wheel; OneLOop normalisation converted with r_Gamma), B0 or C0.
Invariants for (3) and the on-shell flags of (2) come from the momentum identity (no tolerance rule).
usage: with-symbolica python -B intpower.py <wheel dir> <out.json>"""
import json
import os
import sys
import time
import math
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'engine'))
import host as HB  # noqa: E402  engine B
import series as SR  # noqa: E402
sys.path.insert(0, os.path.join(HERE, '..', 'engine2'))
import tri as E2  # noqa: E402
import se_closed as K2  # noqa: E402
sys.path.insert(0, sys.argv[1])
import oneloop_native as olm  # noqa: E402

GE = 0.57721566490153286060651209008240243


def parse(host):
    out = []
    for tok in host.split():
        mom, rest = tok.split('[')
        mass, pw = rest.split(']')
        v = np.zeros(4, int)
        for term in mom[1:].replace('-', ' -').replace('+', ' +').split():
            v = v + (1 if term[0] == '+' else -1) * np.array(E2.SYM[term[1:]])
        out.append((v, mass != '0', 'eps' in pw))
    return out


def numeric(v, P):
    return v[0] * P['p1'] + v[1] * P['p2'] + v[2] * P['pt'] + v[3] * P['ptb']


def inv(v, P, mt):
    """exact invariant: m_t^2 / 0 by the momentum identity, numeric otherwise"""
    if E2.on_shell(v, True):
        return mt ** 2
    if E2.on_shell(v, False) or not np.any(v):
        return 0.0
    w = numeric(v, P)
    return float(K2.dot(w, w))


def rgamma_series():
    # r_Gamma = 1 - g eps + (g^2/2 - pi^2/12) eps^2
    return [1.0, -GE, GE ** 2 / 2 - math.pi ** 2 / 12]


def main():
    out_path = sys.argv[2]
    G = json.load(open(os.path.join(HERE, '..', 'inputs', 'wp2-graphs.json')))['graphs']
    fams = {}
    for g in G:
        fams.setdefault(g['fixed_family'], (g['host'], g['n_points'], g['partner'], g['channel']))
    evs = K2.load_events()
    res = {}
    mp.mp.dps = 30
    for evn, (Pm, mt) in evs.items():
        ev = K2.Ev(Pm, mt, 'gg')
        P = {'p1': ev.p1, 'p2': ev.p2, 'pt': ev.pt, 'ptb': ev.ptb}
        for fam, (host, npts, partner, ch) in sorted(fams.items()):
            props = parse(host)
            d = [i for i, p in enumerate(props) if p[2]]
            assert len(d) == 1
            order = d + [i for i in range(len(props)) if i not in d]
            props = [props[i] for i in order]
            qd = props[0][0]
            rel = [(p[0] - qd, p[1]) for p in props]          # dressed line -> k
            m2 = [mt ** 2 if mass else 0.0 for (_, mass) in rel]
            n = len(rel)
            rec = {'host': host, 'n_points': npts, 'example_partner': '%s:%s' % (ch, partner)}
            # (3) library
            t0 = time.time()
            if n == 2:
                lib = olm.b0(inv(rel[1][0], P, mt), m2[0], m2[1], mu_squared=1.0)
            else:
                q1, q2 = rel[1][0], rel[2][0]
                lib = olm.c0(inv(q1, P, mt), inv(q2 - q1, P, mt), inv(q2, P, mt), m2[0], m2[1], m2[2], mu_squared=1.0)
            fin, pole, dpole = [complex(x) for x in lib]
            rg = rgamma_series()
            # OneLOop -> raw: series (dpole/eps^2 + pole/eps + fin) * r_Gamma ; library sign (k^2-m^2) -> A: (-1)^n
            sgn = (-1) ** n
            libs = {-2: sgn * dpole, -1: sgn * (pole + rg[1] * dpole), 0: sgn * (fin + rg[1] * pole + rg[2] * dpole)}
            rec['oneloopmaster'] = {str(k): [v.real, v.imag] for k, v in libs.items()}
            rec['oneloopmaster_s'] = time.time() - t0
            # (1) engine B
            t0 = time.time()
            hprops = [(1, numeric(v, P).astype(float), math.sqrt(mm)) for (v, _), mm in zip(rel, m2)]
            h = HB.Host(hprops, [('mat', 'one')], 1)
            T = h.table({'one': np.eye(4, dtype=complex)}, np.eye(4, dtype=complex) / 4)
            vals = {}
            for N, lam in ((500, 1.0), (400, 0.7)):
                J, diag = h.integrals(T, N=N, lam=lam, integer_power=True)
                S = h.value(J, integer_power=True)
                vals['N%d_lam%.1f' % (N, lam)] = ({k: complex(S.coeff(k)) for k in (-2, -1, 0)}, diag)
            c = vals['N500_lam1.0'][0]
            rec['engineB'] = {str(k): [v.real, v.imag] for k, v in c.items()}
            rec['engineB_variant_spread'] = max(abs(vals['N400_lam0.7'][0][k] - c[k]) / max(abs(c[k]), 1e-300)
                                                for k in (-2, -1, 0) if abs(c[k]) > 0)
            rec['engineB_worst_imF_over_absF'] = max(v[1]['worst_imF_over_absF'] for v in vals.values())
            rec['engineB_s'] = time.time() - t0
            # (2) engine 2
            t0 = time.time()
            hh = E2.Host.__new__(E2.Host)
            hh.n = n - 1
            hh.q = [numeric(v, P).astype(float) for (v, _) in rel[1:]]
            hh.m2 = m2[1:]
            hh.os = [E2.on_shell(v, mass) for (v, mass) in rel[1:]]
            if hh.n == 1:
                hh.q.append(hh.q[0]); hh.m2.append(hh.m2[0]); hh.os.append(hh.os[0])
            hh.nu0 = 1
            hh.eps_nu = 0
            q1, q2 = hh.q
            hh.q11, hh.q12, hh.q22 = K2.dot(q1, q1), K2.dot(q1, q2), K2.dot(q2, q2)
            hh.a1 = 0.0 if hh.os[0] else hh.m2[0] - hh.q11
            hh.a2 = 0.0 if hh.os[1] else hh.m2[1] - hh.q22
            assert m2[0] == 0.0
            e2v = {}
            for tag, (N, hm, Kp, r) in (('central', (24, 3.5, 24, 0.05)), ('v2', (32, 4.0, 32, 0.04))):
                nodes = hh.nodes(N, hm)

                def f(e):
                    tot = 0
                    for (y, w) in nodes:
                        Q1, P2 = hh.Q1P(y)
                        tot += w * hh.F(e, 0, 0, Q1, P2)
                    return complex(tot)
                e2v[tag] = E2.laurent(f, lo=-2, hi=0, r=r, Kp=Kp)
            rec['engine2'] = {str(k): [v.real, v.imag] for k, v in e2v['central'].items()}
            rec['engine2_variant_spread'] = max(abs(e2v['v2'][k] - e2v['central'][k]) / abs(e2v['central'][k])
                                                for k in (-2, -1, 0) if abs(e2v['central'][k]) > 0)
            rec['engine2_s'] = time.time() - t0
            # agreement (relative to the largest of the three per order; orders where the library value is zero
            # are compared on the absolute scale of the eps^0 value)
            agree = {}
            for k in (-2, -1, 0):
                a = libs[k]
                b = complex(*rec['engineB'][str(k)])
                cc = complex(*rec['engine2'][str(k)])
                sc = max(abs(a), abs(libs[0]) if abs(a) == 0 else 0, 1e-300)
                agree[str(k)] = {'B_vs_lib': abs(b - a) / sc, 'E2_vs_lib': abs(cc - a) / sc, 'B_vs_E2': abs(b - cc) / sc,
                                 'lib_zero': abs(a) == 0}
            rec['agreement'] = agree
            res.setdefault(evn, {})[fam] = rec
            print(evn, fam, host, ' '.join('%s:%.1e/%.1e' % (k, v['B_vs_lib'], v['E2_vs_lib']) for k, v in agree.items()),
                  'imF %.1e' % rec['engineB_worst_imF_over_absF'], flush=True)
    json.dump(res, open(out_path, 'w'), indent=1)


if __name__ == '__main__':
    main()
