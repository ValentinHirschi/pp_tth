"""C3 (pre-registered) sign controls of the three-gluon vertex as used in my loop numerator (numC.v3_terms).
(a) Born calibration, per event and helicity: the s-channel current built with numC.v3_terms vs the public
    kin.ggg_current; Ward identity of the full Born colour vector assembled with MY current (e1 -> p1, e2 -> p2);
    negative control: my current with the sign flipped.
(b) Leg relabelling, per sampled host and part: numerator tables with the vertex legs in a cyclic order and in an
    odd order (f sign flipped) vs the reference order.
usage: ../code/py c3_controls.py OUT.json HOST[,HOST..]
"""
import sys, json
import numpy as np
import wp4common as W
C = W.C
import numA as N
import numC, hostC as H

kin = N.kin


def my_current(P, st, flip=1.0):
    p1, p2 = np.asarray(P[0], float), np.asarray(P[1], float)
    mom = {'g1': p1, 'g2': p2, 'G': -(p1 + p2)}
    vec = {'g1': st['e1'], 'g2': st['e2']}
    u = np.zeros(4, complex)
    for (X, Y), v, Z in numC.v3_terms(('g1', 'g2', 'G'), mom):
        if Z == 'G':
            u = u + kin.mdot(vec[X], vec[Y]) * v
        else:
            other = Y if X == 'G' else X
            assert 'G' in (X, Y)
            u = u + vec[other] * kin.mdot(v, vec[Z])
    return flip * u


def born_vec(pt, st, u):
    s = 2 * kin.mdot(*pt['momenta'][:2])
    tot = 0; mags = 0.0
    for order in (('H', 'G'), ('G', 'H')):
        J = kin.chain(pt, st, order)
        b = -1j * kin.mdot(u, J) * (-1j / s)
        tot = tot + kin.COL_F * b; mags += abs(b)
    import itertools
    for order in itertools.permutations(['g1', 'g2', 'H']):
        b = -1j * kin.chain(pt, st, list(order))
        col = kin.COL_AB if order.index('g1') < order.index('g2') else kin.COL_BA
        tot = tot + col * b; mags += abs(b)
    return tot, mags


def part_a():
    out = {}
    for name, ev in C.events().items():
        P = ev['P']
        pt = kin.custom_point(P, ev['mt'], ev['mh'])
        cur = 0.0; ward = 0.0; ward_flip = np.inf; ward_pub = 0.0
        for h in kin.HELICITIES:
            st = kin.states(pt, h, 'helicity')
            u_pub = kin.ggg_current(pt, st)
            u_me = my_current(P, st)
            cur = max(cur, float(np.max(np.abs(u_me - u_pub)) / max(np.max(np.abs(u_pub)), 1e-300)))
            for leg, p in (('e1', P[0]), ('e2', P[1])):
                st2 = dict(st); st2[leg] = np.asarray(p, complex)
                for flip, tag in ((1.0, 'me'), (-1.0, 'flip')):
                    v, mags = born_vec(pt, st2, my_current(P, st2, flip))
                    r = float(np.max(np.abs(v)) / mags)
                    if tag == 'me':
                        ward = max(ward, r)
                    else:
                        ward_flip = min(ward_flip, r)
                v, mags = born_vec(pt, st2, kin.ggg_current(pt, st2))
                ward_pub = max(ward_pub, float(np.max(np.abs(v)) / mags))
        out[name] = dict(current_vs_public_max_rel=cur, ward_my_vertex_max=ward, ward_public_vertex_max=ward_pub,
                         ward_flipped_vertex_min=ward_flip,
                         passed=bool(cur <= 1e-12 and ward <= 1e-10 and ward_flip > 1e-3))
    return out


def tabdiff(a, b):
    num = 0.0; den = 0.0
    keys = set()
    for k in N.COMPS:
        for r in set(a[k]) | set(b[k]):
            for mono in set(a[k].get(r, {})) | set(b[k].get(r, {})):
                x = a[k].get(r, {}).get(mono, np.zeros(1)); y = b[k].get(r, {}).get(mono, np.zeros(1))
                n = max(len(x), len(y)); xx = np.zeros(n, complex); yy = np.zeros(n, complex)
                xx[:len(x)] = x; yy[:len(y)] = y
                num = max(num, float(np.max(np.abs(xx - yy)))); den = max(den, float(np.max(np.abs(xx))))
    return num / den


def part_b(hosts):
    gs, by = H.load_hosts()
    out = {}
    for name, ev in C.events().items():
        for h in hosts:
            g = by[h]
            ref = numC.GraphC(g, ev, order='ref')
            rec = {}
            for part in ('metric', 'long'):
                tr = ref.tables(part)
                for o in ('cyclic', 'odd'):
                    rec['%s|%s' % (part, o)] = tabdiff(tr, numC.GraphC(g, ev, clos=ref.clos, order=o).tables(part))
            out['%s|%s' % (h, name)] = dict(max_rel=rec, passed=bool(max(rec.values()) <= 1e-12))
            print(h, name, rec, flush=True)
    return out


if __name__ == '__main__':
    res = {'a_born_calibration': part_a()}
    print(res, flush=True)
    res['b_leg_relabelling'] = part_b(sys.argv[2].split(','))
    with open(sys.argv[1], 'x') as f:
        json.dump(res, f, indent=1)
