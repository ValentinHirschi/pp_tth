"""Shared loaders for the pilot pair: routes (stable ids), events, builder + tables + sector integrator.
Units GeV; quantities are 2 Re-free complex 2 sum_spins A_B^* A_G per light flavour, colour stripped
(colour factor applied by the caller), raw measure, mu^2 = 1 GeV^2, HV, Feynman gauge."""
import gzip, json, os, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, '..', 'ref')
FIX = os.path.join(REF, 'benchmarks', 'qqbar-bridge-partners', 'fixtures')
IDS = {'D113': '8610e30e182b55f8ed8f05a5162604ab', 'D120': 'be40f0e0a8ccd56a9ed0163aa0c4b611'}
COLOUR = {'D113': -1.0 / 3.0, 'D120': -1.0 / 3.0}     # T_F/16 (d.d - f.f), runs/colour.json
EVENTS = {'archived500': 'archived-point.json', 'authors1tev': 'authors1tev-point.json'}

import numer as N
import secdec as SD
import amp as AMP


def routes():
    inv = json.loads(gzip.open(os.path.join(FIX, 'qqbar-native-one.json.gz')).read())
    by = {r['id']: r for r in inv['routes']}
    return {k: by[v] for k, v in IDS.items()}


def event(name):
    d = json.load(open(os.path.join(FIX, EVENTS[name])))
    P = [np.array(p, float) for p in d['momenta_GeV']]
    return P, float(d['mt_GeV'])


def conjugate_event(P):
    """C image: p1 <-> p2, p3 <-> p4 (H unchanged)."""
    return [P[1], P[0], P[3], P[2], P[4]]


def setup(route, P, m, part, swap_light=False, strategy='minimal'):
    b = AMP.build(route, P, m, part, swap_light=swap_light)
    t0 = time.time()
    tab = N.two_trace_table(b['s1'], b['s2'], b['nmono'])
    b['table_seconds'] = time.time() - t0
    b['S'] = SD.SectorIntegrator(b['props'], tab, strategy=strategy)
    b['tab'] = tab
    return b


def evaluate(b, eps, npts, **kw):
    """returns pref * Box(eps) [* b'(eps) unless part == 'int'] on the eps list (colour stripped)."""
    I = b['S'].integrate(np.asarray(eps), npts=npts, **kw)
    if isinstance(I, tuple):
        I, diag = I
    else:
        diag = None
    return b['pref'] * I, diag


def bfac(eps):
    return np.array([AMP.bubble_factor(e) for e in eps])


def setup_W(route, P, m, strategy='minimal'):
    W = AMP.build_longW(route, P, m)
    for pc in W['pieces']:
        pc['tab'] = N.two_trace_table(pc['s1'], pc['s2'], pc['nmono'])
        pc['S'] = SD.SectorIntegrator(pc['props'], pc['tab'], strategy=strategy)
    return W


def window(S, tabs):
    lo, hi, bad = -np.inf, np.inf, False
    for s in S.sectors:
        for r in tabs:
            A, B = S.exponents(s, r)
            for a, bb in zip(A, B):
                if bb == 0:
                    bad |= a + 1 <= 0
                elif bb > 0:
                    lo = max(lo, -(a + 1) / bb)
                else:
                    hi = min(hi, -(a + 1) / bb)
    return lo, hi, bad
