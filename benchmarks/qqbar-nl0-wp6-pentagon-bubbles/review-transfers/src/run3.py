"""Direct evaluation of an n_l^0 graph X from X's OWN route (nl1active inventory) with my penta-bubble route.
Output is colour stripped and multiplied by the quark-loop kernel b'(eps) exactly as run2; the X kernel ratio
kappa_P(eps) = rho_P/6 and the colour C_X are applied afterwards in compare.py.
usage: run3.py XNAME PART N R OUT [nproc]  (same env as run2)"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
import xgraph as XG  # noqa: E402  (puts my penta-bubble src on sys.path)
import run2  # noqa: E402

_orig_graph = XG.Mo.Graph


def setup(gname, part):
    routes = {r['name']: r for r in json.load(open(XG.INV1))['routes']}
    r = routes[gname]
    g = XG.XGraph(r)
    assert g.kind in ('ghost', 'gluon'), g.kind
    P, mt, mh = XG.Mo.load_event(run2.EV)
    s = XG.Mo.mdot(P[0] + P[1], P[0] + P[1])
    terms = XG.Mo.build_terms(g, part)
    raw, info = [], []
    for T in terms:
        props, const, rr, poly, diag = XG.Mo.term_numerator(g, T, P, mt)
        raw.append((props, T.cpow, poly, rr, const))
        I = run2.SD.Integral(props, T.cpow, poly, rr, s, eps_power=(part != 'int'))
        info.append(dict(label=T.label, nprops=len(props), kinds=[p['kind'] for p in props], rank=rr, const=[const.real, const.imag],
                         D4_coef_rel=diag, scaleless=I.scaleless, nsec=0 if I.scaleless else len(I.secs), x_id=r['id'], x_kind=g.kind))
    return dict(g=g, P=P, mt=mt, s=s, raw=raw, info=info, part=part)


run2.setup = setup
if __name__ == '__main__':
    run2.main()
