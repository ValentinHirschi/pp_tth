"""Route A production for one (graph, event, part, settings).  Writes runs/A/<graph>_<event>_<part>_<tag>.json with
the eps circle, the function values and Laurent coefficients eps^-4..eps^2 of
   metric / long : pref * b'(eps) * Box(eps)       (long = Ward-reduced pieces, route W kernel; per piece too)
   int           : pref * Box_int(eps)             (integer powers, bubble factor -> 1)
colour stripped, raw measure, mu^2 = 1 GeV^2, HV, Feynman gauge, units GeV^-2.
Usage: python3 -B run.py GRAPH EVENT PART N K RHO LAM PMAP TAG [conj]   (conj: evaluate GRAPH at C(EVENT))"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pair as PR, secdec as SD


def cplx(z):
    return [float(np.real(z)), float(np.imag(z))]


def main(g, ev, part, n, K, rho, lam, pmap, tag, conj=False):
    pmap = pmap if pmap == 'q' else int(pmap)
    R = PR.routes()
    P, m = PR.event(ev)
    if conj:
        P = PR.conjugate_event(P)
    eps = SD.circle(K, rho)
    t0, c0 = time.time(), time.process_time()
    out = dict(graph=g, graph_id=PR.IDS[g], event=ev, conjugated_event=conj, part=part, npts=n, K=K, rho=rho, lam=lam,
               pmap=str(pmap), eps=[cplx(e) for e in eps], m_t=m)
    if part in ('metric', 'int'):
        b = PR.setup(R[g], P, m, part)
        v, dg = PR.evaluate(b, eps, n, lam=lam, pmap=pmap, return_diag=True)
        out.update(pref=cplx(b['pref']), sectors=len(b['S'].sectors), diag=dg, nearest_singular_eps=b['S'].singular_eps(),
                   props=[dict(label=p['label'], q=list(map(float, p['q'])), m=p['m'], nu=list(p['nu'])) for p in b['props']],
                   cleaned=b['S'].cleaned)
    elif part == 'long':
        W = PR.setup_W(R[g], P, m)
        v = 0
        out['pieces'] = []
        for pc in W['pieces']:
            vp, dg = PR.evaluate(pc, eps, n, lam=lam, pmap=pmap, return_diag=True)
            vp = vp * PR.bfac(eps)
            Lp = SD.laurent(eps, vp, -4, 2)
            out['pieces'].append(dict(term=pc['term'], labels=pc['labels'], pref=cplx(pc['pref']), sectors=len(pc['S'].sectors),
                                      diag=dg, laurent={str(k): cplx(x) for k, x in Lp.items()}))
            v = v + vp
        out.update(sigma_light=W['sigma_light'], sigma_top=W['sigma_top'], light_case=W['light_case'])
    else:
        raise SystemExit('part')
    if part == 'metric':
        v = v * PR.bfac(eps)
    L = SD.laurent(eps, v, -4, 2)
    out['values'] = [cplx(x) for x in v]
    out['laurent'] = {str(k): cplx(x) for k, x in L.items()}
    out['wall_s'] = time.time() - t0
    out['cpu_s'] = time.process_time() - c0
    d = os.path.join(HERE, '..', 'runs', 'A')
    os.makedirs(d, exist_ok=True)
    fn = os.path.join(d, '%s_%s%s_%s_%s.json' % (g, ev, '_C' if conj else '', part, tag))
    json.dump(out, open(fn, 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
    print(fn, 'wall %.1f cpu %.1f' % (out['wall_s'], out['cpu_s']), {k: '%.6e%+.6ej' % tuple(x) for k, x in out['laurent'].items()}, flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    main(a[0], a[1], a[2], int(a[3]), int(a[4]), float(a[5]), float(a[6]), a[7], a[8], len(a) > 9 and a[9] == 'conj')
