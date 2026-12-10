"""Route A production for one (graph, event, part, settings) of the eight-route package.  Same computation as the
pilot's run.py (frozen settings); differences: all eight routes (common8), the generalised Ward reduction (amp8) for
'long', output under eight/runs/A.  Usage: python3 -B run8.py GRAPH EVENT PART N K RHO LAM PMAP TAG [conj]"""
import json, os, sys, time
import numpy as np
import common8 as C


def cplx(z):
    return [float(np.real(z)), float(np.imag(z))]


def main(g, ev, part, n, K, rho, lam, pmap, tag, conj=False):
    pmap = pmap if pmap == 'q' else int(pmap)
    R = C.routes()
    P, m = C.event(ev)
    if conj:
        P = C.conjugate_event(P)
    eps = C.SD.circle(K, rho)
    t0, c0 = time.time(), time.process_time()
    out = dict(graph=g, graph_id=C.IDS[g], event=ev, conjugated_event=conj, part=part, npts=n, K=K, rho=rho, lam=lam,
               pmap=str(pmap), eps=[cplx(e) for e in eps], m_t=m)
    if part in ('metric', 'int'):
        b = C.setup(R[g], P, m, part)
        v, dg = C.evaluate(b, eps, n, lam=lam, pmap=pmap, return_diag=True)
        out.update(pref=cplx(b['pref']), sectors=len(b['S'].sectors), diag=dg, nearest_singular_eps=b['S'].singular_eps(),
                   props=[dict(label=p['label'], q=list(map(float, p['q'])), m=p['m'], nu=list(p['nu'])) for p in b['props']],
                   cleaned=b['S'].cleaned)
    elif part == 'long':
        W = C.setup_W8(R[g], P, m)
        v = 0
        out['pieces'] = []
        for pc in W['pieces']:
            vp, dg = C.evaluate(pc, eps, n, lam=lam, pmap=pmap, return_diag=True)
            vp = vp * C.bfac(eps)
            Lp = C.SD.laurent(eps, vp, -4, 2)
            out['pieces'].append(dict(term=pc['term'], labels=pc['labels'], pref=cplx(pc['pref']), sectors=len(pc['S'].sectors),
                                      diag=dg, laurent={str(k): cplx(x) for k, x in Lp.items()}))
            v = v + vp
        out.update(sigma_light=W['sigma_light'], sigma_top=W['sigma_top'], light_case=W['light_case'], top_case=W.get('top_case'))
    else:
        raise SystemExit('part')
    if part == 'metric':
        v = v * C.bfac(eps)
    L = C.SD.laurent(eps, v, -4, 2)
    out['values'] = [cplx(x) for x in v]
    out['laurent'] = {str(k): cplx(x) for k, x in L.items()}
    out['wall_s'] = time.time() - t0
    out['cpu_s'] = time.process_time() - c0
    d = os.path.join(C.RUNS, 'A')
    os.makedirs(d, exist_ok=True)
    fn = os.path.join(d, '%s_%s%s_%s_%s.json' % (g, ev, '_C' if conj else '', part, tag))
    json.dump(out, open(fn, 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
    print(os.path.basename(fn), 'wall %.1f cpu %.1f' % (out['wall_s'], out['cpu_s']), flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    main(a[0], a[1], a[2], int(a[3]), int(a[4]), float(a[5]), float(a[6]), a[7], a[8], len(a) > 9 and a[9] == 'conj')
