"""Penta-bubble route (released cross-line kernel + own builder amp_pb.py) for D107-D110 (and the released cross-line
boxes D113-D122 as a builder convention check).
Usage: python -B run_pb.py GRAPH EVENT PART N K RHO LAM TAG      PART: metric | int | longW | longWnu1
EVENT: archived500 | archived500C (C-image: p1<->p2, p3<->p4).
Writes runs/PB/<GRAPH>_<EVENT>_<PART>_<TAG>.json (O_EXCL): Laurent eps^-4..eps^2 of pref x b'(eps) x I_nu(eps)
(metric/longW), pref x I(eps) (int); colour stripped, raw measure, mu^2 = 1."""
import gzip, json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WD = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import amp_pb as A
import events as EV
import numer as N
import secdec as SD

_gl_nodes = SD.nodes


def ts_nodes(n, p, xmax=3.0):
    """tanh-sinh (double-exponential) nodes on [0,1] (driver-side quadrature choice; the kernel integrand is unchanged):
    t = (1 + tanh(pi/2 sinh x))/2, x = -xmax..xmax in n equal steps; 1 - t is never formed by subtraction."""
    x = np.linspace(-xmax, xmax, n)
    h = x[1] - x[0]
    u = np.pi / 2 * np.sinh(x)
    t = 1 / (1 + np.exp(-2 * u))
    w = h * np.pi / 2 * np.cosh(x) / (2 * np.cosh(u) ** 2)
    return t, w


def nodes_dispatch(n, p):
    if p == 'ts':
        return ts_nodes(n, p)
    return _gl_nodes(n, p)


SD.nodes = nodes_dispatch

LAM_CANDS = (0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 32.0)


def sector_lam(S, s, cands=LAM_CANDS, ng=8):
    """Driver-side choice of the deformation strength for one sector (kernel unchanged): on a coarse product grid,
    the lambda with the largest min|Ftilde(z)|/scale among those with max Im Ftilde(z)/|Ftilde| <= 1e-12 (causal side)."""
    nv = S.n - 1
    Pt = s['Pt']
    scale = max(abs(v) for v in Pt.values())
    Fc = SD.Compiled(Pt, nv)
    dF = [SD.Compiled(SD.pdiff(Pt, j), nv) for j in range(nv)]
    g1 = SD.nodes(ng, 'q')[0]
    T = np.array([x.ravel() for x in np.meshgrid(*([g1] * nv), indexing='ij')])
    tc = [T[j].astype(complex) for j in range(nv)]
    gr = [(d(tc).real / scale) if len(d.E) else np.zeros(T.shape[1]) for d in dF]
    best, rows = None, []
    for lam in cands:
        z = [T[j] - 1j * lam * T[j] * (1 - T[j]) * gr[j] for j in range(nv)]
        Ft = Fc(z)
        imax = float(np.max(Ft.imag / np.abs(Ft)))
        mn = float(np.min(np.abs(Ft)) / scale)
        rows.append((lam, mn, imax))
        if imax <= 1e-12 and (best is None or mn > best[1]):
            best = (lam, mn)
    return (best[0] if best else 1.0), rows


def integrate_auto(S, eps, n, pmap, lam):
    """lam > 0: the kernel's single lambda.  lam <= 0: per-sector lambda from sector_lam (|lam| caps the choice if > 0
    ... not used); returns (I, diag) with per-sector lambdas recorded."""
    persec = os.environ.get('PB_PERSEC') == '1' or bool(os.environ.get('PB_SECSEL')) or bool(os.environ.get('PB_SECNPTS'))
    if lam > 0 and not persec:
        return S.integrate(np.asarray(eps), npts=n, lam=lam, pmap=pmap, return_diag=True)
    allsec = S.sectors
    tot = np.zeros(len(eps), complex)
    dg = dict(per_sector=[])
    sel = os.environ.get('PB_SECSEL')                       # diagnostic: restrict to these sector indices
    sel = None if not sel else [int(x) for x in sel.split(',')]
    secn = json.loads(os.environ.get('PB_SECNPTS', '{}'))  # per-sector npts (int or per-dimension list) overriding n
    try:
        for k, s in enumerate(allsec):
            if sel is not None and k not in sel:
                continue
            ls, rows = sector_lam(S, s) if lam <= 0 else (lam, None)
            S.sectors = [s]
            nk = secn.get(str(k), n)
            I, d = S.integrate(np.asarray(eps), npts=nk, lam=ls, pmap=pmap, return_diag=True)
            d['npts'] = nk; d['index'] = k
            tot = tot + I
            dg['per_sector'].append(dict(lam=ls, scan=rows, diag=d, l=int(s['l']), T=np.asarray(s['T']).tolist(), values=[cplx(x) for x in I]))
    finally:
        S.sectors = allsec
    return tot, dg

GRAPHS = ['D107', 'D108', 'D109', 'D110', 'D113', 'D114', 'D115', 'D116', 'D119', 'D120', 'D121', 'D122']


def event(ev):
    if ev == 'archived500C':
        (p1, p2, p3, p4, pH), m = EV.event('archived500')
        return [p2, p1, p4, p3, pH], m
    return EV.event(ev)


def routes():
    d = json.loads(gzip.open(os.path.join(WD, 'ref', 'qqbar-native-one.json.gz')).read())
    return {r['name']: r for r in d['routes'] if r['name'] in GRAPHS}


def cplx(z):
    return [float(np.real(z)), float(np.imag(z))]


def setup(g, ev, part):
    P, m = event(ev)
    b = A.build(routes()[g], P, m, part)
    b['tab'] = N.two_trace_table(b['s1'], b['s2'], b['nmono'])
    b['S'] = SD.SectorIntegrator(b['props'], b['tab'], strategy='minimal')
    return b, P, m


def main(g, ev, part, n, K, rho, lam, tag, pmap='q'):
    t0, c0 = time.time(), time.process_time()
    eps = SD.circle(K, rho)
    if part in ('longW', 'longWnu1'):           # own Ward reduction: sum of the non-scaleless pieces (nu1: negative control, power 1+eps)
        P, m = event(ev)
        pieces, info = A.build_longW(routes()[g], P, m, nu=(1, 1) if part == 'longWnu1' else (2, 1))
        v = np.zeros(len(eps), complex)
        dg, sing, live = [], [], []
        for pc in pieces:
            U, F, _ = SD.symanzik(pc['props'])
            pc['scaleless'] = not any(abs(x) > 0 for x in F.values())
            if pc['scaleless']:
                continue
            tab = N.two_trace_table(pc['s1'], pc['s2'], pc['nmono'])
            S = SD.SectorIntegrator(pc['props'], tab, strategy='minimal')
            I, d = integrate_auto(S, eps, n, pmap, lam)
            v = v + pc['pref'] * I
            dg.append(d); sing.append(S.singular_eps()); live.append(pc['props'])
        b = dict(props=[p for pr in live for p in pr], light=[], top=[], pref=0j,
                 S=None, info=info, pieces=[dict(scaleless=p['scaleless'], removed=p['removed'], props=[q['label'] for q in p['props']], factor=[float(np.real(p['factor'])), float(np.imag(p['factor']))]) for p in pieces])
        nsing = min(sing)
    else:
        b, P, m = setup(g, ev, part)
        I, dg = integrate_auto(b['S'], eps, n, pmap, lam)
        v = b['pref'] * I
        nsing = b['S'].singular_eps()
    if part != 'int':
        v = v * np.array([A.bprime(e) for e in eps])
    L = SD.laurent(eps, v, -4, 2)
    out = dict(graph=g, event=ev, part=part, pmap=str(pmap), npts=n, K=K, rho=rho, lam=lam, m_t=m,
               props=[dict(label=p['label'], q=list(map(float, p['q'])), m=p['m'], nu=list(p['nu'])) for p in b['props']],
               light=str(b.get('parsed', {}).get('light', b.get('light'))), top=str(b.get('parsed', {}).get('top', b.get('top'))), pref=cplx(b['pref']), sectors=(len(b['S'].sectors) if b['S'] else None), diag=dg,
               ward=(dict(info=b['info'], pieces=b['pieces']) if part in ('longW', 'longWnu1') else None), nearest_singular_eps=nsing, eps=[cplx(e) for e in eps], values=[cplx(x) for x in v],
               laurent={str(k): cplx(x) for k, x in L.items()}, wall_s=time.time() - t0, cpu_s=time.process_time() - c0)
    d = os.path.join(WD, 'runs', 'PB')
    os.makedirs(d, exist_ok=True)
    fn = os.path.join(d, '%s_%s_%s_%s.json' % (g, ev, part, tag))
    with open(fn, 'x') as f:
        json.dump(out, f, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
    print(os.path.basename(fn), 'cpu %.1f' % out['cpu_s'], {k: '%.9e%+.9ej' % tuple(x) for k, x in out['laurent'].items()}, flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    pm = 'q'
    if len(a) > 8:
        pm = ('qp', int(a[8][2:])) if a[8].startswith('qp') else (a[8] if a[8] in ('q', 'ts') else float(a[8]))
    main(a[0], a[1], a[2], int(a[3]), int(a[4]), float(a[5]), float(a[6]), a[7], pm)
