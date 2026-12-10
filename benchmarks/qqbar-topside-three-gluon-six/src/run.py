"""Production job: one graph x event x part x circle x contour, a grid ladder, checkpointed after every grid.

usage: run.py GRAPH EVENT PART CIRCLE LAM PHI GRIDS [integer] [gg]
  GRAPH  native name (D040 ... D047 or an Abelian C1 graph D151/D160/D130/D128)
  PART   metric (nu0 = 1+eps) | long (nu0 = 2+eps); 'integer' sets nu0 = 1 (or 2) exactly (C2 control)
  GRIDS  python list of (nr, nv, nu) triples, e.g. "[(48,48,48),(64,64,64)]"
  gg     close the open alpha with R^gg (gg twin, gg.py) instead of the public q qbar R (common.Kin.Ra)
Output: out/<GRAPH>_<EVENT>_<PART>_<CIRCLE>_l<LAM>_p<PHI>[_int].json with, per grid, the circle values of
the colour-stripped kinematic interference kin(eps) (raw measure, mu^2 = 1 GeV^2, GeV^-2) and its Laurent
coefficients eps^-4..eps^2.  The colour factor is stored separately (qq: +-3i/2 for 3g graphs).
"""
import sys, os, json, time, resource
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import setup as S, kernel, integ2, colour

graph, evn, part, circ = sys.argv[1:5]
lam, phi = float(sys.argv[5]), float(sys.argv[6])
grids = [tuple(g) for g in eval(sys.argv[7])]
flags = sys.argv[8:]
integer = 'integer' in flags
closure = 'gg' if 'gg' in flags else 'qq'
nu_int = {'metric': 1, 'long': 2}[part]

ev, K = S.event(evn)
P, m = ev['P'], ev['mt']
a = S.topo.analyse(S.routes()[graph])
if 'gg' in sys.argv[8:]:
    a_gg = S.topo.analyse(S.routes('gg')[S.GG_TWIN[graph]])
    assert a_gg['seq'] == a['seq'] and a_gg['kind'] == a['kind'], (a_gg['seq'], a['seq'])
    a = dict(a, id=a_gg['id'])
if closure == 'gg':
    import gg
    Rclose = gg.R_gg(evn)
else:
    Rclose = K.Ra
kr = kernel.Kernel(a['seq'], a['kind'], P, m, Rclose)
L = integ2.Lines(kr.rvecs, kr.masses, m)
Kc, rho = S.CIRCLES[circ]
eps = np.asarray(S.integ.circle(Kc, rho))
kind = '3g' if a['kind'] == '3g' else 'abelian'
col = complex(colour.qq_colour(a['seq'])) if kind == '3g' else None
if closure == 'gg':
    col = col / 2      # kappa_top = +-(i/2) C_A T_F; the gg colour overlap <col_t|F> is inside R^gg

tag = '%s%s_%s_%s_%s_l%g_p%g%s' % ('gg-' if closure == 'gg' else '', graph, evn, part, circ, lam, phi, '_int' if integer else '')
os.makedirs(os.path.join(S.ROOT, 'out'), exist_ok=True)
path = os.path.join(S.ROOT, 'out', tag + '.json')
rec = json.load(open(path)) if os.path.exists(path) else dict(
    graph=graph if closure == 'qq' else S.GG_TWIN[graph], qq_route=graph, closure=closure, id=S.NEW.get(graph) if closure == 'qq' else a['id'], event=evn, part=part, circle=[Kc, rho], lam=lam, phi=phi,
    integer=integer, seq=a['seq'], kind=kind, mode=L.mode, colour=None if col is None else [col.real, col.imag],
    units='GeV^-2', measure='raw', mu2=1.0, normalization='kin = 2/s^2 * pref * tree * I (* 1/2 for 3g); '
    'value = colour x kin = 2 sum_{spins,colours} B^* M_graph per light flavour (unaveraged); [Re, Im] of value = [2Re, 2Im]', grids={})
tab = kr.tab(part)
pref = S.pref(kind, eps, integer=integer)
for g in grids:
    key = '%dx%dx%d' % g
    if key in rec['grids']:
        continue
    c0, w0 = time.process_time(), time.time()
    I, dg = integ2.oneloop(L, tab, nu_int, eps, npts=g, lam=lam, phi=phi, eps_coeff=0 if integer else 1,
                           return_diag=True)
    kin = 2 / K.s ** 2 * pref * kr.tree * I * kr.half
    rec['grids'][key] = dict(
        cpu_s=time.process_time() - c0, wall_s=time.time() - w0, diag=dg,
        maxrss_MB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
        kin_circle=[[z.real, z.imag] for z in kin], laurent=S.lau_json(eps, kin))
    tmp = path + '.tmp'
    json.dump(rec, open(tmp, 'w'), indent=1)
    os.replace(tmp, path)
    c = rec['grids'][key]['laurent']
    print(tag, key, '%.1fs' % rec['grids'][key]['wall_s'],
          ' '.join('%s:%.10e%+.10ej' % (o, *c[o]) for o in ('-3', '-2', '-1', '0', '1')), flush=True)
