"""Per-graph jobs of the 26 light-bubble three-point graphs (numpy + mpmath, single thread).

    python3 -B compute.py JOB OUTDIR

JOB:
  se:NAME[:BASIS]     self-energy graph (closed 2F1 form K24/K32, quintic ladder, anti-causal mutation,
                      longitudinal closed form): the 14 public calibration graphs and the Ward partners
  tri:NAME[:BASIS]    triangle graph: metric ladder t1..t4 (phi = 0.3), t4 with phi = 0.6, t3 on circle K32;
                      longitudinal route 1 ladder t2..t4, t4 with phi = 0.6, t3 K32
  tric:NAME[:BASIS]   reduced triangle job (t3, t4 metric and longitudinal) for the reference variation
  int:NAME            integer-power control: metric part with gluon power exactly 1, grids t3 and t4
  neg:NAME            negative-control variants (x0 rotated to the wrong side; swapped beams)
BASIS: helicity (opposite-beam reference, default) | helicity_ref_top.
Every Laurent table is the full projected value 2 sum B^* M_G at mu^2 = 1, raw measure, coefficients eps^-4..eps^2.

Every triangle is integrated with integ_x0 (geometry kinds one-off-shell-x0, all-off-shell, four-gluon).  The
producer's box jobs are not part of this package (the two boxes D0431, D0432 are withheld)."""
import json, os, sys, time, math
import numpy as np
import ggcore as gc
import strings, routes_describe as rd, integ, integ_ext, integ_x0
from dirac import mdot, reduce_loop

CIRCLES = {'K24': (24, 0.07), 'K32': (32, 0.05)}
TRI_GRIDS = {'t1': (128, 128, 1), 't2': (192, 192, 1), 't3': (256, 256, 1), 't4': (384, 384, 1)}
SE_NODES = {'n1': 100, 'n2': 200, 'n3': 400, 'n4': 800}
CONTOUR = dict(lam=1.0, phi=0.3)          # integ_x0 uses phi only; lam < 0 = wrong-side control
CONTOUR_DEFORM = dict(lam=0.5, phi=0.6)   # second contour (rotation angle 0.6)
ORDERS = (-4, 2)


def lau(eps, vals):
    return {str(k): [v.real, v.imag] for k, v in integ.laurent(eps, np.asarray(vals), *ORDERS).items()}


class GSetup:
    def __init__(self, name, basis='helicity'):
        N, I = rd.load()
        r = N[name]
        self.four = rd.KIND[r['vertices'][str(r['external_vertices'][0])]] == 'gggg'
        if self.four:
            import fourgluon
            s = fourgluon.parse(r)
        else:
            s = strings.topline_string(r)
        s['weight'] = r['weight']
        self.s = s
        self.name, self.id = name, r['id']
        self.ev = gc.load_event()
        self.cl = gc.Closing(self.ev, basis)
        t0 = time.time()
        if self.four:
            self.g = fourgluon.FourGluonEval(s, self.cl)
        else:
            self.g = gc.GraphEval(s, self.cl)
        self.t_setup = time.time() - t0
        self.m = self.ev['mt']
        self._tabs = {}
        self.t_tables = {}

    def tab(self, kind):
        if kind not in self._tabs:
            t0 = time.time()
            self._tabs[kind] = self.g.table(kind)
            self.t_tables[kind] = time.time() - t0
        return self._tabs[kind]

    def eps(self, circ):
        return integ.circle(*CIRCLES[circ])

    def val(self, eps, I):
        return self.g.pref(eps) * np.asarray(I)

    def rcoefs(self):
        """integer momentum coefficients over (k1, k2, p1, p2, p3, p4) of the two non-dressed loop lines, in the
        order of self.g.rvecs (used by integ_x0.stable_quad for the d12 momentum identity)."""
        tops = [tuple(int(z) for z in x[1]) for x in self.s['items'] if x[0] == 'T']
        if self.four:
            return [tops[0], tuple(int(z) for z in self.s['rg'])]
        return tops

    def geometry(self):
        """integ_x0 geometry of the two non-dressed lines: one off-shell top (the other on shell next to the soft
        corner), both tops off shell, or the four-gluon geometry (top + massless gluon)."""
        rv = self.g.rvecs
        m = self.m
        assert len(rv) == 2, 'triangles only'
        if self.four:
            ms = self.g.masses
            Ls = [ms[i] ** 2 - mdot(r, r) for i, r in enumerate(rv)]
            off = [i for i, L in enumerate(Ls) if abs(L) > 1e-6 * m * m]
            # Cheng-Wu variable t on the top line: the massless two-gluon corner (x_top -> 0, F -> 0) is then the
            # clustered corner t -> 0 of the point map; the map scale uses max |L'| (the top line may be on shell)
            o = [i for i in range(len(rv)) if ms[i] > 0][0]
            g = integ_ext.Geometry2(rv, ms, o, m, map_lp=float(np.max(np.abs(Ls))))
            kind = 'four-gluon'
        else:
            off = [i for i, r in enumerate(rv) if abs(mdot(r, r) - m * m) > 1e-6 * m * m]
            if len(off) == 1:
                g = integ_ext.Geometry2(rv, [m] * len(rv), off[0], m)
                kind = 'one-off-shell-x0'
            else:
                # all lines off shell: Cheng-Wu variable t on the line with the largest |L'|
                Ls = [abs(m * m - mdot(r, r)) for r in rv]
                o = int(np.argmax(Ls))
                g = integ_ext.Geometry2(rv, [m] * len(rv), o, m)
                kind = 'all-off-shell'
        g.rcoefs = self.rcoefs()
        return g, kind, off

    def oneloop(self, geo, kind_geo, tab, nu0, eps, npts, lam, phi, **kw):
        # breakpoint/Duffy point set, x0 ray rotation only (integ_x0); lam < 0 requests the wrong rotation side
        # (negative control)
        return integ_x0.oneloop_n2(geo, tab, nu0, eps, npts=npts, phi=phi, flip=lam < 0, return_diag=True, **kw)


def head(S):
    return dict(graph=S.name, native_id=S.id, basis=S.cl.basis, event=S.ev['name'], mt=S.m, mh=S.ev['mh'],
                items=[[x[0]] + ([list(x[1])] if len(x) > 1 else []) for x in S.s['items']],
                i_factor=[S.g.ifac.real, S.g.ifac.imag], tree=S.g.tree,
                lines=(S.g.lines if S.four else S.g.tops), four_gluon=S.four)


def job_se(S):
    out = head(S)
    q = S.g.rvecs[0]; q2 = mdot(q, q); m = S.m
    tab = S.tab('metric'); tabL = S.tab('long')
    rec = {}
    for circ in CIRCLES:
        e = S.eps(circ)
        rec['metric_closed_' + circ] = lau(e, S.val(e, [integ.two_point_closed(m, q2, tab, 1, x) for x in e]))
        rec['long_closed_' + circ] = lau(e, S.val(e, [integ.two_point_closed(m, q2, tabL, 2, x) for x in e]))
    e = S.eps('K24')
    for lab, n in SE_NODES.items():
        rec['metric_quintic_' + lab] = lau(e, S.val(e, integ.two_point_numeric(m, q2, tab, 1, e, n=n)))
    rec['metric_quintic_n3_deform'] = lau(e, S.val(e, integ.two_point_numeric(m, q2, tab, 1, e, n=400, phi=0.6)))
    rec['long_quintic_n3'] = lau(e, S.val(e, integ.two_point_numeric(m, q2, tabL, 2, e, n=400)))
    rec['NEG_metric_closed_K24_anticausal'] = lau(e, S.val(e, [integ.two_point_closed(m, q2, tab, 1, x, sheet=+1) for x in e]))
    rec['NEG_long_closed_K24_anticausal'] = lau(e, S.val(e, [integ.two_point_closed(m, q2, tabL, 2, x, sheet=+1) for x in e]))
    out['rec'] = rec
    return out


def job_tri(S, reduced=False):
    out = head(S)
    geo, gk, off = S.geometry()
    out['geometry'] = dict(kind=gk, offshell_tops=off, cheng_wu_line=geo.off)
    tab = S.tab('metric'); tabL = S.tab('long')
    rec = {}; dg = {}
    e = S.eps('K24')
    grids = ['t3', 't4'] if reduced else list(TRI_GRIDS)
    for lab in grids:
        I, d = S.oneloop(geo, gk, tab, 1, e, TRI_GRIDS[lab], CONTOUR['lam'], CONTOUR['phi'])
        rec['metric_' + lab] = lau(e, S.val(e, I)); dg['metric_' + lab] = d
    for lab in (['t3', 't4'] if reduced else ['t2', 't3', 't4']):
        I, d = S.oneloop(geo, gk, tabL, 2, e, TRI_GRIDS[lab], CONTOUR['lam'], CONTOUR['phi'])
        rec['long_' + lab] = lau(e, S.val(e, I)); dg['long_' + lab] = d
    if not reduced:
        for kind, t, nu in (('metric', tab, 1), ('long', tabL, 2)):
            I, d = S.oneloop(geo, gk, t, nu, e, TRI_GRIDS['t4'], CONTOUR_DEFORM['lam'], CONTOUR_DEFORM['phi'])
            rec[kind + '_t4_deform'] = lau(e, S.val(e, I)); dg[kind + '_t4_deform'] = d
            e32 = S.eps('K32')
            I, d = S.oneloop(geo, gk, t, nu, e32, TRI_GRIDS['t3'], CONTOUR['lam'], CONTOUR['phi'])
            rec[kind + '_t3_K32'] = lau(e32, S.val(e32, I)); dg[kind + '_t3_K32'] = d
    out['rec'] = rec; out['deformation'] = dg
    cd = dict(note='integ_x0: no (t) deformation; x0 rotated by exp(-i sign(S) phi), Im F <= 0 by construction; '
                   'max Im F/|F| and the breakpoint data per run are in deformation[*]')
    out['contour_diag'] = cd
    return out


def job_int(S):
    """integer-power control: dressed power exactly 1 (no bubble), D = 4 - 2 eps kept; returns the projected
    integral sum_h w_h int ubar N v/((-k^2) prod D_t) Laurent table (no prefactor) at t3 and t4."""
    out = head(S)
    geo, gk, off = S.geometry()
    tab = S.tab('metric')
    e = S.eps('K24')
    rec = {}
    for lab in ('t3', 't4'):
        I, d = integ_x0.oneloop_n2(geo, tab, 1, e, npts=TRI_GRIDS[lab], phi=CONTOUR['phi'], return_diag=True,
                                   eps_in_nu0=False)
        rec['int_' + lab] = lau(e, I)
    out['rec'] = rec
    # the tables themselves (for the COLLIER contraction): {r: {mono: D-polynomial coefficients}}
    out['metric_table'] = {str(r): {','.join(map(str, mono)): [[c.real, c.imag] for c in arr] for mono, arr in d.items()}
                           for r, d in tab.items()}
    out['rvecs'] = [list(map(float, r)) for r in S.g.rvecs]
    out['masses'] = list(S.g.masses) if S.four else [S.m] * len(S.g.rvecs)
    out['pref_factor'] = dict(ifac=[S.g.ifac.real, S.g.ifac.imag], tree=S.g.tree)
    return out


def job_neg(S):
    out = head(S)
    geo, gk, off = S.geometry()
    tab = S.tab('metric')
    e = S.eps('K24')
    I, d = S.oneloop(geo, gk, tab, 1, e, TRI_GRIDS['t3'], -CONTOUR['lam'], CONTOUR['phi'])
    out['NEG_wrong_side_contour_t3'] = lau(e, S.val(e, I)); out['NEG_deformation'] = d
    # swapped beams (e1 <-> e2) in the same kernel
    sw = dict(S.s); sw['items'] = [(('e2',) if x[0] == 'e1' else ('e1',) if x[0] == 'e2' else x) for x in S.s['items']]
    g2 = gc.GraphEval(sw, S.cl)
    tab2 = g2.table('metric')
    I2, d2 = S.oneloop(geo, gk, tab2, 1, e, TRI_GRIDS['t3'], CONTOUR['lam'], CONTOUR['phi'])
    out['NEG_swapped_beams_metric_t3'] = lau(e, g2.pref(e) * I2)
    return out


def main(job, outdir):
    os.makedirs(outdir, exist_ok=True)
    parts = job.split(':')
    kind, name = parts[0], parts[1]
    basis = 'helicity'
    if parts[-1].startswith('helicity'):
        basis = parts[-1]; parts = parts[:-1]
    t0 = time.time(); c0 = time.process_time()
    S = GSetup(name, basis)
    if kind == 'se':
        body = job_se(S)
    elif kind == 'tri':
        body = job_tri(S)
    elif kind == 'tric':
        body = job_tri(S, reduced=True)
    elif kind == 'int':
        body = job_int(S)
    elif kind == 'neg':
        body = job_neg(S)
    else:
        raise SystemExit('unknown job ' + job)
    body['job'] = job
    body['table_seconds'] = dict(S.t_tables, setup=S.t_setup) if 'table_seconds' not in body else body['table_seconds']
    body['wall_seconds'] = time.time() - t0
    body['cpu_seconds'] = time.process_time() - c0
    fn = os.path.join(outdir, job.replace(':', '--') + '.json')
    json.dump(body, open(fn + '.tmp', 'w'), indent=1, default=float)
    os.replace(fn + '.tmp', fn)
    print('done', job, round(body['wall_seconds'], 1), flush=True)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
