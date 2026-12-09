"""Numerical producer (numpy + mpmath).  One job per call, single-threaded:

    python3 -B compute.py EVENT JOB OUTDIR

EVENT in archived500, archived750, authors1tev.  JOB is one of
    base                      SE (closed form + quintic ladder), VH/Vg triangles (grid ladder, deformation,
                              extraction variant), all longitudinal pieces (route 2 closed form, route 1),
                              soft triangle, fixed-eps unpinched box longitudinal check
    box:NAME:GRID[:VARIANT]   NAME in BOX_A, BOX_B; GRID in g1..g5; VARIANT in K32 (circle K=32, rho=0.05)
                              or deform (blam=2, phi=0.6)
    checks                    analytic / algebraic checks (colour, WT integrand identity, closed forms, sheets)

Every number written is the colour-stripped kinematic quantity  kin = (2/s^2) * P(eps) * tree * I
of one directed graph, P = -i c(D) G(eps) / (16 pi^2)^2, raw measure d^Dk/(i pi^{D/2}) per loop at
mu^2 = 1 GeV^2, as Laurent coefficients eps^-4..eps^2 from the discrete Cauchy circle.
Scale and measure are applied later, analytically, to these coefficients (assemble.py).
"""
import json, sys, time, math, os
import numpy as np
import common, graphs, integ, longit
from dirac import reduce_loop, evaluate_tables, mdot

CIRCLES = {'K24': (24, 0.07), 'K32': (32, 0.05)}
BOX_GRIDS = {'g1': (32, 32, 160), 'g2': (40, 40, 224), 'g3': (52, 52, 288), 'g4': (64, 64, 352), 'g5': (80, 80, 448)}
TRI_GRIDS = {'t1': (128, 128, 1), 't2': (192, 192, 1), 't3': (256, 256, 1), 't4': (384, 384, 1)}
SE_NODES = {'n1': 100, 'n2': 200, 'n3': 400, 'n4': 800}
CONTOUR = dict(lam=1.0, blam=3.0, phi=0.3)
CONTOUR_DEFORM = dict(lam=0.5, blam=2.0, phi=0.6)
TREEPOW = {'BOX_A': 0, 'BOX_B': 0, 'Vg_A': 1, 'Vg_B': 1, 'VH_A': 1, 'VH_B': 1, 'SE_A': 2, 'SE_B': 2}
ORDERS = (-4, 2)


def merge_tabs(parts):
    tab = {}
    for src, f in parts:
        for r, d in src.items():
            o = tab.setdefault(r, {})
            for mono, arr in d.items():
                a = o.get(mono, np.zeros(0, complex))
                n = max(len(a), len(arr)); b = np.zeros(n, complex)
                b[:len(a)] += a; b[:len(arr)] += f * arr
                o[mono] = b
    return tab


def lau(eps, vals):
    return {str(k): [v.real, v.imag] for k, v in integ.laurent(eps, np.asarray(vals), *ORDERS).items()}


class Setup:
    def __init__(self, evname):
        common.check_pins()
        ev = common.events()[evname]
        self.ev = ev
        self.K = common.Kin(ev)
        self.m = self.K.m
        self.vec = self.K.vecs()
        self.norm = 2.0 / self.K.s ** 2
        self.stt = mdot(self.K.p3 + self.K.p4, self.K.p3 + self.K.p4)

    def eps(self, circ):
        return integ.circle(*CIRCLES[circ])

    def pref(self, eps):
        return -1j * np.array([integ.cG(e) for e in eps]) / (16 * np.pi ** 2) ** 2

    def tree(self, name):
        g = graphs.GRAPHS[name]
        if not TREEPOW[name]:
            return 1.0
        q = self.vec[g['tree']]
        return 1.0 / (self.m ** 2 - mdot(q, q)) ** TREEPOW[name]

    def tab(self, name, kind):
        g = graphs.GRAPHS[name]
        return evaluate_tables(reduce_loop(graphs.numerator(name, kind)), self.vec, g['tops'], self.K.Ra, self.m)

    def geo(self, name):
        g = graphs.GRAPHS[name]
        return integ.Geometry([self.vec[r] for r in g['tops']], g['off'], self.m)

    def kin(self, name, eps, I):
        return self.norm * self.pref(eps) * self.tree(name) * np.asarray(I)


def box_metric(S, name, eps, npts, blam, phi):
    g = graphs.GRAPHS[name]
    m, vec = S.m, S.vec
    parts = graphs.box_remainder_parts(name)
    q = vec[g['tops'][g['off']]]; D20 = m * m - mdot(q, q)
    tE1 = evaluate_tables(parts['E1'], vec, g['tops'], S.K.Ra, m)
    tE2 = evaluate_tables(parts['E2'], vec, g['tops'], S.K.Ra, m)
    tE0 = evaluate_tables(parts['E0'], vec, g['tops'], S.K.Ra, m)
    tab = merge_tabs([(tE1, 1.0), (tE2, 1.0 / D20)])
    N0 = np.array([integ.eval_tab(tE0[0], [], 4 - 2 * e) for e in eps])
    soft = np.array([integ.soft_triangle(m, S.stt, e) for e in eps])
    I, dg = integ.oneloop(S.geo(name), tab, 1, eps, npts=npts, lam=blam, phi=phi, return_diag=True)
    Isoft = N0 * soft / D20
    return I + Isoft, Isoft, dg


def job_box(S, name, grid, variant):
    circ = 'K32' if variant == 'K32' else 'K24'
    ct = CONTOUR_DEFORM if variant == 'deform' else CONTOUR
    eps = S.eps(circ)
    t0 = time.time()
    I, Isoft, dg = box_metric(S, name, eps, BOX_GRIDS[grid], ct['blam'], ct['phi'])
    dt = time.time() - t0
    return dict(graph=name, grid=grid, npts=BOX_GRIDS[grid], circle=CIRCLES[circ], contour=ct,
                metric=lau(eps, S.kin(name, eps, I)), metric_soft_triangle_part=lau(eps, S.kin(name, eps, Isoft)),
                deformation=dg, seconds=dt)


def job_base(S):
    out = dict(graphs={}, seconds={})
    m = S.m
    for name, g in graphs.GRAPHS.items():
        t0 = time.time()
        rec = {}
        kind = name.split('_')[0]
        tabL = S.tab(name, 'long')
        # ---- longitudinal route 2 (Ward-Takahashi pinch, closed 2F1) on both circles ----
        for circ in CIRCLES:
            eps = S.eps(circ)
            L2 = np.array([S.norm * longit.route2(S.K, name, e) for e in eps]) * S.pref(eps)
            rec['long_route2_' + circ] = lau(eps, L2)
        eps = S.eps('K24')
        if kind == 'SE':
            q2 = mdot(S.vec[g['tops'][0]], S.vec[g['tops'][0]])
            tab = S.tab(name, 'metric')
            for circ in CIRCLES:
                e_c = S.eps(circ)
                Ic = [integ.two_point_closed(m, q2, tab, 1, e) for e in e_c]
                rec['metric_closed_' + circ] = lau(e_c, S.kin(name, e_c, Ic))
            for lab, n in SE_NODES.items():
                rec['metric_quintic_' + lab] = lau(eps, S.kin(name, eps, integ.two_point_numeric(m, q2, tab, 1, eps, n=n)))
            rec['metric_quintic_n3_deform'] = lau(eps, S.kin(name, eps, integ.two_point_numeric(
                m, q2, tab, 1, eps, n=SE_NODES['n3'], phi=CONTOUR_DEFORM['phi'])))
            rec['metric_square_n3_historical'] = lau(eps, S.kin(name, eps, integ.two_point_numeric(
                m, q2, tab, 1, eps, n=400, cmap='square')))
            rec['metric_closed_K24_anticausal'] = lau(eps, S.kin(name, eps, [integ.two_point_closed(m, q2, tab, 1, e, sheet=+1) for e in eps]))
            # longitudinal route 1: the unpinched graph numerator k..k, closed form and quintic quadrature
            rec['long_route1_closed_K24'] = lau(eps, S.kin(name, eps, [integ.two_point_closed(m, q2, tabL, 2, e) for e in eps]))
            rec['long_route1_quintic_n3'] = lau(eps, S.kin(name, eps, integ.two_point_numeric(m, q2, tabL, 2, eps, n=SE_NODES['n3'])))
        elif kind in ('VH', 'Vg'):
            tab = S.tab(name, 'metric')
            geo = S.geo(name)
            dgs = {}
            for lab, npts in TRI_GRIDS.items():
                I, dg = integ.oneloop(geo, tab, 1, eps, npts=npts, lam=CONTOUR['lam'], phi=CONTOUR['phi'], return_diag=True)
                rec['metric_' + lab] = lau(eps, S.kin(name, eps, I)); dgs[lab] = dg
            e32 = S.eps('K32')
            rec['metric_t3_K32'] = lau(e32, S.kin(name, e32, integ.oneloop(geo, tab, 1, e32, npts=TRI_GRIDS['t3'],
                                                                          lam=CONTOUR['lam'], phi=CONTOUR['phi'])))
            rec['metric_t3_K24'] = rec['metric_t3']
            I, dg = integ.oneloop(geo, tab, 1, eps, npts=TRI_GRIDS['t4'], lam=CONTOUR_DEFORM['lam'],
                                  phi=CONTOUR_DEFORM['phi'], return_diag=True)
            rec['metric_t4_deform'] = lau(eps, S.kin(name, eps, I)); dgs['t4_deform'] = dg
            rec['metric_t3_fd_jacobian_historical'] = lau(eps, S.kin(name, eps, integ.oneloop(
                geo, tab, 1, eps, npts=TRI_GRIDS['t3'], lam=CONTOUR['lam'], phi=CONTOUR['phi'], jac='fd')))
            rec['deformation'] = dgs
            rec['long_route1_t3'] = lau(eps, S.kin(name, eps, integ.oneloop(geo, tabL, 2, eps, npts=TRI_GRIDS['t3'],
                                                                           lam=CONTOUR['lam'], phi=CONTOUR['phi'])))
        if kind in ('BOX', 'Vg'):
            # unpinched longitudinal integral at fixed real eps < 0 (where it converges) vs route 2
            geo = S.geo(name)
            fixed = {}
            for e in (-0.12, -0.06):
                npts = BOX_GRIDS['g1'] if kind == 'BOX' else TRI_GRIDS['t1']
                lam = CONTOUR['blam'] if kind == 'BOX' else CONTOUR['lam']
                I1 = integ.oneloop(geo, tabL, 2, [e], npts=npts, lam=lam, phi=CONTOUR['phi'], p_rad=4, p_v=4)[0] * S.tree(name)
                I2 = longit.route2(S.K, name, e)
                fixed[str(e)] = dict(route1=[I1.real, I1.imag], route2=[I2.real, I2.imag], rel=abs(I1 - I2) / abs(I2))
            rec['long_fixed_eps_unpinched'] = fixed
        rec.update(native=g['native'], colour=g['colour'], tops=g['tops'])
        out['graphs'][name] = rec
        out['seconds'][name] = time.time() - t0
    return out


def job_checks(S):
    import mpmath as mp
    K, m = S.K, S.m
    r = {'colour_SU3_explicit': common.colour_factors(), 'born_colour_summed': K.born2()}
    r['WT_integrand_identity_worst_rel'] = longit.integrand_identity(K, np.random.default_rng(7), 40)
    worst_pin = 0; sheet = {}
    for q, lab in ((K.qA, 'A'), (K.qB, 'B')):
        for e in (-0.1, -0.05 + 0.03j, 0.07 - 0.05j, 0.1j):
            a = integ.pinched_closed(m, mdot(q, q), e); b = integ.pinched_param(m, mdot(q, q), e)
            worst_pin = max(worst_pin, max(abs(a[0] - b[0]) / abs(a[0]), abs(a[1] - b[1]) / abs(a[1])))
        e = 0.05 + 0.02j
        with mp.workdps(30):
            ee = mp.mpc(e); z = mp.mpf(mdot(q, q)) / mp.mpf(m) ** 2 - mp.mpc(0, mp.mpf(10) ** -25)
            pre = mp.gamma(1 + 2 * ee) / mp.gamma(2 + ee) * (mp.mpf(m) ** 2) ** (-1 - 2 * ee)
            aw = complex(pre * m * mp.beta(2 + ee, -2 * ee) * mp.hyp2f1(1 + 2 * ee, 2 + ee, 2 - ee, z))
        a = integ.pinched_closed(m, mdot(q, q), e)
        sheet[lab] = abs(aw - a[0]) / abs(a[0])
    worst_soft = 0
    for e in (0.1, -0.07 + 0.07j, 0.05j):
        a = integ.soft_triangle(m, S.stt, e); b = integ.soft_triangle(m, S.stt, e, route='quad')
        worst_soft = max(worst_soft, abs(a - b) / abs(a))
    # the one-top closed form against an independent tanh-sinh quadrature of its defining integral
    worst_tp = 0
    for name in ('SE_A', 'SE_B'):
        g = graphs.GRAPHS[name]
        q2 = mdot(S.vec[g['tops'][0]], S.vec[g['tops'][0]])
        tab = S.tab(name, 'metric')
        for e in (0.07, -0.05 + 0.04j):
            cf = integ.two_point_closed(m, q2, tab, 1, e)
            nm = integ.two_point_numeric(m, q2, tab, 1, [e], n=1600)[0]
            worst_tp = max(worst_tp, abs(cf - nm) / abs(cf))
    r.update(pinched_closed_vs_param_worst_rel=worst_pin, soft_closed_vs_quad_worst_rel=worst_soft,
             one_top_closed_vs_quintic1600_worst_rel=worst_tp,
             NEG_wrong_sheet_q2_minus_i0_rel_change=sheet,
             qA2_over_mt2=mdot(K.qA, K.qA) / m ** 2, qB2_over_mt2=mdot(K.qB, K.qB) / m ** 2,
             stt_over_4mt2=S.stt / (4 * m * m))
    return r


def main(evname, job, outdir):
    os.makedirs(outdir, exist_ok=True)
    S = Setup(evname)
    t0 = time.time()
    head = dict(event=evname, job=job, mt=S.m, mh=S.ev['mh'], sqrt_s=math.sqrt(S.K.s), born_colour_summed=S.K.born2())
    if job == 'base':
        body = job_base(S)
    elif job == 'checks':
        body = job_checks(S)
    elif job.startswith('box:'):
        parts = job.split(':')
        body = job_box(S, parts[1], parts[2], parts[3] if len(parts) > 3 else None)
    else:
        raise SystemExit('unknown job ' + job)
    head.update(body)
    head['wall_seconds'] = time.time() - t0
    fn = os.path.join(outdir, '%s--%s.json' % (evname, job.replace(':', '-')))
    json.dump(head, open(fn + '.tmp', 'w'), indent=1, default=float)
    os.replace(fn + '.tmp', fn)
    print('done', evname, job, round(head['wall_seconds'], 1), flush=True)


if __name__ == '__main__':
    main(*sys.argv[1:4])
