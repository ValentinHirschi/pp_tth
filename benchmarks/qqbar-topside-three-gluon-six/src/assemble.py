"""Assemble per-graph and class Laurent coefficients, uncertainties, scale/measure transport and the checks
C2, C3, C5b, C6 from the run.py records in out/.  Writes out/results.json and out/check_*.json.

value = colour x kin = 2 sum_{spins,colours} B^* M_graph per light flavour (unaveraged), GeV^-2; stored as
[Re, Im, dRe, dIm] = [2Re, 2Im, d2Re, d2Im] per order eps^-3..eps^1.
"""
import os, sys, json, math
import numpy as np
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import setup as S, unc, colour, ward

ROOT = S.ROOT
OUT = os.path.join(ROOT, 'out')
GAMMA_E = float(mp.euler)
ORDERS = ['-3', '-2', '-1', '0', '1']
ALLO = ['-4', '-3', '-2', '-1', '0', '1', '2']
BOXES = ('D040', 'D041')
TRIS = ('D043', 'D044', 'D046', 'D047')
SIX = BOXES + TRIS
CENTRAL = {g: ((4, 0.3) if g in BOXES else (1, 0.3)) for g in SIX}
VARIANT = {g: ((3, 0.6) if g in BOXES else (1.5, 0.6)) for g in SIX}
CHARTS = {'raw_mu2=1': (False, False), 'raw_mu=mt': (False, True), 'exp_mu2=1': (True, False), 'exp_mu=mt': (True, True)}
PUB_TEN = {'D132': 'D132 BOX_A', 'D131': 'D131 BOX_B', 'D151': 'D151 Vg_A', 'D160': 'D160 Vg_B'}
CHECKS = {}


def fname(closure, g, ev, part, circ, lp, integer=False):
    return os.path.join(OUT, '%s%s_%s_%s_%s_l%g_p%g%s.json' % ('gg-' if closure == 'gg' else '', g, ev, part, circ,
                                                              lp[0], lp[1], '_int' if integer else ''))


def cx(v):
    return complex(v[0], v[1])


def kin_graph(closure, g, ev, part):
    """central kin Laurent, delta per order (dRe, dIm), meta"""
    rec = json.load(open(fname(closure, g, ev, part, 'K24', CENTRAL[g])))
    cen, dq, keys = unc.ladder(rec)
    fin = keys[-1]
    meta = dict(grids=keys, finest=fin, colour=rec['colour'], mode=rec['mode'], id=rec['id'], name=rec['graph'],
                cpu_s=sum(rec['grids'][k]['cpu_s'] for k in keys), wall_s=sum(rec['grids'][k]['wall_s'] for k in keys),
                maxrss_MB=max(rec['grids'][k]['maxrss_MB'] for k in keys),
                diag_finest=rec['grids'][fin]['diag'], circle=rec['circle'], lam_phi=CENTRAL[g])
    circ_vals = np.array([cx(z) for z in rec['grids'][fin]['kin_circle']])
    de = {}; dc = {}
    p32 = fname(closure, g, ev, part, 'K32', CENTRAL[g])
    pv = fname(closure, g, ev, part, 'K24', VARIANT[g])
    r32 = json.load(open(p32)) if os.path.exists(p32) else None
    rv = json.load(open(pv)) if os.path.exists(pv) else None
    for o in cen:
        if r32 and fin in r32['grids']:
            z = cx(r32['grids'][fin]['laurent'][o]) - cen[o]
            de[o] = (abs(z.real), abs(z.imag))
            meta['cpu_s'] += r32['grids'][fin]['cpu_s']; meta['wall_s'] += r32['grids'][fin]['wall_s']
        else:
            de[o] = (math.inf, math.inf)
        if rv and fin in rv['grids']:
            z = cx(rv['grids'][fin]['laurent'][o]) - cen[o]
            dc[o] = (abs(z.real), abs(z.imag))
        else:
            dc[o] = (math.inf, math.inf)
    if rv and fin in rv['grids']:
        meta['cpu_s'] += rv['grids'][fin]['cpu_s']; meta['wall_s'] += rv['grids'][fin]['wall_s']
    dl = {o: tuple(max(dq[o][i], dc[o][i]) + de[o][i] for i in (0, 1)) for o in cen}
    meta['delta_parts'] = {o: dict(quad=dq[o], contour=dc[o], extraction=de[o]) for o in ORDERS}
    eps = np.asarray(S.integ.circle(*rec['circle']))
    return cen, dl, meta, eps, circ_vals


def times_colour(cen, dl, col):
    c = complex(col)
    v = {o: c * cen[o] for o in cen}
    d = {o: (abs(c.real) * dl[o][0] + abs(c.imag) * dl[o][1], abs(c.imag) * dl[o][0] + abs(c.real) * dl[o][1]) for o in dl}
    return v, d


def chart_series(chart, mt):
    is_exp, is_mt = CHARTS[chart]
    a = (2 * math.log(mt * mt) if is_mt else 0.0) + (2 * GAMMA_E if is_exp else 0.0)
    return [a ** n / math.factorial(n) for n in range(7)], a


def transport(v, d, chart, mt):
    ser, _ = chart_series(chart, mt)
    nv, nd = {}, {}
    for k in ALLO:
        kk = int(k)
        s = 0; dr = 0; di = 0
        for n in range(0, 7):
            j = str(kk - n)
            if j in v:
                s += ser[n] * v[j]; dr += abs(ser[n]) * d[j][0]; di += abs(ser[n]) * d[j][1]
        nv[k] = s; nd[k] = (dr, di)
    return nv, nd


def fmt(v, d):
    return {o: [v[o].real, v[o].imag, d[o][0], d[o][1]] for o in ORDERS}


def add(a, b):
    """(v, d) + (v, d), deltas added linearly"""
    return ({o: a[0][o] + b[0][o] for o in a[0]}, {o: (a[1][o][0] + b[1][o][0], a[1][o][1] + b[1][o][1]) for o in a[1]})


def assemble(closure):
    res = {}
    rows_c6 = []
    for ev in S.EVENTS:
        evd, K = S.event(ev)
        mt = evd['mt']
        res[ev] = {c: {'graphs': {}, 'classes': {}} for c in CHARTS}
        gv = {}
        for g in SIX:
            for part in ('metric', 'long'):
                try:
                    cen, dl, meta, eps, circ = kin_graph(closure, g, ev, part)
                except FileNotFoundError as e:
                    print('missing', closure, g, ev, part, e)
                    continue
                v, d = times_colour(cen, dl, complex(*meta['colour']))
                gv[(g, part)] = (v, d, meta, eps, circ * complex(*meta['colour']))
        for chart in CHARTS:
            ser, a = chart_series(chart, mt)
            for (g, part), (v, d, meta, eps, circ) in gv.items():
                tv, td = transport(v, d, chart, mt)
                key = '%s %s' % (meta['name'], meta['id'])
                ent = res[ev][chart]['graphs'].setdefault(key, {})
                ent[part] = fmt(tv, td)
                # C6: re-extraction from circle values
                if chart != 'raw_mu2=1':
                    lv = S.laurent(eps, circ * np.exp(a * eps))
                    mx = max(abs(lv[int(o)]) for o in ('-2', '-1', '0', '1'))
                    worst = max(abs(lv[int(o)] - tv[o]) for o in ('-2', '-1', '0', '1')) / mx
                    rows_c6.append(dict(event=ev, chart=chart, graph=g, part=part, rel=worst, ok=worst <= 1e-11))
            # totals and classes
            for (g, part) in list(gv):
                pass
            for g in SIX:
                if (g, 'metric') in gv and (g, 'long') in gv:
                    key = '%s %s' % (gv[(g, 'metric')][2]['name'], gv[(g, 'metric')][2]['id'])
                    m = transport(*gv[(g, 'metric')][:2], chart, mt); l = transport(*gv[(g, 'long')][:2], chart, mt)
                    res[ev][chart]['graphs'][key]['total'] = fmt(*add(m, l))
            for cname, members in (('six', SIX), ('boxes', BOXES), ('triangles_H_next_to_t', ('D043', 'D044')),
                                   ('triangles_H_next_to_tbar', ('D046', 'D047'))):
                for part in ('metric', 'long'):
                    if all((g, part) in gv for g in members):
                        acc = None
                        for g in members:
                            t = transport(*gv[(g, part)][:2], chart, mt)
                            acc = t if acc is None else add(acc, t)
                        res[ev][chart]['classes'].setdefault(cname, {})[part] = fmt(*acc)
                if all(p in res[ev][chart]['classes'].get(cname, {}) for p in ('metric', 'long')):
                    cm = res[ev][chart]['classes'][cname]
                    res[ev][chart]['classes'][cname]['total'] = {
                        o: [cm['metric'][o][0] + cm['long'][o][0], cm['metric'][o][1] + cm['long'][o][1],
                            cm['metric'][o][2] + cm['long'][o][2], cm['metric'][o][3] + cm['long'][o][3]] for o in ORDERS}
        res[ev]['_gv'] = gv
    CHECKS.setdefault('C6', {})[closure] = dict(rule='relative <= 1e-11 at eps^-2..eps^1 (coefficient transport vs '
                                                'circle re-extraction)', compared=len(rows_c6) * 4,
                                                failed=sum(not r['ok'] for r in rows_c6),
                                                worst=max([r['rel'] for r in rows_c6] or [None]))
    return res


def ten_graph(res):
    """qq: six dressed 3g graphs + the -C_A/2 parts of the public D131, D132, D151, D160 (gauge-dependent subset)"""
    pub = json.load(open(os.path.join(S.EIGHT, 'results.json')))['results']
    out = {}
    for ev in S.EVENTS:
        out[ev] = {}
        for chart in CHARTS:
            six = res[ev][chart]['classes'].get('six')
            if not six or 'total' not in six:
                continue
            ent = {}
            for part in ('metric', 'long', 'total'):
                acc = {o: list(six[part][o]) for o in ORDERS}
                pubpart = {}
                for g, key in PUB_TEN.items():
                    pv = pub[ev][chart][key]['mCA2_%s' % part]
                    pubpart[key] = {o: pv[o] for o in ORDERS}
                    for o in ORDERS:
                        for i in range(4):
                            acc[o][i] += pv[o][i]
                ent[part] = dict(sum=acc, public_minus_CA_over_2_parts=pubpart)
            out[ev][chart] = ent
    return out


def checks_C2_C3_C5(res, closure):
    rows2, rows3, rows5 = [], [], []
    cpu_int = 0.0
    for ev in S.EVENTS:
        evd, K = S.event(ev)
        gv = res[ev]['_gv']
        # ---- C2 (qq only): integer-power control vs the public bridge graphs
        if closure == 'qq':
            br = json.load(open(S.BRIDGE))
            bg = {x['name']: x for x in br['events'][{'archived500': 'archived', 'authors1tev': 'authors'}[ev]]['mu2_1']['graphs'].values()}
            NB = {'D043': 'D045', 'D044': 'D045', 'D046': 'D048', 'D047': 'D048', 'D040': 'D042', 'D041': 'D042'}
            for g in SIX:
                p = fname('qq', g, ev, 'metric', 'K24', CENTRAL[g], integer=True)
                if not os.path.exists(p):
                    continue
                rec = json.load(open(p))
                fin = sorted(rec['grids'], key=lambda k: [int(x) for x in k.split('x')])[-1]
                cpu_int += sum(rec['grids'][k]['cpu_s'] for k in rec['grids'])
                eps = np.asarray(S.integ.circle(*rec['circle']))
                kin1 = np.array([cx(z) for z in rec['grids'][fin]['kin_circle']])
                R = np.array([S.cG(e) * complex(mp.exp(-e * (mp.log(K.s) - 1j * mp.pi))) for e in eps]) / (16 * np.pi ** 2)
                c = S.laurent(eps, complex(*rec['colour']) * R * kin1)
                pub = bg[NB[g]]['raw']
                mx = max(abs(cx(x)) for x in pub)
                for o in (-2, -1, 0):
                    rel = abs(c[o] - cx(pub[o + 4])) / mx
                    rows2.append(dict(event=ev, graph=g, bridge=NB[g], order=o, rel=rel, ok=rel <= 1e-8, grid=fin))
        # ---- C3
        for g in SIX:
            for part in ('metric', 'long'):
                if (g, part) not in gv:
                    continue
                v = gv[(g, part)][0]
                r = abs(v['-3']) / max(abs(v['-2']), abs(v['-1']))
                rows3.append(dict(check='a', event=ev, graph=g, part=part, value=r, ok=r <= 1e-9))
            if (g, 'metric') not in gv:
                continue
            v = gv[(g, 'metric')][0]
            if g in BOXES:
                r = abs(v['-2']) / abs(v['-1'])
                rows3.append(dict(check='b', event=ev, graph=g, part='metric', value=r, ok=r <= 1e-8))
                p = fname(closure, g, ev, 'metric', 'K24', CENTRAL[g], integer=True)
                if os.path.exists(p):
                    rec = json.load(open(p)); cen1, _, _ = unc.ladder(rec)
                    exp_ = (-2 * 2 / 3) / (16 * np.pi ** 2) * complex(*rec['colour']) * cen1['0']
                    r = abs(v['-1'] - exp_) / abs(exp_)
                    rows3.append(dict(check='d', event=ev, graph=g, part='metric', value=r, ok=r <= 1e-8,
                                      mine=[v['-1'].real, v['-1'].imag], expected=[exp_.real, exp_.imag]))
            else:
                order = 'A' if g in ('D043', 'D044') else 'B'
                X = ward.T_born(order, K, None if closure == 'qq' else Rgg(ev))
                # expectation: value_-2 = -1.5/(16 pi^2)^2 x 2 sum_{full colour} B^* B_X, with heavy(borntop_X) = i T_X
                # (c_X = i/(m^2 - q_X^2)).  qq: 2/s^2 heavy_X = sum_full B^* B_X (Born colour sum 2 = qq_trace check);
                # gg: 2/s^2 heavy^gg_X = 2 sum_full B^* B_X (gg_trace = 2 gg_spinor, gg.c9_checks)
                bX = (2 if closure == 'qq' else 1) * (2 / K.s ** 2) * 1j * X
                exp_ = -1.5 / (16 * np.pi ** 2) ** 2 * bX
                r = abs(v['-2'] - exp_) / abs(exp_)
                rows3.append(dict(check='c', event=ev, graph=g, part='metric', value=r, ok=r <= 1e-8,
                                  mine=[v['-2'].real, v['-2'].imag], expected=[exp_.real, exp_.imag]))
        # ---- C5b: integrated Ward sum rule and remainder
        for order, trip in (('A', (('D040', 1), ('D044', 1), ('D043', -1))), ('B', (('D041', -1), ('D047', -1), ('D046', 1)))):
            if not all((g, 'long') in gv for g, _ in trip):
                continue
            # kin = value / colour; colour_order sign s_g: value = s_g * (3i/2 or 3i/4) * kin
            kins = {}
            for g, sg in trip:
                v, d, meta, eps, circ = gv[(g, 'long')]
                col = complex(*meta['colour'])
                kins[g] = ({o: v[o] / col for o in v}, {o: (d[o][1] / abs(col), d[o][0] / abs(col)) for o in d}, sg)
            plain = {o: sum(kins[g][0][o] for g, _ in trip) for o in ORDERS}
            dpl = {o: (sum(kins[g][1][o][0] for g, _ in trip), sum(kins[g][1][o][1] for g, _ in trip)) for o in ORDERS}
            sc = max(abs(kins[g][0][o]) for g, _ in trip for o in ('-1', '0', '1'))
            for o in ORDERS:
                rel = abs(plain[o]) / sc
                okd = abs(plain[o].real) <= 3 * dpl[o][0] + 1e-8 * sc and abs(plain[o].imag) <= 3 * dpl[o][1] + 1e-8 * sc
                rows5.append(dict(check='b-sumrule', closure=closure, event=ev, ordering=order, order=int(o), rel_to_max=rel,
                                  ok=bool(okd)))
            # colour-weighted (dressed-before-undressed = +) kin sum vs closed form
            # sign convention: s_g = colour_order(seq); the A triple is (+,+,-), the B triple (uHd: -, udH: -, duH: +)
            cw = {o: sum(sg * kins[g][0][o] for g, sg in trip) for o in ORDERS}
            dcw = {o: (sum(kins[g][1][o][0] for g, _ in trip), sum(kins[g][1][o][1] for g, _ in trip)) for o in ORDERS}
            eps = gv[(trip[0][0], 'long')][3]
            R = None if closure == 'qq' else Rgg(ev)
            cf = ward.remainder_kin(order, eps, K, R)   # = -2 int Z_X for both orderings (integrand test C5a)
            lc = S.laurent(eps, cf)
            for o in ORDERS:
                z = cw[o] - lc[int(o)]
                rel = abs(z) / max(abs(lc[int(oo)]) for oo in (-1, 0, 1))
                okd = abs(z.real) <= 3 * dcw[o][0] + 1e-8 * sc and abs(z.imag) <= 3 * dcw[o][1] + 1e-8 * sc
                rows5.append(dict(check='b-remainder', closure=closure, event=ev, ordering=order, order=int(o), rel_to_max=rel,
                                  mine=[cw[o].real, cw[o].imag], closed_form=[lc[int(o)].real, lc[int(o)].imag], ok=bool(okd)))
    if closure == 'qq':
        CHECKS['C2'] = dict(rule='|diff| <= 1e-8 max_order |published bridge graph|, eps^-2..eps^0', rows=rows2,
                            compared=len(rows2) * 2, failed=sum(not r['ok'] for r in rows2), cpu_s=cpu_int)
    CHECKS.setdefault('C3', {})[closure] = dict(rows=rows3, compared=len(rows3), failed=sum(not r['ok'] for r in rows3))
    CHECKS.setdefault('C5b', {})[closure] = dict(rows=rows5, compared=len(rows5), failed=sum(not r['ok'] for r in rows5))


_RGG = {}


def Rgg(ev):
    if ev not in _RGG:
        import gg
        _RGG[ev] = gg.R_gg(ev)
    return _RGG[ev]


def main(closures=('qq', 'gg')):
    allres = {}
    for cl in closures:
        res = assemble(cl)
        checks_C2_C3_C5(res, cl)
        if cl == 'qq':
            allres['ten_graph_gauge_dependent_subset'] = ten_graph(res)
        for ev in res:
            res[ev].pop('_gv')
        allres[cl] = res
    json.dump(allres, open(os.path.join(OUT, 'results.json'), 'w'), indent=1)
    json.dump(CHECKS, open(os.path.join(OUT, 'checks_assembled.json'), 'w'), indent=1, default=str)
    for k, v in CHECKS.items():
        if 'compared' in v:
            print(k, 'compared', v['compared'], 'failed', v['failed'])
        else:
            for cl, vv in v.items():
                print(k, cl, 'compared', vv['compared'], 'failed', vv['failed'], 'worst', vv.get('worst', ''))


if __name__ == '__main__':
    main(tuple(sys.argv[1:]) or ('qq', 'gg'))
