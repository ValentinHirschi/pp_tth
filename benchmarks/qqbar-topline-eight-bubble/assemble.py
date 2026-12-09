"""Assembly (standard library only).

    python3 -B assemble.py RUNDIR [--outdir DIR] [--costs PATH]

1. raw.json      every Laurent table produced by compute.py (all grids, contours and circles), timings removed
2. results.json  derived release: 8 graphs x components x 3 events x 4 scale/measure charts x eps^-3..eps^1,
                 signed Re/Im with separate absolute uncertainties, the 12 groups, programmatic caps,
                 public overlap and controls.

Derivation (all linear in the raw colour-stripped Laurent coefficients c_n, n = -4..2, mu^2 = 1, raw measure):
  central   BOX: grid g5;  VH/Vg: grid t4;  SE: closed 2F1 form;  longitudinal: route 2 (closed 2F1 pinch)
  delta     per order and separately for Re and Im
            metric       max(d_quad, d_contour) + d_extraction
              d_quad       ladder (a, b, c) = (g3, g4, g5) | (t2, t3, t4):  d1 = |a-b|, d2 = |b-c|, r = d2/d1;
                           d2 * max(1, r/(1-r)) if r < 0.8, else 4 max(d1, d2) (flagged "not contracting");
                           SE: |quintic n=800 - closed|
              d_contour    |deformed contour - undeformed| at g4 | t4 | SE quintic n=400
              d_extraction |circle K=32, rho=0.05 - circle K=24, rho=0.07| at g4 | t3 | closed
            longitudinal |route2 K32 - route2 K24| + |route 1 - route 2|   (route 1: unpinched numerator,
                           SE closed form, VH/Vg grid t3; a BOX uses its Vg partner's route-1 test because
                           BOX_X^L = -Vg_X^L identically)
            eps^-3, eps^-4: delta >= |c| (analytic value zero)
  transport (mu^2)^{2 eps} exp(2 gamma_E eps)^[exp] applied to the Laurent coefficients:
            c'_n = sum_k a_k c_{n-k},  a_k = l^k/k!,  l = 2 ln mu^2 [+ 2 gamma_E];   delta'_n = sum_k |a_k| delta_{n-k}
  colour    C_F part 4/3, -C_A/2 part -3/2 (= -9/8 x 4/3), full spanning -1/6, full side 4/3 (Born colour sum
            and T_F included);  delta scales with |colour|
  groups    sums of members; delta = sum of member deltas (no cancellation assumed)
"""
import json, math, os, sys, glob

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get('PPTTH_REPO', os.path.normpath(os.path.join(HERE, '..', '..')))
EVENTS = ['archived500', 'archived750', 'authors1tev']
GRAPHS = ['BOX_A', 'BOX_B', 'Vg_A', 'Vg_B', 'VH_A', 'VH_B', 'SE_A', 'SE_B']
NATIVE = {'BOX_A': 'D132', 'BOX_B': 'D131', 'Vg_A': 'D151', 'Vg_B': 'D160', 'VH_A': 'D130', 'VH_B': 'D128',
          'SE_A': 'D144', 'SE_B': 'D156'}
SPAN = {'BOX_A', 'BOX_B', 'Vg_A', 'Vg_B'}
COL = {'CF': 4.0 / 3.0, 'mCA2': -1.5, 'full_span': -1.0 / 6.0, 'full_side': 4.0 / 3.0}
GAMMA_E = 0.57721566490153286
ORD_RAW = [str(n) for n in range(-4, 3)]
ORD_OUT = [str(n) for n in range(-3, 2)]
MEASURES = ['raw_mu2=1', 'raw_mu=mt', 'exp_mu2=1', 'exp_mu=mt']
PUBKEY = {'archived500': 'archive_index_0', 'archived750': 'archive_index_3'}
RATIO_MAX = 0.8


def C(x):
    return complex(x[0], x[1])


# ------------------------------------------------------------------ raw.json from the job files
def collect(rundir):
    raw, costs = {}, {}
    for e in EVENTS:
        base = json.load(open(os.path.join(rundir, e + '--base.json')))
        chk = json.load(open(os.path.join(rundir, e + '--checks.json')))
        ev = dict(mt=base['mt'], mh=base['mh'], sqrt_s=base['sqrt_s'], born_colour_summed=base['born_colour_summed'],
                  graphs={}, checks={k: v for k, v in chk.items() if k not in ('event', 'job', 'mt', 'mh', 'sqrt_s', 'born_colour_summed', 'wall_seconds')})
        costs[e] = {'base': base['wall_seconds'], 'checks': chk['wall_seconds'], 'base_per_graph': base['seconds']}
        for g in GRAPHS:
            r = base['graphs'][g]
            m, L, extra = {}, {}, {}
            kind = g.split('_')[0]
            if kind == 'BOX':
                for fn in sorted(glob.glob(os.path.join(rundir, '%s--box-%s-*.json' % (e, g)))):
                    b = json.load(open(fn))
                    lab = b['grid'] + ('' if b['circle'] == [24, 0.07] and b['contour']['phi'] == 0.3 else
                                       ('_K32' if b['circle'] == [32, 0.05] else '_deform'))
                    m[lab] = b['metric']
                    extra['deformation_' + lab] = b['deformation']
                    costs[e]['%s %s' % (g, lab)] = b['wall_seconds']
                    if lab == 'g5':
                        extra['metric_soft_triangle_part_g5'] = b['metric_soft_triangle_part']
            elif kind in ('VH', 'Vg'):
                for lab in ('t1', 't2', 't3', 't4', 't3_K32', 't4_deform', 't3_fd_jacobian_historical'):
                    m[lab] = r['metric_' + lab]
                extra['deformation'] = r['deformation']
                L['route1'] = r['long_route1_t3']
            else:
                m['closed'] = r['metric_closed_K24']; m['closed_K32'] = r['metric_closed_K32']
                for lab in ('n1', 'n2', 'n3', 'n4'):
                    m['quintic_' + lab] = r['metric_quintic_' + lab]
                m['quintic_n3_deform'] = r['metric_quintic_n3_deform']
                m['square_n3_historical'] = r['metric_square_n3_historical']
                m['closed_anticausal'] = r['metric_closed_K24_anticausal']
                L['route1'] = r['long_route1_closed_K24']
                L['route1_quintic_n3'] = r['long_route1_quintic_n3']
            L['route2'] = r['long_route2_K24']; L['route2_K32'] = r['long_route2_K32']
            if 'long_fixed_eps_unpinched' in r:
                extra['long_fixed_eps_unpinched'] = r['long_fixed_eps_unpinched']
            ev['graphs'][g] = dict(native=NATIVE[g], metric=m, long=L, **extra)
        raw[e] = ev
    return raw, costs


# ------------------------------------------------------------------ uncertainties of the raw kinematic pieces
def ladder(a, b, c):
    """returns (delta, ratio, contracting) for one real component"""
    d1, d2 = abs(a - b), abs(b - c)
    if d2 == 0.0:
        return 0.0, 0.0, True
    if d1 == 0.0:
        return 4 * d2, math.inf, False
    r = d2 / d1
    if r < RATIO_MAX:
        return d2 * max(1.0, r / (1.0 - r)), r, True
    return 4 * max(d1, d2), r, False


def kin_tables(ev):
    """central and delta (Re, Im separately) of the colour-stripped metric and longitudinal pieces, raw measure"""
    out, flags = {}, []
    for g in GRAPHS:
        r = ev['graphs'][g]
        kind = g.split('_')[0]
        M, L = r['metric'], r['long']
        if kind == 'BOX':
            cen, lad, con, ext = 'g5', ('g3', 'g4', 'g5'), ('g4_deform', 'g4'), ('g4_K32', 'g4')
        elif kind in ('VH', 'Vg'):
            cen, lad, con, ext = 't4', ('t2', 't3', 't4'), ('t4_deform', 't4'), ('t3_K32', 't3')
        else:
            cen, lad, con, ext = 'closed', None, ('quintic_n3_deform', 'quintic_n3'), ('closed_K32', 'closed')
        partner = {'BOX_A': 'Vg_A', 'BOX_B': 'Vg_B'}.get(g, g)
        Lr1 = ev['graphs'][partner]['long']
        mc, md, lc, ld, budget = {}, {}, {}, {}, {}
        for o in ORD_RAW:
            mc[o] = M[cen][o]
            dm, dl, bud = [0.0, 0.0], [0.0, 0.0], {}
            for i, part in enumerate(('re', 'im')):
                if lad:
                    dq, ratio, ok = ladder(*(M[x][o][i] for x in lad))
                    if not ok:
                        flags.append(dict(event=None, graph=g, order=o, component=part, ratio=ratio, delta=dq))
                else:
                    dq, ratio = abs(M['quintic_n4'][o][i] - M['closed'][o][i]), None
                dc = abs(M[con[0]][o][i] - M[con[1]][o][i])
                dx = abs(M[ext[0]][o][i] - M[ext[1]][o][i])
                dm[i] = max(dq, dc) + dx
                lx = abs(L['route2_K32'][o][i] - L['route2'][o][i])
                lr = abs(Lr1['route1'][o][i] - Lr1['route2'][o][i])
                dl[i] = lx + lr
                if o in ('-4', '-3'):
                    dm[i] = max(dm[i], abs(mc[o][i]))
                    dl[i] = max(dl[i], abs(L['route2'][o][i]))
                bud[part] = dict(quadrature=dq, ladder_ratio=ratio, contour=dc, extraction=dx,
                                 long_extraction=lx, long_route1_minus_route2=lr)
            md[o] = dm; lc[o] = L['route2'][o]; ld[o] = dl; budget[o] = bud
        out[g] = dict(metric=mc, metric_delta=md, long=lc, long_delta=ld, budget=budget)
    return out, flags


# ------------------------------------------------------------------ transport, colour, groups
def transport_coeffs(mname, mt):
    mu2 = 1.0 if mname.endswith('mu2=1') else mt * mt
    ell = 2 * math.log(mu2) + (2 * GAMMA_E if mname.startswith('exp') else 0.0)
    return [ell ** k / math.factorial(k) for k in range(len(ORD_RAW))]


def transport(c, d, a):
    """c, d: {order: [re, im]} raw; returns {order: [re, im, d_re, d_im]} for ORD_OUT"""
    out = {}
    for o in ORD_OUT:
        n = int(o)
        v = [0.0, 0.0, 0.0, 0.0]
        for k in range(0, n + 5):
            src = str(n - k)
            if src not in c:
                continue
            for i in (0, 1):
                v[i] += a[k] * c[src][i]
                v[2 + i] += abs(a[k]) * d[src][i]
        out[o] = v
    return out


def scale(t, f):
    return {o: [f * v[0], f * v[1], abs(f) * v[2], abs(f) * v[3]] for o, v in t.items()}


def add(*ts):
    out = {}
    for o in ORD_OUT:
        out[o] = [sum(t[o][i] for t in ts) for i in range(4)]
    return out


def chart(kt, mname, mt):
    a = transport_coeffs(mname, mt)
    met = {g: transport(kt[g]['metric'], kt[g]['metric_delta'], a) for g in GRAPHS}
    lon = {g: transport(kt[g]['long'], kt[g]['long_delta'], a) for g in GRAPHS}
    R = {}
    for g in GRAPHS:
        full = COL['full_span'] if g in SPAN else COL['full_side']
        tot = add(met[g], lon[g])
        comp = dict(CF_metric=scale(met[g], COL['CF']), CF_long=scale(lon[g], COL['CF']), CF_total=scale(tot, COL['CF']))
        if g in SPAN:
            comp.update(mCA2_metric=scale(met[g], COL['mCA2']), mCA2_long=scale(lon[g], COL['mCA2']),
                        mCA2_total=scale(tot, COL['mCA2']))
        comp.update(full_colour_metric=scale(met[g], full), full_colour_long=scale(lon[g], full),
                    full_colour_total=scale(tot, full))
        R[NATIVE[g] + ' ' + g] = comp
    grp = {}
    for X in 'AB':
        grp['mCA2_pair_' + X] = scale(add(met['Vg_' + X], lon['Vg_' + X], met['BOX_' + X], lon['BOX_' + X]), COL['mCA2'])
        grp['mCA2_pair_long_' + X] = scale(add(lon['Vg_' + X], lon['BOX_' + X]), COL['mCA2'])
    four = ('Vg_A', 'Vg_B', 'BOX_A', 'BOX_B')
    grp['mCA2_four'] = scale(add(*[met[g] for g in four], *[lon[g] for g in four]), COL['mCA2'])
    grp['mCA2_four_metric'] = scale(add(*[met[g] for g in four]), COL['mCA2'])
    grp['mCA2_four_long'] = scale(add(*[lon[g] for g in four]), COL['mCA2'])
    grp['CF_eight_metric'] = scale(add(*[met[g] for g in GRAPHS]), COL['CF'])
    grp['CF_eight_long'] = scale(add(*[lon[g] for g in GRAPHS]), COL['CF'])
    grp['full_colour_eight'] = add(*[scale(add(met[g], lon[g]), COL['full_span'] if g in SPAN else COL['full_side']) for g in GRAPHS])
    grp['NEG_wrong_colour_Vg_CF_box_mCA2_long'] = add(*[scale(lon['Vg_' + X], COL['CF']) for X in 'AB'],
                                                      *[scale(lon['BOX_' + X], COL['mCA2']) for X in 'AB'])
    grp['NEG_missing_Vg_A_long'] = scale(lon['BOX_A'], COL['mCA2'])
    R['groups'] = grp
    checks = {'CF_pair_long_' + X: scale(add(lon['SE_' + X], lon['VH_' + X]), COL['CF']) for X in 'AB'}
    return R, checks


# ------------------------------------------------------------------ public overlap
def public_overlap(results):
    pub = json.load(open(os.path.join(REPO, 'benchmarks/qqbar-topline-nl.json')))['events']
    out = {}
    for e, key in PUBKEY.items():
        pg = pub[key]['per_graph']
        rows = {}
        for g in GRAPHS:
            mine = results[e]['raw_mu2=1'][NATIVE[g] + ' ' + g]['CF_metric']
            p = pg[g]
            rr = {}
            for o in ('-2', '-1', '0'):
                R = C(p['bare_two_loop_CF_part'][o])
                PmR = C(p['route_P_minus_R_two_loop'][o])
                rv = p.get('R_variant_max_abs_two_loop', {}).get(o, 0.0)
                d_pub = [max(abs(PmR.real), rv), max(abs(PmR.imag), rv)]
                v = mine[o]
                diff = [v[0] - R.real, v[1] - R.imag]
                rr[o] = dict(diff_re=diff[0], diff_im=diff[1], delta_re=v[2], delta_im=v[3], public_delta_re=d_pub[0],
                             public_delta_im=d_pub[1],
                             ratio=max(abs(diff[0]) / (v[2] + d_pub[0]), abs(diff[1]) / (v[3] + d_pub[1])),
                             rel=abs(complex(*diff)) / abs(R))
                if g in SPAN and 'minus_CA_over_2_remainder_bare_two_loop' in p:
                    rem = C(p['minus_CA_over_2_remainder_bare_two_loop'][o])
                    mm = results[e]['raw_mu2=1'][NATIVE[g] + ' ' + g]['mCA2_metric'][o]
                    rr[o]['public_minus_CA_over_2_remainder_rel'] = abs(complex(mm[0], mm[1]) - rem) / abs(rem)
                    rr[o]['public_remainder_over_CF'] = (rem / R).real
            rows[NATIVE[g] + ' ' + g] = rr
        out[e] = rows
    return out


# ------------------------------------------------------------------ caps
def caps(results):
    cats = {}

    def put(cat, e, mname, name, comp, o, v):
        for i, part in ((2, 're'), (3, 'im')):
            k = (cat, o, part)
            rel = v[i] / abs(complex(v[0], v[1])) if (v[0] or v[1]) else math.inf
            if k not in cats or v[i] > cats[k]['delta']:
                cats[k] = dict(delta=v[i], relative=rel, event=e, chart=mname, name=name, component=comp)
    for e in EVENTS:
        for mname in MEASURES:
            R = results[e][mname]
            for name, comps in R.items():
                if name == 'groups':
                    for gname, t in comps.items():
                        for o, v in t.items():
                            put('group ' + gname, e, mname, gname, '', o, v)
                    continue
                kind = name.split()[1].split('_')[0]
                for comp, t in comps.items():
                    piece = 'long' if comp.endswith('long') else ('metric' if comp.endswith('metric') else 'total')
                    for o, v in t.items():
                        put('per-graph %s %s %s' % (kind, comp.split('_')[0] if not comp.startswith('full') else 'full_colour', piece), e, mname, name, comp, o, v)
                        put('per-graph any %s' % piece, e, mname, name, comp, o, v)
    out = {}
    for (cat, o, part), v in sorted(cats.items()):
        out.setdefault(cat, {}).setdefault(o, {})[part] = v
    return out


def pole_ratios(results):
    worst = {}
    for e in EVENTS:
        for mname in MEASURES:
            R = results[e][mname]
            for name, comps in R.items():
                items = list(comps.items())
                ref2 = 0.0 if name == 'groups' else max(abs(complex(v['-2'][0], v['-2'][1])) for v in comps.values())
                for comp, t in items:
                    m2 = max(abs(complex(t['-2'][0], t['-2'][1])), ref2)
                    m3 = abs(complex(t['-3'][0], t['-3'][1]))
                    if m2 == 0:
                        continue
                    k = 'groups' if name == 'groups' else 'graphs'
                    if k not in worst or m3 / m2 > worst[k]['ratio']:
                        worst[k] = dict(ratio=m3 / m2, eps_m3_abs=m3, event=e, chart=mname, name=name, component=comp)
    return worst


def build(raw):
    results, kt_all, flags_all, pair_checks = {}, {}, [], {}
    for e in EVENTS:
        kt, flags = kin_tables(raw[e])
        for f in flags:
            f['event'] = e
        flags_all += flags
        kt_all[e] = kt
        results[e], pair_checks[e] = {}, {}
        for mname in MEASURES:
            results[e][mname], pair_checks[e][mname] = chart(kt, mname, raw[e]['mt'])
    return results, kt_all, flags_all, pair_checks


def main(argv):
    rundir = argv[1]
    outdir = argv[argv.index('--outdir') + 1] if '--outdir' in argv else HERE
    raw, costs = collect(rundir)
    results, kt, flags, pair_checks = build(raw)
    budgets = {e: {NATIVE[g] + ' ' + g: kt[e][g]['budget'] for g in GRAPHS} for e in EVENTS}
    census = json.load(open(os.path.join(HERE, 'census.json')))
    rel = dict(
        schema='qqbar-topline-eight-bubble/1',
        observable='2 sum_{spins,colours} B^* M_graph (signed Re, Im), unaveraged, GeV^-2, per light flavour '
                   '(multiply by n_l), g_s = |y_t| = 1, bare (no counterterm of any kind), HV scheme, Feynman gauge',
        colour_projections=dict(CF='4/3', minus_CA_over_2='-3/2', minus_CA_over_2_over_CF='-9/8', full_spanning='-1/6',
                                full_side='4/3', note='values include T_F = 1/2 and the Born colour sum 2'),
        measures={'raw_mu2=1': '(mu^2)^eps/(16 pi^2) d^Dk/(i pi^{D/2}) per loop, mu^2 = 1 GeV^2',
                  'raw_mu=mt': 'same, mu = m_t of the event',
                  'exp_mu2=1': 'raw x exp(gamma_E eps) per loop (exp(2 gamma_E eps) overall), mu^2 = 1 GeV^2',
                  'exp_mu=mt': 'same, mu = m_t'},
        format='[Re, Im, delta_Re, delta_Im] per Laurent order eps^-3..eps^1; eps^-3 is analytically zero '
               '(measured residue given, delta >= |value|)',
        events={e: dict(mt_GeV=raw[e]['mt'], mh_GeV=raw[e]['mh'], sqrt_s_GeV=raw[e]['sqrt_s'],
                        born_colour_summed=raw[e]['born_colour_summed']) for e in EVENTS},
        graphs={g['chain']: dict(native=n, colour=g['colour']) for n, g in census['graphs'].items()},
        results=results,
        uncertainty_budget_raw_colour_stripped=budgets,
        non_contracting_ladder_components=flags,
        caps=caps(results),
        eps_minus3_over_eps_minus2_max=pole_ratios(results),
        CF_pair_longitudinal_SE_plus_VH=pair_checks,
        public_overlap_raw_mu2_1=public_overlap(results),
    )
    os.makedirs(outdir, exist_ok=True)
    json.dump(raw, open(os.path.join(outdir, 'raw.json'), 'w'), indent=1, sort_keys=True)
    json.dump(rel, open(os.path.join(outdir, 'results.json'), 'w'), indent=1)
    if '--costs' in argv:
        json.dump(costs, open(argv[argv.index('--costs') + 1], 'w'), indent=1)
    print('wrote', outdir, 'non-contracting components:', len(flags))


if __name__ == '__main__':
    main(sys.argv)
