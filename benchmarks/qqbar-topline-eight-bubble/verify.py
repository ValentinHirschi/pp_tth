"""Portable verifier (standard library only unless --replay).

  python3 -B verify.py                 manifest, census, independent re-derivation of results.json from raw.json,
                                       science checks (colour, measure, longitudinal, poles, convergence, overlap
                                       with the published C_F fragments, error propagation, caps, hygiene)
  python3 -B verify.py --self-test     the checks above on adverse mutations; every mutation must be detected
  python3 -B verify.py --replay OUT    (numpy + mpmath) recompute a subset with compute.py into OUT and compare
                                       with raw.json; OUT must be outside the package
  python3 -B verify.py --write-manifest   (maintainer) re-pin the package files
"""
import copy, gzip, hashlib, json, math, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get('PPTTH_REPO', os.path.normpath(os.path.join(HERE, '..', '..')))
PINNED = ['README.md', 'assemble.py', 'census.json', 'census.py', 'common.py', 'compute.py', 'dirac.py', 'graphs.py',
          'integ.py', 'longit.py', 'raw.json', 'results.json', 'run.sh', 'verify.py']
EVENTS = ['archived500', 'archived750', 'authors1tev']
MEASURES = ['raw_mu2=1', 'raw_mu=mt', 'exp_mu2=1', 'exp_mu=mt']
ORDERS = ['-3', '-2', '-1', '0', '1']
NAT = {'BOX_A': 'D132', 'BOX_B': 'D131', 'Vg_A': 'D151', 'Vg_B': 'D160', 'VH_A': 'D130', 'VH_B': 'D128',
       'SE_A': 'D144', 'SE_B': 'D156'}
SPAN = ('BOX_A', 'BOX_B', 'Vg_A', 'Vg_B')
GROUPS = ['mCA2_pair_A', 'mCA2_pair_long_A', 'mCA2_pair_B', 'mCA2_pair_long_B', 'mCA2_four', 'mCA2_four_metric',
          'mCA2_four_long', 'CF_eight_metric', 'CF_eight_long', 'full_colour_eight',
          'NEG_wrong_colour_Vg_CF_box_mCA2_long', 'NEG_missing_Vg_A_long']
GAMMA_E = 0.57721566490153286
# host paths and provider/account telemetry; stored reversed so that this file does not contain them
FORBIDDEN = [t[::-1] for t in ['/derahs/', '/emoh/', '/3t.', 'eertkrow', 'atouq', 'tnuocca-edualc', 'noitazilitu', 'htuao', 'ciporhtna']]
LADDER = {'BOX': ('g3', 'g4', 'g5'), 'Vg': ('t2', 't3', 't4'), 'VH': ('t2', 't3', 't4')}
POLE_RATIO_LIMIT = 1e-9         # |eps^-3| / |eps^-2|, analytic value 0
MAX_NONCONTRACTING = 'stored'   # the count stored in results.json is re-derived and must match


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def load_unique(path):
    def hook(pairs):
        keys = [k for k, _ in pairs]
        if len(keys) != len(set(keys)):
            raise Fail('duplicate key in %s' % os.path.basename(path))
        return dict(pairs)
    return json.load(open(path), object_pairs_hook=hook)


# ------------------------------------------------------------------------------------------ manifest
def manifest_check(man, files_sha):
    need(set(man['files']) == set(PINNED), 'manifest file set differs: %s' % sorted(set(man['files']) ^ set(PINNED)))
    for f, h in man['files'].items():
        need(files_sha[f] == h, 'manifest hash mismatch for %s' % f)
    need(set(man['inputs']) >= {'reduction/fixtures/point-table-campaign.json', 'benchmarks/qqbar-topline-nl.json'},
         'manifest inputs incomplete')
    for f, h in man['inputs'].items():
        need(sha(os.path.join(REPO, f)) == h, 'input hash mismatch for %s' % f)


def hygiene(texts):
    for name, t in texts.items():
        low = t.lower()
        for w in FORBIDDEN:
            need(w not in low, 'forbidden token %r in %s' % (w, name))


# ------------------------------------------------------------------------------------------ independent re-derivation
def series_exp(ell, n):
    """coefficients of exp(ell eps) up to eps^(n-1) by the recursion a_k = a_{k-1} ell / k"""
    a = [1.0]
    for k in range(1, n):
        a.append(a[-1] * ell / k)
    return a


def kin_delta(ev, g):
    """re-derive central and delta of the colour-stripped raw pieces from the raw tables"""
    r = ev['graphs'][g]
    M, L = r['metric'], r['long']
    kind = g.split('_')[0]
    part = {'BOX_A': 'Vg_A', 'BOX_B': 'Vg_B'}.get(g, g)
    L1 = ev['graphs'][part]['long']
    cen = {'BOX': 'g5', 'Vg': 't4', 'VH': 't4', 'SE': 'closed'}[kind]
    con = {'BOX': ('g4_deform', 'g4'), 'Vg': ('t4_deform', 't4'), 'VH': ('t4_deform', 't4'),
           'SE': ('quintic_n3_deform', 'quintic_n3')}[kind]
    ext = {'BOX': ('g4_K32', 'g4'), 'Vg': ('t3_K32', 't3'), 'VH': ('t3_K32', 't3'), 'SE': ('closed_K32', 'closed')}[kind]
    mc, md, lc, ld, nflag = {}, {}, {}, {}, 0
    for o in M[cen]:
        dm, dl = [], []
        for i in (0, 1):
            if kind in LADDER:
                a, b, c = (M[x][o][i] for x in LADDER[kind])
                d1, d2 = abs(a - b), abs(b - c)
                if d2 == 0:
                    q = 0.0
                elif d1 > 0 and d2 / d1 < 0.8:
                    rr = d2 / d1
                    q = d2 * max(1.0, rr / (1 - rr))
                else:
                    q = 4 * max(d1, d2); nflag += 1
            else:
                q = abs(M['quintic_n4'][o][i] - M['closed'][o][i])
            v = max(q, abs(M[con[0]][o][i] - M[con[1]][o][i])) + abs(M[ext[0]][o][i] - M[ext[1]][o][i])
            w = abs(L['route2_K32'][o][i] - L['route2'][o][i]) + abs(L1['route1'][o][i] - L1['route2'][o][i])
            if o in ('-4', '-3'):
                v = max(v, abs(M[cen][o][i])); w = max(w, abs(L['route2'][o][i]))
            dm.append(v); dl.append(w)
        mc[o], md[o], lc[o], ld[o] = M[cen][o], dm, L['route2'][o], dl
    return mc, md, lc, ld, nflag


def derive(raw):
    """returns {event: {measure: {graph: {'metric': t, 'long': t}}}} with t = {order: [re, im, dre, dim]} and the
    number of non-contracting ladder components"""
    out, nflag = {}, 0
    for e in EVENTS:
        ev = raw[e]
        out[e] = {}
        kin = {}
        for g in NAT:
            mc, md, lc, ld, nf = kin_delta(ev, g)
            kin[g] = (mc, md, lc, ld); nflag += nf
        for mname in MEASURES:
            mu2 = 1.0 if mname.endswith('mu2=1') else ev['mt'] ** 2
            ell = 2.0 * math.log(mu2) + (2.0 * GAMMA_E if mname.startswith('exp') else 0.0)
            a = series_exp(ell, 8)
            res = {}
            for g, (mc, md, lc, ld) in kin.items():
                pair = {}
                for lab, c, d in (('metric', mc, md), ('long', lc, ld)):
                    t = {}
                    for o in ORDERS:
                        n = int(o)
                        acc = [0.0] * 4
                        for src in range(-4, n + 1):
                            k = n - src
                            for i in (0, 1):
                                acc[i] += a[k] * c[str(src)][i]
                                acc[2 + i] += abs(a[k]) * d[str(src)][i]
                        t[o] = acc
                    pair[lab] = t
                res[g] = pair
            out[e][mname] = res
    return out, nflag


def lin(*terms):
    """terms: (factor, table); central adds with factor, delta with |factor|"""
    out = {}
    for o in ORDERS:
        v = [0.0] * 4
        for f, t in terms:
            for i in (0, 1):
                v[i] += f * t[o][i]
                v[2 + i] += abs(f) * t[o][2 + i]
        out[o] = v
    return out


def expected_tables(d):
    """per graph components and groups from the derived kinematic tables"""
    CF, MCA, FS, FD = 4.0 / 3.0, -1.5, -1.0 / 6.0, 4.0 / 3.0
    comp, grp = {}, {}
    for g, t in d.items():
        full = FS if g in SPAN else FD
        m, l = t['metric'], t['long']
        c = dict(CF_metric=lin((CF, m)), CF_long=lin((CF, l)), CF_total=lin((CF, m), (CF, l)),
                 full_colour_metric=lin((full, m)), full_colour_long=lin((full, l)), full_colour_total=lin((full, m), (full, l)))
        if g in SPAN:
            c.update(mCA2_metric=lin((MCA, m)), mCA2_long=lin((MCA, l)), mCA2_total=lin((MCA, m), (MCA, l)))
        comp[NAT[g] + ' ' + g] = c
    for X in 'AB':
        grp['mCA2_pair_' + X] = lin(*[(MCA, d[g][p]) for g in ('Vg_' + X, 'BOX_' + X) for p in ('metric', 'long')])
        grp['mCA2_pair_long_' + X] = lin(*[(MCA, d[g]['long']) for g in ('Vg_' + X, 'BOX_' + X)])
    grp['mCA2_four'] = lin(*[(MCA, d[g][p]) for g in SPAN for p in ('metric', 'long')])
    grp['mCA2_four_metric'] = lin(*[(MCA, d[g]['metric']) for g in SPAN])
    grp['mCA2_four_long'] = lin(*[(MCA, d[g]['long']) for g in SPAN])
    grp['CF_eight_metric'] = lin(*[(CF, d[g]['metric']) for g in NAT])
    grp['CF_eight_long'] = lin(*[(CF, d[g]['long']) for g in NAT])
    grp['full_colour_eight'] = lin(*[(FS if g in SPAN else FD, d[g][p]) for g in NAT for p in ('metric', 'long')])
    grp['NEG_wrong_colour_Vg_CF_box_mCA2_long'] = lin((CF, d['Vg_A']['long']), (CF, d['Vg_B']['long']),
                                                      (MCA, d['BOX_A']['long']), (MCA, d['BOX_B']['long']))
    grp['NEG_missing_Vg_A_long'] = lin((MCA, d['BOX_A']['long']))
    return comp, grp


def close(a, b, scale, tol=1e-12):
    return abs(a - b) <= tol * scale + 1e-300


# ------------------------------------------------------------------------------------------ the checks
def check_all(raw, res, census_stored, census_fresh, files_sha=None, man=None, texts=None):
    log = {}
    # -- structure / completeness
    R = res['results']
    need(sorted(R) == sorted(EVENTS), 'events %s' % sorted(R))
    for e in EVENTS:
        need(sorted(R[e]) == sorted(MEASURES), 'measures of %s' % e)
        for mname in MEASURES:
            keys = set(R[e][mname])
            need(keys == {NAT[g] + ' ' + g for g in NAT} | {'groups'}, 'graph set %s %s: %s' % (e, mname, sorted(keys)))
            need(sorted(R[e][mname]['groups']) == sorted(GROUPS), 'group set %s %s' % (e, mname))
            for name, comps in R[e][mname].items():
                tabs = comps.values() if name != 'groups' else comps.values()
                for t in tabs:
                    need(sorted(t) == sorted(ORDERS, key=int) or set(t) == set(ORDERS), 'orders in %s' % name)
                    for o in ORDERS:
                        v = t[o]
                        need(len(v) == 4 and all(isinstance(x, float) and math.isfinite(x) for x in v) and v[2] >= 0 and v[3] >= 0,
                             'malformed entry %s %s %s %s' % (e, mname, name, o))
    log['complete'] = '3 events x 4 charts x 8 graphs x components + 12 groups x eps^-3..eps^1'
    # -- census
    need(census_fresh == census_stored, 'census.json differs from a fresh census')
    need(census_stored['five_flavour_copy_count'] == 40, 'five-flavour copies')
    need(census_stored['published_CF_eight_overlap']['count'] == 8 and not census_stored['published_CF_eight_overlap']['new_directed_ids'],
         'directed-ID overlap with the published C_F eight')
    for n, g in census_stored['graphs'].items():
        need(NAT[g['chain']] == n, 'chain of %s' % n)
        need((g['colour_class'] == 'span') == (g['chain'] in SPAN), 'colour class of %s' % n)
    log['census'] = '8 directed IDs, 40 five-flavour copies, overlap 8/8 with the published C_F eight, 0 new IDs'
    # -- independent re-derivation of every released number
    d, nflag = derive(raw)
    worst = 0.0
    for e in EVENTS:
        for mname in MEASURES:
            comp, grp = expected_tables(d[e][mname])
            got = R[e][mname]
            for name, cs in comp.items():
                need(set(got[name]) == set(cs), 'component set of %s' % name)
                for cname, t in cs.items():
                    for o in ORDERS:
                        big = max(abs(complex(x[o][0], x[o][1])) for x in cs.values())
                        sc = abs(complex(t[o][0], t[o][1])) + big + abs(complex(t['-2'][0], t['-2'][1])) * 1e-3 + 1e-30
                        for i in range(4):
                            err = abs(got[name][cname][o][i] - t[o][i])
                            ref = sc if i < 2 else max(t[o][i], 1e-30)
                            worst = max(worst, err / ref)
                            need(close(got[name][cname][o][i], t[o][i], ref, 1e-11),
                                 're-derivation %s %s %s %s %s[%d]: %r vs %r' % (e, mname, name, cname, o, i, got[name][cname][o][i], t[o][i]))
            for gname, t in grp.items():
                for o in ORDERS:
                    big = max(abs(complex(*x[o][:2])) for gg in d[e][mname].values() for x in gg.values())
                    sc = abs(complex(*t[o][:2])) + big + abs(complex(*t['-2'][:2])) * 1e-3 + 1e-30
                    for i in range(4):
                        ref = sc if i < 2 else max(t[o][i], 1e-30)
                        need(close(got['groups'][gname][o][i], t[o][i], ref, 1e-11) or (t[o][i] == 0 and abs(got['groups'][gname][o][i]) < 1e-300),
                             're-derivation group %s %s %s %s[%d]' % (e, mname, gname, o, i))
    need(nflag == len(res['non_contracting_ladder_components']), 'non-contracting ladder count %d vs stored %d' % (nflag, len(res['non_contracting_ladder_components'])))
    log['re_derivation_worst_rel'] = worst
    # -- colour: exact -9/8, full projections
    for e in EVENTS:
        for mname in MEASURES:
            for g in NAT:
                c = R[e][mname][NAT[g] + ' ' + g]
                for o in ORDERS:
                    for i in (0, 1):
                        sc = abs(complex(*c['CF_metric'][o][:2])) + abs(complex(*c['CF_long'][o][:2])) + 1e-300
                        if g in SPAN:
                            for p in ('metric', 'long', 'total'):
                                need(close(c['mCA2_' + p][o][i], -9.0 / 8.0 * c['CF_' + p][o][i], sc, 1e-14), 'colour -9/8 %s %s' % (g, p))
                                need(close(c['full_colour_' + p][o][i], -1.0 / 8.0 * c['CF_' + p][o][i], sc, 1e-14), 'full colour %s %s' % (g, p))
                        else:
                            need(close(c['full_colour_total'][o][i], c['CF_total'][o][i], sc, 1e-14), 'side colour %s' % g)
                        need(close(c['CF_total'][o][i], c['CF_metric'][o][i] + c['CF_long'][o][i], sc, 1e-13), 'total = metric + long %s' % g)
    log['colour'] = '(-C_A/2)/C_F = -9/8 and full = C_F - C_A/2 = -1/8 C_F on the spanning four; full = C_F on the side four'
    # -- measure: exp x exp(-2 gamma_E eps) = raw, mu = m_t -> mu^2 = 1 by (m_t^2)^(-2 eps), both from released numbers
    worst_m = 0.0
    for e in EVENTS:
        mt2 = raw[e]['mt'] ** 2
        for src, dst, ell in (('exp_mu2=1', 'raw_mu2=1', -2 * GAMMA_E), ('raw_mu=mt', 'raw_mu2=1', -2 * math.log(mt2)),
                              ('exp_mu=mt', 'raw_mu2=1', -2 * GAMMA_E - 2 * math.log(mt2))):
            a = series_exp(ell, 6)
            for name in R[e][src]:
                if name == 'groups':
                    continue
                for cname, t in R[e][src][name].items():
                    tgt = R[e][dst][name][cname]
                    for o in ('-2', '-1', '0'):
                        n = int(o)
                        for i in (0, 1):
                            v = sum(a[n - k] * t[str(k)][i] for k in range(-3, n + 1))
                            big = max(abs(complex(*x[k][:2])) for x in R[e][dst][name].values() for k in ('-2', o))
                            sc = big * 10 ** max(n + 2, 0) + abs(complex(*tgt[o][:2])) + 1e-300
                            worst_m = max(worst_m, abs(v - tgt[o][i]) / sc)
                            need(abs(v - tgt[o][i]) <= 1e-9 * sc, 'measure/scale inversion %s %s %s %s %s' % (e, src, name, cname, o))
    log['measure_inversion_worst_rel'] = worst_m
    # -- longitudinal: pairwise cancellation, nonzero individual pieces, Landau-like pole of Vg, route 1 = route 2
    for e in EVENTS:
        for mname in MEASURES:
            G = R[e][mname]['groups']
            for X in 'AB':
                for o in ORDERS:
                    need(G['mCA2_pair_long_' + X][o][0] == 0.0 and G['mCA2_pair_long_' + X][o][1] == 0.0, 'pair longitudinal %s' % X)
                for o in ('-2', '-1', '0', '1'):
                    for g in ('Vg_' + X, 'BOX_' + X, 'VH_' + X, 'SE_' + X):
                        v = R[e][mname][NAT[g] + ' ' + g]['CF_long'][o]
                        need(abs(complex(v[0], v[1])) > 1e3 * (v[2] + v[3]), 'individual longitudinal %s %s not resolved' % (g, o))
                vg = R[e][mname][NAT['Vg_' + X] + ' Vg_' + X]
                need(abs(complex(*vg['CF_total']['-2'][:2])) <= 1e-9 * abs(complex(*vg['CF_metric']['-2'][:2])),
                     'Vg eps^-2: metric + longitudinal must cancel')
                vh = R[e][mname][NAT['VH_' + X] + ' VH_' + X]
                need(abs(complex(*vh['CF_total']['-2'][:2]) - 0.75 * complex(*vh['CF_metric']['-2'][:2])) <= 1e-9 * abs(complex(*vh['CF_metric']['-2'][:2])),
                     'VH eps^-2: total = 3/4 metric')
    for e in EVENTS:
        for g in ('Vg_A', 'Vg_B', 'VH_A', 'VH_B', 'SE_A', 'SE_B'):
            L = raw[e]['graphs'][g]['long']
            for o in ('-2', '-1', '0', '1'):
                sc = abs(complex(*L['route2'][o]))
                need(abs(complex(*L['route1'][o]) - complex(*L['route2'][o])) <= 1e-7 * sc, 'route1 vs route2 %s %s %s' % (e, g, o))
        for g in ('BOX_A', 'BOX_B', 'Vg_A', 'Vg_B'):
            for k, f in raw[e]['graphs'][g]['long_fixed_eps_unpinched'].items():
                need(f['rel'] < 1e-3, 'fixed-eps unpinched longitudinal %s %s' % (g, k))
    log['longitudinal'] = 'pairs Vg_X+BOX_X cancel exactly (route 2); individual pieces resolved; Vg eps^-2 metric+long = 0; VH eps^-2 total = 3/4 metric; route 1 (unpinched) = route 2 to 1e-7'
    # -- leading poles: eps^-3 analytically zero
    for e in EVENTS:
        for mname in MEASURES:
            for name, cs in R[e][mname].items():
                tabs = cs.items()
                ref2 = 0.0 if name == 'groups' else max(abs(complex(*x['-2'][:2])) for x in cs.values())
                for cname, t in tabs:
                    m2 = max(abs(complex(*t['-2'][:2])), ref2)
                    m3 = abs(complex(*t['-3'][:2]))
                    if m2 > 0:
                        need(m3 <= POLE_RATIO_LIMIT * m2, 'eps^-3 residue %s %s %s %s: %.2e' % (e, mname, name, cname, m3 / m2))
                    need(t['-3'][2] >= abs(t['-3'][0]) and t['-3'][3] >= abs(t['-3'][1]), 'eps^-3 delta must cover zero')
    log['eps_minus3'] = 'measured |eps^-3|/|eps^-2| <= %g everywhere' % POLE_RATIO_LIMIT
    # -- convergence evidence in raw: SE closed vs quintic ladder; BOX and triangle ladders; central = finest
    for e in EVENTS:
        for g in ('SE_A', 'SE_B'):
            M = raw[e]['graphs'][g]['metric']
            for o in ('-2', '-1', '0', '1'):
                sc = abs(complex(*M['closed'][o])) + abs(complex(*M['closed']['-2'])) * 1e-2
                need(abs(complex(*M['quintic_n4'][o]) - complex(*M['closed'][o])) <= 1e-9 * sc, 'SE quintic n=800 vs closed %s %s %s' % (e, g, o))
                need(abs(complex(*M['quintic_n3'][o]) - complex(*M['closed'][o])) <= 1e-9 * sc, 'SE quintic n=400 vs closed %s %s %s' % (e, g, o))
    # -- box grids: the central (finest) grid must sit on a ladder that has refined by a large factor overall
    worst_lad = 0.0
    for e in EVENTS:
        for g in ('BOX_A', 'BOX_B'):
            M = raw[e]['graphs'][g]['metric']
            for o in ('-1', '0', '1'):
                sc = abs(complex(*M['g5'][o]))
                for i in (0, 1):
                    first, last = abs(M['g1'][o][i] - M['g2'][o][i]), abs(M['g4'][o][i] - M['g5'][o][i])
                    if first > 1e-13 * sc:
                        worst_lad = max(worst_lad, last / first)
                        need(last <= 0.25 * first + 1e-13 * sc, 'box ladder not refined %s %s %s[%d]: |g4-g5| = %.2e vs |g1-g2| = %.2e'
                             % (e, g, o, i, last, first))
    log['box_ladder_last_over_first_step_max'] = worst_lad
    # -- causal contours: Im F <= 0 at every integration point of every deformed integral
    nd = 0
    for e in EVENTS:
        for g, r in raw[e]['graphs'].items():
            for k, v in r.items():
                if k.startswith('deformation'):
                    for dg in (v.values() if 'max_ImF_over_absF' not in v else [v]):
                        need(dg['max_ImF_over_absF'] <= 0.0, 'deformation sign %s %s %s' % (e, g, k)); nd += 1
    log['causal_contours'] = '%d deformed integrals with Im F <= 0 everywhere' % nd
    # -- overlap with the published C_F fragments (two independent public routes R and P)
    ov = res['public_overlap_raw_mu2_1']
    pub = json.load(open(os.path.join(REPO, 'benchmarks/qqbar-topline-nl.json')))['events']
    worst_ov = 0.0
    for e, key in (('archived500', 'archive_index_0'), ('archived750', 'archive_index_3')):
        for g in NAT:
            p = pub[key]['per_graph'][g]
            for o in ('-2', '-1', '0'):
                mine = R[e]['raw_mu2=1'][NAT[g] + ' ' + g]['CF_metric'][o]
                Rr = p['bare_two_loop_CF_part'][o]
                PmR = p['route_P_minus_R_two_loop'][o]
                rv = p.get('R_variant_max_abs_two_loop', {}).get(o, 0.0)
                for i in (0, 1):
                    dp = max(abs(PmR[i]), rv)
                    ratio = abs(mine[i] - Rr[i]) / (mine[2 + i] + dp + 1e-300)
                    worst_ov = max(worst_ov, ratio)
                    need(ratio <= 1.0, 'public C_F overlap %s %s %s[%d]: |diff| = %.2e > delta %.2e + public %.2e'
                         % (e, g, o, i, abs(mine[i] - Rr[i]), mine[2 + i], dp))
                st = ov[e][NAT[g] + ' ' + g][o]
                need(abs(st['ratio'] - max(abs(mine[0] - Rr[0]) / (mine[2] + max(abs(PmR[0]), rv)),
                                           abs(mine[1] - Rr[1]) / (mine[3] + max(abs(PmR[1]), rv)))) <= 1e-9 * max(st['ratio'], 1e-300) + 1e-300,
                     'stored overlap ratio %s %s %s' % (e, g, o))
                if g in SPAN:
                    rem = p['minus_CA_over_2_remainder_bare_two_loop'][o]
                    need(abs(complex(*rem) + 9.0 / 8.0 * complex(*Rr)) <= 1e-14 * abs(complex(*Rr)), 'published remainder is -9/8 C_F')
    log['public_overlap_worst_ratio'] = worst_ov
    # -- caps recomputed
    caps = {}
    for e in EVENTS:
        for mname in MEASURES:
            for name, cs in R[e][mname].items():
                if name == 'groups':
                    for gname, t in cs.items():
                        for o in ORDERS:
                            for i, part in ((2, 're'), (3, 'im')):
                                k = ('group ' + gname, o, part)
                                caps[k] = max(caps.get(k, 0.0), t[o][i])
    for (cat, o, part), v in caps.items():
        need(res['caps'][cat][o][part]['delta'] == v, 'cap %s %s %s: stored %r vs %r' % (cat, o, part, res['caps'][cat][o][part]['delta'], v))
    log['caps'] = 'group caps re-derived over 3 events x 4 charts'
    if man is not None:
        manifest_check(man, files_sha)
        log['manifest'] = 'all %d package files and %d inputs match' % (len(man['files']), len(man['inputs']))
    if texts is not None:
        hygiene(texts)
        log['hygiene'] = 'no host path, provider or account telemetry'
    return log


def load_package(base=HERE):
    files_sha = {f: sha(os.path.join(base, f)) for f in PINNED if os.path.exists(os.path.join(base, f))}
    man = load_unique(os.path.join(base, 'manifest.json'))
    raw = load_unique(os.path.join(base, 'raw.json'))
    res = load_unique(os.path.join(base, 'results.json'))
    cen = load_unique(os.path.join(base, 'census.json'))
    texts = {f: open(os.path.join(base, f), encoding='utf-8').read() for f in PINNED + ['manifest.json']}
    return raw, res, cen, files_sha, man, texts


def fresh_census():
    sys.path.insert(0, HERE)
    import census
    return json.loads(json.dumps(census.build()))


# ------------------------------------------------------------------------------------------ self-test
def mutations(raw, res):
    """each yields (name, raw', res', census_override, manifest_override)"""
    import assemble
    def rebuild(r):
        out = copy.deepcopy(res)
        results, kt, flags, pc = assemble.build(r)
        out['results'] = results
        out['non_contracting_ladder_components'] = flags
        out['caps'] = assemble.caps(results)
        out['public_overlap_raw_mu2_1'] = assemble.public_overlap(results)
        return out
    M = []
    r = copy.deepcopy(raw)
    for e in EVENTS:
        for g in ('SE_A', 'SE_B'):
            r[e]['graphs'][g]['metric']['closed'] = r[e]['graphs'][g]['metric']['square_n3_historical']
    M.append(('SE1D: historical z=a^2, n=400 self energy as central', r, rebuild(r)))
    r = copy.deepcopy(raw)
    for e in EVENTS:
        for g in ('BOX_A', 'BOX_B'):
            r[e]['graphs'][g]['metric']['g5'] = r[e]['graphs'][g]['metric']['g1']
    M.append(('under-resolved BOX: grid 32x32x160 as central', r, rebuild(r)))
    r = copy.deepcopy(raw)
    for e in EVENTS:
        for g in NAT:
            m = r[e]['graphs'][g]['metric']
            cen = {'BOX': 'g5', 'Vg': 't4', 'VH': 't4', 'SE': 'closed'}[g.split('_')[0]]
            for o in ('-3', '-2', '-1', '0', '1', '2'):
                # aliasing of a coarse circle (K=16, rho=0.1, nearest singularity at eps=1/4):
                # every c_n picks up ~ (rho/0.25)^16 = 0.4^16 of the leading coefficient
                m[cen][o] = [x + 0.4 ** 16 * y for x, y in zip(m[cen][o], m[cen]['-2'])]
    M.append(('aliasing: K=16, rho=0.1 style leakage into every order', r, rebuild(r)))
    r = copy.deepcopy(raw)
    for e in EVENTS:
        r[e]['graphs']['SE_B']['metric']['closed'] = r[e]['graphs']['SE_B']['metric']['closed_anticausal']
    M.append(('wrong phase: anti-causal +i0 sheet for D156', r, rebuild(r)))
    r = copy.deepcopy(raw)
    for e in EVENTS:
        for g in ('Vg_A', 'Vg_B', 'VH_A', 'VH_B'):
            m = r[e]['graphs'][g]['metric']
            bias = {o: [a - b for a, b in zip(m['t3_fd_jacobian_historical'][o], m['t3'][o])] for o in m['t3']}
            for lab in ('t1', 't2', 't3', 't4', 't3_K32', 't4_deform'):
                m[lab] = {o: [a + b for a, b in zip(m[lab][o], bias[o])] for o in m[lab]}
    M.append(('contour Jacobian by h=1e-6 finite differences (historical, ~1e-11 bias)', r, rebuild(r)))
    s = copy.deepcopy(res)
    for e in EVENTS:
        for mname in MEASURES:
            c = s['results'][e][mname]['D151 Vg_A']
            c['mCA2_metric'] = {o: [v[0] * 9.0 / 8.0 * -1, v[1] * 9.0 / 8.0 * -1, v[2], v[3]] for o, v in c['mCA2_metric'].items()}
    M.append(('wrong colour: -C_A/2 projection with +9/8', raw, s))
    s = copy.deepcopy(res)
    for e in EVENTS:
        s['results'][e]['exp_mu=mt'] = copy.deepcopy(s['results'][e]['raw_mu=mt'])
    M.append(('wrong measure: exp chart without exp(2 gamma_E eps)', raw, s))
    r = copy.deepcopy(raw)
    for e in EVENTS:
        for o in r[e]['graphs']['Vg_A']['long']['route2']:
            r[e]['graphs']['Vg_A']['long']['route2'][o] = [0.0, 0.0]
            r[e]['graphs']['Vg_A']['long']['route2_K32'][o] = [0.0, 0.0]
    M.append(('dropped longitudinal piece of D151', r, rebuild(r)))
    s = copy.deepcopy(res)
    del s['results']['authors1tev']['exp_mu=mt']['D156 SE_B']
    M.append(('missing graph D156 in one chart', raw, s))
    s = copy.deepcopy(res)
    for e in EVENTS:
        del s['results'][e]['raw_mu2=1']['groups']['full_colour_eight']
    M.append(('missing group full_colour_eight', raw, s))
    s = copy.deepcopy(res)
    for e in EVENTS:
        for mname in MEASURES:
            t = s['results'][e][mname]['groups']['full_colour_eight']
            for o in ORDERS:
                t[o][2] *= 0.25; t[o][3] *= 0.25
    M.append(('incomplete error propagation on full_colour_eight', raw, s))
    s = copy.deepcopy(res)
    for e in EVENTS:
        t = s['results'][e]['raw_mu2=1']['groups']['mCA2_four']
        t['0'][2] = 0.5 * t['0'][2]
    M.append(('cap understated: mCA2_four eps^0 delta halved', raw, s))
    return M


def self_test():
    raw, res, cen, files_sha, man, texts = load_package()
    fresh = fresh_census()
    out = {}
    for name, r, s in mutations(raw, res):
        try:
            check_all(r, s, cen, fresh)
            out[name] = 'NOT DETECTED'
        except Fail as x:
            out[name] = 'detected: ' + str(x)[:160]
    # census mutation: a missing five-flavour copy
    c2 = copy.deepcopy(cen); c2['five_flavour_copies']['D131'] = c2['five_flavour_copies']['D131'][:4]; c2['five_flavour_copy_count'] = 39
    try:
        check_all(raw, res, c2, fresh); out['missing five-flavour copy'] = 'NOT DETECTED'
    except Fail as x:
        out['missing five-flavour copy'] = 'detected: ' + str(x)[:160]
    # manifest mutations
    m2 = copy.deepcopy(man); m2['files']['raw.json'] = '0' * 64
    try:
        manifest_check(m2, files_sha); out['modified manifest hash'] = 'NOT DETECTED'
    except Fail as x:
        out['modified manifest hash'] = 'detected: ' + str(x)[:160]
    txt = open(os.path.join(HERE, 'manifest.json')).read().replace('"README.md":', '"verify.py": "%s",\n  "README.md":' % man['files']['verify.py'], 1)
    tmp = os.path.join(os.environ.get('TMPDIR', '/tmp'), 'qqbar-eight-manifest-dup-%d.json' % os.getpid())
    open(tmp, 'w').write(txt)
    try:
        load_unique(tmp); out['duplicate manifest entry'] = 'NOT DETECTED'
    except Fail as x:
        out['duplicate manifest entry'] = 'detected: ' + str(x)[:160]
    finally:
        os.remove(tmp)
    m3 = copy.deepcopy(man); del m3['files']['results.json']
    try:
        manifest_check(m3, files_sha); out['manifest missing a file'] = 'NOT DETECTED'
    except Fail as x:
        out['manifest missing a file'] = 'detected: ' + str(x)[:160]
    t2 = dict(texts); t2['README.md'] = t2['README.md'] + '\nrun from ' + FORBIDDEN[0] + 'somewhere\n'
    try:
        hygiene(t2); out['host path in README'] = 'NOT DETECTED'
    except Fail as x:
        out['host path in README'] = 'detected: ' + str(x)[:160]
    bad = [k for k, v in out.items() if v == 'NOT DETECTED']
    return out, bad


# ------------------------------------------------------------------------------------------ replay
REPLAY_JOBS = [('archived750', 'base'), ('archived750', 'box:BOX_B:g1'), ('authors1tev', 'box:BOX_A:g1'), ('authors1tev', 'checks')]


def replay(outdir):
    outdir = os.path.abspath(outdir)
    need(not outdir.startswith(HERE + os.sep) and outdir != HERE, 'replay OUT must be outside the package')
    raw = load_unique(os.path.join(HERE, 'raw.json'))
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    worst = 0.0
    for e, job in REPLAY_JOBS:
        subprocess.run([sys.executable, '-B', os.path.join(HERE, 'compute.py'), e, job, outdir], check=True, env=env)
        d = json.load(open(os.path.join(outdir, '%s--%s.json' % (e, job.replace(':', '-')))))
        if job == 'base':
            for g, r in d['graphs'].items():
                st = raw[e]['graphs'][g]
                pairs = [(r['long_route2_K24'], st['long']['route2'])]
                if g.startswith('SE'):
                    pairs.append((r['metric_closed_K24'], st['metric']['closed']))
                elif not g.startswith('BOX'):
                    pairs.append((r['metric_t4'], st['metric']['t4']))
                for a, b in pairs:
                    sc = abs(complex(*b['-2'])) + 1e-300
                    for o in b:
                        worst = max(worst, abs(complex(*a[o]) - complex(*b[o])) / sc)
        elif job.startswith('box'):
            g = job.split(':')[1]
            b = raw[e]['graphs'][g]['metric']['g1']
            sc = abs(complex(*b['-2'])) + 1e-300
            for o in b:
                worst = max(worst, abs(complex(*d['metric'][o]) - complex(*b[o])) / sc)
        else:
            need(abs(d['born_colour_summed'] - raw[e]['born_colour_summed']) <= 1e-14 * raw[e]['born_colour_summed'], 'Born replay')
            need(d['WT_integrand_identity_worst_rel'] < 1e-10, 'WT identity replay')
    need(worst < 1e-10, 'replay differs: %.2e' % worst)
    return dict(jobs=REPLAY_JOBS, worst_relative_to_eps_m2=worst)


def write_manifest():
    import common
    man = dict(schema='qqbar-topline-eight-bubble-manifest/1',
               files={f: sha(os.path.join(HERE, f)) for f in sorted(PINNED)},
               inputs={p: h for p, h in sorted(common.PINS.items())})
    open(os.path.join(HERE, 'manifest.json'), 'w').write(json.dumps(man, indent=1) + '\n')


def main(argv):
    if '--write-manifest' in argv:
        write_manifest(); print('manifest written'); return 0
    if '--replay' in argv:
        print(json.dumps(replay(argv[argv.index('--replay') + 1]), indent=1)); return 0
    if '--self-test' in argv:
        out, bad = self_test()
        print(json.dumps(out, indent=1))
        print('SELF-TEST', 'FAILED: ' + ', '.join(bad) if bad else 'PASSED (%d mutations detected)' % len(out))
        return 1 if bad else 0
    raw, res, cen, files_sha, man, texts = load_package()
    try:
        log = check_all(raw, res, cen, fresh_census(), files_sha, man, texts)
    except Fail as x:
        print('FAIL:', x); return 1
    print(json.dumps(log, indent=1))
    print('VERIFIED')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
