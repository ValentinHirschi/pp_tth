"""Reviewer comparison (run only after reviewer predictions are hashed in out/PREDICTIONS_SHA256.json).
Usage: python -B rcompare.py REVIEWDIR PRODUCERDIR   (from pp_tth root)"""
import hashlib, json, math, os, sys
import numpy as np
RV, PD = sys.argv[1], sys.argv[2]
O = os.path.join(RV, 'out')
pin = json.load(open(os.path.join(O, 'PREDICTIONS_SHA256.json')))
for f, h in pin['sha256'].items():
    assert hashlib.sha256(open(os.path.join(O, f), 'rb').read()).hexdigest() == h, f
cz = lambda a: np.array([complex(*x) for x in a])
L2 = lambda a: [[complex(x).real, complex(x).imag] for x in a]
inp = json.load(open('benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json'))
man = pin['roles']
rep = {'predictions_manifest_sha256': hashlib.sha256(open(os.path.join(O, 'PREDICTIONS_SHA256.json'), 'rb').read()).hexdigest(), 'events': {}}
LO = 16 * math.pi ** 2


def ld(f):
    return json.load(open(os.path.join(O, f)))


def rel(a, b):
    return float(abs(a - b) / abs(b))


for ev in ('archived_500gev', 'authors_1tev'):
    r = man[ev]
    best = ld(r['best'])
    alts = [ld(f) for f in r['alts']]
    nat = inp['native'][ev]
    b2 = 2 * nat['born_spin_colour_sum']
    natC = [complex(*x) / b2 for x in nat['projections']['box:central']['2<B|.>_hv']][2:]
    natD = [complex(*x) / b2 for x in nat['projections']['box:total']['2<B|.>_hv']][2:]
    errC = [x / b2 for x in nat['projections']['box:central']['abs_error']][2:]
    errD = [x / b2 for x in nat['projections']['box:total']['abs_error']][2:]
    pr = json.load(open(os.path.join(PD, f'out/prod_{ev}.json')))
    pC = cz(pr['configs']['8x32_lam1.0']['box_central']); pD = cz(pr['configs']['8x32_lam1.0']['box_D'])
    C = cz(best['total']['central']); D = cz(best['total']['D_analytic'])
    radC = [max(abs(cz(a['total']['central'])[k] - C[k]) for a in alts) for k in range(4)]
    radD = [max(abs(cz(a['total']['D_analytic'])[k] - D[k]) for a in alts) for k in range(4)]
    fdf = ld(r['fd']) if r.get('fd') else None
    if fdf:
        rich = cz(fdf['richardson'])
        an_same = cz(fdf['analytic'])  # analytic D at the same quadrature rule as the stencil
        fd_diff = [abs(rich[k] - an_same[k]) for k in range(3)]
    out = {'born_norm_mine_over_native': best['target_norm'] / nat['born_spin_colour_sum'],
           'config_best': best['config'], 'configs_alt': [a['config'] for a in alts],
           'max_sheet_signed_ImF': max([best['max_sheet_signed_ImF']] + [a['max_sheet_signed_ImF'] for a in alts]),
           'orders': {}}
    for k in range(3):
        out['orders'][f'eps{k}'] = {
            'reviewer_central': L2([C[k]]), 'reviewer_D_analytic': L2([D[k]]),
            'reviewer_radius_central_abs': radC[k], 'reviewer_radius_D_abs': radD[k],
            'reviewer_D_FD_richardson': L2([rich[k]]) if fdf else None,
            'reviewer_D_analytic_minus_FD_same_rule_abs': fd_diff[k] if fdf else None,
            'central_rel_vs_producer': rel(C[k], pC[k]), 'D_rel_vs_producer': rel(D[k], pD[k]),
            'central_rel_vs_native': rel(C[k], natC[k]), 'D_rel_vs_native': rel(D[k], natD[k]),
            'native_err_rel_central': errC[k] / abs(natC[k]), 'native_err_rel_D': errD[k] / abs(natD[k]),
            'reviewer_radius_rel_central': radC[k] / abs(C[k]), 'reviewer_radius_rel_D': radD[k] / abs(D[k]),
            'FD_richardson_rel_vs_native': rel(rich[k], natD[k]) if fdf else None,
        }
    # pieces (reviewer-only decomposition)
    pieces = {}
    for key in ('central_4dim', 'central_rational_eps_dim', 'dM_numerator', 'dM_denominator'):
        v = cz(best['total'][key]) * (best['M_over_m'] * 0 + 1)
        if key.startswith('dM'):
            v = v * nat['top_mass']
        pieces[key] = L2(v[:3])
    out['pieces'] = pieces
    out['pieces_note'] = 'central = central_4dim + central_rational_eps_dim (rational from the (D-4) part of the l^mu l^nu contraction); D = dM_numerator + dM_denominator (times m)'
    # per graph vs producer (producer 8x24 lam1.5 graphs)
    pg = pr['graphs_8x24_lam1.5']
    out['per_graph'] = {}
    for g, v in best['graphs'].items():
        c = cz(v['central']); d = cz(v['dM']) * nat['top_mass']
        pc = cz(pg[g]['central']); pdd = cz(pg[g]['D'])
        out['per_graph'][g] = {'central_eps0..2': L2(c[:3]), 'D_eps0..2': L2(d[:3]),
                               'max_abs_diff_central_vs_producer_over_|class_eps0|': float(max(abs(c[k] - pc[k]) for k in range(3)) / abs(C[0])),
                               'max_abs_diff_D_vs_producer_over_|classD_eps0|': float(max(abs(d[k] - pdd[k]) for k in range(3)) / abs(D[0]))}
    # Furry: with one common colour structure for all graphs, C-conjugate pairs must cancel (odd number of vector vertices)
    if r.get('furry'):
        fu = ld(r['furry']); fur = {}
        for g in ('cabH', 'caHb', 'cHab'):
            rv = g[0] + g[1:][::-1]
            for key in ('central', 'dM'):
                a_, b_ = cz(fu['graphs'][g][key]), cz(fu['graphs'][rv][key])
                fur[f'{g}+{rv}:{key}'] = float(max(abs(a_[k] + b_[k]) for k in range(3)) / max(abs(a_[k]) for k in range(3)))
                fur[f'{g}-{rv}:{key}:negative_control'] = float(max(abs(a_[k] - b_[k]) for k in range(3)) / max(abs(a_[k]) for k in range(3)))
        out['furry_uniform_colour_pair_sums'] = fur
        out['furry_config'] = fu['config']
    # per gluon helicity vs producer per-helicity (summed over top/antitop helicities)
    if r.get('hel'):
        h = ld(r['hel'])
        ph = pr['per_helicity_8x24_lam1.5']
        labs = ph['labels_g1_g2_t_tbar']
        prodh = {}
        for i, lab in enumerate(labs):
            key = (lab[0], lab[1])
            prodh[key] = prodh.get(key, 0) + cz(ph['central'][i])
        mine = {}
        for ic, key in enumerate([(-1, -1), (-1, 1), (1, -1), (1, 1)]):
            mine[key] = sum(cz(v['per_pol_central'][ic]) for v in h['graphs'].values())
        out['per_gluon_helicity_central'] = {f'{k[0]:+d}{k[1]:+d}': {'reviewer': L2(mine[k][:3]), 'producer': L2(prodh[k][:3]),
                                                                    'max_abs_diff_over_|class_eps0|': float(max(abs(mine[k][j] - prodh[k][j]) for j in range(3)) / abs(C[0]))}
                                             for k in mine}
        hs = sum(mine.values())
        out['helicity_basis_sum_vs_linear_basis_rel'] = float(max(abs(hs[k] - cz(h['total']['central'])[k]) for k in range(3)) / abs(C[0]))
    # mutations / negative controls (same config as their 'base')
    mut = {}
    for lab, f in r.get('mutations', {}).items():
        m = ld(f); base = ld(r['mut_base'])
        mc, md = cz(m['total']['central']), cz(m['total']['D_analytic'])
        bc, bd = cz(base['total']['central']), cz(base['total']['D_analytic'])
        mut[lab] = {'central_shift_rel_eps0..2': [float(abs(mc[k] - bc[k]) / abs(bc[k])) for k in range(3)],
                    'D_shift_rel_eps0..2': [float(abs(md[k] - bd[k]) / abs(bd[k])) for k in range(3)],
                    'detected_vs_native_at_eps0..2': [bool(abs(mc[k] - natC[k]) > 10 * errC[k] + 1e-6 * abs(natC[k])) or bool(abs(md[k] - natD[k]) > 10 * errD[k] + 1e-6 * abs(natD[k])) for k in range(3)]}
    out['mutations'] = mut
    # scale: direct mu2 = 1 vs transport
    if r.get('mu1'):
        m1 = cz(ld(r['mu1'])['total']['central'])
        C1 = cz(ld(r['mut_base'])['total']['central'])
        ell = math.log(1.0 / best['mu2'])
        tr = [sum(C1[j] * ell ** (k - j) / math.factorial(k - j) for j in range(k + 1)) for k in range(4)]
        out['scale_mu2_1_direct_vs_transport_rel'] = [float(abs(m1[k] - tr[k]) / abs(m1[0])) for k in range(3)]
    # propagation into the finite UV addition (two-loop normalisation of README table 1), using native box D
    def uv_fin(Dser, mu2):
        Lg = math.log(mu2 / nat['top_mass'] ** 2)
        return LO * (-4 * (Dser[1] + 2 * Lg * Dser[0]) - (16 / 3) * Dser[0]), LO * (-4 * Dser[0])
    uv = {}
    for lab, mu2 in (('mu=m_t', nat['top_mass'] ** 2), ('mu=1GeV', 1.0)):
        dD = [D[k] - natD[k] for k in range(2)]
        f, p = uv_fin(dD, mu2)
        Lg = abs(math.log(mu2 / nat['top_mass'] ** 2))
        rad_abs = LO * (4 * (radD[1] + 2 * Lg * radD[0]) + (16 / 3) * radD[0])
        fbox, _ = uv_fin(natD, mu2)
        uv[lab] = {'finite_shift_reviewer_minus_native': L2([f]), 'pole_shift': L2([p]), 'reviewer_radius_abs': rad_abs,
                   'native_box_contribution_finite': L2([fbox]),
                   'box_sign_flip_would_shift_finite_by': float(abs(2 * fbox))}
    out['uv_addition_propagation'] = uv
    rep['events'][ev] = out

# mixed n_l n_h epsilon^1 cross: V2_box and X_bare[1] box share
GRAM = [[16 / 3, -2 / 3, 4], [-2 / 3, 16 / 3, 4], [4, 4, 24]]
light = {'archived_500gev': 'one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json',
         'authors_1tev': 'one_loop_squared/fixtures/squared_amplitudes_1tev.json'}
pcmp = json.load(open(os.path.join(PD, 'out_compare.json')))
mixed = {}
for ev, lf in light.items():
    r = man[ev]
    best = ld(r['best'])
    d = json.load(open(lf)); ch = d['channels']['gg']; mu2L = d['kinematics']['mu_squared']; pw = ch['light']['epsilon_powers']
    ell = math.log(mu2L / best['mu2'])
    C = cz(best['total']['central'])
    tr = lambda S: [sum(S[j] * ell ** (k - j) / math.factorial(k - j) for j in range(k + 1)) for k in range(len(S))]
    V2 = 2 * best['target_norm'] * tr(C)[2]
    nat = inp['native'][ev]
    natC = [complex(*x) for x in nat['projections']['box:central']['2<B|.>_hv']][2:]
    V2n = tr(natC)[2]
    ent = {'light_mu2': mu2L, 'V2box_reviewer': L2([V2]), 'V2box_native': L2([V2n]), 'V2box_rel': rel(V2, V2n),
           'c_zh_times_dV2_GeV^-2': L2([(V2 - V2n) / (24 * math.pi ** 2)])}
    if r.get('jc'):
        jc = ld(r['jc'])
        BJ = complex(*jc['<B|J_c>']); JJ = jc['<J_c|J_c>']
        ip = lambda a, b: sum(a[i].conjugate() * GRAM[i][j] * b[j] for i in range(3) for j in range(3))
        BL = {p: 0j for p in pw}
        for h in ch['helicities']:
            bv = [complex(*x) for x in h['born']]
            for io, p in enumerate(pw):
                BL[p] += ip(bv, [complex(*x) for x in h['light_bare'][io]])
        W = {p: BL[p] / BJ for p in pw}
        Hj = tr(cz(jc['total']['central']))
        X1 = 2 * sum(W[p].conjugate() * Hj[1 - p] for p in pw if 0 <= 1 - p < len(Hj))
        X1_no_eps3 = 2 * sum(W[p].conjugate() * Hj[1 - p] for p in pw if 0 <= 1 - p < 3)
        pX = complex(*pcmp['mixed_cross'][ev]['box_share_X_bare[1]_GeV^-2'][0])
        ent.update({'X_bare1_box_share_reviewer': L2([X1]), 'X_bare1_box_share_producer': L2([pX]), 'X_bare1_rel': rel(X1, pX),
                    'X_bare1_dependence_on_eps3_term_abs': float(abs(X1 - X1_no_eps3)),
                    '<B|J_c>_reviewer': [BJ.real, BJ.imag], '<J_c|J_c>_reviewer': JJ,
                    'W_reviewer': {str(p): L2([W[p]]) for p in pw}})
    mixed[ev] = ent
rep['mixed_cross'] = mixed
json.dump(rep, open(os.path.join(RV, 'out', 'compare.json'), 'w'), indent=1)
print(json.dumps(rep, indent=1))
