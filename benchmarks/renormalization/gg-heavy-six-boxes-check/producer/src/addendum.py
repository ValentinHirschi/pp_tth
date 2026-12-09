"""Post-freeze addendum (does not alter frozen predictions): numerical radii from quadrature/contour spread and
small-step reintegration, their propagation into the finite gg n_h UV addition, and L ∝ J_c checks at eps^1."""
import json, math, os, sys
C = sys.argv[1]
cz = lambda p: complex(p[0], p[1])
cmp_ = json.load(open(os.path.join(C, 'out_compare.json')))
inp = json.load(open('benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json'))
GRAM = [[16 / 3, -2 / 3, 4], [-2 / 3, 16 / 3, 4], [4, 4, 24]]
add = {}
for ev in ('archived_500gev', 'authors_1tev'):
    pr = json.load(open(os.path.join(C, f'out/prod_{ev}.json')))
    best = pr['configs']['8x32_lam1.0']
    rad = {}
    for part in ('box_central', 'box_D'):
        b = [cz(x) for x in best[part]]
        r = [max(abs(cz(c[part][k]) - b[k]) for c in pr['configs'].values()) for k in range(3)]
        rad[part] = r
    if ev == 'archived_500gev':
        fx = json.load(open(os.path.join(C, 'out/fdx_archived_500gev.json')))
        an = [cz(x) for x in fx['analytic_D']]; ri = [cz(x) for x in fx['richardson']]
        fdd = [abs(an[k] - ri[k]) for k in range(3)]
    else:
        an = [cz(x) for x in pr['configs']['8x24_lam1.0']['box_D']]; ri = [cz(x) for x in pr['fd']['richardson']]
        fdd = [abs(an[k] - ri[k]) for k in range(3)]
    rD = [max(rad['box_D'][k], fdd[k]) for k in range(3)]
    # finite UV response (README normalisation /ell^2): mu=m_t: |4 dD1| + |16/3 dD0| times 16 pi^2
    lo = 16 * math.pi ** 2
    nat = inp['native'][ev]; m2 = nat['top_mass'] ** 2
    resp = {}
    for lab, mu2 in (('mu=m_t', m2), ('mu=1GeV', 1.0)):
        Lg = math.log(mu2 / m2)
        # delta1 = -(4/3) A (3/eps + 4 + 8 eps), A=(mu2/m2)^eps(1+z2/2 eps^2); D(mu) = (mu2/m2)^eps D(m)
        d_m1 = -4.0; d_0 = -(4 / 3) * (4 + 3 * Lg)
        # finite = d_m1 * (D1 + Lg D0) + d_0 * D0
        resp[lab] = lo * (abs(d_m1) * (rD[1] + abs(Lg) * rD[0]) + abs(d_0) * rD[0])
    add[ev] = {'radius_central_eps0..2': rad['box_central'], 'radius_D_eps0..2': rD,
               'fd_small_step_minus_analytic_abs_eps0..2': fdd,
               'finite_UV_addition_numerical_radius_from_my_D': resp,
               'finite_UV_shift_mine_minus_native': cmp_['events'][ev]['uv_addition_effect_two_loop_normalisation']}
# L ∝ J_c at eps^0, eps^1 via convention-free spin sums
lf = {'archived_500gev': 'one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json',
      'authors_1tev': 'one_loop_squared/fixtures/squared_amplitudes_1tev.json'}
for ev, f in lf.items():
    d = json.load(open(f)); ch = d['channels']['gg']; pw = ch['light']['epsilon_powers']
    jc = json.load(open(os.path.join(C, f'out/jc_{ev}.json'))); JJ = jc['<J_c|J_c>']
    W = {int(k): cz(v[0]) for k, v in cmp_['mixed_cross'][ev]['W_by_order'].items()}
    ip = lambda a, b: sum(a[i].conjugate() * GRAM[i][j] * b[j] for i in range(3) for j in range(3))
    s = {(0, 0): 0j, (0, 1): 0j, (1, 1): 0j}
    for h in ch['helicities']:
        L = {p: [cz(x) for x in h['light_bare'][pw.index(p)]] for p in (0, 1)}
        for (a, b) in s:
            s[(a, b)] += ip(L[a], L[b])
    add[ev]['L_prop_Jc_checks'] = {f'<L{a}|L{b}>/(conj(W{a})W{b}<J|J>)-1': abs(s[(a, b)] / (W[a].conjugate() * W[b] * JJ) - 1) for (a, b) in s}
json.dump(add, open(os.path.join(C, 'out_addendum.json'), 'w'), indent=1)
print(json.dumps(add, indent=1))
