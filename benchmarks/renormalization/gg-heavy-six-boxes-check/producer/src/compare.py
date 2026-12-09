"""Post-freeze comparison of the independent six-box results with native, MadLoop and release targets.

Run only after src/freeze.py wrote FREEZE.json.  Usage (from pp_tth root):
  python -B CAMPAIGN/src/compare.py CAMPAIGN
"""
import json
import math
import os
import sys
import hashlib

C = sys.argv[1]
ROOT = os.getcwd()
assert os.path.exists(os.path.join(C, 'FREEZE.json')), 'freeze first'
fr = json.load(open(os.path.join(C, 'FREEZE.json')))
for rel, h in fr['sha256'].items():
    assert hashlib.sha256(open(os.path.join(C, rel), 'rb').read()).hexdigest() == h, f'frozen file changed: {rel}'

inp = json.load(open('benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json'))
cz = lambda p: complex(p[0], p[1])
L2 = lambda a: [[x.real, x.imag] for x in a]
report = {'frozen_manifest_sha256': hashlib.sha256(open(os.path.join(C, 'FREEZE.json'), 'rb').read()).hexdigest(), 'events': {}}

# other independent computation (non-box closed-H classes) for the MadLoop subtraction
sys.path.insert(0, 'benchmarks/renormalization/gg-heavy-mass-insertion')
import csv
import independent_currents as IC  # noqa: E402
with open('benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv') as f:
    ml = {r['point']: r for r in csv.DictReader(f) if r['helicity'] == 'sum'}

for ev, short in (('archived_500gev', 'archived'), ('authors_1tev', 'authors')):
    pr = json.load(open(os.path.join(C, f'out/prod_{ev}.json')))
    nat = inp['native'][ev]
    b2 = 2 * nat['born_spin_colour_sum']
    out = {'born_spin_colour_sum_native_over_mine': nat['born_spin_colour_sum'] / pr['sum_absB2']}
    # normalisation sanity on the combined total vs README table (ratio = 2<B|X>/2<B|B>)
    out['all_total_ratio_eps0_native'] = L2([cz(nat['projections']['all:total']['2<B|.>_hv'][2]) / b2])
    best = pr['configs'].get('12x32_lam1.0') or pr['configs']['8x32_lam1.0']
    mineC = [cz(x) for x in best['box_central']]
    mineD = [cz(x) for x in best['box_D']]
    natC = [cz(x) for x in nat['projections']['box:central']['2<B|.>_hv']]  # eps^-2..eps^2, absolute
    natD = [cz(x) for x in nat['projections']['box:total']['2<B|.>_hv']]
    errC = nat['projections']['box:central']['abs_error']
    errD = nat['projections']['box:total']['abs_error']
    rows = {}
    for k in range(3):
        nc, nd = natC[k + 2] / b2, natD[k + 2] / b2
        rows[f'eps{k}'] = {
            'mine_central': L2([mineC[k]]), 'native_central': L2([nc]),
            'central_rel_diff': abs(mineC[k] - nc) / abs(nc),
            'native_central_abs_error_ratio': errC[k + 2] / b2,
            'mine_D': L2([mineD[k]]) if k < 3 else None, 'native_D': L2([nd]),
            'D_rel_diff': abs(mineD[k] - nd) / abs(nd),
            'native_D_abs_error_ratio': errD[k + 2] / b2,
        }
    out['native_poles_central'] = L2(natC[:2]); out['native_poles_D'] = L2(natD[:2])
    out['box_vs_native'] = rows
    # spread of my configurations (numerical uncertainty)
    spread = {}
    for key, cfg in pr['configs'].items():
        spread[key] = {'dC_rel': [abs(cz(cfg['box_central'][k]) - mineC[k]) / abs(mineC[k]) for k in range(3)],
                       'dD_rel': [abs(cz(cfg['box_D'][k]) - mineD[k]) / abs(mineD[k]) for k in range(3)]}
    out['my_config_spread_vs_best'] = spread
    # MadLoop finite anchor: closed-H minus independently computed non-box closed-H classes
    pred = IC.calculate(nat['momenta'], nat['top_mass'])
    central = pred[0]
    closed_h = complex(float(ml[short]['finite_closed_higgs_re']), float(ml[short]['finite_closed_higgs_im']))
    ml_box = closed_h - sum(central[k][1] for k in IC.CLASSES if k != 'open_H')
    out['madloop_box_eps0_ratio'] = L2([ml_box / b2])
    out['mine_vs_madloop_eps0_rel'] = abs(mineC[0] - ml_box / b2) / abs(ml_box / b2)
    # effect on the finite gg n_h UV addition through ell*delta1*D_h (README normalisation: divide by ell^2)
    # delta1/ell = -C_F e^{gE eps}Gamma(1+eps)(mu^2/m^2)^eps (3-2eps)/(eps(1-2eps)); D/ell scaled by (mu^2/m^2)^eps
    def uv_finite(dD, mu2):
        Lg = math.log(mu2 / nat['top_mass'] ** 2)
        z2 = math.pi ** 2 / 6
        g = [1.0, 0.0, z2 / 2]
        sc = [1.0, Lg, Lg * Lg / 2]
        A = [sum(g[i] * sc[k - i] for i in range(k + 1)) for k in range(3)]
        r = [3.0, 4.0, 8.0]  # (3-2e)/(1-2e) = 3 + 4e + 8e^2 ; times 1/eps
        d1 = [-(4 / 3) * sum(A[i] * r[k - i] for i in range(k + 1)) for k in range(3)]  # coeff of eps^{k-1}
        Ds = [sum(dD[i] * sc[k - i] for i in range(k + 1)) for k in range(2)]
        lo = 16 * math.pi ** 2
        # finite: d1[eps^-1]*D[eps^1] + d1[eps^0]*D[eps^0]
        return (d1[0] * Ds[1] + d1[1] * Ds[0]) * lo, d1[0] * Ds[0] * lo
    natDr = [natD[k + 2] / b2 for k in range(2)]
    diff = [mineD[k] - natDr[k] for k in range(2)]
    unc = [max(abs(cz(cfg['box_D'][k]) - mineD[k]) for cfg in pr['configs'].values()) for k in range(2)]
    fdr = [cz(x) for x in pr['fd']['richardson']]
    unc = [max(unc[k], abs(fdr[k] - mineD[k])) for k in range(2)]
    eff = {}
    for lab, mu2 in (('mu=m_t', nat['top_mass'] ** 2), ('mu=1GeV', 1.0)):
        f0, pole = uv_finite(diff, mu2)
        fu, _ = uv_finite([abs(unc[0]), abs(unc[1])], mu2)
        fnat, _ = uv_finite(natDr, mu2)
        eff[lab] = {'finite_shift_mine_minus_native': L2([f0]), 'pole_shift': L2([pole]),
                    'finite_numerical_radius_mine(abs-sum)': abs(fu), 'native_box_D_term_finite': L2([fnat])}
    out['uv_addition_effect_two_loop_normalisation'] = eff
    out['D_numerical_radius_mine_eps0_eps1'] = unc
    report['events'][ev] = out
print(json.dumps(report, indent=1))
json.dump(report, open(os.path.join(C, 'out_compare.json'), 'w'), indent=1)

# ---------------- mixed n_l n_h one-loop cross: box share of X[1] = 2<L|H>[1] via L = W J_c
GRAM = [[16 / 3, -2 / 3, 4], [-2 / 3, 16 / 3, 4], [4, 4, 24]]
light_files = {'archived_500gev': 'one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json',
               'authors_1tev': 'one_loop_squared/fixtures/squared_amplitudes_1tev.json'}
mixed = {}
for ev, lf in light_files.items():
    d = json.load(open(lf)); ch = d['channels']['gg']; mu2L = d['kinematics']['mu_squared']
    pw = ch['light']['epsilon_powers']
    jc = json.load(open(os.path.join(C, f'out/jc_{ev}.json')))
    pr = json.load(open(os.path.join(C, f'out/prod_{ev}.json')))
    BJ = cz(jc['<B|J_c>'][0]); JJ = jc['<J_c|J_c>']
    def ip(a, b):
        return sum(a[i].conjugate() * GRAM[i][j] * b[j] for i in range(3) for j in range(3))
    BB = 0; BL = {p: 0j for p in pw}; LL0 = 0
    for h in ch['helicities']:
        bv = [cz(x) for x in h['born']]
        BB += ip(bv, bv).real
        for io, p in enumerate(pw):
            lv = [cz(x) for x in h['light_bare'][io]]
            BL[p] += ip(bv, lv)
        l0 = [cz(x) for x in h['light_bare'][pw.index(0)]]
        LL0 += ip(l0, l0).real
    W = {p: BL[p] / BJ for p in pw}   # <B|L> = W <B|J_c> with my J_c normalisation
    # transport box projections from mu2 (event) to light-packet scale: bare finite box ~ (mu^2)^eps
    ell = math.log(mu2L / pr['mu2'])
    Hj = [cz(x) for x in jc['<J_c|box>_central_raw']]
    Hj = [sum(Hj[j] * ell ** (k - j) / math.factorial(k - j) for j in range(k + 1)) for k in range(len(Hj))]
    X1 = 2 * sum(W[p].conjugate() * Hj[1 - p] for p in pw if p <= 1 and 1 - p < len(Hj))
    mineC = [cz(x) for x in pr['configs']['8x32_lam1.0']['box_central']]
    V2box_mine = 2 * pr['sum_absB2'] * sum(mineC[j] * ell ** (2 - j) / math.factorial(2 - j) for j in range(3))
    nat = inp['native'][ev]
    natC = [cz(x) for x in nat['projections']['box:central']['2<B|.>_hv']]
    natC = natC[2:]
    V2box_nat = sum(natC[j] * ell ** (2 - j) / math.factorial(2 - j) for j in range(3))
    allC = [cz(x) for x in nat['projections']['all:central']['2<B|.>_hv']][2:]
    V2all_nat = sum(allC[j] * ell ** (2 - j) / math.factorial(2 - j) for j in range(3))
    c_light = 1 / (24 * math.pi ** 2)
    mixed[ev] = {
        'light_mu2': mu2L, 'packet_born_sum_over_mine': BB / pr['sum_absB2'],
        'W_by_order': {str(p): L2([W[p]]) for p in pw},
        'structure_check_<L0|L0>/(|W0|^2<J|J>)': LL0 / (abs(W[0]) ** 2 * JJ) if abs(W[0]) > 0 else None,
        'box_share_X_bare[1]_GeV^-2': L2([X1]),
        'box_V2_mine_abs_GeV^-2': L2([V2box_mine]), 'box_V2_native_abs_GeV^-2': L2([V2box_nat]),
        'box_V2_rel_diff': abs(V2box_mine - V2box_nat) / abs(V2box_nat),
        '|V2box|/|V2all|_native': abs(V2box_nat) / abs(V2all_nat), '|V2box_mine|/|V2all_native|': abs(V2box_mine) / abs(V2all_nat),
        'UV_cross_shift_c*(V2mine-V2nat)_GeV^-2': L2([c_light * (V2box_mine - V2box_nat)]),
    }
report['mixed_cross'] = mixed
print(json.dumps(mixed, indent=1))
json.dump(report, open(os.path.join(C, 'out_compare.json'), 'w'), indent=1)
