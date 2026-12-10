"""C5a (integrand Ward), C7 (colour), C9 (gg sewing), C10 (census) and the negative controls n1..n6.
Writes out/check_misc.json."""
import os, sys, json, math, time, collections
import numpy as np
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import setup as S, kernel, integ2, colour, ward, gg, unc

OUT = os.path.join(S.ROOT, 'out')
res = {}
t0 = time.process_time()

# ---------------- C5a
rows = []
for cl in ('qq', 'gg'):
    for ev in S.EVENTS:
        r = ward.integrand_test(ev, nk=20, closure=cl)
        rows.append(dict(closure=cl, event=ev, n_k=len(r), worst_sumrule_A=max(x['sumA'] for x in r),
                         worst_sumrule_B=max(x['sumB'] for x in r), worst_cw_A=max(x['cwA'] for x in r),
                         worst_cw_B=max(x['cwB'] for x in r), typical_scale=float(np.median([x['scale'][0] for x in r]))))
res['C5a'] = dict(rule='worst relative residual <= 1e-10 (random real k, 4x4 numerics, closed with R_alpha)',
                  rows=rows, compared=sum(4 * x['n_k'] for x in rows),
                  failed=sum(any(x[k] > 1e-10 for k in ('worst_sumrule_A', 'worst_sumrule_B', 'worst_cw_A', 'worst_cw_B')) for x in rows))

# ---------------- C7 colour
rows = []
for g in ('D040', 'D041', 'D043', 'D044', 'D046', 'D047'):
    seq = S.topo.analyse(S.routes()[g])['seq']
    c = complex(colour.qq_colour(seq))
    e = 1.5j * kernel.colour_order(seq)
    rows.append(dict(graph=g, seq=seq, explicit=[c.real, c.imag], expected=[e.real, e.imag], diff=abs(c - e)))
# gg: f^{a1 a2 a} f^{a b c} (T^b T^c) T_F = kappa COL_F, kappa = (i/2) C_A T_F
F, T = gg.ggkin.FABC, gg.ggkin.TG
tw = 0.5 * np.einsum('xya,abc,bik,ckj->xyij', F, F, T, T)
kap = 0.75j
ggdiff = float(np.abs(tw - kap * gg.ggkin.COL_F).max())
res['C7'] = dict(rule='explicit Gell-Mann colour = +-3i/2 (qq, Born colour sum 2 and T_F included); gg twin colour tensor '
                 '= (i/2) C_A T_F f^{a1 a2 c} T^c (dressed before undressed), agreement <= 1e-13',
                 rows=rows, gg_twin_colour_max_diff=ggdiff, compared=len(rows) + 1,
                 failed=sum(r['diff'] > 1e-13 for r in rows) + (ggdiff > 1e-13))

# ---------------- C9 gg sewing
rows = []
for ev in S.EVENTS:
    lam, mis = gg.calibrate(ev)
    c = gg.c9_checks(ev)
    rows.append(dict(event=ev, lam=[lam.real, lam.imag], Rqq_vs_public_Ra_rel=mis,
                     qq_trace_over_2spinor=abs(c['qq_trace'] / (2 * c['qq_spinor']) - 1),
                     gg_trace_over_2spinor=abs(c['gg_trace'] / (2 * c['gg_spinor']) - 1),
                     gg_trace=[c['gg_trace'].real, c['gg_trace'].imag], qq_trace=[c['qq_trace'].real, c['qq_trace'].imag]))
b = gg.gg_born2('archived500')
twins = []
for g, t in S.GG_TWIN.items():
    info = S.topo.twin_identity(S.routes()[g], S.routes('gg')[t])
    ok = bool(info['edges_identical'] and info['external_vertices_identical'] and info['only_beam_vertex_differs'])
    twins.append(dict(qq=g, gg=t, gg_id=S.topo.analyse(S.routes('gg')[t])['id'], identical_top_and_loop=ok, info=str(info)))
res['C9'] = dict(rule='R^qq from explicit states = public common.Kin.Ra element-wise (64 entries, 1e-12); gg Born^2 = '
                 'public gg-factorized-top-current archived Born (1e-12); s-channel Born interference by trace = by '
                 'spinors (1e-12); twins share the top/loop edges (code level)',
                 rows=rows, gg_born2_archived=b, gg_born2_public=gg.GG_BORN_ARCHIVED,
                 gg_born2_rel=abs(b / gg.GG_BORN_ARCHIVED - 1), twins=twins,
                 compared=len(rows) * 3 + 1 + len(twins),
                 failed=sum((r['Rqq_vs_public_Ra_rel'] > 1e-12) + (r['qq_trace_over_2spinor'] > 1e-12) +
                            (r['gg_trace_over_2spinor'] > 1e-12) for r in rows) + (abs(b / gg.GG_BORN_ARCHIVED - 1) > 1e-12)
                 + sum(not t['identical_top_and_loop'] for t in twins))

# ---------------- C10 census
R5 = S.topo.load_routes(S.QQ_FIVE)
rows = []
for r in R5:
    a = S.topo.analyse(r)
    if a['kind'] == '3g':
        rows.append(dict(name=r['name'], id=r['id'], seq=a['seq'], loop_pdg=[f['pdg'] for f in r['fermions'] if not f['external']]))
one = {v: k for k, v in S.NEW.items()}
R1 = S.routes('qq')
n3g_one = sum(S.topo.analyse(r)['kind'] == '3g' for r in R1.values())
n3g_gg = sum(S.topo.analyse(r)['kind'] == '3g' for r in S.routes('gg').values())
res['C10'] = dict(one_flavour_routes=len(R1), one_flavour_3g=n3g_one, five_flavour_routes=len(R5), five_flavour_3g=len(rows),
                  by_loop_flavour=dict(collections.Counter(str(x['loop_pdg']) for x in rows)),
                  by_seq=dict(collections.Counter(''.join(x['seq']) for x in rows)),
                  one_flavour_ids_in_five=[(x['name'], one[x['id']]) for x in rows if x['id'] in one],
                  gg_routes=len(S.routes('gg')), gg_3g=n3g_gg,
                  rule='6 one-flavour ids, 30 five-flavour copies (6 topologies x loop flavours 1..5); five = 5 x one '
                       '(massless loop flavours, flavour-blind bubble)',
                  failed=int(n3g_one != 6 or len(rows) != 30 or n3g_gg != 6))

# ---------------- negative controls
neg = {}
ev, K = S.event('archived500'); P, m = ev['P'], ev['mt']
br = json.load(open(S.BRIDGE))
bg = {x['name']: x for x in br['events']['archived']['mu2_1']['graphs'].values()}
eps = np.asarray(S.integ.circle(24, 0.07))
Rb = np.array([S.cG(e) * complex(mp.exp(-e * (mp.log(K.s) - 1j * mp.pi))) for e in eps]) / (16 * np.pi ** 2)


def c2(g, ggg_sign=1, lam=1.0, phi=0.3, npts=(64, 64, 64)):
    a = S.topo.analyse(S.routes()[g])
    kr = kernel.Kernel(a['seq'], a['kind'], P, m, K.Ra, ggg_sign=ggg_sign)
    L = integ2.Lines(kr.rvecs, kr.masses, m)
    I = integ2.oneloop(L, kr.tab('metric'), 1, eps, npts=npts, eps_coeff=0, lam=lam, phi=phi)
    c = S.laurent(eps, colour.qq_colour(a['seq']) * Rb * 2 / K.s ** 2 * S.pref('3g', eps, integer=True) * kr.tree * I * kr.half)
    pub = bg['D045']['raw']; mx = max(abs(complex(*x)) for x in pub)
    return max(abs(c[o] - complex(*pub[o + 4])) / mx for o in (-2, -1, 0))


base = c2('D043')
neg['n1_flipped_3g_vertex_sign'] = dict(check='C2', graph='D043', event='archived500', rel=c2('D043', ggg_sign=-1),
                                        threshold=1e-8, control_same_grid=base)
neg['n2_anticausal_contour'] = dict(check='C2', graph='D043', event='archived500', rel=c2('D043', lam=-1.0, phi=-0.3),
                                    threshold=1e-8, control_same_grid=base)
# n3: nu0 = 1 instead of 1+eps (no factor 1/2 of the UV pole)
a = S.topo.analyse(S.routes()['D043'])
kr = kernel.Kernel(a['seq'], a['kind'], P, m, K.Ra); L = integ2.Lines(kr.rvecs, kr.masses, m)
I = integ2.oneloop(L, kr.tab('metric'), 1, eps, npts=(64, 64, 64), eps_coeff=0)
v = S.laurent(eps, colour.qq_colour(a['seq']) * 2 / K.s ** 2 * S.pref('3g', eps) * kr.tree * I * kr.half)
X = ward.T_born('A', K)
exp_ = -1.5 / (16 * np.pi ** 2) ** 2 * 2 * (2 / K.s ** 2) * 1j * X
neg['n3_nu0_integer_for_UV_pole'] = dict(check='C3c', graph='D043', rel=abs(v[-2] - exp_) / abs(exp_), threshold=1e-8,
                                         ratio=[(v[-2] / exp_).real, (v[-2] / exp_).imag])
# n4: one graph dropped from the colour-weighted Ward sum
r = ward.integrand_test('archived500', nk=5, drop=('H', 'u', 'd'))
neg['n4_graph_dropped_from_ward_sum'] = dict(check='C5a', worst=max(x['cwA'] for x in r), threshold=1e-10)
# n5: exp chart without e^{2 gamma_E eps}
p = os.path.join(OUT, 'D043_archived500_metric_K24_l1_p0.3.json')
if os.path.exists(p):
    rec = json.load(open(p)); fin = sorted(rec['grids'], key=lambda k: [int(x) for x in k.split('x')])[-1]
    circ = np.array([complex(*z) for z in rec['grids'][fin]['kin_circle']]) * complex(*rec['colour'])
    e2 = np.asarray(S.integ.circle(*rec['circle']))
    a_ = 2 * math.log(m * m) + 2 * float(mp.euler)
    ref = S.laurent(e2, circ * np.exp(a_ * e2))
    wrong = S.laurent(e2, circ * np.exp(2 * math.log(m * m) * e2))
    mx = max(abs(ref[o]) for o in (-2, -1, 0, 1))
    neg['n5_exp_chart_without_euler_factor'] = dict(check='C6', rel=max(abs(ref[o] - wrong[o]) for o in (-2, -1, 0, 1)) / mx,
                                                     threshold=1e-11)
# n6: public Vg_A with my 3g prefactor convention (+cG instead of -i cG)
pub8 = json.load(open(os.path.join(S.EIGHT, 'results.json')))['results']['archived500']['raw_mu2=1']['D151 Vg_A']['CF_metric']
a = S.topo.analyse(S.routes()['D151'])
kr = kernel.Kernel(a['seq'], a['kind'], P, m, K.Ra); L = integ2.Lines(kr.rvecs, kr.masses, m)
I = integ2.oneloop(L, kr.tab('metric'), 1, eps, npts=(64, 64, 1))
wrong = S.laurent(eps, 2 / K.s ** 2 * S.pref('3g', eps) * kr.tree * I)
right = S.laurent(eps, 2 / K.s ** 2 * S.pref('abelian', eps) * kr.tree * I)
mx = max(abs(complex(*pub8[o][:2])) for o in pub8) / (4 / 3)
neg['n6_public_VgA_with_3g_prefactor'] = dict(check='C1', rel_wrong=max(abs(wrong[o] - complex(*pub8[str(o)][:2]) / (4 / 3)) for o in (-2, -1, 0, 1)) / mx,
                                              rel_right_same_grid=max(abs(right[o] - complex(*pub8[str(o)][:2]) / (4 / 3)) for o in (-2, -1, 0, 1)) / mx,
                                              threshold=1e-9)
for k, v in neg.items():
    val = v.get('rel', v.get('worst', v.get('rel_wrong')))
    v['failed_as_intended'] = bool(val > v['threshold'])
res['negative_controls'] = neg
res['cpu_s'] = time.process_time() - t0
json.dump(res, open(os.path.join(OUT, 'check_misc.json'), 'w'), indent=1, default=str)
for k in ('C5a', 'C7', 'C9', 'C10'):
    print(k, 'compared', res[k].get('compared', '-'), 'failed', res[k]['failed'])
for k, v in neg.items():
    print(k, v.get('rel', v.get('worst', v.get('rel_wrong'))), 'failed_as_intended', v['failed_as_intended'])
print('cpu', res['cpu_s'])
