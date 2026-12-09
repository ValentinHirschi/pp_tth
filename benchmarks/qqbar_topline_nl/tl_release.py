#!/usr/bin/env python3
"""Release driver: q qbar -> t tbar H, two-loop C_F T_F n_l top-line class (eight native graphs).

    python3 -B benchmarks/qqbar_topline_nl/tl_release.py check                 # minutes: replay + controls
    python3 -B benchmarks/qqbar_topline_nl/tl_release.py full --out DIR -j 64  # full regeneration
    python3 -B benchmarks/qqbar_topline_nl/tl_release.py publish DIR           # DIR/release.json -> fixture
    python3 -B benchmarks/qqbar_topline_nl/tl_release.py point --chart h,s,t13,t14,t23,t24 [--mt M]

Inputs: reduction/fixtures/point-table-campaign.json (tracked) and the frozen native graph records
benchmarks/qqbar-topline-nl-graphs.jsonl.  Nothing under checks/ is read.

Two routes evaluate every graph at both loop orders (gluon power 1 and 1+eps):
  R  tl_radial.py      producer engine, refined (deep breakpoint ladder, finer self-energy rule)
  P  tl_projective.py  independent engine (Cheng-Wu sectors, endpoint subtraction, tanh-sinh)
Per-graph Laurent coefficients are combined in Laurent space with exact (40-digit) series for the
bubble dressing, the on-shell Z_m/Z_2 (two independent closed forms), e^{eps gamma_E}(mu^2)^eps and
the MS-bar coupling counterterm.  Only the class sum is gauge invariant.
"""
import argparse, concurrent.futures as cf, hashlib, itertools, json, math, os, subprocess, sys, time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tl_env  # noqa: E402
import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402
import tl_radial as R  # noqa: E402
import tl_projective as P  # noqa: E402
import tl_oracles as O  # noqa: E402

DIAGS = ['SE_A', 'SE_B', 'VH_A', 'VH_B', 'Vg_A', 'Vg_B', 'BOX_A', 'BOX_B']
NATIVE = {'SE_A': 'D144', 'SE_B': 'D156', 'VH_A': 'D130', 'VH_B': 'D128',
          'Vg_A': 'D151', 'Vg_B': 'D160', 'BOX_A': 'D132', 'BOX_B': 'D131'}
DESCR = {'SE_A': 'internal top self energy, H on top side (A)', 'SE_B': 'internal top self energy, H on antitop side (B)',
         'VH_A': 'Htt vertex (A)', 'VH_B': 'Htt vertex (B)', 'Vg_A': 'g*tt vertex (A)', 'Vg_B': 'g*tt vertex (B)',
         'BOX_A': 't..H..g*..tbar box (A)', 'BOX_B': 't..g*..H..tbar box (B)'}
NONABELIAN = ('Vg_A', 'Vg_B', 'BOX_A', 'BOX_B')     # full colour C_F - C_A/2
CF, CA, TF = 4.0 / 3.0, 3.0, 0.5
A = 1 / (16 * math.pi ** 2)
EVENTS = (0, 3)
JMIN, JMAX = -4, 3
SCHEMA = 'qqbar-topline-nl/2'

# ------------------------------------------------------------------------------------- settings
R_SETTINGS = {
    'central':   dict(ladder=12, qv=16, qb=6, se=(400, 3), lam=4.0, K=24, rho=0.07),
    'order':     dict(ladder=12, qv=20, qb=7, se=(600, 3), lam=4.0, K=24, rho=0.07),
    'deform':    dict(ladder=12, qv=16, qb=6, se=(400, 3), lam=2.0, K=24, rho=0.07),
    'cycle':     dict(ladder=12, qv=16, qb=6, se=(400, 3), lam=4.0, K=32, rho=0.05),
    'ladder':    dict(ladder=10, qv=16, qb=6, se=(400, 3), lam=4.0, K=24, rho=0.07),
    'producer':  dict(ladder=None, qv=6, qb=6, se=(200, 2), lam=4.0, K=16, rho=0.10),
}
R_VARIANTS = ('order', 'deform', 'cycle', 'ladder')   # enter the uncertainty; 'producer' is diagnostic


def r_box_settings(name):
    """Box grids: the 3-d radial box grid grows like (ladder intervals)^3, so the boxes use a shallower
    ladder (depth 5; 8 in the 'ladder' variant) than the vertices and self energies (12; 10)."""
    s = dict(R_SETTINGS[name])
    s['ladder_box'] = BOX_LADDER.get(name, None)
    return s


BOX_LADDER = dict(central=5, order=5, deform=5, cycle=5, ladder=8, producer=None)   # box breakpoint depth (README)


def p_specs(evts=EVENTS):
    """Job list of the projective route: the independent test's make_specs.py grids, deformations and
    orders; the eps circles are (24, 0.07) (main) and (32, 0.05) (cycle variant) instead of (20, 0.08)
    and (24, 0.12), whose aliasing against the eps = 1/4 singularity is amplified at mu = m_t."""
    def circ(K, rho):
        return [[z.real, z.imag] for z in P.circle(K, rho)]
    MAIN, CYC = (24, 0.07), (32, 0.05)
    prod, var = [], []
    for evt in evts:
        for d in DIAGS:
            for nu_s in (0, 1):
                h = 1 / 32 if d.startswith('BOX') else 1 / 64
                hs = {'5': 1 / 64, '7': 1 / 64} if d.startswith('BOX') else {}
                prod.append(dict(evt=evt, diag=d, nu_s=nu_s, h=h, h_sector=hs, lam=0.3, eps=circ(*MAIN),
                                 circle=list(MAIN), tag='main'))
                if d.startswith('BOX'):
                    var.append(dict(evt=evt, diag=d, nu_s=nu_s, h=1 / 32, h_sector=hs, lam=0.5, eps=circ(*MAIN),
                                    circle=list(MAIN), tag='deform'))
                    var.append(dict(evt=evt, diag=d, nu_s=nu_s, h=1 / 32, lam=0.3, eps=circ(*MAIN),
                                    circle=list(MAIN), tag='order'))
                    var.append(dict(evt=evt, diag=d, nu_s=nu_s, h=1 / 32, h_sector=hs, lam=0.3, eps=circ(*CYC),
                                    circle=list(CYC), tag='cycle'))
                else:
                    prod[-1].update(kappa=1.0, lam=1.0)
                    var.append(dict(evt=evt, diag=d, nu_s=nu_s, h=1 / 64, kappa=1.0, lam=0.5, eps=circ(*MAIN),
                                    circle=list(MAIN), tag='deform'))
                    var.append(dict(evt=evt, diag=d, nu_s=nu_s, h=1 / 128, kappa=1.0, lam=1.0, eps=circ(*MAIN),
                                    circle=list(MAIN), tag='order'))
                    var.append(dict(evt=evt, diag=d, nu_s=nu_s, h=1 / 64, kappa=1.0, lam=1.0, eps=circ(*CYC),
                                    circle=list(CYC), tag='cycle'))
                    var.append(dict(evt=evt, diag=d, nu_s=nu_s, h=1 / 64, kappa=0.02, lam=0.3, eps=circ(*MAIN),
                                    circle=list(MAIN), tag='deform_saturating'))
    return prod + var


# ------------------------------------------------------------------------------------- inputs
def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def git_blob_status(path):
    """'clean-tracked' if the working file equals the HEAD blob, else a description."""
    if not os.path.exists(os.path.join(tl_env.ROOT, '.git')):
        return 'source archive (sha256 recorded)'
    rel = os.path.relpath(path, tl_env.ROOT)
    try:
        head = subprocess.run(['git', '-C', tl_env.ROOT, 'rev-parse', 'HEAD:' + rel], capture_output=True, text=True)
        work = subprocess.run(['git', '-C', tl_env.ROOT, 'hash-object', path], capture_output=True, text=True)
    except FileNotFoundError:
        return 'Git unavailable (sha256 recorded)'
    if head.returncode:
        return 'untracked'
    return 'clean-tracked' if not work.returncode and head.stdout.strip() == work.stdout.strip() else 'modified-tracked'


def chart_of(evt):
    pt = json.load(open(tl_env.POINTS))
    e = [x for x in pt['events'] if x['archive_index'] == evt][0]
    return e['point']['coordinates'], e['archive_id']


def radial_process(chart, mt=R.MT):
    P_, m, mh = R.point_from_chart([float(Fraction(c)) for c in chart], mt)
    return R.Process(P_, m, mh)


def checked_point_process(chart, mt):
    """Require a regular physical point before either square root in the radial reconstruction is taken."""
    if len(chart) != 6:
        raise ValueError('expected six rational coordinates h,s,t13,t14,t23,t24')
    h, s, t13, t14, t23, t24 = map(Fraction, chart)
    if not math.isfinite(mt) or mt <= 0 or h <= 0 or s <= 0:
        raise ValueError('m_t, h and s must be positive and finite')
    # In units of m_t the light-cone components are a_i/sqrt(s) and b_i/sqrt(s).
    a3, b3, a4, b4 = 1 - t13, 1 - t23, 1 - t14, 1 - t24
    if min(a3, b3, a4, b4) <= 0 or 2 * s <= a3 + b3 + a4 + b4:
        raise ValueError('the outgoing particles must have positive energies')
    r3sq, r4sq = a3 * b3 / s - 1, a4 * b4 / s - 1
    p3p4 = (h + 2 - s - t13 - t14 - t23 - t24) / 2
    transverse_dot = (a3 * b4 + a4 * b3) / (2 * s) - p3p4
    if min(r3sq, r4sq) <= 0 or r3sq * r4sq <= transverse_dot ** 2:
        raise ValueError('the transverse Gram determinant must be positive (regular physical phase space)')
    proc = radial_process(chart, mt)
    h_rebuilt = R.mdot(proc.P[4], proc.P[4]) / mt ** 2
    if not np.isfinite(proc.P).all() or not math.isfinite(h_rebuilt) or abs(h_rebuilt - float(h)) > 1e-11:
        raise ValueError('numerical four-momenta do not reproduce the requested Higgs mass ratio within 1e-11')
    return proc


# ------------------------------------------------------------------------------------- series algebra
def ser_mul(a, b, jmin=JMIN, jmax=JMAX):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if jmin <= i + j <= jmax:
                out[i + j] = out.get(i + j, 0) + x * y
    return out


def ser_add(*ss):
    out = {}
    for s in ss:
        for j, v in s.items():
            out[j] = out.get(j, 0) + v
    return out


def ser_scale(s, c):
    return {j: c * v for j, v in s.items()}


def ser_shift(s, k):
    """multiply by eps^k"""
    return {j + k: v for j, v in s.items() if JMIN <= j + k <= JMAX}


def circle_laurent(eps, vals, jmin=-3, jmax=JMAX):
    e = np.array(eps, complex)
    v = np.array(vals, complex)
    return {j: complex(np.mean(v * e ** (-j))) for j in range(jmin, jmax + 1)}


def raw_laurent(eps, vals, nu_s, m, jmin=-3, jmax=JMAX):
    """Laurent series of a raw integral v(eps) from its values on a circle (discrete Cauchy formula).
    Aliasing: the two-loop graphs have a singularity at eps = +1/4 (soft Gamma(-4 eps) structure), so
    the coefficients grow like 4^n once the m^{-4 eps} scale factor is removed; a circle of K points and
    radius rho aliases at ~(4 rho)^K, which the mu = m_t conversion (a factor e^{+20.6 eps}) amplifies
    ~e^{5}.  Release circles therefore use rho <= 0.07 with K >= 24 ((0.28)^24 ~ 5e-14).  Rescaling
    by (m^2)^{(1+nu_s) eps} before the circle was tried and is worse (it amplifies the eps = 1/4 residue);
    nu_s and m are kept in the signature for that diagnostic."""
    return circle_laurent(eps, vals, jmin, jmax)


def mp_series(f, jmin, jmax, K=96, rho='0.1'):
    """Laurent coefficients of an mpmath function by a 40-digit Cauchy circle."""
    with mp.workdps(40):
        rho = mp.mpf(rho)
        pts = [rho * mp.expj(2 * mp.pi * (k + mp.mpf(1) / 2) / K) for k in range(K)]
        vals = [f(e) for e in pts]
        return {j: complex(mp.fsum(v * e ** (-j) for v, e in zip(vals, pts)) / K) for j in range(jmin, jmax + 1)}


def s_series(mu, n=JMAX + 6):
    """e^{eps gamma_E} (mu^2)^eps"""
    L = 2 * math.log(mu) + float(mp.euler)
    return {j: L ** j / math.factorial(j) for j in range(n)}


def dressing_series():
    def f(e):
        D = 4 - 2 * e
        return mp.mpf(1) / 2 * (-2 * (D - 2) / (D - 1)) * mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e)
    return mp_series(f, -1, JMAX + 3)


def z_series(m, route):
    """zm1, z21 (one loop, C_F a) and zm2, z22 (two loop incl. dressing, C_F a^2), raw measure, mu = 1 GeV.
    route 'R': producer closed form (tl_radial.self_energy_os, Gamma/Beta functions);
    route 'P': independent momentum-space reduction (tl_oracles.sigma_parts)."""
    m2 = mp.mpf(m) ** 2

    def parts(e, nu):
        D = 4 - 2 * e
        if route == 'R':
            with mp.workdps(40):
                ee = mp.mpc(e)
                Dd = 4 - 2 * ee
                nuu = 1 + nu * ee
                a = Dd / 2 - 1 - nuu
                pre = mp.gamma(1 + nuu - Dd / 2) / mp.gamma(nuu)
                I = lambda j: pre * m2 ** a * mp.beta(j + 1 + 2 * a, nuu)
                dI = lambda j: pre * (-a) * m2 ** (a - 1) * mp.beta(j + 2 * a, nuu + 1)
                SigV = -(Dd - 2) * (I(0) - I(1))
                SigS = Dd * I(0)
                dV = -(Dd - 2) * (dI(0) - dI(1))
                dS = Dd * dI(0)
                return SigS + SigV, SigV + 2 * m2 * (dS + dV)
        S, V, dS, dV = O.sigma_parts(1 + nu * e, D)      # at m = 1; restore (m^2)^{-nu-eps...}
        sc = m2 ** (-(1 + nu) * e)
        return (S + V) * sc, (V + 2 * (dS + dV)) * sc

    def dres(e):
        D = 4 - 2 * e
        return mp.mpf(1) / 2 * (-2 * (D - 2) / (D - 1)) * mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e)
    out = {}
    out['zm1'] = mp_series(lambda e: -CF * A * parts(e, 0)[0], JMIN, JMAX)
    out['z21'] = mp_series(lambda e: CF * A * parts(e, 0)[1], JMIN, JMAX)
    out['zm2'] = mp_series(lambda e: -CF * A ** 2 * parts(e, 1)[0] * dres(e), JMIN, JMAX)
    out['z22'] = mp_series(lambda e: CF * A ** 2 * parts(e, 1)[1] * dres(e), JMIN, JMAX)
    return out


# ------------------------------------------------------------------------------------- Born / dipole
def born_R(proc):
    dr = R.Dirac(4)
    O0, Odm = R.born_ops(proc, dr)
    W = R.projector(proc, dr, O0)
    return R.proj(dr, W, O0).real, R.proj(dr, W, Odm).real


def born_P(kin):
    """colour-stripped Born and m d/dm projection, independent code (finite-difference mass derivative)."""
    cl = P.Cliff(4)
    W, Ob = P.projector(kin, cl)
    B = sum(cl.tr(Ob[mu] @ W[mu]) for mu in range(4)).real

    def Oint(mint):
        def S(p):
            return 1j * (cl.sl(P.ext(p, 4)) + mint * cl.one) / (P.mdot(p, p) - mint * mint)
        qA = kin.segments('A')[0][1]
        qB = kin.segments('B')[0][1]
        return [(-1j * cl.one) @ S(qA) @ (-1j * cl.g[n]) + (-1j * cl.g[n]) @ S(qB) @ (-1j * cl.one) for n in range(4)]
    m, h = kin.m, 1e-3
    Op = [Oint(m + k * h) for k in (-2, -1, 1, 2)]
    dO = [(Op[0][n] - 8 * Op[1][n] + 8 * Op[2][n] - Op[3][n]) / (12 * h) for n in range(4)]
    Bdm = sum(cl.tr((m * dO[mu] + Ob[mu]) @ W[mu]) for mu in range(4)).real
    return B, Bdm


def dipole(pt, ptb, m, sheet=-1):
    """Becher-Neubert massive dipole; sheet=-1: principal arccosh(-w - i0) (physical); +1 = wrong cut."""
    w = R.mdot(pt, ptb) / m ** 2
    br = math.acosh(w)
    bcoth = (br + sheet * 1j * math.pi) / math.tanh(br)
    return w, 4 * CF * (bcoth - 1), -(80.0 / 9.0) * TF * CF * (bcoth - 1)


# ------------------------------------------------------------------------------------- assembly
def assemble(v1, v2, B, Bdm, z, dres, G0, G1nl, m, mus=(None, 1.0), drop=(), coupling_ct='msbar', front='msbar'):
    """Class Laurent series from per-graph raw Laurent series v1 (gluon power 1) and v2 (1+eps).

    coupling_ct: 'msbar' (correct: (4/3)T_F/eps), 'heavy' (wrong: decoupled-heavy factor
                 e^{gamma eps}Gamma(1+eps)(mu^2/m^2)^eps applied to the light counterterm);
    front:       'msbar' (correct: e^{eps gamma_E}(mu^2)^eps per loop); 'gamma' ((mu^2)^eps/Gamma(1+eps): differs at
                 O(eps^2) per loop, which cancels exactly in this class, see controls()); 'ms' (wrong at O(eps):
                 (mu^2)^eps without e^{eps gamma_E}).
    mus: None stands for mu = m."""
    keys = [k for k in DIAGS if k not in drop]
    d1 = {k: ser_scale(v1[k], 4 * CF * 1j * A) for k in keys}
    d2 = {k: ser_mul(dres, ser_scale(v2[k], 4 * CF * 1j * A ** 2)) for k in keys}
    M1b = ser_add(*d1.values())
    M2b = ser_add(*d2.values())
    ct1 = ser_add(ser_scale(z['z21'], 4 * B), ser_scale(z['zm1'], 4 * Bdm))
    ct2 = ser_add(ser_scale(z['z22'], 4 * B), ser_scale(z['zm2'], 4 * Bdm))
    out = dict(bare_one_loop=M1b, bare_two_loop=M2b, onshell_ct_two_loop=ct2, per_graph_bare_two_loop=d2,
               per_graph_bare_one_loop=d1, ren={})
    born2 = 2 * B * 2   # colour-summed Born (2B) times the 2 of 2<M0|M>
    for mu in mus:
        mu_v = m if mu is None else mu
        if front == 'msbar':
            S = s_series(mu_v)
        elif front == 'ms':
            L = 2 * math.log(mu_v)
            S = {j: L ** j / math.factorial(j) for j in range(JMAX + 6)}
        else:
            g = mp_series(lambda e: mp.mpf(mu_v) ** (2 * e) / mp.gamma(1 + e), 0, JMAX + 4)
            S = {j: v for j, v in g.items()}
        M1r = ser_mul(S, ser_add(M1b, ct1))
        if coupling_ct == 'msbar':
            cc = {-1: (4.0 / 3.0) * TF * A}
        else:
            hv = mp_series(lambda e: mp.exp(e * mp.euler) * mp.gamma(1 + e) * (mp.mpf(mu_v) ** 2 / mp.mpf(m) ** 2) ** e,
                           0, JMAX + 4)
            cc = ser_shift(ser_scale(hv, (4.0 / 3.0) * TF * A), -1)
        M2r = ser_add(ser_mul(ser_mul(S, S), ser_add(M2b, ct2)), ser_mul(cc, M1r))
        pred = {'one_loop_-1': G0 / 2 * A * born2, '-2': (TF / 3.0) * G0 * A ** 2 * born2, '-1': G1nl / 4 * A ** 2 * born2}
        lab = 'mu=mt' if mu is None else 'mu=%gGeV' % mu
        out['ren'][lab] = dict(one_loop=M1r, two_loop=M2r, bn_prediction=pred,
                               bn_rel_dev={'-2': abs(M2r.get(-2, 0) - pred['-2']) / abs(pred['-2']),
                                           '-1': abs(M2r.get(-1, 0) - pred['-1']) / abs(pred['-1']),
                                           '-3': abs(M2r.get(-3, 0)) / abs(pred['-2']),
                                           'one_loop_-1': abs(M1r.get(-1, 0) - pred['one_loop_-1']) / abs(pred['one_loop_-1']),
                                           'one_loop_-2': abs(M1r.get(-2, 0)) / abs(pred['one_loop_-1'])})
    return out


def class_vector(asm):
    """Flat dict of reported class components (signed complex)."""
    out = {}
    for j in (-3, -2, -1, 0):
        out['bare_two_loop/eps^%d' % j] = asm['bare_two_loop'].get(j, 0)
    for lab, r in asm['ren'].items():
        for j in (-3, -2, -1, 0):
            out['ren_two_loop_%s/eps^%d' % (lab, j)] = r['two_loop'].get(j, 0)
    for j in (-2, -1, 0):
        out['bare_one_loop/eps^%d' % j] = asm['bare_one_loop'].get(j, 0)
    for lab, r in asm['ren'].items():
        out['ren_one_loop_%s/eps^0' % lab] = r['one_loop'].get(0, 0)
    return out


# ------------------------------------------------------------------------------------- route R tasks
_RCACHE = {}


def r_numerators(chart, mt):
    key = (tuple(chart), mt)
    if key not in _RCACHE:
        proc = radial_process(chart, mt)
        t = time.perf_counter()
        _RCACHE[key] = (proc, R.diagram_numerators(proc), time.perf_counter() - t)
    return _RCACHE[key]


def r_task(args):
    """(label, chart, mt, diag, nu_s, setting dict) -> raw values on the setting circle."""
    label, chart, mt, diag, nu_s, st = args
    proc, nums, tnum = r_numerators(chart, mt)
    is_box = diag.startswith('BOX')
    R.set_ladder(st.get('ladder_box') if is_box else st['ladder'])
    R.SE_GRID[:] = list(st['se'])
    R.ENGINE['name'] = 'radial'
    eps = R.circle(st['K'], st['rho'])
    q = st['qb'] if is_box else st['qv']
    t = time.perf_counter()
    v, aud = R.diagram_values(proc, {diag: nums[diag]}, eps, nu_s, -q, 2, st['lam'])
    return dict(label=label, diag=diag, nu_s=nu_s, eps=[[e.real, e.imag] for e in eps],
                values=[[x.real, x.imag] for x in v[diag]], audit=aud[diag], seconds=time.perf_counter() - t,
                numerator_seconds=tnum, heldout_D10=nums[diag]['heldout_rel'], setting=st)


# ------------------------------------------------------------------------------------- route P tasks
_PCACHE = {}


def p_task(args):
    spec, k = args
    P.KAPPA = spec.get('kappa', 0.02)
    key = (spec['evt'], spec['diag'], spec.get('mt'))
    if key not in _PCACHE:
        ev = P.load_event(spec['evt'], spec.get('mt'))
        kin = P.Kin(ev['mom'], ev['mt'])
        _PCACHE[key] = (kin, P.fit_numerator(kin, spec['diag']))
    kin, num = _PCACHE[key]
    S, bk = P.diagram_sectors(kin, spec['diag'])[k]
    eps = [complex(a, b) for a, b in spec['eps']]
    h = spec.get('h_sector', {}).get(str(k), spec['h'])
    t = time.perf_counter()
    v, a = P.sector_integral(S, num, eps, spec['nu_s'], h, spec['lam'], bk)
    return dict(spec_id=spec['id'], sector=k, h=h, values=[[x.real, x.imag] for x in v], audit=a,
                seconds=time.perf_counter() - t, x_fit_residual=num['x_fit_residual'], heldout_D10=num['heldout_D10'])


def p_nsectors(diag):
    return {3: 8, 2: 5, 1: 2}[{'SE': 1, 'VH': 2, 'Vg': 2, 'BO': 3}[diag[:2]]]


# ------------------------------------------------------------------------------------- run pool
def cost_r(t):
    """Scheduling weight in the units of cost_p (worker elapsed seconds on the shared node); measured in the
    final run: central box 1.8e3 s, cycle 2.3e3, order (q=7) 6.2e3, ladder (depth 8) 6.7e3 per task."""
    st = t[5]
    if t[3].startswith('BOX'):
        depth = st.get('ladder_box') or 2
        return 1800.0 * (st['qb'] / 6) ** 3 * ((7 + 2 * depth) / 17) ** 3 * (0.6 + 0.4 * st['K'] / 24)
    return 0.5 * (st['qv'] / 16) ** 2


def cost_p(t):
    spec, k = t
    h = spec.get('h_sector', {}).get(str(k), spec['h'])
    return (3 if 'BOX' in spec['diag'] else 0.01) / h ** 3 * len(spec['eps']) / 1e4


def task_key(kind, t):
    if kind == 'R':
        return 'R|%s|%s|%d' % (t[0], t[3], t[4])
    return 'P|%d|%d' % (t[0]['id'], t[1])


def result_key(kind, r):
    if kind == 'R':
        return 'R|%s|%s|%d' % (r['label'], r['diag'], r['nu_s'])
    return 'P|%d|%d' % (r['spec_id'], r['sector'])


def run_pool(rtasks, ptasks, jobs, log, sink=None, done_before=None):
    """sink: path of a JSONL file to which every finished task is appended (checkpoint);
    done_before: {'R': [...], 'P': [...]} results of an interrupted run (resume)."""
    res_r, res_p = list((done_before or {}).get('R', [])), list((done_before or {}).get('P', []))
    have = set(result_key('R', r) for r in res_r) | set(result_key('P', r) for r in res_p)
    allt = [('R', t, cost_r(t)) for t in rtasks if task_key('R', t) not in have] + \
           [('P', t, cost_p(t)) for t in ptasks if task_key('P', t) not in have]
    allt.sort(key=lambda x: -x[2])
    if have:
        log('  resuming: %d tasks already done, %d to run' % (len(have), len(allt)))
    t0 = time.perf_counter()
    sf = open(sink, 'a') if sink else None
    with cf.ProcessPoolExecutor(jobs) as ex:
        futs = {ex.submit(r_task if kind == 'R' else p_task, t): kind for kind, t, _ in allt}
        done = 0
        for f in cf.as_completed(futs):
            r = f.result()
            (res_r if futs[f] == 'R' else res_p).append(r)
            if sf:
                sf.write(json.dumps(dict(kind=futs[f], result=r)) + '\n')
                sf.flush()
            done += 1
            if done % 25 == 0 or done == len(futs):
                log('  %d/%d tasks, %.0f s' % (done, len(futs), time.perf_counter() - t0))
    return res_r, res_p, time.perf_counter() - t0


# ------------------------------------------------------------------------------------- analysis
def laurent_r(results, label, m=R.MT):
    out = {0: {}, 1: {}}
    for r in results:
        if r['label'] == label:
            eps = [complex(*e) for e in r['eps']]
            vals = [complex(*v) for v in r['values']]
            out[r['nu_s']][r['diag']] = raw_laurent(eps, vals, r['nu_s'], m)
    return out


def laurent_p(specs, per_sector, evt, tag):
    out = {0: {}, 1: {}}
    for s in specs:
        if s['evt'] != evt or s['tag'] != tag:
            continue
        rs = [r for r in per_sector if r['spec_id'] == s['id']]
        assert len(rs) == p_nsectors(s['diag']), (s['diag'], len(rs))
        tot = np.sum([[complex(*v) for v in r['values']] for r in rs], axis=0)
        K = s['circle'][0]
        eps = [complex(*e) for e in s['eps']][:K]
        out[s['nu_s']][s['diag']] = raw_laurent(eps, list(tot)[:K], s['nu_s'], s.get('mt') or P.MT)
    return out


def substitute(base, var):
    out = {0: dict(base[0]), 1: dict(base[1])}
    for nu in (0, 1):
        out[nu].update(var[nu])
    return out


def cplx(z):
    return [float(np.real(z)), float(np.imag(z))]


def ser_json(s, jmin=-3, jmax=1):
    return {str(j): cplx(s.get(j, 0)) for j in range(jmin, jmax + 1)}


def component_uncertainties(deviations):
    """Absolute empirical envelope for each Laurent coefficient and Cartesian component."""
    variations = ['route_P_minus_R', *('R_' + v for v in R_VARIANTS),
                  'P_deform', 'P_order', 'P_cycle', 'P_deform_saturating']
    result = {}
    for k in deviations['route_P_minus_R']:
        result[k] = {}
        for i, component in enumerate(('re', 'im')):
            envelope = max(abs(deviations[name][k][i]) for name in variations)
            extra = abs(deviations['counterterm_P_minus_R'][k][i]) + abs(deviations['normalisation_P_minus_R'][k][i])
            result[k][component] = envelope + extra
    return result


def graph_colour_agrees(chain, graph):
    if graph['native'] != NATIVE[chain] or graph['full_qcd_colour'] != R.DIAGRAMS[chain][3]:
        return False
    remainder = graph.get('minus_CA_over_2_remainder_bare_two_loop')
    if chain not in NONABELIAN:
        return remainder is None
    factor = -(CA / 2) / CF
    expected = {j: [factor * x for x in v] for j, v in graph['bare_two_loop_CF_part'].items()}
    return remainder == expected


def analyse_event(evt, chart, mt, rres, pres, pspecs, zR, zP, dres):
    proc = radial_process(chart, mt)
    ev = P.load_event(evt)
    kin = P.Kin(ev['mom'], ev['mt'])
    BR, BdmR = born_R(proc)
    BP, BdmP = born_P(kin)
    w, G0, G1 = dipole(proc.pt, proc.ptb, proc.m)
    m = proc.m
    lab = 'evt%d' % evt
    LR = {name: laurent_r(rres, '%s/%s' % (lab, name), m) for name in R_SETTINGS}
    LP = {'main': laurent_p(pspecs, pres, evt, 'main')}
    for tag in sorted(set(s['tag'] for s in pspecs if s['evt'] == evt and s['tag'] != 'main')):
        LP[tag] = substitute(LP['main'], laurent_p(pspecs, pres, evt, tag))

    def asm(L, z=zR, B=BR, Bdm=BdmR, **kw):
        return assemble(L[0], L[1], B, Bdm, z, dres, G0, G1, m, **kw)
    central = asm(LR['central'])
    cv = class_vector(central)
    pmain = asm(LP['main'], z=zP, B=BP, Bdm=BdmP)
    pv = class_vector(pmain)
    rvar = {v: asm(LR[v]) for v in R_VARIANTS}
    prodset = asm(LR['producer'])
    dev = {'route_P_minus_R': {k: pv[k] - cv[k] for k in cv}}
    for name, a in (('counterterm_P_minus_R', asm(LR['central'], z=zP)),
                    ('normalisation_P_minus_R', asm(LR['central'], B=BP, Bdm=BdmP))):
        vec = class_vector(a)
        dev[name] = {k: vec[k] - cv[k] for k in cv}
    for v, a in rvar.items():
        vec = class_vector(a)
        dev['R_' + v] = {k: vec[k] - cv[k] for k in cv}
    for t in LP:
        if t != 'main':
            vec = class_vector(asm(LP[t], z=zP, B=BP, Bdm=BdmP))
            dev['P_' + t] = {k: vec[k] - pv[k] for k in cv}
    vec = class_vector(prodset)
    dev['producer_settings_minus_release'] = {k: vec[k] - cv[k] for k in cv}
    deviations = {n: {k: cplx(v) for k, v in d.items()} for n, d in dev.items()}
    # per graph (g_{mu nu}-dressed fragments, not gauge invariant)
    pg = {}
    for d in DIAGS:
        c2 = central['per_graph_bare_two_loop'][d]
        c1 = central['per_graph_bare_one_loop'][d]
        ent = dict(native=NATIVE[d], description=DESCR[d], full_qcd_colour=R.DIAGRAMS[d][3],
                   bare_two_loop_CF_part=ser_json(c2, -3, 0), bare_one_loop_CF_part=ser_json(c1, -2, 0),
                   route_P_minus_R_two_loop={str(j): cplx(pmain['per_graph_bare_two_loop'][d].get(j, 0) - c2.get(j, 0))
                                             for j in (-2, -1, 0)},
                   route_P_minus_R_one_loop={str(j): cplx(pmain['per_graph_bare_one_loop'][d].get(j, 0) - c1.get(j, 0))
                                             for j in (-1, 0)},
                   R_variant_max_abs_two_loop={str(j): max(abs(a['per_graph_bare_two_loop'][d].get(j, 0) - c2.get(j, 0))
                                                           for a in rvar.values()) for j in (-2, -1, 0)},
                   producer_setting_minus_release_two_loop={
                       str(j): cplx(prodset['per_graph_bare_two_loop'][d].get(j, 0) - c2.get(j, 0)) for j in (-2, -1, 0)})
        if d in NONABELIAN:
            ent['minus_CA_over_2_remainder_bare_two_loop'] = ser_json(ser_scale(c2, -(CA / 2) / CF), -3, 0)
            ent['minus_CA_over_2_note'] = ('-C_A T_F/2 colour part of this graph, g_{mu nu}-dressed fragment; NOT in the class, '
                                           'not gauge invariant on its own (needs the three-gluon graphs)')
        pg[d] = ent
    eik = eikonal_table(evt, chart, mt, LR['central'], LP['main'])
    circ = {}
    for r in rres:
        if r['label'] == '%s/central' % lab:
            circ['%s/nu%d' % (r['diag'], r['nu_s'])] = r['values']
            circ['eps'] = r['eps']
    stored = {'%s/nu%d' % (d, nu): {str(j): cplx(v) for j, v in LR['central'][nu][d].items()}
              for d in DIAGS for nu in (0, 1)}
    main_p = {s['id']: s['diag'] for s in pspecs if s['evt'] == evt and s['tag'] == 'main' and s['nu_s'] == 1}
    p_samples = {main_p[r['spec_id']]: r['values'][0] for r in pres if r['spec_id'] in main_p and r['sector'] == 1}
    box_shifts = {}
    for d in ('BOX_A', 'BOX_B'):
        central_box = central['per_graph_bare_two_loop'][d][0]
        variants = {'R_' + tag: a for tag, a in rvar.items()}
        variants['P_minus_R'] = pmain
        box_shifts[d] = {tag: abs(a['per_graph_bare_two_loop'][d][0] - central_box) / abs(central_box)
                         for tag, a in variants.items()}
    rep = dict(archive_index=evt, chart=list(chart), sqrt_s_GeV=math.sqrt(proc.s), mt_GeV=m, mh_GeV=proc.mh,
               born_colour_summed=2 * BR, born_colour_summed_P=2 * BP, born_mass_derivative=2 * BdmR,
               born_mass_derivative_P=2 * BdmP, dipole=dict(w=w, Gamma0=cplx(G0), Gamma1_nl=cplx(G1)),
               class_central={k: cplx(v) for k, v in cv.items()},
               class_projective={k: cplx(v) for k, v in pv.items()},
               class_uncertainty=component_uncertainties(deviations), deviations=deviations,
               becher_neubert={lab2: dict(prediction={j: cplx(v) for j, v in r['bn_prediction'].items()},
                                          rel_dev=r['bn_rel_dev'],
                                          projective_rel_dev=pmain['ren'][lab2]['bn_rel_dev'])
                               for lab2, r in central['ren'].items()},
               per_graph=pg,
               dressed_box_finite_relative_deviations=box_shifts,
               stored_raw_laurent=stored,
               stored_raw_central_circle=circ,
               projective_check=dict(sector_index=1, epsilon_index=0, nu_s=1, values=p_samples),
               box_eikonal_pole=eik,
               audit=dict(bad_sign_points_R=sum(r['audit']['bad_sign_points'] for r in rres if r['label'].startswith(lab + '/')
                                                and 'producer' not in r['label']),
                          bad_sign_points_P=sum(r['audit']['bad_sign_points'] for r in pres
                                                if pspecs[r['spec_id']]['evt'] == evt),
                          heldout_D10_R=max(r['heldout_D10'] for r in rres if r['label'].startswith(lab + '/')),
                          heldout_D10_P=max(r['heldout_D10'] for r in pres if pspecs[r['spec_id']]['evt'] == evt)))
    return rep, dict(LR=LR, LP=LP, B=(BR, BdmR), dip=(G0, G1), m=m)


def eikonal_pole(pt, ptb, m, c00, c1, nu_s):
    """Analytic soft pole of the raw box: v_{-1} = c00/c1 * (-1/(2(1+nu_s))) * I_eik,
    I_eik = int_0^1 du/((u pt - (1-u) ptb)^2 - i0) = [2 ln((1-b)/(1+b)) + 2 pi i]/(2 m^2 (1+w) b)."""
    w = R.mdot(pt, ptb) / m ** 2
    b = math.sqrt((w - 1) / (w + 1))
    Ieik = (2 * math.log((1 - b) / (1 + b)) + 2j * math.pi) / (2 * m ** 2 * (1 + w) * b)
    return c00 / c1 * (-1 / (2 * (1 + nu_s))) * Ieik


def eikonal_table(evt, chart, mt, LR, LP):
    """Box eps^-1 of both routes against the analytic eikonal pole (constant numerators from each route)."""
    proc, nums, _ = r_numerators(chart, mt)
    ev = P.load_event(evt)
    kin = P.Kin(ev['mom'], ev['mt'])
    out = {}
    for d in ('BOX_A', 'BOX_B'):
        loop = nums[d]['loop']
        c1 = proc.m ** 2 - R.mdot(loop[1], loop[1])
        c00R = R.eval_D(nums[d]['N0'][(0, 0, 0)], 4.0)
        num = P.fit_numerator(kin, d)
        i0 = num['E0'].index((0, 0, 0))
        c00P = num['N0'][0, i0] + 4 * num['N0'][1, i0] + 16 * num['N0'][2, i0]
        for nu in (0, 1):
            pr = eikonal_pole(proc.pt, proc.ptb, proc.m, c00R, c1, nu)
            pp = eikonal_pole(proc.pt, proc.ptb, proc.m, c00P, c1, nu)
            out['%s/nu%d' % (d, nu)] = dict(analytic=cplx(pr), R_rel_dev=abs(LR[nu][d][-1] - pr) / abs(pr),
                                            P_rel_dev=abs(LP[nu][d][-1] - pp) / abs(pp),
                                            numerator_c00_R_vs_P=abs(c00R - c00P) / abs(c00R))
    return out


# ------------------------------------------------------------------------------------- oracles
def mvr_oracle():
    """On-shell Z_m, Z_2 n_l terms from Melnikov & van Ritbergen, Nucl. Phys. B591 (2000) 515
    [hep-ph/0005131], Eqs. (39)-(44): Z = 1 + a0 C_F(-3/(4eps) - 1/(1-2eps)) + a0^2 C_F (... + T_R N_L X),
    X = d3 (Z_m) or f3 (Z_2), a0 = (alpha_s^0/pi) Gamma(1+eps) m^{-2eps} (4pi)^eps (bare coupling).
    Converted to MS-bar a = alpha_s(mu)/(4pi), e^{eps gamma_E}, mu = m:
       a0 = 4 a Z_alpha e^{eps gamma_E} Gamma(1+eps),  Z_alpha = 1 + (4/3) T_F n_l a/eps + ...
    Result per C_F T_F a^2 (exact through eps^0)."""
    with mp.workdps(40):
        pi2 = mp.pi ** 2
        d3 = {-2: mp.mpf(1) / 8, -1: mp.mpf(7) / 16, 0: mp.mpf(45) / 32 + pi2 / 12}
        f3 = {-2: mp.mpf(1) / 8, -1: mp.mpf(9) / 16, 0: mp.mpf(59) / 32 + pi2 / 12}
        G = mp.taylor(lambda e: mp.exp(e * mp.euler) * mp.gamma(1 + e), 0, 4)
        G2 = [mp.fsum(G[i] * G[k - i] for i in range(k + 1)) for k in range(5)]
        z1 = {-1: mp.mpf(-3) / 4, 0: -1, 1: -2, 2: -4}

        def conv(X):
            res = {}
            for j in (-2, -1, 0):
                A_ = 16 * mp.fsum(G2[k] * X.get(j - k, 0) for k in range(0, 3))
                B_ = (mp.mpf(16) / 3) * mp.fsum(G[k] * z1.get(j + 1 - k, 0) for k in range(0, 4))
                res[j] = A_ + B_
            return res
        return {'Zm': {j: float(v) for j, v in conv(d3).items()}, 'Z2': {j: float(v) for j, v in conv(f3).items()},
                'source': 'K. Melnikov, T. van Ritbergen, Nucl. Phys. B591 (2000) 515, hep-ph/0005131 v1, Eqs. (39)-(44), '
                          'T_R N_L coefficients d3^(2), f3^(2) (read from the arXiv PDF)',
                'url': 'https://arxiv.org/pdf/hep-ph/0005131',
                'scope': 'two-loop on-shell mass and field counterterms per C_F T_F n_l a^2 through eps^0 at mu=m_t',
                'raw_coefficients': {'d3': '1/(8eps^2)+7/(16eps)+45/32+pi^2/12', 'f3': '1/(8eps^2)+9/(16eps)+59/32+pi^2/12'}}


def z_closed_forms():
    """Our Z_m^OS, Z_2^OS n_l at mu = m per C_F T_F a^2 from both closed forms (exact series)."""
    out = {}
    for route in ('R', 'P'):
        z = z_series(1.0, route)   # m = 1 -> mu = m
        S = s_series(1.0)
        res = {}
        for name, z1n, z2n in (('Zm', 'zm1', 'zm2'), ('Z2', 'z21', 'z22')):
            # Z^(2) n_l (MS-bar coupling) = S^2 z2 + (4/3)T_F a/eps * S z1, divide by C_F T_F a^2
            tot = ser_add(ser_mul(ser_mul(S, S), z[z2n]), ser_mul({-1: (4.0 / 3.0) * TF * A}, ser_mul(S, z[z1n])))
            res[name] = {j: float(np.real(tot.get(j, 0)) / (CF * TF * A ** 2)) for j in (-3, -2, -1, 0)}
        out[route] = res
    return out


def ward_summary(evts=EVENTS):
    out = {}
    for evt in evts:
        ev = P.load_event(evt)
        kin = P.Kin(ev['mom'], ev['mt'])
        t = time.perf_counter()
        rows = O.ward_oracle(kin)
        main = [r for r in rows if r['test'] != 'SE_identity']
        se = [r for r in rows if r['test'] == 'SE_identity']
        out['evt%d' % evt] = dict(
            max_rel_resid_telescoped=max(r['rel_resid_L_minus_prediction'] for r in main),
            max_rel_resid_symmetrised=max(r['rel_resid_symmetrised'] for r in main),
            max_rel_resid_SE_identity=max(r['rel_resid'] for r in se),
            neg_drop_SE_min_rel=min(r['neg_control_drop_SE_rel'] for r in main),
            neg_full_colour_min_rel=min(r['neg_control_full_colour_rel'] for r in main),
            seconds=time.perf_counter() - t)
    # longitudinal on-shell counterterms vanish identically (power 2+eps and 2)
    with mp.workdps(40):
        mx = 0
        for e in (mp.mpf('0.07'), mp.mpc('-0.05', '0.03')):
            for nu in (2 + e, mp.mpf(2)):
                S, V, dS, dV = O.sigma_parts(nu, 4 - 2 * e, longitudinal=True)
                mx = max(mx, abs(S + V), abs(V + 2 * (dS + dV)))
    out['longitudinal_onshell_dm_Z2_max_abs'] = float(mx)
    return out


# ------------------------------------------------------------------------------------- controls
def controls(evtdata, release_ev, tol_factor=1.0):
    """Negative controls; each must FAIL (be detected).  Returns dict name -> (detected, detail)."""
    LR = evtdata['LR']['central']
    BR, BdmR = evtdata['B']
    G0, G1 = evtdata['dip']
    m = evtdata['m']
    zR = evtdata['zR']
    dres = evtdata['dres']
    unc = release_ev['class_uncertainty']
    ref = {k: complex(*v) for k, v in release_ev['class_central'].items()}
    out = {}

    def max_pull(vec):
        p = 0
        for k, v in vec.items():
            for part, fn in (('re', np.real), ('im', np.imag)):
                d = abs(fn(v) - fn(ref[k]))
                p = max(p, d / max(unc[k][part], 1e-300))
        return p
    base = assemble(LR[0], LR[1], BR, BdmR, zR, dres, G0, G1, m)
    out['reference_reassembly'] = dict(max_pull=max_pull(class_vector(base)),
                                       bn=max(base['ren'][l]['bn_rel_dev'][j] for l in base['ren'] for j in ('-2', '-1')))
    for d in DIAGS:
        a = assemble(LR[0], LR[1], BR, BdmR, zR, dres, G0, G1, m, drop=(d,))
        bn = max(a['ren'][l]['bn_rel_dev'][j] for l in a['ren'] for j in ('-2', '-1', 'one_loop_-1'))
        out['drop_%s(%s)' % (d, NATIVE[d])] = dict(bn_max_rel_dev=bn, max_pull=max_pull(class_vector(a)))
    a = assemble(LR[0], LR[1], BR, BdmR, zR, dres, G0, G1, m, coupling_ct='heavy')
    out['heavy_decoupling_factor_on_light_ct'] = dict(
        bn_rel_dev_mu1=max(a['ren']['mu=1GeV']['bn_rel_dev'][j] for j in ('-2', '-1')),
        bn_rel_dev_mumt=max(a['ren']['mu=mt']['bn_rel_dev'][j] for j in ('-2', '-1')),
        max_pull=max_pull(class_vector(a)))
    # Replacing e^{eps gamma_E} by 1/Gamma(1+eps) gives the ratio 1 - zeta_2 eps^2/2 + O(eps^3) per loop.
    # The finite shift is -(zeta_2/2)[2 X_{-2} + c M1_{-1}] with X = M2b + ct2, c = (4/3)T_F a; the RG relation
    # M2r_{-2} = (c/2) M1r_{-1} of this class makes it vanish identically (and eps^-3 = 0 kills O(eps^3)):
    # the class finite part is front-factor independent at O(eps^2).  Verified here, not a failure mode.
    a = assemble(LR[0], LR[1], BR, BdmR, zR, dres, G0, G1, m, front='gamma')
    cv = class_vector(a)
    base_cv = class_vector(base)
    out['front_gamma_prefactor_identity'] = dict(
        bn_rel_dev=max(a['ren'][l]['bn_rel_dev'][j] for l in a['ren'] for j in ('-2', '-1')),
        max_abs_finite_shift=max(abs(cv[k] - base_cv[k]) for k in cv if k.endswith('eps^0') and 'two_loop' in k),
        max_pull=max_pull(cv))
    # front factor wrong at O(eps): MS, (mu^2)^eps without e^{eps gamma_E} (a rescaling of mu: poles blind)
    a = assemble(LR[0], LR[1], BR, BdmR, zR, dres, G0, G1, m, front='ms')
    out['front_ms_without_eulergamma'] = dict(
        bn_rel_dev=max(a['ren'][l]['bn_rel_dev'][j] for l in a['ren'] for j in ('-2', '-1')),
        max_pull=max_pull(class_vector(a)))
    # wrong cut: Becher-Neubert with the wrong Coulomb sheet
    w, G0w, G1w = dipole(*evtdata['ptptb'], m, sheet=+1)
    a = assemble(LR[0], LR[1], BR, BdmR, zR, dres, G0w, G1w, m)
    out['wrong_cut_bn_sheet'] = dict(bn_max_rel_dev=max(a['ren'][l]['bn_rel_dev'][j] for l in a['ren']
                                                       for j in ('-2', '-1', 'one_loop_-1')))
    return out


def deformation_sign_control(evt, chart, mt, st):
    """Physical cut: flip the contour deformation (lambda -> -lambda) for the six vertex/SE graphs;
    the sign audit and finite fixture comparison detect the flip."""
    proc, nums, _ = r_numerators(chart, mt)
    R.set_ladder(st['ladder'])
    R.SE_GRID[:] = list(st['se'])
    eps = R.circle(st['K'], st['rho'])
    flipped, bad = {0: {}, 1: {}}, 0
    for d in DIAGS[:6]:
        for nu in (0, 1):
            v, a = R.diagram_values(proc, {d: nums[d]}, eps, nu, -st['qv'], 2, -st['lam'])
            flipped[nu][d] = raw_laurent(eps, v[d], nu, proc.m)
            bad += a[d]['bad_sign_points']
    return flipped, bad


# ------------------------------------------------------------------------------------- modes
def fmt(z):
    return '%+.10e %+.10ei' % (np.real(z), np.imag(z))


def build_tasks(evts, rset_names, chart_of_evt, include_p=True):
    rt = []
    for evt in evts:
        chart = chart_of_evt[evt]
        for name in rset_names:
            st = r_box_settings(name)
            for d in DIAGS:
                for nu in (0, 1):
                    rt.append(('evt%d/%s' % (evt, name), tuple(chart), R.MT, d, nu, st))
    pt, specs = [], []
    if include_p:
        specs = p_specs(evts)
        for i, s in enumerate(specs):
            s['id'] = i
            for k in range(p_nsectors(s['diag'])):
                pt.append((s, k))
    return rt, pt, specs


def environment():
    return dict(python=sys.version.split()[0], numpy=np.__version__, mpmath=mp.__version__,
                mpmath_path=os.path.dirname(mp.__file__), host=os.uname().nodename,
                nproc=os.cpu_count(), load=os.getloadavg())


def sources():
    files = ['tl_env.py', 'tl_radial.py', 'tl_projective.py', 'tl_oracles.py', 'tl_release.py']
    out = {('benchmarks/qqbar_topline_nl/' + f): sha(os.path.join(HERE, f)) for f in files}
    for p in (tl_env.POINTS, tl_env.GRAPHS):
        out[os.path.relpath(p, tl_env.ROOT)] = sha(p)
    status = {os.path.relpath(p, tl_env.ROOT): git_blob_status(p) for p in (tl_env.POINTS,)}
    return out, status


def native_map():
    """Map the frozen native graph records onto the eight chains (routed top momenta, up to sign)."""
    chart, _ = chart_of(0)
    proc = radial_process(chart)
    Pm = proc.P
    basis = [Pm[0], Pm[1], Pm[2], Pm[3]]
    mine = {k: [np.array(x) for x in R.chain(proc, *R.DIAGRAMS[k][:3])[1]] for k in DIAGS}

    def same(u, v):
        if len(u) != len(v):
            return False
        return any(all(np.allclose(sign * x, y, rtol=0, atol=1e-6) for x, y in zip(u, order))
                   for sign in (1, -1) for order in itertools.permutations(v))
    out = {}
    for line in open(tl_env.GRAPHS):
        g = json.loads(line)['graph']
        light = set(sum(g['closed_quark_edges'], []))
        mom = lambda e: sum(c * v for c, v in zip(e['shift'], basis))
        tops = [e for e in g['edges'] if abs(e['pdg']) == 6 and not e['external'] and any(e['loops'])]
        gl = [e for e in g['edges'] if e['pdg'] == 21 and any(e['loops']) and e['edge'] not in light]
        ref = gl[0]
        ps = []
        for e in tops:
            j = 0 if ref['loops'][0] else 1
            ps.append(mom(e) + (-e['loops'][j] / ref['loops'][j]) * mom(ref))
        cands = [k for k, v in mine.items() if same(ps, v)]
        if g['name'] in out:
            raise ValueError('duplicate native graph %s' % g['name'])
        out[g['name']] = dict(native_id=g['id'], chain=cands)
    ok = (set(out) == set(NATIVE.values()) and len({g['native_id'] for g in out.values()}) == len(DIAGS)
          and all(out[NATIVE[k]]['chain'] == [k] for k in DIAGS))
    return out, ok


def mode_full(args):
    out = os.path.abspath(args.out)
    sink = os.path.join(out, 'tasks.jsonl')
    done_before = None
    if args.resume:
        done_before = {'R': [], 'P': []}
        for line in open(sink):
            try:
                x = json.loads(line)
            except ValueError:      # a line cut by the interruption
                continue
            done_before[x['kind']].append(x['result'])
    else:
        os.makedirs(out, exist_ok=False)
    logf = open(os.path.join(out, 'run.log'), 'a')

    def log(*a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        logf.write(s + '\n')
        logf.flush()
    t0 = time.perf_counter()
    srcs, status = sources()
    log('sources', json.dumps(srcs, indent=1), json.dumps(status))
    log('environment', json.dumps(environment()))
    charts = {e: chart_of(e)[0] for e in EVENTS}
    rt, pt, specs = build_tasks(EVENTS, list(R_SETTINGS), charts)
    log('tasks: %d radial, %d projective sector jobs, %d workers' % (len(rt), len(pt), args.jobs))
    rres, pres, wall_pool = run_pool(rt, pt, args.jobs, log, sink=sink, done_before=done_before)
    json.dump(dict(results=rres), open(os.path.join(out, 'raw_radial.json'), 'w'))
    json.dump(dict(specs=specs, per_sector=pres), open(os.path.join(out, 'raw_projective.json'), 'w'))
    log('pool wall %.1f s, summed radial task elapsed %.0f s, summed projective task elapsed %.0f s' % (
        wall_pool, sum(r['seconds'] for r in rres), sum(r['seconds'] for r in pres)))
    rel = analyse_run(rres, pres, specs, charts, log)
    rel['timing'].update(pool_wall_s=wall_pool, total_wall_s=time.perf_counter() - t0, workers=args.jobs)
    rel['sources'] = dict(sha256=srcs, git_status=status, environment=environment())
    json.dump(rel, open(os.path.join(out, 'release.json'), 'w'), indent=1)
    log('wrote', os.path.join(out, 'release.json'), 'total %.1f s' % rel['timing']['total_wall_s'])
    print_summary(rel, log)


def analyse_run(rres, pres, specs, charts, log):
    t = time.perf_counter()
    dres = dressing_series()
    zR = z_series(R.MT, 'R')
    zP = z_series(R.MT, 'P')
    rel = build_release(rres, pres, specs, charts, zR, zP, dres, log)
    rel['oracles'] = dict(z_closed_forms=z_closed_forms(), z_melnikov_van_ritbergen=mvr_oracle(),
                          ward=ward_summary(), z_negative_controls=O.z_negative_controls())
    gm, ok = native_map()
    rel['native_graph_map'] = dict(map=gm, all_eight_matched=ok)
    rel['timing'] = dict(task_clock='sum of time.perf_counter() intervals around integration in each worker; '
                                    'excludes numerator setup; workers overlap and may wait for CPU',
                         radial_task_elapsed_s=sum(r['seconds'] for r in rres),
                         projective_task_elapsed_s=sum(r['seconds'] for r in pres),
                         radial_task_elapsed_s_by_setting={n: sum(r['seconds'] for r in rres if r['label'].endswith('/' + n))
                                                           for n in R_SETTINGS},
                         projective_task_elapsed_s_by_tag={tg: sum(r['seconds'] for r in pres if specs[r['spec_id']]['tag'] == tg)
                                                           for tg in sorted(set(x['tag'] for x in specs))},
                         analysis_s=time.perf_counter() - t)
    return rel


def mode_analyse(args):
    """Re-run the analysis on the raw circle values of a finished full run (no integration)."""
    run = os.path.abspath(args.run)
    rres = json.load(open(os.path.join(run, 'raw_radial.json')))['results']
    pj = json.load(open(os.path.join(run, 'raw_projective.json')))
    charts = {e: chart_of(e)[0] for e in EVENTS}
    rel = analyse_run(rres, pj['per_sector'], pj['specs'], charts, print)
    raw = dict(run_id=os.path.basename(run), raw_radial_sha256=sha(os.path.join(run, 'raw_radial.json')),
               raw_projective_sha256=sha(os.path.join(run, 'raw_projective.json')))
    old = os.path.join(run, 'release.json')
    if os.path.exists(old):
        original = json.load(open(old))
        raw['integration_source_sha256'] = original['sources']['sha256']
        raw['original_release_sha256'] = sha(old)
        for k in ('pool_wall_s', 'total_wall_s', 'workers'):
            rel['timing'][k + '_of_raw_run'] = original['timing'].get(k)
    srcs, status = sources()
    rel['sources'] = dict(sha256=srcs, git_status=status, environment=environment(), raw_data=raw)
    json.dump(rel, open(args.out, 'w'), indent=1)
    print('wrote', args.out)
    print_summary(rel)


def build_release(rres, pres, specs, charts, zR, zP, dres, log):
    rel = dict(
        schema=SCHEMA,
        observable='signed real and imaginary parts of 2 sum B* M2 (and 2 sum B* M1), unaveraged over external spins and '
                   'colours, GeV^-2; B is the native tree amplitude; its squared norm is born_colour_summed = sum |B|^2; '
                   'g_s = |y_t| = 1; n_l = 1, T_F = 1/2 and C_F = 4/3 are included in the two-loop class, '
                   'with Born colour sum 2 and (16 pi^2)^-2; '
                   'HV scheme (four-dimensional external spinors and s-channel index); m_t = 173.3 GeV, m_H = 125 GeV',
        class_definition='C_F T_F n_l top-line class: light-quark bubble on a gluon with both ends on the open top line, '
                         'native graphs D128 D130 D131 D132 D144 D151 D156 D160 (C_F colour part of each), plus the n_l '
                         'two-loop on-shell Z_m (internal mass and Yukawa, y ~ m) and Z_2, and the n_l MS-bar coupling '
                         'counterterm (4/3)T_F n_l/eps times the renormalised one-loop top-line class. The k_mu k_nu part of the '
                         'dressed propagator cancels in the class (Ward identity, tested) and is dropped; per-graph entries are '
                         'g_{mu nu}-dressed fragments. The -C_A/2 pieces of D131, D132, D151 and D160 belong to a '
                         'separate non-Abelian sum. This class is one contribution to the full quark-annihilation amplitude.',
        conventions=dict(bare='raw measure d^Dk/(i pi^{D/2}) per loop, mu^2 = 1 GeV^2, D = 4 - 2 eps',
                         renormalised='e^{eps gamma_E}(mu^2)^eps per loop; alpha_s MS-bar with n_l light flavours (the n_l '
                                      'coefficient is identical with the top decoupled or active); on-shell m_t, y_t, Z_2',
                         renormalised_laurent='ren_two_loop_* is UV renormalised before IR subtraction. Its negative '
                                              'powers are infrared poles of the massive top dipole.',
                         ir_subtracted_finite='For this projected class only, H2 = M2_ren - Z1 H1 - Z2 B in minimal '
                                              'Becher-Neubert subtraction. Z2 has only poles and the HV Born is independent '
                                              'of eps. Z1 H1 has no light-flavour term with both ends of the dressed gluon '
                                              'on the top line. H2 is finite and its eps^0 coefficient is ren_two_loop_*/eps^0.',
                         pole_comparison='Becher-Neubert, arXiv:0904.1021, Eqs. (14)-(18), massive top dipole. '
                                         'becher_neubert.rel_dev uses central radial R; projective_rel_dev uses independent P. '
                                         'These are complex pole comparisons. The finite class is compared between R and P.',
                         scales='mu = m_t = 173.3 GeV and mu = 1 GeV'),
        settings=dict(radial=R_SETTINGS, radial_box_ladder=BOX_LADDER, radial_variants=list(R_VARIANTS),
                      projective='see p_specs(): main (24, 0.07) + deform/order/cycle (32, 0.05)/deform_saturating variants'),
        uncertainty_model='absolute empirical budget for the central R class value, separately for Re and Im: '
                          'max(|P - R|, max_v |R_v - R|, max_t |P_t - P|) + |CT_P - CT_R| + |norm_P - norm_R|; '
                          'R = refined producer route (central), P = independent route; R_v in {order, deform, cycle, ladder}; '
                          'P_t in {deform, order, cycle, deform_saturating}; CT = on-shell Z_m/Z_2 closed forms of both routes; '
                          'norm = Born and m dBorn/dm projections of both routes',
        events={})
    store = {}
    for evt in EVENTS:
        rep, data = analyse_event(evt, charts[evt], R.MT, rres, pres, specs, zR, zP, dres)
        rel['events']['archive_index_%d' % evt] = rep
        store[evt] = data
        log('event', evt, 'analysed')
    # controls on the fresh numbers
    for evt in EVENTS:
        data = store[evt]
        proc = radial_process(charts[evt])
        data.update(zR=zR, dres=dres, ptptb=(proc.pt, proc.ptb))
        c = controls(data, rel['events']['archive_index_%d' % evt])
        rel['events']['archive_index_%d' % evt]['negative_controls'] = c
    return rel


def print_summary(rel, log=print):
    for ek, ev in rel['events'].items():
        log('== %s  sqrt(s) = %.1f GeV  Born = %.16e' % (ek, ev['sqrt_s_GeV'], ev['born_colour_summed']))
        for k in ('bare_two_loop/eps^-2', 'bare_two_loop/eps^-1', 'bare_two_loop/eps^0',
                  'ren_two_loop_mu=mt/eps^-2', 'ren_two_loop_mu=mt/eps^-1', 'ren_two_loop_mu=mt/eps^0',
                  'ren_two_loop_mu=1GeV/eps^-2', 'ren_two_loop_mu=1GeV/eps^-1', 'ren_two_loop_mu=1GeV/eps^0'):
            v = ev['class_central'][k]
            u = ev['class_uncertainty'][k]
            log('  %-30s %+.10e (%.1e) %+.10e (%.1e) i' % (k, v[0], u['re'], v[1], u['im']))
        for lab, b in ev['becher_neubert'].items():
            log('  BN %-8s rel dev eps^-2 %.1e eps^-1 %.1e one-loop %.1e' % (
                lab, b['rel_dev']['-2'], b['rel_dev']['-1'], b['rel_dev']['one_loop_-1']))
        if 'negative_controls' in ev:
            for n, c in ev['negative_controls'].items():
                log('  control %-38s %s' % (n, json.dumps(c)))


def mode_publish(args):
    src = os.path.abspath(args.run)
    if os.path.isdir(src):
        src = os.path.join(src, 'release.json')
    rel = json.load(open(src))
    rel['published_from'] = dict(path=os.path.relpath(src, tl_env.ROOT), sha256=sha(src))
    json.dump(rel, open(tl_env.RELEASE, 'w'), indent=1)
    print('published', tl_env.RELEASE)


def mode_check(args):
    """Replay the central radial vertices, self energies and selected R/P integration samples.
    Assemble with the stored radial box Laurent coefficients and test the budgets, poles and controls."""
    t0 = time.perf_counter()
    rel = json.load(open(tl_env.RELEASE))
    if rel.get('schema') != SCHEMA:
        print('CHECK FAILED: reanalyse the original raw run with this driver and publish the new fixture')
        return 1
    fails = []

    def check(name, ok, detail=''):
        print('%-4s %-66s %s' % ('ok' if ok else 'FAIL', name, detail), flush=True)
        if not ok:
            fails.append(name)
    srcs, status = sources()
    for k, v in srcs.items():
        check('sha256 %s' % k, v == rel['sources']['sha256'].get(k))
    point_status = status['reduction/fixtures/point-table-campaign.json']
    check('point table provenance', point_status in ('clean-tracked', 'source archive (sha256 recorded)',
                                                    'Git unavailable (sha256 recorded)'), point_status)
    if fails:
        print('CHECK FAILED: %d input/source failures' % len(fails))
        return 1
    gm, ok = native_map()
    check('eight native IDs and routed chains match the fixture', ok and rel['native_graph_map'] == dict(map=gm, all_eight_matched=True))
    invariants = chart_of(0)[0][1:]
    reach = checked_point_process(['12/23', *invariants], R.MT)
    check('new-point physical rational chart h=12/23 reconstructs the Higgs mass',
          abs(R.mdot(reach.P[4], reach.P[4]) / R.MT ** 2 - 12 / 23) < 1e-11)
    try:
        checked_point_process(['2', *invariants], R.MT)
    except ValueError:
        check('new-point unphysical h=2 at event-0 invariants rejected', True)
    else:
        check('new-point unphysical h=2 at event-0 invariants rejected', False)
    for evt in EVENTS:
        ev = rel['events']['archive_index_%d' % evt]
        dev = ev['deviations']
        check('evt%d component uncertainty budget (Re and Im)' % evt, component_uncertainties(dev) == ev['class_uncertainty'])
        check('evt%d signed projective minus radial differences (Re and Im)' % evt,
              all([p - r for p, r in zip(ev['class_projective'][k], v)] == dev['route_P_minus_R'][k]
                  for k, v in ev['class_central'].items()))
        check('evt%d per-graph chain and colour assignment' % evt,
              set(ev['per_graph']) == set(DIAGS)
              and all(graph_colour_agrees(d, g) for d, g in ev['per_graph'].items()))
    if fails:
        print('CHECK FAILED: %d fixture consistency failures' % len(fails))
        return 1
    dres = dressing_series()
    zR, zP = z_series(R.MT, 'R'), z_series(R.MT, 'P')
    st = R_SETTINGS['central']
    for evt in EVENTS:
        ek = 'archive_index_%d' % evt
        ev = rel['events'][ek]
        chart = chart_of(evt)[0]
        t = time.perf_counter()
        proc, nums, _ = r_numerators(chart, R.MT)
        BR, BdmR = born_R(proc)
        check('%s Born reproduces fixture' % ek, abs(2 * BR - ev['born_colour_summed']) <= 1e-15 * abs(2 * BR),
              '%.16e' % (2 * BR))
        check('%s numerator D-interpolation held-out d=10' % ek, max(v['heldout_rel'] for v in nums.values()) < 1e-12)
        eps = R.circle(st['K'], st['rho'])
        L = {0: {}, 1: {}}
        bad = 0
        for d in DIAGS:
            for nu in (0, 1):
                if d.startswith('BOX'):
                    # stored box Laurent series (raw) from the fixture
                    L[nu][d] = {int(j): complex(*v) for j, v in ev['stored_raw_laurent']['%s/nu%d' % (d, nu)].items()}
                    continue
                R.set_ladder(st['ladder'])
                R.SE_GRID[:] = list(st['se'])
                v, a = R.diagram_values(proc, {d: nums[d]}, eps, nu, -st['qv'], 2, st['lam'])
                bad += a[d]['bad_sign_points']
                L[nu][d] = raw_laurent(eps, v[d], nu, proc.m)
                ref = {int(j): complex(*x) for j, x in ev['stored_raw_laurent']['%s/nu%d' % (d, nu)].items()}
                dev = max(abs(L[nu][d][j] - ref[j]) / max(abs(ref[j]), 1e-300) for j in (-1, 0, 1))
                check('%s %s nu_s=%d recomputed vs fixture (rel, eps^-1..1)' % (ek, d, nu), dev < 1e-9, '%.1e' % dev)
        check('%s sign audit of the recomputed graphs' % ek, bad == 0, str(bad))
        # end-to-end replay of the two-loop boxes at one point of the central eps circle
        circ = ev['stored_raw_central_circle']
        e0 = complex(*circ['eps'][0])
        R.set_ladder(BOX_LADDER['central'])
        for d in ('BOX_A', 'BOX_B'):
            tb = time.perf_counter()
            v, a = R.diagram_values(proc, {d: nums[d]}, [e0], 1, -st['qb'], 2, st['lam'])
            ref = complex(*circ['%s/nu1' % d][0])
            dev = abs(v[d][0] - ref) / abs(ref)
            check('%s %s nu_s=1 replay at eps=%.4f%+.4fi vs fixture' % (ek, d, e0.real, e0.imag),
                  dev < 1e-10 and a[d]['bad_sign_points'] == 0, 'rel %.1e, %.0f s' % (dev, time.perf_counter() - tb))
        sample = ev['projective_check']
        for i, spec in enumerate(p_specs((evt,))):
            if spec['tag'] != 'main' or spec['nu_s'] != sample['nu_s']:
                continue
            spec.update(id=i, eps=[spec['eps'][sample['epsilon_index']]])
            r = p_task((spec, sample['sector_index']))
            reference = complex(*sample['values'][spec['diag']])
            diff = abs(complex(*r['values'][0]) - reference) / max(abs(reference), 1e-300)
            check('%s %s projective sector %d, first dressed circle point' % (ek, spec['diag'], sample['sector_index']),
                  diff < 1e-9 and r['audit']['bad_sign_points'] == 0, 'rel %.1e' % diff)
        w, G0, G1 = dipole(proc.pt, proc.ptb, proc.m)
        asm = assemble(L[0], L[1], BR, BdmR, zR, dres, G0, G1, proc.m)
        cv = class_vector(asm)
        unc = ev['class_uncertainty']
        pull = max(abs(f(cv[k]) - f(complex(*ev['class_central'][k]))) / max(unc[k][p], 1e-300)
                   for k in cv for p, f in (('re', np.real), ('im', np.imag)))
        check('%s class reassembly within quoted uncertainty' % ek, pull <= 1.0, 'max pull %.2e' % pull)
        asmP = assemble(L[0], L[1], BR, BdmR, zP, dres, G0, G1, proc.m)
        cvP = class_vector(asmP)
        dct = max(abs(cvP[k] - cv[k]) / max(abs(cv[k]), 1e-300) for k in cv if abs(cv[k]) > 1e-14)
        check('%s two counterterm closed forms agree' % ek, dct < 1e-10, '%.1e' % dct)
        for lab, r in asm['ren'].items():
            dv = r['bn_rel_dev']
            fx = ev['becher_neubert'][lab]['rel_dev']
            lim = {j: max(10 * fx[j], 1e-9) for j in ('-3', '-2', '-1', 'one_loop_-1')}
            check('%s Becher-Neubert poles %s (eps^-3, eps^-2, eps^-1; one loop)' % (ek, lab),
                  all(dv[j] <= lim[j] for j in lim) and dv['-1'] < 1e-5,
                  '%.1e %.1e %.1e  one-loop %.1e' % (dv['-3'], dv['-2'], dv['-1'], dv['one_loop_-1']))
        data = dict(LR={'central': L}, B=(BR, BdmR), dip=(G0, G1), m=proc.m, zR=zR, dres=dres, ptptb=(proc.pt, proc.ptb))
        c = controls(data, ev)
        for n, x in c.items():
            if n == 'reference_reassembly':
                continue
            if n.startswith('drop_'):
                check('%s control %s detected (BN or fixture)' % (ek, n), x['bn_max_rel_dev'] > 1e-3 or x['max_pull'] > 100,
                      'BN %.1e pull %.1e' % (x['bn_max_rel_dev'], x['max_pull']))
            elif n.startswith('heavy'):
                check('%s control heavy-decoupling factor on light CT detected' % ek,
                      x['bn_rel_dev_mu1'] > 1e-3 and x['max_pull'] > 100,
                      'BN(mu=1GeV) %.1e, BN(mu=mt) %.1e, pull %.1e' % (x['bn_rel_dev_mu1'], x['bn_rel_dev_mumt'], x['max_pull']))
            elif n.startswith('front_gamma'):
                check('%s front factor 1/Gamma(1+eps) vs e^{eps gamma}: finite RG identity' % ek,
                      x['max_pull'] < 1e-3, 'max |shift| %.1e GeV^-2, pull %.1e' % (x['max_abs_finite_shift'], x['max_pull']))
            elif n.startswith('front_ms'):
                # dropping e^{eps gamma} = rescaling mu^2 -> mu^2 e^{-gamma}; the poles of this class are mu
                # independent (Gamma' = 0), so only the fixture can see it
                check('%s control MS front factor (no e^{eps gamma}) detected (fixture)' % ek,
                      x['max_pull'] > 100, 'pull %.1e, BN %.1e (mu-independent poles: blind)' % (x['max_pull'], x['bn_rel_dev']))
            elif n.startswith('wrong_cut'):
                check('%s control wrong Coulomb sheet detected (BN)' % ek, x['bn_max_rel_dev'] > 1e-2,
                      'BN %.1e' % x['bn_max_rel_dev'])
        flipped, nbad = deformation_sign_control(evt, chart, R.MT, st)
        Lf = {0: dict(L[0]), 1: dict(L[1])}
        for nu in (0, 1):
            Lf[nu].update(flipped[nu])
        af = assemble(Lf[0], Lf[1], BR, BdmR, zR, dres, G0, G1, proc.m)
        bnf = max(af['ren'][l]['bn_rel_dev'][j] for l in af['ren'] for j in ('-1',))
        pf = max(abs(f(v) - f(complex(*ev['class_central'][k]))) / max(unc[k][p], 1e-300)
                 for k, v in class_vector(af).items() for p, f in (('re', np.real), ('im', np.imag)))
        check('%s control flipped deformation (physical cut) detected' % ek, nbad > 0 and pf > 100,
              'sign-audit points %d, BN eps^-1 %.1e, pull %.1e' % (nbad, bnf, pf))
        print('     %s replay %.1f s' % (ek, time.perf_counter() - t))
    t = time.perf_counter()
    zc = z_closed_forms()
    mvr = mvr_oracle()
    for name in ('Zm', 'Z2'):
        for route in ('R', 'P'):
            d = max(abs(zc[route][name][j] - mvr[name][j]) for j in (-2, -1, 0))
            check('%s^OS n_l (%s closed form) = Melnikov-van Ritbergen hep-ph/0005131' % (name, route), d < 1e-9,
                  '%s vs %s' % ([round(zc[route][name][j], 12) for j in (-2, -1, 0)], [round(mvr[name][j], 12) for j in (-2, -1, 0)]))
    exp = {'Zm': (-2, 5 / 3, 71 / 6 + 4 * math.pi ** 2 / 3), 'Z2': (-2, 11 / 3, 113 / 6 + 4 * math.pi ** 2 / 3)}
    for name, e in exp.items():
        check('%s^OS n_l = (%g, %s, %s)' % (name, e[0], Fraction(e[1]).limit_denominator(10), '%.12f' % e[2]),
              max(abs(mvr[name][j] - x) for j, x in zip((-2, -1, 0), e)) < 1e-12)
    zn = O.z_negative_controls()
    check('Z control: gluon power 1 at two loops changes Z_m', abs(zn['power1'][0] - exp['Zm'][2]) > 1)
    check('Z control: flipped bubble sign changes Z_m', abs(zn['sign_flip'][0] - exp['Zm'][2]) > 1)
    ward = ward_summary()
    for evt in EVENTS:
        wv = ward['evt%d' % evt]
        check('evt%d Ward: four insertions telescope to B(0)-X(k) (d=4,6,8)' % evt, wv['max_rel_resid_telescoped'] < 1e-12,
              '%.1e' % wv['max_rel_resid_telescoped'])
        check('evt%d Ward: self-energy insertion identity' % evt, wv['max_rel_resid_SE_identity'] < 1e-12)
        check('evt%d Ward control: dropped self-energy graph detected' % evt, wv['neg_drop_SE_min_rel'] > 1e-2,
              'min %.1e' % wv['neg_drop_SE_min_rel'])
        check('evt%d Ward control: full colour (C_F-C_A/2) weighting detected' % evt, wv['neg_full_colour_min_rel'] > 1e-2,
              'min %.1e' % wv['neg_full_colour_min_rel'])
    check('Ward with counterterms: longitudinal on-shell dm, Z2 vanish (power 2+eps and 2)',
          ward['longitudinal_onshell_dm_Z2_max_abs'] < 1e-30, '%.1e' % ward['longitudinal_onshell_dm_Z2_max_abs'])
    print('     oracles %.1f s' % (time.perf_counter() - t))
    print('%s: %d failures, %.1f s wall' % ('CHECK PASSED' if not fails else 'CHECK FAILED', len(fails),
                                           time.perf_counter() - t0))
    return 1 if fails else 0


def mode_point(args):
    """Reach: class at an arbitrary rational chart point (route R central + one order variant)."""
    chart = [c.strip() for c in args.chart.split(',')]
    t0 = time.perf_counter()
    try:
        mt = float(Fraction(args.mt)) if args.mt else R.MT
        proc = checked_point_process(chart, mt)
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        raise SystemExit('Invalid --point chart: %s' % exc) from exc
    dres = dressing_series()
    zR = z_series(mt, 'R')
    tasks = []
    for name in ('central', 'order'):
        st = r_box_settings(name)
        for d in DIAGS:
            for nu in (0, 1):
                tasks.append(('pt/' + name, tuple(chart), mt, d, nu, st))
    rres, _, wall = run_pool(tasks, [], args.jobs, print)
    bad_by_setting = {tag: sum(r['audit']['bad_sign_points'] for r in rres if r['label'] == 'pt/' + tag)
                      for tag in ('central', 'order')}
    audit = dict(bad_sign_points=sum(bad_by_setting.values()), bad_sign_points_by_setting=bad_by_setting,
                 integration_tasks=len(rres))
    if audit['bad_sign_points']:
        if args.out:
            with open(args.out, 'w') as f:
                json.dump(dict(status='failed_contour_sign', chart=chart, mt=mt, audit=audit), f, indent=1)
        raise SystemExit('POINT FAILED: %d bad contour-sign samples' % audit['bad_sign_points'])
    BR, BdmR = born_R(proc)
    w, G0, G1 = dipole(proc.pt, proc.ptb, proc.m)
    res = {}
    for name in ('central', 'order'):
        L = laurent_r(rres, 'pt/' + name, proc.m)
        res[name] = assemble(L[0], L[1], BR, BdmR, zR, dres, G0, G1, proc.m)
    cv, co = class_vector(res['central']), class_vector(res['order'])
    out = dict(chart=chart, mt=mt, sqrt_s=math.sqrt(proc.s), born_colour_summed=2 * BR, audit=audit,
               radial_settings={name: r_box_settings(name) for name in ('central', 'order')},
               class_central={k: cplx(v) for k, v in cv.items()},
               order_variant_abs_dev={k: [abs(np.real(co[k] - cv[k])), abs(np.imag(co[k] - cv[k]))] for k in cv},
               becher_neubert={l: r['bn_rel_dev'] for l, r in res['central']['ren'].items()},
               seconds=dict(pool_wall=wall, task_elapsed_sum=sum(r['seconds'] for r in rres),
                            task_elapsed_sum_central=sum(r['seconds'] for r in rres if r['label'].endswith('central')),
                            total=time.perf_counter() - t0, workers=args.jobs),
               environment=environment())
    if args.out:
        json.dump(out, open(args.out, 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'order_variant_abs_dev'}, indent=1))


def e(x):
    """compact signed scientific notation"""
    return '%+.10e' % x


def mode_report(args):
    """Markdown tables for the documentation, generated from a release JSON."""
    rel = json.load(open(args.release or tl_env.RELEASE))
    L = []
    w = L.append
    rows = [('bare (raw, μ² = 1 GeV²)', 'bare_two_loop'), ('UV-renormalised, μ = m_t', 'ren_two_loop_mu=mt'),
            ('UV-renormalised, μ = 1 GeV', 'ren_two_loop_mu=1GeV')]
    w('Negative powers of the UV-renormalised class are infrared poles before subtraction. '
      'In minimal Becher–Neubert subtraction Z₂ has only poles, the HV Born is ε independent, and Z₁H₁ '
      'has no light flavour in this top-line projection. The finite hard coefficient equals the UV-renormalised ε⁰.')
    for ek, ev in rel['events'].items():
        w('\n#### %s, sqrt(s) = %.1f GeV, Born ⟨B|B⟩ = %.16e GeV^-2\n' % (ek, ev['sqrt_s_GeV'], ev['born_colour_summed']))
        w('| quantity | order | Re | δ Re | Im | δ Im |')
        w('|---|---|---:|---:|---:|---:|')
        for lab, key in rows:
            for j in (-3, -2, -1, 0):
                k = '%s/eps^%d' % (key, j)
                v, u = ev['class_central'][k], ev['class_uncertainty'][k]
                w('| %s | ε^%d | %s | %.1e | %s | %.1e |' % (lab, j, e(v[0]), u['re'], e(v[1]), u['im']))
        w('')
        w('| Becher-Neubert | route | ε^-2 rel. dev. | ε^-1 rel. dev. | one-loop ε^-1 rel. dev. | ε^-3 / pred(ε^-2) |')
        w('|---|---|---:|---:|---:|---:|')
        for lab, b in ev['becher_neubert'].items():
            for route, key in (('R', 'rel_dev'), ('P', 'projective_rel_dev')):
                d = b[key]
                w('| %s | %s | %.1e | %.1e | %.1e | %.1e |' % (lab, route, d['-2'], d['-1'], d['one_loop_-1'], d['-3']))
        w('')
        w('Uncertainty budget, finite parts (absolute GeV^-2, Re / Im):\n')
        w('| source | bare ε^0 | μ = m_t ε^0 | μ = 1 GeV ε^0 |')
        w('|---|---|---|---|')
        for name in ev['deviations']:
            dv = ev['deviations'][name]
            cells = []
            for key in ('bare_two_loop', 'ren_two_loop_mu=mt', 'ren_two_loop_mu=1GeV'):
                z = dv['%s/eps^0' % key]
                cells.append('%.1e / %.1e' % (abs(z[0]), abs(z[1])))
            w('| %s | %s |' % (name, ' | '.join(cells)))
        w('')
        w('Per graph, bare two-loop ε^0 (raw, μ^2 = 1 GeV^2), g_{μν}-dressed fragments, NOT gauge invariant:\n')
        w('| native | chain | full colour | C_F part (in class) | abs(P − R) | −C_A/2 remainder (outside class) |')
        w('|---|---|---|---|---|---|')
        for d, g in ev['per_graph'].items():
            c = g['bare_two_loop_CF_part']['0']
            dd = g['route_P_minus_R_two_loop']['0']
            rem = g.get('minus_CA_over_2_remainder_bare_two_loop', {}).get('0')
            w('| %s | %s | %s | %s %s i | %.1e | %s |' % (
                g['native'], d, g['full_qcd_colour'], e(c[0]), e(c[1]), math.hypot(*dd),
                ('%s %s i' % (e(rem[0]), e(rem[1]))) if rem else '—'))
        w('')
        w('Relative shifts of the dressed bare two-loop box ε⁰ from the radial central value\n')
        w('| dressed box | radial λ = 2 | radial q = 7 | radial ladder depth 8 | radial ε-circle variation | projective − radial |')
        w('|---|---:|---:|---:|---:|---:|')
        for d, shifts in ev['dressed_box_finite_relative_deviations'].items():
            values = [shifts[k] for k in ('R_deform', 'R_order', 'R_ladder', 'R_cycle', 'P_minus_R')]
            w('| %s (%s) | %s |' % (NATIVE[d], d, ' | '.join('%.2e' % x for x in values)))
        w('')
        w('Deliberate variations and the front-factor identity\n')
        w('| control | result |')
        w('|---|---|')
        for n, c in ev['negative_controls'].items():
            w('| %s | %s |' % (n, ', '.join('%s %.2g' % (k, v) if isinstance(v, float) else '%s %s' % (k, v) for k, v in c.items())))
    print('\n'.join(L))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='mode', required=True)
    sub.add_parser('check')
    f = sub.add_parser('full')
    f.add_argument('--out', required=True)
    f.add_argument('-j', '--jobs', type=int, default=32)
    f.add_argument('--resume', action='store_true', help='continue an interrupted run in --out from tasks.jsonl')
    p = sub.add_parser('publish')
    p.add_argument('run')
    q = sub.add_parser('point')
    q.add_argument('--chart', required=True, help='h,s,t13,t14,t23,t24 as exact rationals (units of m_t^2)')
    q.add_argument('--mt', default=None, help='top mass in GeV (rational allowed), default 173.3')
    q.add_argument('-j', '--jobs', type=int, default=16)
    q.add_argument('--out', default=None)
    an = sub.add_parser('analyse')
    an.add_argument('run')
    an.add_argument('--out', required=True)
    rp = sub.add_parser('report')
    rp.add_argument('release', nargs='?', default=None)
    if len(sys.argv) > 1 and sys.argv[1] in ('--check', '--full', '--point', '--report', '--publish', '--analyse'):
        sys.argv[1] = sys.argv[1][2:]        # accept the flag spelling, e.g. `tl_release.py --check`
    args = ap.parse_args()
    if args.mode == 'check':
        sys.exit(mode_check(args))
    if args.mode == 'full':
        mode_full(args)
    elif args.mode == 'publish':
        mode_publish(args)
    elif args.mode == 'point':
        mode_point(args)
    elif args.mode == 'analyse':
        mode_analyse(args)
    elif args.mode == 'report':
        mode_report(args)


if __name__ == '__main__':
    main()
