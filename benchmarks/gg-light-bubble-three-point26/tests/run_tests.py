#!/usr/bin/env python3
"""Tests of the shipped integrator code (numpy + mpmath; single thread).

    uv run --no-project --with numpy==2.5.5 --with mpmath --with sympy python -B tests/run_tests.py   # reference
    python3 -B tests/run_tests.py            # run, compare with fixtures/geometry.json and fixtures/integrator-control.json
    python3 -B tests/run_tests.py --write    # rewrite those two fixtures

1. geometry (all 26 triangles, no integration):
   - geometry kind and breakpoints of integ_x0 equal those of the released runs;
   - F4: the d12 = m_t^2 replacement by the momentum identity (integ_x0.stable_quad) against the producer's former
     1e-12 tolerance rule (reproduced below as `tolerance_rule_quad`): both fire on exactly D0846 and D0848, and the
     Q(t) coefficients are identical bit for bit for all 26 graphs, so no released number changes;
   - literal causal side: max Im F/|F| <= 0 on the integ_x0 point set (grid t3).
2. integer-power control (gluon power exactly 1) against COLLIER (fixtures/integer-power-control.json), grid t3:
   - D1073 (both loop tops off shell): integ_x0 passes at 1e-15; the fixed rotation of the public algorithm
     (integ_ext.oneloop2) fails (S = sum x_i L'_i changes sign inside the simplex);
   - D0433 (one top off shell): integ_x0 and the fixed rotation both pass (the public algorithm is not off by 1e-8, F1).
   The producer's pointwise-rotation variant is not shipped; its numbers are quoted from the review record.
   The D1073 integ_x0 value sits at the binary64 floor: numpy 2.5.5 (the environment of the producer and the review)
   reproduces the recorded 9.96e-16 bit for bit; numpy 2.5.2 gives 1.02e-15 (summation order), i.e. the 1e-15 bound
   is met only in the reference environment (see README).
3. rerun: metric and longitudinal parts of all 26 triangles at grid t3 (circle K24) with the shipped code, against the
   released run records: identical up to floating-point summation order."""
import json, gzip, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(PKG, 'code'))
import numpy as np                       # noqa: E402
import compute as CP                     # noqa: E402
import integ, integ_ext, integ_x0        # noqa: E402

FIX = os.path.join(PKG, 'fixtures')


def load(name):
    p = os.path.join(FIX, name)
    return json.load(gzip.open(p, 'rt')) if p.endswith('.gz') else json.load(open(p))


def tolerance_rule_quad(geo, snap=1e-12):
    """the producer's former rule (reference copy for the F4 before/after comparison only)"""
    from dirac import mdot
    o = geo.off; p = 1 - o
    d = geo.rvecs[0] - geo.rvecs[1]
    d12 = float(mdot(d, d))
    snapped = None
    for mm in set(float(m) ** 2 for m in geo.masses if m > 0):
        if abs(d12 - mm) < snap * mm:
            snapped = dict(d12_raw=d12, d12=mm); d12 = mm
    mo2, mp2 = float(geo.masses[o]) ** 2, float(geo.masses[p]) ** 2
    return np.array([d12, mo2 - mp2 - d12, mp2]), snapped


def rel_vs(L, V):
    out = {}
    for k in ('-1', '0'):
        den = abs(V['0']) if (k == '-1' and abs(V['-1']) < 1e-12 * abs(V['0'])) else abs(V[k])
        out[k] = float(abs(L[int(k)] - V[k]) / den)
    return out


def geometry_tests(runs):
    res, identical = {}, True
    for n, r in sorted(runs['triangles'].items()):
        S = CP.GSetup(n)
        geo, kind, off = S.geometry()
        cq_new, sn_new = integ_x0.stable_quad(geo)
        cq_old, sn_old = tolerance_rule_quad(geo)
        same = bool(np.array_equal(cq_new, cq_old)) and bool(sn_new) == bool(sn_old)
        identical = identical and same
        ts, typ, cq, cs = integ_x0.breakpoints(geo)
        breaks = [[float(t), typ.get(t)] for t in ts]
        T, X0, Wt, sg = integ_x0.points_n2(geo, CP.TRI_GRIDS['t3'])[:4]
        F = np.polyval(cq, T) + X0 * np.exp(1j * CP.CONTOUR['phi'] * sg) * (cs[0] * T + cs[1])
        res[n] = dict(kind=kind, kind_equals_release=kind == r['geometry']['kind'],
                      breaks_equal_release=breaks == r['breakpoints'],
                      rcoefs=[list(c) for c in geo.rcoefs], rvecs=[[float(x) for x in v] for v in geo.rvecs],
                      identity_rule=sn_new, tolerance_rule=sn_old, Q_coefficients_identical=same,
                      max_ImF_over_absF_t3=float(np.max(F.imag / np.abs(F))))
    return res, identical


def integrator_tests(runs, ip):
    out = {}
    for n in ('D1073', 'D0433'):
        S = CP.GSetup(n)
        geo, kind, off = S.geometry()
        tab = S.tab('metric')
        e = S.eps('K24')
        npts = CP.TRI_GRIDS['t3']
        V = {k: complex(*v) for k, v in ip['graphs'][n]['collier'].items()}
        t0 = time.time()
        I, d = integ_x0.oneloop_n2(geo, tab, 1, e, npts=npts, phi=CP.CONTOUR['phi'], return_diag=True, eps_in_nu0=False)
        Lx = integ.laurent(e, np.asarray(I), -4, 2)
        tx = time.time() - t0
        rec = {k: complex(*v) for k, v in runs['triangles'][n]['int']['int_t3'].items()}
        same = max(abs(Lx[int(k)] - rec[k]) / abs(rec['0']) for k in ('-2', '-1', '0', '1'))
        g2 = integ_ext.Geometry2(S.g.rvecs, [S.m] * len(S.g.rvecs), geo.off, S.m)
        t0 = time.time()
        I2, d2 = integ_ext.oneloop2(g2, tab, 1, e, npts=npts, lam=CP.CONTOUR['lam'], phi=CP.CONTOUR['phi'],
                                    return_diag=True, eps_in_nu0=False)
        Lf = integ.laurent(e, np.asarray(I2), -4, 2)
        tf = time.time() - t0
        # sign of S = sum x_i L'_i on the deformed point set of the fixed rotation (public point map)
        T, U, Y, W = integ.points(g2, npts, 3, 3)
        tt, uu, J = integ.deform(g2, T, U, CP.CONTOUR['lam'], abs(g2.Lp) + g2.m ** 2 + max(abs(g2.G).max(), 1.0), 'exact')
        x = g2.x_of(tt, uu)
        Sneg = float(np.mean(sum(x[i] * g2.L[i] for i in range(g2.n)).real < 0))
        out[n] = dict(geometry_kind=kind, L_prime=[float(x) for x in geo.L],
                      x0=dict(rel_vs_collier=rel_vs(Lx, V), max_ImF_over_absF=float(d['max_ImF_over_absF']), seconds=round(tx, 1)),
                      fixed_rotation=dict(rel_vs_collier=rel_vs(Lf, V), max_ImF_over_absF=float(d2['max_ImF_over_absF']),
                                          S_negative_fraction=Sneg, seconds=round(tf, 1)),
                      x0_equals_released_run_rel=float(same))
    return out


def rerun_tests(runs):
    out = {}
    for n in sorted(runs['triangles']):
        S = CP.GSetup(n)
        geo, kind, off = S.geometry()
        e = S.eps('K24')
        row = {}
        for comp, nu in (('metric', 1), ('long', 2)):
            I, d = S.oneloop(geo, kind, S.tab(comp), nu, e, CP.TRI_GRIDS['t3'], CP.CONTOUR['lam'], CP.CONTOUR['phi'])
            L = CP.lau(e, S.val(e, I))
            ref = runs['triangles'][n]['tri']['%s_t3' % comp]
            sc = max(abs(complex(*ref[k])) for k in ('-2', '-1', '0'))
            row[comp] = max(abs(complex(*L[k]) - complex(*ref[k])) for k in ('-2', '-1', '0', '1')) / sc
        out[n] = row
    return out


def main():
    write = '--write' in sys.argv
    runs = load('runs.json.gz'); ip = load('integer-power-control.json')
    t0 = time.time()
    geo, identical = geometry_tests(runs)
    t1 = time.time()
    ictl = integrator_tests(runs, ip)
    t2 = time.time()
    rer = rerun_tests(runs)
    t3 = time.time()
    review = load('review-integrator-reproduction.json')
    env = dict(numpy=np.__version__, python=sys.version.split()[0])
    g = dict(schema='gg-light-bubble-three-point26/geometry/1', environment=env,
             note='written by tests/run_tests.py: integ_x0 geometry of the 26 triangles, F4 before/after (identity rule '
                  'vs the former 1e-12 tolerance rule) and the literal causal side on the t3 point set',
             Q_coefficients_identical_old_vs_new_rule=identical, graphs=geo)
    c = dict(schema='gg-light-bubble-three-point26/integrator-control/1', environment=env,
             note='written by tests/run_tests.py: integer-power control (gluon power 1) at grid t3 against COLLIER',
             runs=ictl,
             review_record_pointwise_rotation={k: dict(rel_vs_collier=v['runs']['auto']['rel_vs_collier'],
                                                       max_ImF_over_absF=v['runs']['auto']['max_ImF_over_absF'],
                                                       flipped_rotation_points=v['runs']['auto']['flipped_rotation_points'])
                                               for k, v in review['records'].items()},
             rerun_t3_vs_released_runs=rer)
    checks = {
        'kinds_and_breaks_equal_release': all(v['kind_equals_release'] and v['breaks_equal_release'] for v in geo.values()),
        'F4_identity_fires_on_D0846_D0848_only': sorted(k for k, v in geo.items() if v['identity_rule']) == ['D0846', 'D0848'],
        'F4_same_set_as_tolerance_rule': all(bool(v['identity_rule']) == bool(v['tolerance_rule']) for v in geo.values()),
        'F4_Q_coefficients_identical': identical,
        'C7_literal_ImF_le_0_t3': max(v['max_ImF_over_absF_t3'] for v in geo.values()) <= 1e-12,
        'D1073_x0_passes_1e-15': ictl['D1073']['x0']['rel_vs_collier']['0'] <= 1e-15,
        'D1073_fixed_rotation_fails': ictl['D1073']['fixed_rotation']['rel_vs_collier']['0'] > 1e-7,
        'D0433_fixed_rotation_passes': ictl['D0433']['fixed_rotation']['rel_vs_collier']['0'] <= 1e-13,
        'x0_reproduces_released_int_runs': all(v['x0_equals_released_run_rel'] <= 1e-14 for v in ictl.values()),
        'rerun_t3_reproduces_released_runs': max(max(v.values()) for v in rer.values()) <= 1e-13,
    }
    for k, v in checks.items():
        print('%-42s %s' % (k, 'PASS' if v else 'FAIL'))
    print('D1073 eps^0 rel vs COLLIER: integ_x0 %.2e, fixed rotation %.2e; D0433: integ_x0 %.2e, fixed %.2e'
          % (ictl['D1073']['x0']['rel_vs_collier']['0'], ictl['D1073']['fixed_rotation']['rel_vs_collier']['0'],
             ictl['D0433']['x0']['rel_vs_collier']['0'], ictl['D0433']['fixed_rotation']['rel_vs_collier']['0']))
    print('rerun t3 worst rel %.2e; seconds: geometry %.0f, integrators %.0f, rerun %.0f'
          % (max(max(v.values()) for v in rer.values()), t1 - t0, t2 - t1, t3 - t2))
    ok = all(checks.values())
    if write:
        json.dump(g, open(os.path.join(FIX, 'geometry.json'), 'w'), indent=1)
        json.dump(c, open(os.path.join(FIX, 'integrator-control.json'), 'w'), indent=1)
        print('wrote fixtures/geometry.json and fixtures/integrator-control.json')
    else:
        old_g = load('geometry.json'); old_c = load('integrator-control.json')
        same_sets = (old_g['Q_coefficients_identical_old_vs_new_rule'] == identical and
                     {k: bool(v['identity_rule']) for k, v in old_g['graphs'].items()} ==
                     {k: bool(v['identity_rule']) for k, v in geo.items()})
        print('fixtures agree with this run (rule sets; numbers within the checks above):', same_sets)
        ok = ok and same_sets
    print('TESTS: %s' % ('PASS' if ok else 'FAIL'))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
