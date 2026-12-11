"""Thin pySecDec 1.6.6 driver (package generation only; no values): one-loop box family with masses (1, 1, 0, 0) (m_t = 1),
propagators k^2 - 1, (k+q1)^2 - 1, (k+q2)^2, (k+q3)^2 with q_j = r_j - r_0 (loop momentum shifted by r_0), integrals
  I[n0..n3] = int d^Dk/(i pi^(D/2)) prod_a (K_a - r0_a)^(n_a) / (D0 D1 D2 D3),   K_a = k.v_a = a-th contravariant component
(v_a . v_b = diag(1,-1,-1,-1); q_j . v_a = qja = component a of q_j; r0_a = component a of r_0), i.e. the monomial in the
components of the unshifted loop momentum used by my numerator fit. Invariants s_ij = (r_i - r_j)^2 with the snapped exact zeros
imposed symbolically: pattern A: s13 = 1, s23 = 0; pattern B: additionally s01 = 0.
j = 0: D = 4 - 2 eps through eps^3; j = 1: D = 6 - 2 eps through eps^2 (I^(1)_D = -eps I_{D+2}).
usage: psd_gen.py <A|B> <0|1> [max_rank] [monomial filter n0n1n2n3,...] -> psd/box<P>j<j>/"""
import sys, os, itertools, sympy as sp
import pySecDec as psd
pat, j = sys.argv[1], int(sys.argv[2]); maxr = int(sys.argv[3]) if len(sys.argv) > 3 else (3 if j == 0 else 1)
only = sys.argv[4].split(',') if len(sys.argv) > 4 else None
monos = [m for r in range(maxr + 1) for m in itertools.product(range(r + 1), repeat=4) if sum(m) == r]
monos = sorted(set(monos), key=lambda m: (sum(m), [-x for x in m]))
if only: monos = [m for m in monos if ''.join(map(str, m)) in only]
inv = {'s13': '1', 's23': '0'}
if pat == 'B': inv['s01'] = '0'
S = lambda n: inv.get(n, n)
rules = [('q1*q1', S('s01')), ('q2*q2', S('s02')), ('q3*q3', S('s03')),
         ('q1*q2', f"({S('s01')}+{S('s02')}-({S('s12')}))/2"), ('q1*q3', f"({S('s01')}+{S('s03')}-({S('s13')}))/2"), ('q2*q3', f"({S('s02')}+{S('s03')}-({S('s23')}))/2")]
for a in range(4):
    for b in range(4): rules.append((f'v{a}*v{b}', '1' if a == b == 0 else ('-1' if a == b else '0')))
    for i in (1, 2, 3): rules.append((f'q{i}*v{a}', f'q{i}{a}'))
params = [p for p in ('s01', 's02', 's03', 's12') if p not in inv] + [f'q{i}{a}' for i in (1, 2, 3) for a in range(4)] + [f'r0{a}' for a in range(4)]
K = sp.symbols('K0:4'); R0 = sp.symbols('r00 r01 r02 r03')
def numerator(m):
    poly = sp.expand(sp.Mul(*[(K[a] - R0[a]) ** m[a] for a in range(4)]))
    terms = []
    for mon, c in sp.Poly(poly, *K).terms():
        idx = 0; fac = []
        for a, p in enumerate(mon):
            for _ in range(p): idx += 1; fac.append(f'k(mu{idx})*v{a}(mu{idx})')
        terms.append('(' + str(c) + ')' + ''.join('*' + f for f in fac))
    return ' + '.join(terms) if terms else '1'
props = ['(k)**2 - 1', '(k+q1)**2 - 1', '(k+q2)**2', '(k+q3)**2']
name = f'box{pat}j{j}'; dim = '4-2*eps' if j == 0 else '6-2*eps'; order = (3 if j == 0 else 2) - (1 if pat == 'B' else 0)
gens = []
for m in monos:
    li = psd.loop_integral.LoopIntegralFromPropagators(props, ['k'], external_momenta=['q1', 'q2', 'q3', 'v0', 'v1', 'v2', 'v3'],
        Lorentz_indices=['mu1', 'mu2', 'mu3'], numerator=numerator(m), replacement_rules=rules, regulators=['eps'], dimensionality=dim)
    gens.append(psd.LoopPackage(f'I{"".join(map(str, m))}', li, requested_orders=[order], real_parameters=params, contour_deformation=True, decomposition_method='geometric'))
os.makedirs('psd', exist_ok=True); os.chdir('psd')
psd.code_writer.sum_package(name, gens, regulators=['eps'], requested_orders=[order], real_parameters=params,
                            form_executable=None, processes=int(os.environ.get('PSD_PROCS', '8')))
print('generated', name, len(monos), 'integrals', [''.join(map(str, m)) for m in monos], 'params', params)
