"""R-PSD export (WP6 pilot): host integrand of a q qbar pentagon graph for pySecDec.

Numerator: my Clifford numerator (ctrl_pb.fit_numerator, imported unchanged; polynomial in kbar and mu^2, degree 2 in
d - 4), re-expressed by an exact least-squares change of basis in T = prod_i (k.p_i)^e_i (k^2)^j, rank <= 3, with
k^2 = kbar^2 - mu^2 (D-dimensional) and k.p_i = kbar.p_i; eps-polynomial coefficients c_{T,n} = (-2)^n C_{T,n}
((d - 4)^n = (-2 eps)^n).  Propagators: the builder's (k + q_j)^2 - m_j^2 with q_j written as integer combinations
of p1..p4 (checked).  Powers: all 1 ('int'), or one line at 1+eps ('metric' of D107..D110: the dressed gluon;
'selfq' of D420/D421: the light-quark line of the D107/D108 one-loop diagram).
Usage: python -B export.py GRAPH EVENT KINDS OUTPREFIX   GRAPH: D107|D108 (one-loop diagram), KINDS: comma list of int|gluon|quark
"""
import itertools, json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WD = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(WD, 'src'))
sys.path.insert(0, os.path.join(WD, 'kernel'))
import amp_pb as A          # noqa: E402  (unchanged)
import run_pb as R          # noqa: E402  (unchanged; event(), routes())
import ctrl_pb as C         # noqa: E402  (unchanged; numerator_fn, fit_numerator)

ETA = np.diag([1.0, -1.0, -1.0, -1.0])


def dot(a, b):
    return float(a @ ETA @ b)


def kp_terms(rank=3):
    out = []
    for j in range(rank // 2 + 1):
        for r in range(rank - 2 * j + 1):
            for e in itertools.product(range(r + 1), repeat=4):
                if sum(e) == r:
                    out.append((tuple(e), j))
    return out


def change_basis(fit, K, seed=7):
    """C[p](kbar) + mu^2 E[p](kbar)  ->  sum_T c_T,p T(k.p, k^2), exact; returns coefficients and the max residual."""
    ps = [np.asarray(K[x], float) for x in ('p1', 'p2', 'p3', 'p4')]
    terms = kp_terms(3)
    rng = np.random.default_rng(seed)
    scale = np.sqrt(abs(dot(ps[0] + ps[1], ps[0] + ps[1])))
    npts = 3 * len(terms)
    X, Y = [], [[] for _ in range(3)]
    for _ in range(npts):
        kb = rng.normal(size=4) * scale
        mu2 = float(rng.uniform(0.01, 1.0)) * scale ** 2
        y = [dot(kb, p) / scale ** 2 for p in ps]
        k2 = (dot(kb, kb) - mu2) / scale ** 2
        X.append([np.prod([y[i] ** e[i] for i in range(4)]) * k2 ** j for e, j in terms])
        for p in range(3):
            v = sum(fit['C'][p][mi] * np.prod([kb[i] ** e[i] for i in range(4)]) for mi, e in enumerate(fit['mons']))
            v += mu2 * sum(fit['E'][p][mi] * np.prod([kb[i] ** e[i] for i in range(4)]) for mi, e in enumerate(fit['mmons']))
            Y[p].append(v)
    X = np.array(X, complex)
    coef, res = [], []
    for p in range(3):
        y = np.array(Y[p])
        sol = np.linalg.lstsq(X, y, rcond=None)[0]
        res.append(float(np.max(np.abs(X @ sol - y)) / (np.max(np.abs(y)) + 1e-300)))
        # undo the scaling: T(y/s^2, k2/s^2) = T(y,k2) / s^(2 (sum e + j))
        # FIXED 06:5xZ: each k.p and each k^2 factor carries s^2, so the weight is s^(2(sum e + j)); the exports in runs/export
        # were written with s^(2(sum e + 2j)) and are corrected by fix_export.py (runs/export-fixed)
        coef.append(np.array([c / scale ** (2 * (sum(e) + j)) for c, (e, j) in zip(sol, terms)]))
    return terms, coef, res


def int_coeffs(q, ps):
    M = np.array(ps).T
    c = np.linalg.lstsq(M, q, rcond=None)[0]
    ci = np.round(c).astype(int)
    assert np.max(np.abs(M @ ci - q)) < 1e-9 * (1 + np.max(np.abs(q))), (q, c)
    return [int(x) for x in ci]


def main(g, ev, kinds, outpre):
    t0, c0 = time.time(), time.process_time()
    P, m = R.event(ev)
    b = A.build(R.routes()[g], P, m, 'int')
    K = b['K']
    ps = [np.asarray(K[x], float) for x in ('p1', 'p2', 'p3', 'p4')]
    fit = C.fit_numerator(b)
    terms, coef, res = change_basis(fit, K)
    for kind in kinds.split(','):
        write(g, ev, kind, outpre + '-' + kind + '.json', b, m, K, ps, fit, terms, coef, res, t0, c0)


def write(g, ev, kind, out, b, m, K, ps, fit, terms, coef, res, t0, c0):
    props = []
    for p in b['props']:
        n, a = 1, 0
        if kind == 'gluon' and p['label'] == 'C_dressed':
            a = 1
        if kind == 'quark' and p['label'].startswith('B_light'):
            a = 1
        props.append(dict(label=p['label'], coeffs=int_coeffs(np.asarray(p['q'], float), ps), m2=float(p['m'] ** 2), power=[n, a]))
    assert sum(p['power'][1] for p in props) == (0 if kind == 'int' else 1)
    num = []
    for t, (e, j) in enumerate(terms):
        poly = [(-2) ** n * coef[n][t] for n in range(3)]
        num.append(dict(kp=list(e), kk=j, eps_poly=[[float(z.real), float(z.imag)] for z in poly]))
    gram = [[dot(a_, b_) for b_ in ps] for a_ in ps]
    rec = dict(graph=g, event=ev, kind=kind, route='R-PSD export', mt2=float(m * m), gram=gram, props=props, numerator=num,
               pref=[float(np.real(b['pref'])), float(np.imag(b['pref']))],
               fit=dict(fit_residual=fit['fit_residual'], polynomial_checks={str(k): v for k, v in fit['polynomial_checks'].items()},
                        change_of_basis_residual=res, n_terms=len(terms)),
               cpu_s=time.process_time() - c0, wall_s=time.time() - t0)
    with open(out, 'x') as f:
        json.dump(rec, f, indent=1)
    print(out, 'terms', len(terms), 'fit', fit['fit_residual'], fit['polynomial_checks'], 'basis', res, 'cpu %.0f' % rec['cpu_s'])


if __name__ == '__main__':
    main(*sys.argv[1:5])
