"""D0453 off-shell tensor and its two invariant projections, using SymPy.

Run without a reduction to emit the signed targets for two_loop_massless_targets.
Pass that program's JSON as argv[1] to reduce the four cubic Yang–Mills vertices.
"""
import itertools
import gzip
import json
import sys
from pathlib import Path

import sympy as sp


d, s = sp.symbols("d s")
z = sp.symbols("z0:5")
k, l, q = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def diff(a, b):
    return tuple(x - y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


# K=−l_native, L=−k_native−l_native. All three momenta enter each vertex.
# The same slot ordering is used for the structure constants.
vertices = [
    (("i", "j", "k"), (diff(l, k), k, neg(l))),
    (("i", "m", "n"), (diff(k, l), diff(q, k), diff(l, q))),
    (("a", "j", "m"), (q, neg(k), diff(k, q))),
    (("b", "k", "n"), (neg(q), l, diff(q, l))),
]
gram = [
    [z[0], (z[0] + z[2] - z[4]) / 2, (z[0] + s - z[1]) / 2],
    [(z[0] + z[2] - z[4]) / 2, z[2], (z[2] + s - z[3]) / 2],
    [(z[0] + s - z[1]) / 2, (z[2] + s - z[3]) / 2, s],
]


def inner(v, w):
    return sum(v[i] * gram[i][j] * w[j] for i in range(3) for j in range(3))


def tensor_projection(longitudinal):
    terms = []
    for choice in itertools.product(range(3), repeat=4):
        labels = "abijkmn"
        roots = {v: v for v in labels}

        def root(a):
            while roots[a] != a:
                a = roots[a]
            return a

        def equal(a, b):
            roots[root(a)] = root(b)

        momenta = []
        for n, (indices, momenta_in) in zip(choice, vertices):
            r, t = (n + 1) % 3, (n + 2) % 3
            equal(indices[n], indices[r])
            momenta.append((indices[t], diff(momenta_in[n], momenta_in[r])))
        if longitudinal:
            momenta.extend([("a", q), ("b", q)])
        else:
            equal("a", "b")
        groups = {root(label): [] for label in labels}
        for index, momentum in momenta:
            groups[root(index)].append(momentum)
        assert all(len(group) in (0, 2) for group in groups.values())
        terms.append(sp.prod(inner(*group) if group else d for group in groups.values()))
    return sp.Poly(sum(terms), *z, s)


def component_test(dim, traces):
    # Independent finite-dimensional Euclidean contraction, using integer
    # components at nonsingular momenta so the scalar identities are exact.
    basis = [
        [((3 * n + 2) % 7) - 2 for n in range(dim)],
        [((2 * n + 3) % 5) - 3 for n in range(dim)],
        [((n * n + 3 * n + 1) % 11) - 4 for n in range(dim)],
    ]

    def components(w):
        return [sum(x * u[i] for x, u in zip(w, basis)) for i in range(dim)]

    def square(v):
        return sum(x * x for x in v)

    def vertex(momenta):
        p, r, t = map(components, momenta)
        return [[[
            (p[k] - r[k] if i == j else 0)
            + (r[i] - t[i] if j == k else 0)
            + (t[j] - p[j] if k == i else 0)
            for k in range(dim)] for j in range(dim)] for i in range(dim)]

    a, b, c, e = [vertex(m) for _, m in vertices]
    gval, qval = 0, 0
    for i, j, u in itertools.product(range(dim), repeat=3):
        if not a[i][j][u]:
            continue
        for m, n in itertools.product(range(dim), repeat=2):
            coefficient = a[i][j][u] * b[i][m][n]
            if not coefficient:
                continue
            gval += coefficient * sum(c[v][j][m] * e[v][u][n] for v in range(dim))
            qval += coefficient * sum(x * row[j][m] for x, row in zip(basis[2], c)) * sum(
                x * row[u][n] for x, row in zip(basis[2], e)
            )
    den = [square(components(v)) for v in [k, diff(k, q), l, diff(l, q), diff(k, l)]]
    exact = [x.as_expr().subs(dict(zip([d, s, *z], [dim, square(basis[2]), *den])))
             for x in traces]
    assert [gval, qval] == exact
    return {"dimension": dim, "metric_trace": gval, "momentum_contraction": qval}


def rows(poly, degree):
    out = {}
    for exponents, a in poly.terms():
        assert sum(exponents) == degree
        powers = tuple(1 - n for n in exponents[:-1])
        out[powers] = out.get(powers, 0) + a
    return out


def table_polynomial(r):
    def poly(coefficients):
        return sum(sp.Rational(x) * d**i for i, x in enumerate(coefficients))
    return poly(r["numerator"]) / poly(r["denominator"])


def analytic_signed_integral(powers):
    """Coefficients of P and U=S/s at s=1, from sequential bubble integration."""
    a, b, c, f, e = powers
    if min(powers) > 0:
        assert powers == (1,) * 5
        # The connected corner follows from ∂_K·(K−L), and a second
        # triangle recurrence for the two pinches with a raised edge.
        return (-2 * (d - 3) / (d - 4),
                2 * (3*d - 8) * (3*d - 10) / (d - 4)**2)
    if e <= 0:
        if min(a, b, c, f) <= 0:
            return (0, 0)
        n = -e
        # Every explicit K² or L² numerator pinches a scaleless bubble.
        # A traceless rank-n moment then has only its leading (q·L)^n
        # term. Integrating L sets q·L=1/2 since q²=1.
        leading = [1, 1, d/(d - 1), (d + 2)/(d - 1)]
        return (sp.Rational(-1, 2)**n * leading[n], 0)
    assert e == 1
    if max(a,b) <= 0 or max(c,f) <= 0:
        return (0,0)
    if a > 0 and b > 0:
        a, b, c, f = c, f, a, b
    if a <= 0:
        a, b, c, f = b, a, f, c
    if f <= 0:
        return (0,0)
    assert a == f == 1 and b <= 0
    # Integrate K² and (K−L)². In a tensor numerator K² pinches a
    # one-propagator subloop. The remaining symmetric traceless moments
    # of (2 K·q)^n are fixed by 2 K·L=L² modulo these pinches.
    x = sp.Symbol("x")
    h = (x + 1)/2  # L·q; (L−q)² cancels the last outer denominator.
    moments = [1, h, (d*h*h-x)/(d-1), ((d+2)*h**3-3*x*h)/(d-1)]
    degree = -b
    residual = sum(sp.binomial(degree,n)*(-1)**n*moments[n] for n in range(degree+1))
    # After the first integration only B(L²)/(L−q)² remains. Ratios of
    # the second, fractional-index bubble follow from
    # G(α−1,1)/G(α,1)=(1−α)/(d−α−1) with α=2−d/2.
    alpha = 2-d/2

    def moment_ratio(n):
        if n < 0:
            return 1/sp.prod((1-alpha-i)/(d-alpha-i-1) for i in range(1,-n+1))
        return sp.prod((1-alpha+i)/(d-alpha+i-1) for i in range(n))

    return (0,sp.factor(sum(coef*moment_ratio(n-c)
                            for (n,),coef in sp.Poly(residual,x).terms())))


def reduced_weights(g, longitudinal, raw):
    result = {}
    for i,column in enumerate(["P", "S_over_s"]):
        rg = sum(w * raw[n][i] for n, w in g.items())
        rl = sum(w * raw[n][i] for n, w in longitudinal.items())
        result[column] = {
            "W_T": str(sp.factor((rg - rl) / (d - 1))),
            "W_L": str(sp.factor(rl)),
        }
    return result


def signed_weights(g, longitudinal):
    return [{
        "powers": n,
        "metric_trace_at_s_1": str(sp.factor(g.get(n, 0))),
        "momentum_contraction_at_s_1": str(sp.factor(longitudinal.get(n, 0))),
    } for n in sorted(g.keys() | longitudinal.keys())]


def euclidean_series(integrated):
    """Laurent coefficients of the invariant scalar including exp(2γε)."""
    ep=sp.Symbol("epsilon")
    # Exact massless bubble/sunset gamma integrals at −s=μ²=1. For the
    # finite term the two spurious poles require the logarithm through ε³.
    def master(leading, power, log_n):
        a=[leading]
        for n in range(1,4):
            a.append(sum(k*log_n(k)*a[n-k] for k in range(1,n+1))/n)
        return sum(c*ep**(power+n) for n,c in enumerate(a))
    def zeta(n):
        return sp.zeta(n) if n>1 else 0
    p=master(sp.Integer(1),-2,lambda n: sp.Rational(2,n)*(2**n+((-1)**n+2-2**n)*zeta(n)))
    u=master(sp.Rational(-1,4),-1,lambda n:(2**n+sp.Rational(3,2)**n+3**n+((-2)**n+3-3**n)*zeta(n))/n)
    result={}
    for projection in ["W_T","W_L"]:
        a,b=[sp.sympify(integrated[c][projection],locals={"d":d}).subs(d,4-2*ep) for c in ["P","S_over_s"]]
        v=sp.expand(sp.series(a,ep,0,3).removeO()*p+sp.series(b,ep,0,2).removeO()*u)
        result[projection]={str(n):str(sp.factor(v.coeff(ep,n))) for n in range(-3,1)}
        assert result[projection]["-3"]=="0"
    return result


def main():
    traces = [tensor_projection(False), tensor_projection(True)]
    checks = [component_test(dim, traces) for dim in [4, 6, 9]]
    g, longitudinal = rows(traces[0], 2), rows(traces[1], 3)
    # D0042 has directed ghost edges (7,8,11,12)=(K,K−q,L,L−q)
    # and internal gluon 10=(K−L). Differentiating the antighost gives
    # K_a (L−q)_b [L·(K−q)] before colour and the ghost-loop sign.
    ghost_scalar = inner(l, diff(k, q))
    ghost_metric = rows(sp.Poly(inner(k, diff(l, q)) * ghost_scalar, *z, s), 2)
    ghost_long = rows(sp.Poly(inner(q, k) * inner(q, diff(l, q)) * ghost_scalar, *z, s), 3)
    targets = sorted(g.keys() | longitudinal.keys() | ghost_metric.keys() | ghost_long.keys())
    analytic = {n: analytic_signed_integral(n) for n in targets}
    result = {
        "native_id": "2ac4f3a1d55ebb01a1e2c504525a9d54",
        "native_edges_in_denominator_order": [9, 11, 10, 12, 8],
        "tensor": "four all-incoming cubic vertices in Feynman gauge with five internal metrics",
        "normalization": "External self-energy T_mu_nu projected as W_T=(g*T−q*T*q/s)/((d−1)s), W_L=q*T*q/s^2. Each graph has its colour, automorphism and Feynman phases stripped.",
        "scale": "With s=q² the integrals are I(a)=s^(4−sum(a)) [r_P(d) P+r_U(d) U], P=B(s)^2, U=S/s. Before integration the tabulated metric and momentum weights multiply s^(sum(a)−3) and s^(sum(a)−2), respectively.",
        "terms_per_contraction": 81,
        "explicit_tensor_checks": checks,
        "targets": targets,
        "weights": signed_weights(g, longitudinal),
        "integrated_from_sequential_tensor_bubbles": reduced_weights(g,longitudinal,analytic),
        "ghost": {
            "native_id": "4dbcab2dd46b31f984a78fa2171fabd0",
            "native_edges_in_denominator_order": [7, 8, 11, 12, 10],
            "tensor": "K_a (L−q)_b [L·(K−q)], graph factor and ghost sign stripped",
            "weights": signed_weights(ghost_metric, ghost_long),
            "integrated_from_sequential_tensor_bubbles": reduced_weights(ghost_metric,ghost_long,analytic),
        },
    }
    for row in [result,result["ghost"]]:
        row["euclidean_msbar_laurent"]=euclidean_series(row["integrated_from_sequential_tensor_bubbles"])
    result["euclidean_msbar_laurent_scale"]="−s=μ²=1. For timelike s multiply the full Laurent series by exp[2ε(log(μ²/s)+iπ)]."
    if len(sys.argv) > 1:
        path=Path(sys.argv[1])
        with (gzip.open(path,"rt") if path.suffix==".gz" else path.open()) as stream:
            table=json.load(stream)
        assert table["schema"] == "pp-tth-massless-two-loop-propagator-reconstruction-v1"
        raw = {tuple(row["powers"]): row for row in table["targets"]}
        if missing := set(targets).difference(raw):
            raise ValueError(f"Missing {len(missing)} signed integrals from the scalar reconstruction")
        coefficients = {n: tuple(table_polynomial(raw[n][col]) for col in ["P","S_over_s"]) for n in targets}
        for n in targets:
            for a,b in zip(analytic[n],coefficients[n]):
                assert sp.cancel(a-b)==0, (n,a,b)
        result["integrated"] = reduced_weights(g, longitudinal, coefficients)
        result["ghost"]["integrated"] = reduced_weights(ghost_metric, ghost_long, coefficients)
        result["native_and_analytic_integrals_compared"] = len(targets)
        result["scalar_reconstruction_unused_prime_audits"] = len(table["verification"])
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
