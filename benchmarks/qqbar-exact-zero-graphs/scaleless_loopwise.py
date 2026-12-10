"""Scaleless demonstration S2: momentum-space, loop by loop (no Feynman parameters, no polytope).

Works directly on the momenta of the loop lines of the graph (not on the canonical family) and has two parts.

(a) Vacuum test with dilatation.  If every loop-momentum-dependent line is massless and carries no external
    momentum, the whole two-loop integrand (denominators and any polynomial numerator) depends on the
    external data only through numerator monomials.  For a numerator monomial of degree n in the loop
    momenta, k_i -> lambda k_i maps the integral I to lambda^(2d + n - 2 sum nu) I, with sum nu the total
    number of loop propagators; with d = 4 - 2 eps the exponent is non-zero for eps != 0, so I = 0.  This
    covers the full Feynman-gauge numerator of the graph, not only its scalar integral.

(b) Explicit loop-by-loop integration of the scalar integral when the graph is a nested two-point graph.
    A loop with exactly two massless lines of momenta l + a and l + b and powers a1, a2 is a one-loop bubble,
        int d^dl / [(-(l+a)^2)^a1 (-(l+b)^2)^a2] = i pi^{d/2} G(a1, a2) (-(a-b)^2)^{d/2 - a1 - a2},
        G(a1, a2) = Gamma(a1 + a2 - d/2) Gamma(d/2 - a1) Gamma(d/2 - a2) / [Gamma(a1) Gamma(a2) Gamma(d - a1 - a2)],
    i.e. it is replaced by one massless line of momentum a - b and non-integer power a1 + a2 - d/2.  The
    remaining loop is then (i) a massless tadpole (all its lines carry the same momentum and no external
    momentum): scaleless, zero; (ii) a bubble whose external momentum Q has Q^2 = 0: scaleless, zero;
    (iii) a bubble with Q^2 != 0: a product of Gamma functions, evaluated numerically at eps = 0.1 and
    eps = 0.3 to show that it does not vanish; (iv) anything else: not evaluated here.
"""
import math
from fractions import Fraction


def _square_is_zero(ext):
    """ext = coefficients of (p1, p2, pt, ptbar); is the square identically zero on shell?  Only massless
    light-like combinations qualify: +-p1, +-p2, 0."""
    nz = [i for i, v in enumerate(ext) if v]
    return not nz or (len(nz) == 1 and nz[0] in (0, 1) and abs(ext[nz[0]]) == 1)


def loop_lines(route):
    return [e for e in route["edges"] if e["coeff"][0] or e["coeff"][1]]


def vacuum_test(route):
    lines = loop_lines(route)
    offenders = [("e%d" % e["edge"], e["mass"], e["coeff"]) for e in lines
                 if e["mass"] != "zero" or any(e["coeff"][2:])]
    n_prop = len(lines)
    return {"loop_lines": len(lines), "all_massless_without_external_momentum": not offenders,
            "first_offenders": offenders[:3],
            "dilatation_exponent": "2d + n - 2*%d = %d - 4*eps + n (n = numerator degree in loop momenta)"
                                   % (n_prop, 8 - 2 * n_prop)}


def G(a1, a2, d):
    g = math.gamma
    return g(a1 + a2 - d / 2) * g(d / 2 - a1) * g(d / 2 - a2) / (g(a1) * g(a2) * g(d - a1 - a2))


def _normalise(c):
    """Fix the overall sign so the first non-zero loop coefficient is positive."""
    for v in c[:2]:
        if v:
            return tuple(x * (1 if v > 0 else -1) for x in c)
    return tuple(c)


def nested_integration(route, eps):
    """Try to integrate the scalar two-loop integral loop by loop; returns a dict with the verdict."""
    d = 4 - 2 * eps
    lines = loop_lines(route)
    if any(e["mass"] != "zero" for e in lines):
        return {"verdict": "not evaluated (massive loop line)"}
    # merge lines with the same momentum (up to sign) into powers
    props = {}
    for e in lines:
        k = _normalise(e["coeff"])
        props[k] = props.get(k, 0) + 1
    for inner in (0, 1):                       # loop direction integrated first
        # change variables so that the inner loop momentum is k_inner; lines depending on it
        dep = {k: p for k, p in props.items() if k[inner]}
        if len(dep) != 2 or any(abs(k[inner]) != 1 for k in dep):
            continue
        (ka, pa), (kb, pb) = dep.items()
        # momenta l + a, l + b with l = k_inner: a = ka with the inner component removed (after sign fix)
        sa = 1 if ka[inner] > 0 else -1
        sb = 1 if kb[inner] > 0 else -1
        a = [sa * x for x in ka]
        b = [sb * x for x in kb]
        a[inner] = b[inner] = 0
        q = tuple(x - y for x, y in zip(a, b))
        new_power = pa + pb - d / 2
        factor = G(pa, pb, d)
        rest = {k: p for k, p in props.items() if k not in dep}
        qn = _normalise(q)
        if not (qn[0] or qn[1]):
            return {"verdict": "inner loop has no outer-loop momentum; not a nested graph"}
        rest[qn] = rest.get(qn, 0) + new_power
        outer = 1 - inner
        oprops = [(k, p) for k, p in rest.items()]
        if any(not k[outer] for k, _ in oprops):
            return {"verdict": "not evaluated (outer lines without the outer loop momentum)"}
        if len({tuple(x * (1 if k[outer] > 0 else -1) for x in k[2:]) for k, _ in oprops}) == 1:
            return {"verdict": "zero: after the inner bubble the outer loop is a massless tadpole "
                               "(all outer lines carry the same momentum, no external scale)",
                    "inner_bubble_powers": [pa, pb], "inner_G": factor, "outer_powers": [p for _, p in oprops]}
        if len(oprops) == 2:
            (k1, p1), (k2, p2) = oprops
            s1 = 1 if k1[outer] > 0 else -1
            s2 = 1 if k2[outer] > 0 else -1
            Q = [s1 * x - s2 * y for x, y in zip(k1[2:], k2[2:])]
            if _square_is_zero(Q):
                return {"verdict": "zero: outer bubble with light-like external momentum", "Q": Q}
            val = factor * G(p1, p2, d)
            return {"verdict": "non-zero: product of Gamma functions times (-Q^2)^(d - sum nu)",
                    "Q_coefficients_p1_p2_pt_ptbar": Q, "G_product": val,
                    "powers_inner": [pa, pb], "powers_outer": [p1, p2]}
        return {"verdict": "not evaluated (outer loop with %d lines)" % len(oprops)}
    return {"verdict": "not evaluated (no loop is a two-line bubble)"}


def analyse(route):
    out = {"vacuum": vacuum_test(route)}
    out["nested"] = {str(e): nested_integration(route, e) for e in (0.1, 0.3)}
    return out
