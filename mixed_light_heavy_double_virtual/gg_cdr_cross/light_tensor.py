#!/usr/bin/env python3
"""Standard-library tensor-structure check of the projected massless-quark gluon factor.

The CDR shift uses M_{1,l} = W(eps, mu) J_c(e1, e2) [Ta, Tb] for every external state, with
J_c = (1/s)(e1.e2 - 2 (e1.p2)(e2.p1)/s) (p1 - p2).H.  A Ward test (e1 -> p1) cannot establish
this: it does not distinguish a four-dimensional axis from an extra-dimensional one.  This
module therefore evaluates the full rank-three vector T^rho(e1, e2) itself, in explicit
integer D = 6 and D = 7 Clifford algebras written here independently of the producer code:

* the massless fermion triangle at three Feynman-parameter points, both fermion-flow
  orientations, for the shifted-numerator q^0 part and the q^2 g^{alpha beta} part;
* the tree three-gluon vertex that multiplies the light vacuum polarization.

For axial-gauge states (e.p1 = e.p2 = 0, e.e = -1) covariance allows only (e1.e2) times a
vector in span(p1, p2).  The checks below verify, component by component in all D indices,
that T vanishes for orthogonal four-dimensional, one-extra-axis and unequal-extra-axis
pairs; that every equal-axis pair (four-dimensional or extra) gives the same vector; that
the vector has no transverse or extra-dimensional components; and that the reversed fermion
flow is exactly the negative (so only [Ta, Tb] survives).  These are integrand-level
identities at sampled Feynman points, so they test the tensor reduction used by the proof;
the all-D statement then follows from O(1, D-1) covariance of tensors built from g, p1, p2.
"""

import math

PAULI = (
    ((0j, 1 + 0j), (1 + 0j, 0j)),
    ((0j, -1j), (1j, 0j)),
    ((1 + 0j, 0j), (0j, -1 + 0j)),
)
ID2 = ((1 + 0j, 0j), (0j, 1 + 0j))


def kron(a, b):
    n, m = len(a), len(b)
    return tuple(tuple(a[i // m][j // m] * b[i % m][j % m] for j in range(n * m)) for i in range(n * m))


def mul(a, b):
    n = len(a)
    bt = tuple(zip(*b))
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in bt) for row in a)


def trace_norm(a):
    # Normalized so that Tr(1) = 4 in every dimension, as in the four-dimensional convention.
    return sum(a[i][i] for i in range(len(a))) * 4.0 / len(a)


def clifford(dim):
    """Minkowski gamma^mu (upper index), metric (+, -, ..., -), 8 x 8 for D = 6, 7."""
    s1, s2, s3 = PAULI
    eu = [
        kron(kron(s1, ID2), ID2),
        kron(kron(s2, ID2), ID2),
        kron(kron(s3, s1), ID2),
        kron(kron(s3, s2), ID2),
        kron(kron(s3, s3), s1),
        kron(kron(s3, s3), s2),
    ]
    if dim == 7:
        eu.append(kron(kron(s3, s3), s3))
    if dim not in (6, 7):
        raise ValueError("dimension must be 6 or 7")
    gam = [eu[0]] + [tuple(tuple(1j * x for x in row) for row in g) for g in eu[1:dim]]
    metric = [1.0] + [-1.0] * (dim - 1)
    # Verify {gamma^mu, gamma^nu} = 2 g^{mu nu}.
    for a in range(dim):
        for b in range(dim):
            ab, ba = mul(gam[a], gam[b]), mul(gam[b], gam[a])
            want = 2.0 * metric[a] if a == b else 0.0
            for i in range(8):
                for j in range(8):
                    diag = want if i == j else 0.0
                    if abs(ab[i][j] + ba[i][j] - diag) > 1e-14:
                        raise AssertionError("Clifford algebra violated")
    return gam, metric


def slash(v, gam, metric):
    n = len(gam[0])
    out = [[0j] * n for _ in range(n)]
    for mu, comp in enumerate(v):
        if comp:
            c = metric[mu] * comp
            g = gam[mu]
            for i in range(n):
                for j in range(n):
                    if g[i][j]:
                        out[i][j] += c * g[i][j]
    return tuple(tuple(r) for r in out)


def prod(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = mul(out, m)
    return out


def triangle_vector(e1, e2, p1, p2, x1, x2, gam, metric, reverse=False):
    """T^rho = coefficient vector of the massless triangle numerator, q^0 and q^2 parts."""
    dim = len(gam)
    a0 = [-x1 * u + x2 * w for u, w in zip(p1, p2)]
    a1 = [u + w for u, w in zip(a0, p1)]
    a2 = [u - w for u, w in zip(a0, p2)]
    sign = -1.0 if reverse else 1.0
    sa = [slash([sign * c for c in a], gam, metric) for a in (a0, a1, a2)]
    se1, se2 = slash(e1, gam, metric), slash(e2, gam, metric)
    v0, v2 = [], []
    for rho in range(dim):
        g = gam[rho]
        if not reverse:
            # Tr[gamma^rho S(a2) e2 S(a0) e1 S(a1)]
            slots = [g, sa[2], se2, sa[0], se1, sa[1]]
            loop = (1, 3, 5)
        else:
            # Charge-conjugate flow: Tr[gamma^rho S(-a1) e1 S(-a0) e2 S(-a2)]
            slots = [g, sa[1], se1, sa[0], se2, sa[2]]
            loop = (1, 3, 5)
        v0.append(trace_norm(prod(*slots)))
        acc = 0j
        for i, j in ((loop[0], loop[1]), (loop[0], loop[2]), (loop[1], loop[2])):
            for al in range(dim):
                s = list(slots)
                s[i] = gam[al]
                s[j] = gam[al]
                acc += metric[al] * trace_norm(prod(*s))
        v2.append(acc)
    return v0, v2


def three_gluon_vector(e1, e2, p1, p2, metric):
    """V^{mu nu rho} e1_mu e2_nu for incoming p1, p2 and outgoing q = p1 + p2."""
    dot = lambda a, b: sum(m * x * y for m, x, y in zip(metric, a, b))
    t1 = [dot(e1, e2) * (u - w) for u, w in zip(p1, p2)]
    t2 = [c * dot([2 * w + u for u, w in zip(p1, p2)], e1) for c in e2]
    t3 = [c * dot([-2 * u - w for u, w in zip(p1, p2)], e2) for c in e1]
    return [a + b + c for a, b, c in zip(t1, t2, t3)]


def run(dims=(6, 7), points=((0.31, 0.43), (0.12, 0.71), (0.57, 0.19))):
    report = {}
    for dim in dims:
        gam, metric = clifford(dim)
        unit = lambda k: [1.0 if i == k else 0.0 for i in range(dim)]
        p1 = [250.0, 0.0, 0.0, 250.0] + [0.0] * (dim - 4)
        p2 = [250.0, 0.0, 0.0, -250.0] + [0.0] * (dim - 4)
        ex, ey = unit(1), unit(2)
        extra = [unit(k) for k in range(4, dim)]
        pairs_zero = {"4D_orthogonal": (ex, ey), "one_extra": (extra[0], ex), "one_extra_swapped": (ey, extra[0]),
                      "unequal_extra": (extra[0], extra[1])}
        if dim == 7:
            pairs_zero["unequal_extra_b"] = (extra[1], extra[2])
        pairs_equal = {"4D_x": (ex, ex), "4D_y": (ey, ey), **{f"extra_{k}": (e, e) for k, e in enumerate(extra)}}
        worst_zero = 0.0
        worst_equal = 0.0
        worst_offspan = 0.0
        worst_cparity = 0.0
        scale = 0.0
        for x1, x2 in points:
            ref = None
            for name, (e1, e2) in pairs_equal.items():
                v0, v2 = triangle_vector(e1, e2, p1, p2, x1, x2, gam, metric)
                r0, r2 = triangle_vector(e1, e2, p1, p2, x1, x2, gam, metric, reverse=True)
                scale = max(scale, max(abs(z) for z in v0 + v2))
                worst_cparity = max(worst_cparity, max(abs(a + b) for a, b in zip(v0 + v2, r0 + r2)))
                # Transverse (x, y) and extra-dimensional rho components must vanish.
                worst_offspan = max(worst_offspan, max(abs(v[k]) for v in (v0, v2) for k in [1, 2] + list(range(4, dim))))
                if ref is None:
                    ref = (v0, v2)
                worst_equal = max(worst_equal, max(abs(a - b) for a, b in zip(v0 + v2, ref[0] + ref[1])))
            for name, (e1, e2) in pairs_zero.items():
                v0, v2 = triangle_vector(e1, e2, p1, p2, x1, x2, gam, metric)
                worst_zero = max(worst_zero, max(abs(z) for z in v0 + v2))
        # Three-gluon vertex (light vacuum polarization insertion): same tensor pattern exactly.
        tg_zero = max(max(abs(z) for z in three_gluon_vector(e1, e2, p1, p2, metric)) for e1, e2 in pairs_zero.values())
        tg_vals = [three_gluon_vector(e1, e2, p1, p2, metric) for e1, e2 in pairs_equal.values()]
        tg_equal = max(max(abs(a - b) for a, b in zip(v, tg_vals[0])) for v in tg_vals)
        # Negative control: a non-axial state (time component added) paired with an extra axis
        # must NOT vanish, showing that the zero tests above are sensitive.
        bad = [0.3, 1.0, 0.0, 0.0] + [0.0] * (dim - 4)
        v0, v2 = triangle_vector(bad, extra[0], p1, p2, *points[0], gam, metric)
        w0, w2 = triangle_vector(bad, bad, p1, p2, *points[0], gam, metric)
        neg_one_extra = max(abs(z) for z in v0 + v2)
        neg_equal_shift = max(abs(a - b) for a, b in zip(w0 + w2, ref[0] + ref[1]))
        report[f"D{dim}"] = {
            "negative_control_nonaxial_with_extra_max": neg_one_extra,
            "negative_control_nonaxial_equal_pair_shift_max": neg_equal_shift,
            "feynman_points": [list(p) for p in points],
            "triangle_scale": scale,
            "triangle_zero_pairs_max": worst_zero,
            "triangle_equal_axis_spread_max": worst_equal,
            "triangle_transverse_or_extra_rho_max": worst_offspan,
            "triangle_reversed_flow_plus_original_max": worst_cparity,
            "three_gluon_zero_pairs_max": tg_zero,
            "three_gluon_equal_axis_spread_max": tg_equal,
            "zero_pairs": sorted(pairs_zero),
            "equal_pairs": sorted(pairs_equal),
        }
    return report


def passes(report, rel=1e-13):
    for r in report.values():
        tol = rel * r["triangle_scale"]
        keys = ("triangle_zero_pairs_max", "triangle_equal_axis_spread_max",
                "triangle_transverse_or_extra_rho_max", "triangle_reversed_flow_plus_original_max")
        if any(r[k] > tol for k in keys):
            return False
        if min(r["negative_control_nonaxial_with_extra_max"], r["negative_control_nonaxial_equal_pair_shift_max"]) < 1e-3 * r["triangle_scale"]:
            return False
        if r["three_gluon_zero_pairs_max"] != 0.0 or r["three_gluon_equal_axis_spread_max"] != 0.0:
            return False
    return True


if __name__ == "__main__":
    import json
    rep = run()
    print(json.dumps(rep, indent=1, sort_keys=True))
    print("light tensor structure", "PASS" if passes(rep) else "FAIL")
