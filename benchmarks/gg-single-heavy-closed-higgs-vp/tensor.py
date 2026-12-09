"""Exact-D one-loop gluon self-energy from Feynman rules: gluon loop, FP ghost loop and one massless quark.

Standard library only, independent of the producer. A tiny Lorentz-index engine contracts the numerators in D
dimensions with exact rational arithmetic. The massless bubble reduction (k^2 -> 0, k.q -> q^2/2 under
1/(k^2 (k-q)^2); every other term is scaleless) gives Sigma^{mu nu} = I2 (A q^2 g + B q q). The dependence on D is
recovered exactly by Lagrange interpolation in D at nine rational points and confirmed at four more.

Conventions (Peskin-Schroeder rules, g_s = 1, Feynman gauge):
  ggg vertex  f^{abc}[g^{mu nu}(k-p)^rho + g^{nu rho}(p-q)^mu + g^{rho mu}(q-k)^nu], all momenta incoming
  ghost vertex -f^{abc} p^mu, p the outgoing ghost momentum (native); the alternative uses the incoming momentum
  gluon propagator -i g/k^2, ghost i/k^2, quark i kslash/k^2, quark vertex i gamma^mu T^a, Tr 1 = 4, T_F = 1/2, C_A = 3
  i Sigma^{mu nu} = i (q^2 g - q q) Pi(q^2), Pi_X = A_X(D) B0(q^2)/(16 pi^2) with the raw per-loop measure.
A dressed propagator then multiplies the parent by Pi, so G_X = A_X B0/(16 pi^2) x M1 once q^mu q^nu decouples.
"""
from fractions import Fraction as Fr
from itertools import count

C_A, T_F = Fr(3), Fr(1, 2)
_fresh = count()


def idx():
    return f"i{next(_fresh)}"


# A term is (coefficient, factors); factors are ("g", a, b), ("v", vec, a) or ("s", vec1, vec2).
def vec(comb, a):
    """Vector index factor for a linear combination {'k': c, 'q': c} -> list of terms."""
    return [(Fr(c), [("v", n, a)]) for n, c in comb.items() if c]


def mul(x, y):
    return [(cx * cy, fx + fy) for cx, fx in x for cy, fy in y]


def add(*xs):
    return [t for x in xs for t in x]


def scale(x, c):
    return [(c * cx, fx) for cx, fx in x]


def metric(a, b):
    return [(Fr(1), [("g", a, b)])]


def sub(p, q):
    return {n: p.get(n, 0) - q.get(n, 0) for n in set(p) | set(q)}


def ggg(p1, a, p2, b, p3, c):
    """Kinematic part of the three-gluon vertex, all momenta incoming."""
    return add(mul(metric(a, b), vec(sub(p1, p2), c)), mul(metric(b, c), vec(sub(p2, p3), a)),
               mul(metric(c, a), vec(sub(p3, p1), b)))


def contract(term, D):
    c, fs = term
    fs = list(fs)
    changed = True
    while changed:
        changed = False
        for i, f in enumerate(fs):
            if f[0] == "g" and f[1] == f[2]:
                c *= D
                del fs[i]
                changed = True
                break
            ids = [x for x in (f[1:] if f[0] == "g" else f[2:]) if f[0] != "s"]
            for a in ids:
                for j, h in enumerate(fs):
                    if j == i or h[0] == "s":
                        continue
                    hid = h[1:] if h[0] == "g" else h[2:]
                    if a not in hid:
                        continue
                    if f[0] == "g":
                        other = f[2] if f[1] == a else f[1]
                        new = ("g",) + tuple(other if x == a else x for x in h[1:]) if h[0] == "g" else ("v", h[1], other)
                    elif h[0] == "g":
                        other = h[2] if h[1] == a else h[1]
                        new = ("v", f[1], other)
                    else:
                        new = ("s",) + tuple(sorted((f[1], h[1])))
                    fs = [x for k, x in enumerate(fs) if k not in (i, j)] + [new]
                    changed = True
                    break
                if changed:
                    break
            if changed:
                break
    return c, fs


def bubble_value(expr, D):
    """Contract all indices, then reduce under the massless bubble: k^2 -> 0, k.q -> q^2/2, q^2 -> 1."""
    total = Fr(0)
    for t in expr:
        c, fs = contract(t, D)
        if any(f[0] != "s" for f in fs):
            raise ValueError("free index left")
        for f in fs:
            c *= {("k", "k"): Fr(0), ("k", "q"): Fr(1, 2), ("q", "q"): Fr(1)}[f[1:]]
        total += c
    return total


def project(numerator, D):
    """numerator(mu, nu) -> (a, b) with <N> = a q^2 g + b q q after bubble reduction."""
    mu, nu = idx(), idx()
    N = numerator(mu, nu)
    trace = bubble_value(mul(N, metric(mu, nu)), D)             # q^2 (D a + b)
    long = bubble_value(mul(mul(N, vec({"q": 1}, mu)), vec({"q": 1}, nu)), D)  # q^4 (a + b)
    a = (trace - long) / (D - 1)
    return a, long - a


K, Q = {"k": 1}, {"q": 1}
KMQ = {"k": 1, "q": -1}


def gluon_numerator(mu, nu):
    r, s = idx(), idx()
    v1 = ggg(Q, mu, {"k": -1}, r, {"k": 1, "q": -1}, s)
    v2 = ggg({"q": -1}, nu, K, r, {"k": -1, "q": 1}, s)
    return mul(v1, v2)


def ghost_numerator(convention):
    """Ghost line 1 carries k from vertex 1 to 2, line 2 carries k-q from 2 to 1."""
    def outgoing(mu, nu):
        return mul(vec(K, mu), vec(KMQ, nu))

    def incoming(mu, nu):
        return mul(vec(KMQ, mu), vec(K, nu))

    def mixed(mu, nu):
        return mul(vec(K, mu), vec(K, nu))
    return {"outgoing": outgoing, "incoming": incoming, "mixed": mixed}[convention]


def quark_numerator(mu, nu):
    """Tr[gamma^mu kslash gamma^nu (kslash - qslash)] = 4[k^mu (k-q)^nu + k^nu (k-q)^mu - g^{mu nu} k.(k-q)]."""
    a = idx()
    return scale(add(mul(vec(K, mu), vec(KMQ, nu)), mul(vec(K, nu), vec(KMQ, mu)),
                     scale(mul(metric(mu, nu), mul(vec(K, a), vec(KMQ, a))), Fr(-1))), Fr(4))


def coefficients(D, variant="native"):
    """(A, B) of Pi^{mu nu} = (A q^2 g + B q q) B0/(16 pi^2) per species at fixed rational D."""
    ag, bg = project(gluon_numerator, D)
    conv = {"native": "outgoing", "incoming_ghost_momentum": "incoming", "mixed_ghost_momentum": "mixed"}.get(variant,
                                                                                                         "outgoing")
    agh, bgh = project(ghost_numerator(conv), D)
    aq, bq = project(quark_numerator, D)
    sym, ghost_sign = Fr(1, 2), Fr(-1)
    if variant == "gluon_symmetry_1":
        sym = Fr(1)
    if variant == "ghost_sign_flipped":
        ghost_sign = Fr(1)
    # i Sigma_g = (1/2) C_A (-i)^2 <N_g>; i Sigma_gh = (-1) C_A f-sign(-1) (i)^2 <N_gh>; i Sigma_q = (-1) T_F i^4 <Tr>
    g = (-sym * C_A * ag, -sym * C_A * bg)
    gh = (ghost_sign * C_A * agh, ghost_sign * C_A * bgh)
    if variant == "ghost_omitted":
        gh = (Fr(0), Fr(0))
    q = (-T_F * aq, -T_F * bq)
    return {"g": g, "gh": gh, "q": q}


def interpolate(points):
    """Lagrange interpolation: [(x, y)] -> polynomial coefficients (lowest first) with Fraction entries."""
    n = len(points)
    coeffs = [Fr(0)] * n
    for i, (xi, yi) in enumerate(points):
        basis, denom = [Fr(1)], Fr(1)
        for j, (xj, _) in enumerate(points):
            if j == i:
                continue
            basis = [Fr(0)] + basis
            for k in range(len(basis) - 1):
                basis[k] -= xj * basis[k + 1]
            denom *= xi - xj
        for k in range(n):
            coeffs[k] += yi * basis[k] / denom
    while len(coeffs) > 1 and coeffs[-1] == 0:
        coeffs.pop()
    return coeffs


def poly_eval(p, x):
    return sum(c * x ** k for k, c in enumerate(p))


FIT_D = [Fr(n, 3) for n in (5, 7, 11, 13, 17, 19, 23, 25, 29)]
CHECK_D = [Fr(41, 7), Fr(-3, 11), Fr(100, 3), Fr(9, 2)]


def derive(variant="native"):
    """Exact D-dependence of (D-1) A_X and (D-1) B_X as polynomials, confirmed off the fit points."""
    samples = {D: coefficients(D, variant) for D in FIT_D + CHECK_D}
    out = {}
    for sp in ("g", "gh", "q"):
        for part, k in (("A", 0), ("B", 1)):
            poly = interpolate([(D, (D - 1) * samples[D][sp][k]) for D in FIT_D])
            if len(poly) > 6 or any(poly_eval(poly, D) != (D - 1) * samples[D][sp][k] for D in CHECK_D):
                raise ValueError(f"{variant}: {sp} {part} is not a low-degree rational function of D")
            out[f"{part}_{sp}"] = poly
    return out


def fmt(poly, denom="(D-1)"):
    terms = " + ".join(f"({c})*D^{k}" for k, c in enumerate(poly) if c) or "0"
    return f"[{terms}]/{denom}"


def ratio_ok(p, q, num, den, points=CHECK_D):
    """p/q == num/den as rational functions (p, q, num, den polynomials)."""
    return all(poly_eval(p, D) * poly_eval(den, D) == poly_eval(q, D) * poly_eval(num, D) for D in points + FIT_D)


def checks():
    nat = derive("native")
    res = {"native": {k: [str(c) for c in v] for k, v in nat.items()}}
    one = [Fr(1)]
    want = {  # producer and textbook forms, as (numerator, denominator) polynomials
        "A_g": ([-15, 18], [-4, 4]), "A_gh": ([3], [-4, 4]), "A_q": ([2, -1], [-1, 1]),
        "B_g/A_g": ([6, -7], [-5, 6]), "B_gh/A_gh": ([-2, 1], one), "A_YM": ([-6, 9], [-2, 2]),
        "A_YM/A_q": ([6, -9], [-4, 2]), "A_g/A_gh": ([-5, 6], one)}
    dm1 = [Fr(-1), Fr(1)]
    A = {sp: nat[f"A_{sp}"] for sp in ("g", "gh", "q")}
    B = {sp: nat[f"B_{sp}"] for sp in ("g", "gh", "q")}
    aym = [x + y for x, y in zip(A["g"] + [0] * 6, A["gh"] + [0] * 6)]
    ok = {
        "A_g": ratio_ok(A["g"], dm1, *want["A_g"]),
        "A_gh": ratio_ok(A["gh"], dm1, *want["A_gh"]),
        "A_q": ratio_ok(A["q"], dm1, *want["A_q"]),
        "B_g/A_g": ratio_ok(B["g"], A["g"], *want["B_g/A_g"]),
        "B_gh/A_gh": ratio_ok(B["gh"], A["gh"], *want["B_gh/A_gh"]),
        "A_g/A_gh": ratio_ok(A["g"], A["gh"], *want["A_g/A_gh"]),
        "A_YM": ratio_ok(aym, dm1, *want["A_YM"]),
        "A_YM/A_q": ratio_ok(aym, A["q"], *want["A_YM/A_q"]),
        "gluon_plus_ghost_transverse": all(poly_eval(A["g"], D) + poly_eval(A["gh"], D) + poly_eval(B["g"], D)
                                           + poly_eval(B["gh"], D) == 0 for D in FIT_D + CHECK_D),
        "quark_transverse": all(poly_eval(A["q"], D) + poly_eval(B["q"], D) == 0 for D in FIT_D + CHECK_D),
        "D4_YM_5_quark_minus_2_3": (poly_eval(aym, 4) / 3, poly_eval(A["q"], 4) / 3) == (Fr(5), Fr(-2, 3)),
    }
    res["identities"] = ok
    controls = {}
    for variant in ("incoming_ghost_momentum", "mixed_ghost_momentum", "ghost_sign_flipped", "ghost_omitted",
                    "gluon_symmetry_1"):
        v = derive(variant)
        transverse = all(sum(poly_eval(v[f"{p}_{sp}"], D) for p in ("A", "B") for sp in ("g", "gh")) == 0
                         for D in FIT_D + CHECK_D)
        same = all(v[k] == nat[k] for k in ("A_gh", "B_gh"))
        controls[variant] = {"transverse": transverse, "ghost_tensor_equals_native": same,
                             "A_gh": [str(c) for c in v["A_gh"]], "B_gh": [str(c) for c in v["B_gh"]]}
    res["controls"] = controls
    expected = {"incoming_ghost_momentum": (True, True), "mixed_ghost_momentum": (False, False),
                "ghost_sign_flipped": (False, False), "ghost_omitted": (False, False), "gluon_symmetry_1": (False, True)}
    res["ggg_leg_exchange"] = x = ggg_leg_exchange()
    ok["ggg_leg_exchange_kinematic_-1_colour_-1_vertex_+1"] = exchange_ok(x)
    res["all_ok"] = all(ok.values()) and all(
        (controls[k]["transverse"], controls[k]["ghost_tensor_equals_native"]) == e for k, e in expected.items())
    return res


def canonical(terms):
    """Sum of terms as {sorted factor tuple: coefficient} (metric indices unordered)."""
    out = {}
    for c, fs in terms:
        key = tuple(sorted(("g",) + tuple(sorted(f[1:])) if f[0] == "g" else f for f in fs))
        out[key] = out.get(key, 0) + c
    return {k: v for k, v in out.items() if v}


def su3_f():
    """f^{abc} = -2i Tr([T^a, T^b] T^c) from the Gell-Mann matrices (T = lambda/2), complex binary64."""
    r3 = 3 ** -0.5
    lam = [[[0, 1, 0], [1, 0, 0], [0, 0, 0]], [[0, -1j, 0], [1j, 0, 0], [0, 0, 0]],
           [[1, 0, 0], [0, -1, 0], [0, 0, 0]], [[0, 0, 1], [0, 0, 0], [1, 0, 0]],
           [[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
           [[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], [[r3, 0, 0], [0, r3, 0], [0, 0, -2 * r3]]]
    T = [[[x / 2 for x in row] for row in m] for m in lam]

    def mm(a, b):
        return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

    def tr(a):
        return a[0][0] + a[1][1] + a[2][2]
    return [[[(-2j * (tr(mm(mm(T[a], T[b]), T[c])) - tr(mm(mm(T[b], T[a]), T[c])))).real for c in range(8)]
             for b in range(8)] for a in range(8)]


def exchange_ok(x):
    return ((x["kinematic_ratio"], x["colour_ratio"], x["full_vertex_ratio"], x["kinematic_cyclic_ratio"])
            == (-1, -1, 1, 1) and abs(x["f123"] - 1) < 1e-15)


def ggg_leg_exchange():
    """Exchanging two legs of the three-gluon vertex (momentum, Lorentz and colour together): the kinematic factor
    and f^{abc} are each odd, the full vertex is even.  This is why the four bridge pairs whose gluon and ghost routes
    reach the tree ggg vertex with an odd role order still obey G_g = +(6D-5) G_gh."""
    p1, p2, p3 = {"p1": 1}, {"p2": 1}, {"p3": 1}
    v = canonical(ggg(p1, "a", p2, "b", p3, "c"))
    swapped = canonical(ggg(p2, "b", p1, "a", p3, "c"))
    cyclic = canonical(ggg(p2, "b", p3, "c", p1, "a"))
    f = su3_f()
    odd = max(abs(f[a][b][c] + f[b][a][c]) for a in range(8) for b in range(8) for c in range(8))
    big = max(abs(f[a][b][c]) for a in range(8) for b in range(8) for c in range(8))
    kin = -1 if swapped == {k: -c for k, c in v.items()} else (1 if swapped == v else 0)
    col = -1 if odd < 1e-15 * big else 0
    return {"kinematic_ratio": kin, "colour_ratio": col, "full_vertex_ratio": kin * col,
            "kinematic_cyclic_ratio": 1 if cyclic == v else 0, "f123": f[0][1][2], "f_antisymmetry_residual": odd}


if __name__ == "__main__":
    import json
    print(json.dumps(checks(), indent=1))
