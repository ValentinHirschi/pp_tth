"""Feynman-rule anchors for the ggg / gggg vertices of Class C (standard library only).

1. Colour: kappa = f^{cba} T^b T^c / T^a = -(i/2) C_A with the Gell-Mann generators (every a, exact up to binary64).
2. Ward identity of the tree gg -> gg amplitude built from exactly the producer's (and the engine's) rules
       ggg   :  f^{abc} [ g^{mu nu}(p_a - p_b)^rho + g^{nu rho}(p_b - p_c)^mu + g^{rho mu}(p_c - p_a)^nu ]  (incoming)
       gggg  :  -i sum_s f^{x y e} f^{z w e} (g^{xz} g^{yw} - g^{xw} g^{yz}),  s in (A,B,J,Q), (A,J,B,Q), (A,Q,B,J)
       gluon :  -i g_{mu nu} delta^{ab} / q^2
   With three physical gluons and the fourth polarisation replaced by its momentum the amplitude must vanish.  It
   does only with the stated relative sign and structure assignment of the contact term; the verifier also builds
   the flipped contact (V4 sign mutation), a colour/Lorentz structure mismatch (tensor mutation) and a halved contact (AutG mutation) and
   requires each of them to violate the identity at O(1).  This pins the relative sign of the V4 graphs to the V1-V3
   graphs through the same Feynman rules (the colour of the loop is fixed separately by kappa and the route tensors).
"""
import cmath
import math
import random

SQ3 = math.sqrt(3.0)
G = (1.0, -1.0, -1.0, -1.0)


def gell_mann():
    z = [[0j] * 3 for _ in range(3)]
    lam = []
    entries = [[(0, 1, 1), (1, 0, 1)], [(0, 1, -1j), (1, 0, 1j)], [(0, 0, 1), (1, 1, -1)], [(0, 2, 1), (2, 0, 1)],
               [(0, 2, -1j), (2, 0, 1j)], [(1, 2, 1), (2, 1, 1)], [(1, 2, -1j), (2, 1, 1j)],
               [(0, 0, 1 / SQ3), (1, 1, 1 / SQ3), (2, 2, -2 / SQ3)]]
    for ent in entries:
        m = [row[:] for row in z]
        for i, j, v in ent:
            m[i][j] = complex(v) / 2          # T^a = lambda^a / 2
        lam.append(m)
    return lam


def mm(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def tr(a):
    return a[0][0] + a[1][1] + a[2][2]


def structure_constants(T):
    """f^{abc} = -2 i Tr([T^a, T^b] T^c)."""
    f = [[[0.0] * 8 for _ in range(8)] for _ in range(8)]
    for a in range(8):
        for b in range(8):
            ab, ba = mm(T[a], T[b]), mm(T[b], T[a])
            com = [[ab[i][j] - ba[i][j] for j in range(3)] for i in range(3)]
            for c in range(8):
                v = -2j * tr(mm(com, T[c]))
                assert abs(v.imag) < 1e-14
                f[a][b][c] = v.real
    return f


def kappa_check():
    """max_a | f^{cba} T^b T^c - kappa T^a | with kappa = -(i/2) C_A, C_A = 3."""
    T = gell_mann()
    f = structure_constants(T)
    kap = -0.5j * 3
    worst = 0.0
    for a in range(8):
        acc = [[0j] * 3 for _ in range(3)]
        for b in range(8):
            for c in range(8):
                if f[c][b][a]:
                    p = mm(T[b], T[c])
                    for i in range(3):
                        for j in range(3):
                            acc[i][j] += f[c][b][a] * p[i][j]
        worst = max(worst, max(abs(acc[i][j] - kap * T[a][i][j]) for i in range(3) for j in range(3)))
    casimir = max(abs(sum(f[a][c][d] * f[b][c][d] for c in range(8) for d in range(8)) - (3.0 if a == b else 0.0))
                  for a in range(8) for b in range(8))
    return {"kappa": [kap.real, kap.imag], "max_abs_residual": worst, "C_A_casimir_residual": casimir}


def dot(p, q):
    return sum(G[i] * p[i] * q[i] for i in range(4))


def v3(mu, nu, rho, pa, pb, pc):
    """Lorentz part of the ggg vertex with upper indices and incoming momenta (no colour, no coupling)."""
    gm = lambda i, j: (G[i] if i == j else 0.0)  # noqa: E731
    return gm(mu, nu) * (pa[rho] - pb[rho]) + gm(nu, rho) * (pb[mu] - pc[mu]) + gm(rho, mu) * (pc[nu] - pa[nu])


def v4(idx, cols, f, sign=1.0, structs=((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)), scale=1.0, lorentz_shift=0):
    """-i sum_s f^{x y e} f^{z w e} (g^{xz} g^{yw} - g^{xw} g^{yz}) for legs (A, B, J, Q) -> positions 0..3.
    lorentz_shift = 1 pairs the colour of structure s with the Lorentz tensor of structure s + 1 (mutation)."""
    gm = lambda i, j: (G[i] if i == j else 0.0)  # noqa: E731
    tot = 0j
    for s_, (x, y, z, w) in enumerate(structs):
        col = sum(f[cols[x]][cols[y]][e] * f[cols[z]][cols[w]][e] for e in range(8))
        if col:
            (x, y, z, w) = structs[(s_ + lorentz_shift) % 3]
            tot += col * (gm(idx[x], idx[z]) * gm(idx[y], idx[w]) - gm(idx[x], idx[w]) * gm(idx[y], idx[z]))
    return -1j * sign * scale * tot


def massless(rng):
    """Random on-shell 2 -> 2 massless momenta (all incoming: p1 + p2 + p3 + p4 = 0) and transverse polarisations."""
    E = 1.0 + rng.random()
    th, ph = rng.uniform(0.3, 2.8), rng.uniform(0, 2 * math.pi)
    p1 = (E, 0.0, 0.0, E)
    p2 = (E, 0.0, 0.0, -E)
    k = (E, E * math.sin(th) * math.cos(ph), E * math.sin(th) * math.sin(ph), E * math.cos(th))
    p3 = tuple(-x for x in k)
    p4 = tuple(-x for x in (E, -k[1], -k[2], -k[3]))
    return [p1, p2, p3, p4]


def pol(p, rng):
    """A complex polarisation with eps.p = 0, eps^0 = 0 (generic combination of the two transverse states)."""
    n = [p[1], p[2], p[3]]
    a = [rng.uniform(-1, 1) for _ in range(3)]
    nn = sum(x * x for x in n)
    t = [a[i] - sum(a[j] * n[j] for j in range(3)) / nn * n[i] for i in range(3)]
    b = [n[1] * t[2] - n[2] * t[1], n[2] * t[0] - n[0] * t[2], n[0] * t[1] - n[1] * t[0]]
    c1, c2 = complex(rng.uniform(-1, 1), rng.uniform(-1, 1)), complex(rng.uniform(-1, 1), rng.uniform(-1, 1))
    return (0j,) + tuple(c1 * t[i] + c2 * b[i] / math.sqrt(nn) for i in range(3))


def amplitude(P, E, cols, f, sign=1.0, structs=((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)), scale=1.0, lorentz_shift=0):
    """Tree gg -> gg (all incoming) with upper-index polarisations E[i]; i-factors as in the engine rules."""
    low = lambda e: [G[i] * e[i] for i in range(4)]  # noqa: E731
    El = [low(e) for e in E]
    tot = 0j
    # exchanges: (i j)(k l) with q = -(p_i + p_j) flowing into the second vertex from the first
    for (i, j, k, l) in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        q = [-(P[i][m] + P[j][m]) for m in range(4)]
        mq = [-x for x in q]
        q2 = dot(q, q)
        for e in range(8):
            c1 = f[cols[i]][cols[j]][e]
            c2 = f[e][cols[k]][cols[l]]
            if not (c1 and c2):
                continue
            acc = 0j
            for lam in range(4):
                # first vertex (i, j, e): momenta p_i, p_j, q (q incoming = -(p_i + p_j))
                a1 = sum(El[i][mu] * El[j][nu] * v3(mu, nu, lam, P[i], P[j], q) for mu in range(4) for nu in range(4))
                # propagator -i g_{lam kap}/q^2, second vertex (e, k, l): momenta -q, p_k, p_l
                a2 = sum(El[k][rho] * El[l][sig] * v3(lam, rho, sig, mq, P[k], P[l]) for rho in range(4) for sig in range(4))
                acc += a1 * (-1j * G[lam] / q2) * a2
            tot += c1 * c2 * acc
    # contact
    for mu in range(4):
        for nu in range(4):
            for rho in range(4):
                for sg in range(4):
                    w = El[0][mu] * El[1][nu] * El[2][rho] * El[3][sg]
                    if w:
                        tot += w * v4((mu, nu, rho, sg), cols, f, sign, structs, scale, lorentz_shift)
    return tot


def ward_check(n_trials=12, seed=20261209):
    """Max over random colours/kinematics of |A(eps_1 -> p_1)| / max|A_physical|, for the engine rules and mutations."""
    T = gell_mann()
    f = structure_constants(T)
    rng = random.Random(seed)
    variants = {"engine": dict(), "contact_sign_flipped": dict(sign=-1.0),
                "contact_colour_lorentz_mismatch": dict(lorentz_shift=1),
                "contact_halved_AutG2": dict(scale=0.5)}
    worst = {k: 0.0 for k in variants}
    for _ in range(n_trials):
        P = massless(rng)
        E = [pol(p, rng) for p in P]
        cols = [rng.randrange(8) for _ in range(4)]
        while not any(f[cols[0]][cols[1]][e] * f[e][cols[2]][cols[3]] for e in range(8)):
            cols = [rng.randrange(8) for _ in range(4)]
        Ew = [tuple(complex(x) for x in P[0])] + E[1:]
        for k, kw in variants.items():
            phys = abs(amplitude(P, E, cols, f, **kw))
            ward = abs(amplitude(P, Ew, cols, f, **kw))
            scale_ = max(phys, 1e-300)
            worst[k] = max(worst[k], ward / scale_)
    return worst


if __name__ == "__main__":
    import json
    print(json.dumps({"kappa": kappa_check(), "ward": ward_check()}, indent=1))
