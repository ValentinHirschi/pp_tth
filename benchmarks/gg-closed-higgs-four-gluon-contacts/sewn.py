"""Analytic sewn-current route for the eight scale-present contact graphs (standard library only).

Each real-family contact graph is its one-loop heavy parent with the tree ggg vertex replaced by the integrated
contact vertex (contact_exact.py):

    Gamma^{abc}_{mu nu rho} = C(Q^2) f^{abc} (g_{mu rho} Q_nu - g_{nu rho} Q_mu),
    C(Q^2) = -(9 N_c / 4) / (16 pi^2) mu^{2 eps} I2(Q^2),   I2(v) = Gamma(eps) Gamma(1-eps)^2 / Gamma(2-2eps) (-v-i0)^{-eps},

with Q the momentum of the bubble leg (incoming), (a, mu), (b, nu) the two gggg legs.  The heavy current is the HV
closed-top triangle tensor T^{rho sigma} = -(i/16pi^2) int d^Dk/(i pi^{D/2}) Tr[1 S_c V2 S_b V1 S_a]/(D_a D_b D_c)
in Feynman parameters (Duffy map, Gauss-Legendre n x n; HV rank-2 term with (-1)^{|M|}(D-4) gamma-hat part).  The
numerator of every Feynman-parameter integrand is a polynomial of degree <= 3 in (x_b, x_c); it is built exactly once
per tensor as a polynomial matrix, so only scalar moments are integrated numerically.  This is a re-implementation of
the producer's numpy Method B (same quadrature, same assembly), sharing no code with it or with the graph engine.
Assembly: M = -i (i M), Born projection sum_h conj(B_h) GRAM c_h, 16 HV helicities.
"""
import cmath
import math

import kin4 as K

NC = 3
ORD = 5          # heavy tensor kept to eps^4
GAMMA_E = 0.57721566490153286061
ZETA = {2: math.pi ** 2 / 6, 3: 1.2020569031595942854, 4: math.pi ** 4 / 90, 5: 1.0369277551433699263,
        6: math.pi ** 6 / 945, 7: 1.0083492773819228268, 8: math.pi ** 8 / 9450}
MUTATIONS = ("coef_term3_sign", "no_symmetry_half", "X_first_term_only", "X_Q_from_wrong_leg", "i2_wrong_sheet",
             "drop_hv_rational", "heavy_drop_positive_orders", "swap_gggg_legs", "colour_sign", "no_fermion_loop_sign")


# ------------------------------------------------------------------ series helpers (lists, index 0 <-> eps^0)
def s_mul(a, b, n):
    out = [0j] * n
    for i, x in enumerate(a[:n]):
        if x:
            for j, y in enumerate(b[:n - i]):
                out[i + j] += x * y
    return out


def s_exp(c, n):
    """exp of a series with c[0] = 0."""
    out = [0j] * n
    out[0] = 1
    for k in range(1, n):  # out' = c' out  ->  k out_k = sum_j j c_j out_{k-j}
        out[k] = sum(j * c[j] * out[k - j] for j in range(1, k + 1) if j < len(c)) / k
    return out


def lgamma1_series(a, n):
    """ln Gamma(1 + a eps) as a list in eps (a real)."""
    c = [0.0] * n
    if n > 1:
        c[1] = -GAMMA_E * a
    for k in range(2, n):
        c[k] = (-1) ** k * ZETA[k] / k * a ** k
    return c


def gamma1_series(n):
    return [x.real for x in s_exp(lgamma1_series(1, n), n)]


def i2_prefactor_series(n):
    """Gamma(1+e) Gamma(1-e)^2 / Gamma(2-2e) = exp[lnG(1+e) + 2 lnG(1-e) - lnG(1-2e) - ln(1-2e)]."""
    a, b, c = lgamma1_series(1, n), lgamma1_series(-1, n), lgamma1_series(-2, n)
    log1m2e = [0.0] + [-(2 ** k) / k for k in range(1, n)]  # ln(1-2e)
    tot = [a[k] + 2 * b[k] - c[k] - log1m2e[k] for k in range(n)]
    return [x.real for x in s_exp(tot, n)]


def i2_series(v, mu2, n, wrong_sheet=False):
    """mu^{2 eps} I2(v) (raw measure) as a list, index 0 <-> eps^-1; the physical sheet (-v - i0)^{-eps}."""
    g = i2_prefactor_series(n)
    L = (math.log(v) - 1j * math.pi) if v > 0 else complex(math.log(-v))
    if wrong_sheet and v > 0:
        L = L.conjugate()
    L -= math.log(mu2)
    ex = [(-L) ** k / math.factorial(k) for k in range(n)]
    return s_mul([complex(x) for x in g], ex, n)


def contact_coefficient(v, mu2, n, mutate=None):
    """C(Q^2) series (index 0 <-> eps^-1)."""
    kappa = {"coef_term3_sign": 2 / 3, "no_symmetry_half": 2.0}.get(mutate, 1.0)
    i2 = i2_series(v, mu2, n, wrong_sheet=(mutate == "i2_wrong_sheet"))
    return [-kappa * (9 * NC / 4) / (16 * math.pi ** 2) * x for x in i2]


# ------------------------------------------------------------------ Gauss-Legendre on [0, 1]
def gauss_legendre01(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        p0, p1 = 1.0, x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = n * (x * p1 - p0) / (x * x - 1)
        xs.append((x + 1) / 2)
        ws.append(1 / ((1 - x * x) * dp * dp))  # 2/((1-x^2)P'^2) / 2
    return xs, ws


# ------------------------------------------------------------------ polynomial matrices in (x_b, x_c)
def pm_const(m):
    return {(0, 0): m}


def pm_mul(a, b):
    out = {}
    for ka, ma in a.items():
        for kb, mb in b.items():
            k = (ka[0] + kb[0], ka[1] + kb[1])
            prod = K.mm(ma, mb)
            out[k] = K.madd(out[k], prod) if k in out else prod
    return out


def pm_chain(*ps):
    out = ps[0]
    for p in ps[1:]:
        out = pm_mul(out, p)
    return out


def pm_trace(a):
    return {k: K.trace(m) for k, m in a.items()}


def triangle_tensor(P1, P2, mt, mu2, n, idx_slots, drop_hv=False, nodes=None):
    """Flow order (v0 = H, v1, v2), incoming P1 at v1 and P2 at v2.  Returns (T, pole, Delta_min, Delta_max) with
    T[k][rho][sigma] the eps^k coefficient (k = 0..ORD-1), rho at v_{idx_slots[0]}, sigma at v_{idx_slots[1]}."""
    P1 = [float(x) for x in P1]
    P12 = [a + float(b) for a, b in zip(P1, P2)]
    m2 = mt * mt
    neg1 = [-x for x in P1]
    neg12 = [-x for x in P12]
    lin = {(1, 0): K.slash(neg1), (0, 1): K.slash(neg12)}   # -slash(Px) = x_b (-P1) + x_c (-P12)
    mI = K.mscale(mt, K.EYE)
    zero = [[0j] * 4 for _ in range(4)]
    slash_part = {}
    for x, c0 in (("a", zero), ("b", K.slash(P1)), ("c", K.slash(P12))):
        slash_part[x] = dict(lin)
        slash_part[x][(0, 0)] = c0
    full = {}
    for x in "abc":
        full[x] = dict(slash_part[x])
        full[x][(0, 0)] = K.madd(slash_part[x][(0, 0)], mI)
    mass = pm_const(mI)
    one = pm_const(K.EYE)
    mono = [(i, j) for i in range(4) for j in range(4 - i)]
    N0 = {k: [[0j] * 4 for _ in range(4)] for k in mono}
    A4 = {k: [[0j] * 4 for _ in range(4)] for k in mono}
    B = {k: [[0j] * 4 for _ in range(4)] for k in mono}
    for r in range(4):
        for s in range(4):
            V = {0: one}
            V[idx_slots[0]] = pm_const(K.GAMMA[r])
            V[idx_slots[1]] = pm_const(K.GAMMA[s])
            # slots in trace order: V0, S_c, V2, S_b, V1, S_a
            slots = [("V", V[0]), ("S", "c"), ("V", V[2]), ("S", "b"), ("V", V[1]), ("S", "a")]

            def fullp(sl):
                return sl[1] if sl[0] == "V" else full[sl[1]]
            for k, v in pm_trace(pm_chain(*[fullp(x) for x in slots])).items():
                N0[k][r][s] += v
            spos = [1, 3, 5]
            for i in range(3):
                for j in range(i + 1, 3):
                    pi, pj = spos[i], spos[j]
                    Lm = pm_chain(one, *[fullp(x) for x in slots[:pi]])
                    Rm = pm_chain(one, *[fullp(x) for x in slots[pj + 1:]])
                    Am = pm_mul(Rm, Lm)
                    terms = [(one, 0)]
                    for kind, val in slots[pi + 1:pj]:
                        new = []
                        for mat, par in terms:
                            if kind == "V":
                                new.append((pm_mul(mat, val), par + 1))
                            else:
                                new.append((pm_mul(mat, slash_part[val]), par + 1))
                                new.append((pm_mul(mat, mass), par))
                        terms = new
                    for mat, par in terms:
                        # Tr[gamma^al M gamma_al A] (4-dim) and (-1)^{|M|} Tr[M A]
                        gm = {k: K.madd(*[K.mscale(K.METRIC[al], K.mm(K.mm(K.GAMMA[al], mk), K.GAMMA[al]))
                                          for al in range(4)]) for k, mk in mat.items()}
                        for k, v in pm_trace(pm_mul(gm, Am)).items():
                            A4[k][r][s] += v
                        for k, v in pm_trace(pm_mul(mat, Am)).items():
                            B[k][r][s] += (-1) ** par * v
    # scalar moments over the Duffy-mapped simplex
    xs, ws = nodes or gauss_legendre01(n)
    p1sq, p12sq, p1p12 = K.mdot(P1, P1), K.mdot(P12, P12), K.mdot(P1, P12)
    KK = ORD + 2
    fac = [math.factorial(k) for k in range(KK + 1)]
    M0 = {k: [0.0] * KK for k in mono}
    MA = {k: [0.0] * KK for k in mono}
    dmin, dmax = float("inf"), -float("inf")
    for xa, wa in zip(xs, ws):
        for v, wv in zip(xs, ws):
            xb, xc = (1 - xa) * v, (1 - xa) * (1 - v)
            w = wa * wv * (1 - xa)
            D = m2 - (xb * p1sq + xc * p12sq) + (xb * xb * p1sq + 2 * xb * xc * p1p12 + xc * xc * p12sq)
            if not D > 0:
                raise ValueError("complex Delta: outside the real-Delta families")
            dmin, dmax = min(dmin, D), max(dmax, D)
            mL = -math.log(D / mu2)
            pw = [1.0]
            for k in range(1, KK):
                pw.append(pw[-1] * mL / k)
            xbp = [1.0, xb, xb * xb, xb ** 3]
            xcp = [1.0, xc, xc * xc, xc ** 3]
            for (i, j) in mono:
                f = w * xbp[i] * xcp[j]
                fd = f / D
                a0, aa = M0[(i, j)], MA[(i, j)]
                for k in range(KK):
                    a0[k] += fd * pw[k]
                    aa[k] += f * pw[k]

    def integ(Nm, M):
        return [[[sum(Nm[mo][r][s] * M[mo][k] for mo in mono) for s in range(4)] for r in range(4)] for k in range(KK)]
    i0, ia, ib = integ(N0, M0), integ(A4, MA), integ(B, MA)
    g1 = gamma1_series(KK)
    ser = [[[0j] * 4 for _ in range(4)] for _ in range(KK + 1)]
    for a in range(KK):
        for b in range(KK - a):
            for r in range(4):
                for s in range(4):
                    ser[a + b + 1][r][s] += -g1[a] * i0[b][r][s]
                    ser[a + b][r][s] += 0.5 * g1[a] * ia[b][r][s]
                    if not drop_hv:
                        ser[a + b + 1][r][s] += -g1[a] * ib[b][r][s]
    pref = -1j / (16 * math.pi ** 2)
    T = [[[pref * ser[k + 1][r][s] for s in range(4)] for r in range(4)] for k in range(ORD)]
    pole = [[pref * ser[0][r][s] for s in range(4)] for r in range(4)]
    return T, pole, dmin, dmax


# ------------------------------------------------------------------ assembly
def lower(v):
    return [v[0], -v[1], -v[2], -v[3]]


def contract_T(T, e):
    el = lower(e)
    return [sum(T[r][s] * el[s] for s in range(4)) for r in range(4)]


def vertex_tree(ua, ub, uc, ka, kb, kc):
    d = K.mdot
    sub = lambda x, y: [p - q for p, q in zip(x, y)]
    return d(ua, ub) * d(sub(ka, kb), uc) + d(ub, uc) * d(sub(kb, kc), ua) + d(uc, ua) * d(sub(kc, ka), ub)


def vertex_contact(ua, ub, uc, Q):
    return K.mdot(ua, uc) * K.mdot(Q, ub) - K.mdot(ub, uc) * K.mdot(Q, ua)


# (family, bubble leg, gggg legs (a, b)) per directed real-family graph; derived again from the census in verify.py
REAL8 = {"D1868": ("TR2", "q", ("g1", "K")), "D1871": ("TR2", "q", ("g1", "K")),
         "D1874": ("TR2", "K", ("g1", "q")), "D1877": ("TR2", "K", ("g1", "q")),
         "D1910": ("TR1", "q", ("g2", "K")), "D1913": ("TR1", "q", ("g2", "K")),
         "D1916": ("TR1", "K", ("g2", "q")), "D1919": ("TR1", "K", ("g2", "q"))}


def states_for(p, mt, ref="none", a1=0.61 - 0.27j, a2=-0.18 + 0.44j, c1=0.37 + 0.21j, c2=-0.53 + 0.11j):
    """External states per helicity with the producer's reference variants:
    none (opposite beam), ref_top (reference p3), shift (eps_i + c_i p_i / E_i), eps_generic
    (eps_i(h) + a_i eps_i(-h) + c_i p_i / E_i), eps1_to_p1 (eps1 -> p1 in the two-loop amplitude only)."""
    hels = K.helicity_list()
    states = [K.external_states(p, mt, h) for h in hels]
    p1, p2, p3 = p[0], p[1], p[2]
    if ref == "ref_top":
        for st in states:
            for e, pp in (("e1", p1), ("e2", p2)):
                c = K.mdot(st[e], p3) / K.mdot(pp, p3)
                st[e] = [x - c * y for x, y in zip(st[e], pp)]
    elif ref == "shift":
        for st in states:
            st["e1"] = [x + c1 / p1[0] * y for x, y in zip(st["e1"], p1)]
            st["e2"] = [x + c2 / p2[0] * y for x, y in zip(st["e2"], p2)]
    elif ref == "eps_generic":
        for h, st in zip(hels, states):
            o1, o2 = K.eps_in(p1, -h[0]), K.eps_in(p2, -h[1])
            st["e1"] = [x + a1 * y + c1 / p1[0] * z for x, y, z in zip(st["e1"], o1, p1)]
            st["e2"] = [x + a2 * y + c2 / p2[0] * z for x, y, z in zip(st["e2"], o2, p2)]
    elif ref not in ("none", "eps1_to_p1"):
        raise ValueError(ref)
    return hels, states


def event_context(p, mt, ref="none"):
    hels, states = states_for(p, mt, ref)
    borns = [K.born_ordered(p, mt, st) for st in states]
    eps = [(st["e1"], st["e2"]) for st in states]
    if ref == "eps1_to_p1":   # Born fixed, eps1 -> p1 in the two-loop amplitude only
        eps = [([complex(x) for x in p[0]], e2) for (_, e2) in eps]
    JK = [K.k_current(st) for st in states]
    return {"hels": hels, "states": states, "borns": borns, "eps": eps, "JK": JK,
            "born_sum": sum(K.colour_project(b, b).real for b in borns)}


def heavy_tensors(p, mt, mu2, n, drop_hv=False, nodes=None):
    pH = p[4]
    out, info = {}, {}
    for fam, pg in (("TR2", p[1]), ("TR1", p[0])):
        q_in = [a - b for a, b in zip(pH, pg)]
        To1, pole1, dmin, dmax = triangle_tensor(pg, q_in, mt, mu2, n, (2, 1), drop_hv, nodes)
        To2, pole2, _, _ = triangle_tensor(q_in, pg, mt, mu2, n, (1, 2), drop_hv, nodes)
        out[fam] = {"o1": To1, "o2": To2}
        ql, pgl = lower(q_in), lower(pg)
        info[fam] = {"q2": K.mdot(q_in, q_in), "Delta_min": dmin, "Delta_max": dmax,
                     "uv_pole_maxabs": max(abs(x) for P_ in (pole1, pole2) for row in P_ for x in row),
                     "scale_maxabs_eps0": max(abs(x) for row in To1[0] for x in row),
                     "orientation_diff_maxabs_eps0..2": [max(abs(To1[k][r][s] - To2[k][r][s]) for r in range(4) for s in range(4))
                                                         for k in range(3)],
                     "ward_q_T_maxabs_eps0..2": [max(abs(sum(ql[r] * To1[k][r][s] for r in range(4))) for s in range(4))
                                                 for k in range(3)],
                     "ward_T_p_maxabs_eps0..2": [max(abs(sum(To1[k][r][s] * pgl[s] for s in range(4))) for r in range(4))
                                                 for k in range(3)]}
    return out, info


def sew(p, mt, mu2, ctx, heavy, orient, mutate=None, graphs=REAL8):
    """Contact graphs of the real families: per graph, per helicity {order: <B|M2>} (orders -1..2) and colour
    component amplitudes <basis_x|M2> per helicity and order."""
    pH = p[4]
    Kv = [a + b for a, b in zip(p[2], p[3])]
    NE = ORD
    i2c = {}
    out = {}
    for nm, (fam, bleg, (la, lb)) in graphs.items():
        pg = p[1] if fam == "TR2" else p[0]
        pother = p[0] if fam == "TR2" else p[1]
        q_in = [a - b for a, b in zip(pH, pg)]
        vec_k = {"q": [-x for x in q_in], "K": [-x for x in Kv], "g1": list(p[0]), "g2": list(p[1])}
        col = K.tree_vertex_colour((la, lb, bleg), "g2" if fam == "TR2" else "g1")
        if mutate == "swap_gggg_legs":      # Lorentz legs exchanged, colour order kept: an orientation error
            la, lb = lb, la
        if mutate == "colour_sign":
            col = [-x for x in col]
        gcol = K.gram_apply(col)
        Q = vec_k[bleg]
        q2v = K.mdot(Q, Q)
        key = (q2v, mutate == "i2_wrong_sheet")
        if key not in i2c:
            i2c[key] = contact_coefficient(q2v, mu2, NE + 2, mutate)
        cser = i2c[key]
        if mutate == "no_fermion_loop_sign":
            cser = [-x for x in cser]
        Tser = heavy[fam][orient[nm]]
        if mutate == "heavy_drop_positive_orders":
            Tser = [Tser[0]] + [[[0j] * 4 for _ in range(4)] for _ in Tser[1:]]
        hel_ser, camp = [], []
        q2in, K2 = K.mdot(q_in, q_in), K.mdot(Kv, Kv)
        for ih in range(len(ctx["hels"])):
            e1, e2 = ctx["eps"][ih]
            eg = e2 if fam == "TR2" else e1
            eo = e1 if fam == "TR2" else e2
            uK = [(-1j / K2) * x for x in ctx["JK"][ih]]
            amps = []
            for k in range(NE):
                uq = [(-1j / q2in) * x for x in contract_T(Tser[k], eg)]
                u = {"q": uq, "K": uK, "g1": eo if fam == "TR2" else None, "g2": eo if fam == "TR1" else None}
                if mutate == "X_first_term_only":
                    amps.append(K.mdot(u[la], u[bleg]) * K.mdot(Q, u[lb]))
                elif mutate == "X_Q_from_wrong_leg":
                    amps.append(vertex_contact(u[la], u[lb], u[bleg], vec_k[la]))
                else:
                    amps.append(vertex_contact(u[la], u[lb], u[bleg], Q))
            tot = {}
            for i, cv in enumerate(cser):
                for k in range(NE):
                    o = i - 1 + k
                    if o <= 2:
                        tot[o] = tot.get(o, 0) + cv * amps[k]
            comp = {o: [-1j * v * g for g in gcol] for o, v in tot.items()}
            camp.append(comp)
            b = ctx["borns"][ih]
            hel_ser.append({o: sum(b[x].conjugate() * c[x] for x in range(3)) for o, c in comp.items()})
        out[nm] = {"family": fam, "bubble_on": bleg, "Q2": q2v, "orientation": orient[nm], "hel": hel_ser,
                   "colour": camp}
    return out


def parents(p, ctx, heavy):
    """One-loop heavy parents with the tree vertex, per family and orientation: per helicity 2<B|M1> orders 0..2."""
    pH = p[4]
    Kv = [a + b for a, b in zip(p[2], p[3])]
    out = {}
    for fam in ("TR2", "TR1"):
        pg = p[1] if fam == "TR2" else p[0]
        pother = p[0] if fam == "TR2" else p[1]
        q_in = [a - b for a, b in zip(pH, pg)]
        kq, kK = [-x for x in q_in], [-x for x in Kv]
        gname = "g1" if fam == "TR2" else "g2"
        gcol = K.gram_apply(K.tree_vertex_colour((gname, "K", "q"), "g2" if fam == "TR2" else "g1"))
        q2in, K2 = K.mdot(q_in, q_in), K.mdot(Kv, Kv)
        for o in ("o1", "o2"):
            hel = []
            for ih in range(len(ctx["hels"])):
                e1, e2 = ctx["eps"][ih]
                eg = e2 if fam == "TR2" else e1
                eo = e1 if fam == "TR2" else e2
                uK = [(-1j / K2) * x for x in ctx["JK"][ih]]
                ser = {}
                for k in range(3):
                    uq = [(-1j / q2in) * x for x in contract_T(heavy[fam][o][k], eg)]
                    v = vertex_tree(eo, uK, uq, pother, kK, kq)
                    b = ctx["borns"][ih]
                    ser[k] = 2 * sum(b[x].conjugate() * (-1j * v * gcol[x]) for x in range(3))
                hel.append(ser)
            out[f"{fam}|{o}"] = hel
    return out
