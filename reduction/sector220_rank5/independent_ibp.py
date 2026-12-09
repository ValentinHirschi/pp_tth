"""Independent full-sector momentum-space IBP checks at a small seed box and two fresh primes.

The review regenerates the literal basis, reduces 76 rank-0/1/2 words to all
13 masters, and checks a new directional differential equation. Further tests
substitute reconstructed rows in higher-rank identities. The final 15,120
identities project to the top two rows, using a saved rank-five auxiliary dump.
Only file decoding is shared with the release's solver.
"""

import json
import re
import time
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path

from common import HERE, read, table_at

FRESH_PRIMES = [2305843009213693951, 2305843009213693921]
RATIONAL_EPS = [Q(1, 7), Q(2, 11), Q(-3, 13)]

VEC = ("k", "l", "p1", "p2", "t", "tb")
EXT = ("p1", "p2", "t", "tb")
PROPS = (
    ((0, 1, -1, -1, 0, 0), 0),  # D1: (l - p1 - p2)^2
    ((0, 1, 0, 0, 0, 0), 0),  # D2: l^2
    ((1, -1, 0, 0, 0, 0), 0),  # D3: (k - l)^2
    ((1, -1, 0, 1, 0, 0), 0),  # D4: (k - l + p2)^2
    ((1, 0, -1, 0, 0, 0), 0),  # D5: (k - p1)^2
    ((1, 0, 0, 0, 0, 0), 0),  # D6: k^2
    ((0, 1, -1, -1, 0, 1), 1),  # D7: (l - p1 - p2 + tb)^2 - 1
    ((0, 1, 0, 0, -1, 0), 1),  # D8: (l - t)^2 - 1
)
ISPS = (("k", "t"), ("k", "tb"), ("l", "p2"))
MASK220_SLOTS = (2, 3, 4, 6, 7)
NUM_SLOTS = (0, 1, 5, 8, 9, 10)
SP_LIST = (("k", "k"), ("l", "l"), ("k", "l")) + tuple(
    (q, e) for q in ("k", "l") for e in EXT
)
SP_IDX = {pair: i for i, pair in enumerate(SP_LIST)}


def native_gram(chart):
    h, s, t13, t14, t23, t24 = chart
    g = {
        ("p1", "p1"): Q(0),
        ("p2", "p2"): Q(0),
        ("t", "t"): Q(1),
        ("tb", "tb"): Q(1),
        ("p1", "p2"): s / 2,
        ("p1", "t"): (1 - t13) / 2,
        ("p1", "tb"): (1 - t14) / 2,
        ("p2", "t"): (1 - t23) / 2,
        ("p2", "tb"): (1 - t24) / 2,
        ("t", "tb"): (h + 2 - s - t13 - t14 - t23 - t24) / 2,
    }
    return {**g, **{(b, a): v for (a, b), v in g.items()}}


def check_routing_and_crossing(chart):
    g = native_gram(chart)
    h, s, t13, t14, t23, t24 = chart

    def dot_ext(u, v):
        return sum(a * b * g[(x, y)] for x, a in u.items() for y, b in v.items())

    q = {
        1: {"tb": -1},
        2: {"p1": -1, "p2": -1, "t": 1, "tb": 1},
        3: {"t": -1},
        4: {"p1": 1},
        5: {"p2": 1},
    }
    assert all(sum(v.get(e, 0) for v in q.values()) == 0 for e in EXT)
    assert {i: dot_ext(q[i], q[i]) for i in range(1, 6)} == {
        1: Q(1),
        2: h,
        3: Q(1),
        4: Q(0),
        5: Q(0),
    }

    v_paper = {
        "v12": 2 * dot_ext(q[1], q[2]),
        "v23": 2 * dot_ext(q[2], q[3]),
        "v34": 2 * dot_ext(q[3], q[4]),
        "v45": 2 * dot_ext(q[4], q[5]),
        "v15": 2 * dot_ext(q[5], q[1]),
        "mTsq": Q(1),
        "qsq": h,
    }
    assert v_paper == {
        "v12": s + t13 + t23 - 2 - h,
        "v23": s + t14 + t24 - 2 - h,
        "v34": t13 - 1,
        "v45": s,
        "v15": t24 - 1,
        "mTsq": Q(1),
        "qsq": h,
    }

    def vec_add(*terms):
        out = {v: 0 for v in VEC}
        for c, d in terms:
            for k, val in d.items():
                out[k] += c * val
        return tuple(out[v] for v in VEC)

    l1 = {"l": -1, "p1": 1, "p2": 1}
    l2 = {"k": -1, "l": 1, "p2": -1}
    paper_rhos = {
        1: (vec_add((1, l1)), 0),
        2: (vec_add((1, l1), (1, q[1])), 1),
        3: (vec_add((1, l1), (1, q[1]), (1, q[2])), 1),
        4: (vec_add((1, l1), (1, q[1]), (1, q[2]), (1, q[3])), 0),
        5: (vec_add((1, l1), (1, l2)), 0),
        6: (vec_add((1, l2)), 0),
        7: (vec_add((1, l2), (1, q[5])), 0),
    }
    slot_to_rho = {0: 1, 1: 4, 2: 7, 3: 6, 4: 5, 6: 2, 7: 3}
    for slot, rho in slot_to_rho.items():
        nmom, nm2 = PROPS[slot]
        pmom, pm2 = paper_rhos[rho]
        assert nm2 == pm2 and (pmom == nmom or pmom == tuple(-x for x in nmom))
    return v_paper, slot_to_rho


def parse_basis_independent(v_paper):
    entries = read(HERE / "basis.json")["rows"]

    def padd(a, b):
        out = dict(a)
        for k, v in b.items():
            nv = out.get(k, Q(0)) + v
            if nv:
                out[k] = nv
            elif k in out:
                del out[k]
        return out

    def pmul(a, b):
        out = {}
        for k1, v1 in a.items():
            for k2, v2 in b.items():
                k = k1 + k2
                nv = out.get(k, Q(0)) + v1 * v2
                if nv:
                    out[k] = nv
                elif k in out:
                    del out[k]
        return out

    class Sym:
        def __init__(self, terms, den=None):
            self.t = terms
            self.d = den if den is not None else {0: Q(1)}

        @staticmethod
        def lift(x):
            return x if isinstance(x, Sym) else Sym({((0,) * 11, None): {0: Q(x)}})

        def __add__(a, b):
            b = Sym.lift(b)
            t = {k: pmul(p, b.d) for k, p in a.t.items()}
            for k, p in b.t.items():
                t[k] = padd(t.get(k, {}), pmul(p, a.d))
            return Sym({k: v for k, v in t.items() if v}, pmul(a.d, b.d))

        __radd__ = __add__

        def __neg__(a):
            return Sym({k: {e: -v for e, v in p.items()} for k, p in a.t.items()}, a.d)

        def __sub__(a, b):
            return a + (-Sym.lift(b))

        def __rsub__(a, b):
            return Sym.lift(b) - a

        def __mul__(a, b):
            b = Sym.lift(b)
            t = {}
            for (d1, r1), p1 in a.t.items():
                for (d2, r2), p2 in b.t.items():
                    assert not (r1 and r2)
                    k = (tuple(x + y for x, y in zip(d1, d2)), r1 or r2)
                    t[k] = padd(t.get(k, {}), pmul(p1, p2))
            return Sym({k: v for k, v in t.items() if v}, pmul(a.d, b.d))

        __rmul__ = __mul__

        def __truediv__(a, b):
            b = Sym.lift(b)
            assert len(b.t) == 1
            (db, rb), pb = next(iter(b.t.items()))
            assert rb is None
            return a * Sym({(tuple(-x for x in db), None): b.d}, pb)

        def __rtruediv__(a, b):
            return Sym.lift(b) / a

        def __pow__(a, n):
            if n >= 0:
                r = Sym.lift(1)
                for _ in range(n):
                    r = r * a
                return r
            return Sym.lift(1) / (a ** (-n))

    rho_to_slot = {1: 0, 4: 1, 7: 2, 6: 3, 5: 4, 2: 6, 3: 7}
    env = {"ep": Sym({((0,) * 11, None): {1: Q(1)}})}
    for k, v in v_paper.items():
        env[k] = Sym.lift(v)
    for j in range(1, 12):
        d = [0] * 11
        d[j - 1] = -1
        env[f"z{j}"] = Sym({(tuple(d), None): {0: Q(1)}})
    for r in ("sqrtG1", "sqrtG5", "sqrtC1"):
        env[r] = Sym({((0,) * 11, r): {0: Q(1)}})

    rows = []
    for idx, pw, ins_s in entries:
        sec = sum(1 << j for j, x in enumerate(pw) if x)
        if sec & ~118:
            continue
        expr = re.sub(r"\s+", "", ins_s).replace("^", "**")
        val = eval(expr, {"__builtins__": {}}, env)
        roots = {r for (_, r) in val.t}
        assert len(roots) == 1
        root = roots.pop()
        low = min(min(p.keys()) for p in val.t.values())
        max_den = max(val.d.keys())
        den_list = [val.d.get(i, Q(0)) for i in range(max_den + 1)]
        terms = []
        for (dots, _), p in val.t.items():
            tot = [a + b for a, b in zip(pw, dots)]
            w = [0] * 11
            for j, x in enumerate(tot, 1):
                if x:
                    w[rho_to_slot[j]] = x
            mdeg = max(p.keys())
            plist = [p.get(i, Q(0)) for i in range(low, mdeg + 1)]
            terms.append((tuple(w), plist))
        terms.sort()
        rows.append(
            {
                "row": idx,
                "paper_sector": sec,
                "root": root,
                "epsilon_power": low,
                "denominator": den_list,
                "terms": terms,
            }
        )
    return rows


def invert_matrix_Q(M):
    n = len(M)
    A = [list(map(Q, r)) + [Q(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        s = A[c][c]
        A[c] = [x / s for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [r[n:] for r in A]


class ZeroSharedIBP:
    def __init__(self, chart):
        self.g = native_gram(chart)
        self.forms = []
        for mom, m2 in PROPS:
            lin, c = self.dot(mom, mom)
            self.forms.append((lin, c - m2))
        for a, b in ISPS:
            u = tuple(int(v == a) for v in VEC)
            v = tuple(int(x == b) for x in VEC)
            self.forms.append(self.dot(u, v))
        M = [[f[0].get(j, Q(0)) for j in range(11)] for f in self.forms]
        self.inv = invert_matrix_Q(M)
        self.grad = {}
        for a in range(11):
            for q in VEC:
                for v in VEC:
                    self.grad[(a, q, v)] = self._slot_grad(
                        a, q, tuple(int(x == v) for x in VEC)
                    )

    def dot(self, u, v):
        lin, c = {}, Q(0)
        for i, a in enumerate(VEC):
            if not u[i]:
                continue
            for j, b in enumerate(VEC):
                if not v[j]:
                    continue
                x = u[i] * v[j]
                if a in EXT and b in EXT:
                    c += x * self.g[(a, b)]
                else:
                    idx = SP_IDX[(a, b)] if (a, b) in SP_IDX else SP_IDX[(b, a)]
                    lin[idx] = lin.get(idx, Q(0)) + x
        return lin, c

    def expand(self, lin, c):
        slots = {}
        const = c
        for j, x in lin.items():
            for a, y in enumerate(self.inv[j]):
                if y:
                    slots[a] = slots.get(a, Q(0)) + x * y
                    const -= x * y * self.forms[a][1]
        return {a: v for a, v in slots.items() if v}, const

    def _slot_grad(self, a, q, v_vec):
        qi = VEC.index(q)
        if a < 8:
            mom = PROPS[a][0]
            if not mom[qi]:
                return {}, Q(0)
            lin, c = self.dot(v_vec, mom)
            s, k = self.expand(lin, c)
            f = 2 * mom[qi]
            return {b: f * x for b, x in s.items()}, f * k
        x, y = ISPS[a - 8]
        other = y if x == q else (x if y == q else None)
        if other is None:
            return {}, Q(0)
        return self.expand(*self.dot(v_vec, tuple(int(z == other) for z in VEC)))

    def ibp_eq(self, seed, q, v):
        out = {}
        if v == q:
            out[seed] = (Q(0), Q(1))
        for a, n in enumerate(seed):
            if not n:
                continue
            slots, const = self.grad[(a, q, v)]
            if not slots and not const:
                continue
            raised = list(seed)
            raised[a] += 1
            if const:
                tw = tuple(raised)
                c0, cd = out.get(tw, (Q(0), Q(0)))
                out[tw] = (c0 - n * const, cd)
            for b, coeff in slots.items():
                w = list(raised)
                w[b] -= 1
                tw = tuple(w)
                c0, cd = out.get(tw, (Q(0), Q(0)))
                out[tw] = (c0 - n * coeff, cd)
        return {w: c for w, c in out.items() if c[0] or c[1]}

    def is_scaleless(self, mask):
        slots = [s for s in range(8) if (mask >> s) & 1]
        if not slots:
            return True
        m = len(slots)
        if not (
            any(PROPS[s][0][0] for s in slots) and any(PROPS[s][0][1] for s in slots)
        ):
            return True
        U = {}
        for i in range(m):
            ai, bi = PROPS[slots[i]][0][0], PROPS[slots[i]][0][1]
            for j in range(i + 1, m):
                aj, bj = PROPS[slots[j]][0][0], PROPS[slots[j]][0][1]
                det_ij = (ai * bj - aj * bi) ** 2
                if det_ij:
                    e = [0] * m
                    e[i] = e[j] = 1
                    U[tuple(e)] = U.get(tuple(e), Q(0)) + det_ij
        U = {k: v for k, v in U.items() if v}
        if not U:
            return True

        def ext_dot(si, sj):
            mi, mj = PROPS[si][0][2:], PROPS[sj][0][2:]
            return sum(
                mi[a] * mj[b] * self.g[(EXT[a], EXT[b])]
                for a in range(4)
                for b in range(4)
            )

        F = {}
        for i in range(m):
            ai, bi = PROPS[slots[i]][0][0], PROPS[slots[i]][0][1]
            for j in range(m):
                aj, bj = PROPS[slots[j]][0][0], PROPS[slots[j]][0][1]
                cij = bi * aj - ai * bj
                if not cij:
                    continue
                for r in range(m):
                    ar, br = PROPS[slots[r]][0][0], PROPS[slots[r]][0][1]
                    cir = bi * ar - ai * br
                    if not cir:
                        continue
                    ed = ext_dot(slots[j], slots[r])
                    if not ed:
                        continue
                    e = [0] * m
                    e[i] += 1
                    e[j] += 1
                    e[r] += 1
                    F[tuple(e)] = F.get(tuple(e), Q(0)) + Q(cij * cir) * ed
        for ue, uv in U.items():
            for r in range(m):
                cr = ext_dot(slots[r], slots[r]) - PROPS[slots[r]][1]
                if not cr:
                    continue
                e = list(ue)
                e[r] += 1
                F[tuple(e)] = F.get(tuple(e), Q(0)) - uv * cr
        F = {k: v for k, v in F.items() if v}
        if not F:
            return True
        exps = list(U.keys()) + list(F.keys())
        mat = [[Q(x) for x in e] + [Q(1)] for e in exps]
        rk = 0
        for col in range(m):
            piv = next((r for r in range(rk, len(mat)) if mat[r][col] != 0), None)
            if piv is None:
                continue
            mat[rk], mat[piv] = mat[piv], mat[rk]
            s = mat[rk][col]
            mat[rk] = [x / s for x in mat[rk]]
            for r in range(len(mat)):
                if r != rk and mat[r][col] != 0:
                    f = mat[r][col]
                    mat[r] = [x - f * y for x, y in zip(mat[r], mat[rk])]
            rk += 1
        return all(r[-1] == 0 for r in mat[rk:])


def mask_of(w):
    return sum(1 << i for i in range(8) if w[i] > 0)


def integral_key(w):
    m = mask_of(w)
    lines = bin(m).count("1")
    dots = sum(max(x - 1, 0) for x in w)
    rank = -sum(min(x, 0) for x in w)
    return (lines, m, dots, rank, w)


def mod_Q(q, p):
    q = Q(q)
    return (q.numerator % p) * pow(q.denominator % p, -1, p) % p


def eval_rat_mod_p(f, x, p):
    num = 0
    for c in reversed(f["numerator"]):
        num = (num * x + mod_Q(c, p)) % p
    den = 0
    for c in reversed(f["denominator"]):
        den = (den * x + mod_Q(c, p)) % p
    return num * pow(den, -1, p) % p


def invert_mod_p(M, p):
    n = len(M)
    A = [r[:] + [int(i == j) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] % p != 0), None)
        if piv is None:
            return None
        A[c], A[piv] = A[piv], A[c]
        inv = pow(A[c][c], -1, p)
        A[c] = [(x * inv) % p for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [(x - f * y) % p for x, y in zip(A[r], A[c])]
    return [r[n:] for r in A]


class FastLaportaSystem:
    """Precomputed symbolic IBP system with integer-indexed fast modular Gaussian elimination."""

    def __init__(self, ibp, non_scaleless, seed_specs):
        """seed_specs: dict {lines: [(dots, rank), ...]}."""
        self.non_scaleless = non_scaleless
        raw_eqs = []
        all_words = set()
        for m in sorted(non_scaleless, key=lambda x: (bin(x).count("1"), x)):
            lines = bin(m).count("1")
            pos_slots = [s for s in range(8) if (m >> s) & 1]
            zero_slots = [s for s in range(11) if s not in pos_slots]
            seen_seeds = set()
            for dots, rk in seed_specs.get(lines, []):
                for extra in combinations_with_replacement(pos_slots, dots):
                    for nums in combinations_with_replacement(zero_slots, rk):
                        w = [0] * 11
                        for s in pos_slots:
                            w[s] = 1
                        for s in extra:
                            w[s] += 1
                        for s in nums:
                            w[s] -= 1
                        seed = tuple(w)
                        if seed in seen_seeds:
                            continue
                        seen_seeds.add(seed)
                        for q in ("k", "l"):
                            for v in VEC:
                                raw = ibp.ibp_eq(seed, q, v)
                                filt = {
                                    u: c
                                    for u, c in raw.items()
                                    if mask_of(u) in non_scaleless
                                }
                                if filt:
                                    raw_eqs.append(filt)
                                    all_words.update(filt.keys())
        # Assign integer column IDs in INCREASING order of complexity (highest ID = lead pivot!)
        self.words = sorted(all_words, key=integral_key)
        self.w2id = {w: i for i, w in enumerate(self.words)}
        self.eqs_int = [
            [(self.w2id[u], c0, cd) for u, (c0, cd) in eq.items()] for eq in raw_eqs
        ]

    def solve_mod_p(self, p, eps_m):
        d_m = (4 - 2 * eps_m) % p
        pivots = {}  # lead_id -> {col_id: coeff_mod_p}
        for eq in self.eqs_int:
            row = {}
            for uid, c0, cd in eq:
                v = (mod_Q(c0, p) + mod_Q(cd, p) * d_m) % p
                if v:
                    row[uid] = v
            while row:
                lead = max(row)
                c_lead = row.pop(lead)
                if lead in pivots:
                    for col, pv in pivots[lead].items():
                        nv = (row.get(col, 0) - c_lead * pv) % p
                        if nv:
                            row[col] = nv
                        elif col in row:
                            del row[col]
                else:
                    inv = pow(c_lead, -1, p)
                    pivots[lead] = {col: (val * inv) % p for col, val in row.items()}
                    break
        return pivots

    def make_reducer(self, pivots, basis_rows, p, eps_m):
        cache = {}

        def red_id(uid):
            if uid in cache:
                return cache[uid]
            if uid not in pivots:
                res = {uid: 1}
                cache[uid] = res
                return res
            acc = {}
            for u, c in pivots[uid].items():
                sub = red_id(u)
                neg_c = (-c) % p
                for m, mv in sub.items():
                    nv = (acc.get(m, 0) + neg_c * mv) % p
                    if nv:
                        acc[m] = nv
                    elif m in acc:
                        del acc[m]
            cache[uid] = acc
            return acc

        n = len(basis_rows)
        basis_red = []
        masters_set = set()
        for b in basis_rows:
            rv = {}
            for w, poly in b["terms"]:
                c = 0
                for coeff in reversed(poly):
                    c = (c * eps_m + mod_Q(coeff, p)) % p
                if not c:
                    continue
                sub = red_id(self.w2id[w])
                for m, mv in sub.items():
                    nv = (rv.get(m, 0) + c * mv) % p
                    if nv:
                        rv[m] = nv
                    elif m in rv:
                        del rv[m]
            basis_red.append(rv)
            masters_set.update(rv.keys())
        masters = sorted(masters_set)
        assert len(masters) == n, (
            f"Expected {n} masters, got {len(masters)}: {[self.words[m] for m in masters]}"
        )
        B = [[basis_red[i].get(masters[j], 0) for j in range(n)] for i in range(n)]
        Binv = invert_mod_p(B, p)
        assert Binv is not None
        m_idx = {m: j for j, m in enumerate(masters)}

        def to_t1(word):
            if mask_of(word) not in self.non_scaleless:
                return [0] * n
            uid = self.w2id.get(word)
            if uid is None:
                return None
            sub = red_id(uid)
            if any(m not in m_idx for m in sub):
                return None
            out = [0] * n
            for m, mv in sub.items():
                j = m_idx[m]
                for i in range(n):
                    out[i] = (out[i] + mv * Binv[j][i]) % p
            return out

        return [self.words[m] for m in masters], to_t1


def review():
    if not __debug__:
        raise ValueError(
            "The independent identity verifier needs Python assertions enabled"
        )
    t0 = time.perf_counter()
    report = {}

    manifest = read(HERE / "manifest-500.json.gz")
    table = table_at("500")
    chart = [Q(x) for x in manifest["chart"]]

    # 1. Routing, masses, crossing
    v_paper, slot_to_rho = check_routing_and_crossing(chart)
    report["routing_and_crossing"] = {
        "verified": True,
        "paper_kinematics": {k: str(v) for k, v in v_paper.items()},
        "slot_to_rho": slot_to_rho,
    }

    # 2. Independent basis.m parsing vs manifest
    basis_rows = parse_basis_independent(v_paper)
    assert len(basis_rows) == 13
    assert [r["row"] for r in basis_rows] == [b["row"] for b in manifest["basis"]]
    for br, mb in zip(basis_rows, manifest["basis"]):
        assert br["paper_sector"] == mb["paper_sector"]
        assert br["root"] == mb["root"]
        assert br["epsilon_power"] == mb["normalization"]["epsilon_power"]
        assert [str(x) for x in br["denominator"]] == mb["normalization"]["denominator"]
        mterms = [
            (tuple(t["word"]), [Q(c) for c in t["epsilon_polynomial"]])
            for t in mb["terms"]
        ]
        assert br["terms"] == mterms
    report["basis_parsing"] = {
        "verified": True,
        "rows_checked": [r["row"] for r in basis_rows],
    }

    # 3. Zero-shared-code scaleless subsectors
    ibp = ZeroSharedIBP(chart)
    non_scaleless = {
        m for m in range(256) if (m & ~220) == 0 and not ibp.is_scaleless(m)
    }
    report["scaleless_analysis"] = {
        "non_scaleless_submasks": sorted(non_scaleless),
        "non_scaleless_count": len(non_scaleless),
    }

    t1_rows = table["T1_rows"]
    assert t1_rows == [r["row"] for r in basis_rows]
    tab_map = {tuple(t["word"]): t["terms"] for t in table["targets"]}

    def eval_table_word(w, x, p):
        out = [0] * 13
        for term in tab_map[w]:
            out[t1_rows.index(term["T1_row"])] = eval_rat_mod_p(term["function"], x, p)
        return out

    # 4. Precompute FULL-SECTOR pure-Python Laporta system (zero RustRed!)
    # Compact box that closes to exact 13 masters & reduces all basis rows, DE derivatives,
    # and all d<=1, r<=1 (plus d=2, r=0 and d=0, r=2) mask-220 words!
    t_build = time.perf_counter()
    full_specs = {
        3: [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1)],
        4: [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1), (0, 2)],
        5: [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (0, 2)],
    }
    sys_full = FastLaportaSystem(ibp, non_scaleless, full_specs)
    build_s = time.perf_counter() - t_build

    # Build fresh-direction canonical DE operator
    FRESH_DIR = (Q(3), Q(-1), Q(2), Q(-5), Q(4), Q(1))
    g0 = native_gram(chart)
    g1 = native_gram([x + y for x, y in zip(chart, FRESH_DIR)])
    dg = {k: g1[k] - g0[k] for k in g0}
    pairs = [(a, b) for i, a in enumerate(EXT) for b in EXT[i:]]
    unknowns = [(i, j) for i in EXT for j in EXT]
    dmat = []
    for a, b in pairs:
        row = [
            (g0[(i, b)] if j == a else Q(0)) + (g0[(a, i)] if j == b else Q(0))
            for i, j in unknowns
        ]
        dmat.append(row + [dg[(a, b)]])
    rk = 0
    pivs = []
    for c in range(len(unknowns)):
        piv = next((r for r in range(rk, len(dmat)) if dmat[r][c] != 0), None)
        if piv is None:
            continue
        dmat[rk], dmat[piv] = dmat[piv], dmat[rk]
        s = dmat[rk][c]
        dmat[rk] = [x / s for x in dmat[rk]]
        for r in range(len(dmat)):
            if r != rk and dmat[r][c] != 0:
                f = dmat[r][c]
                dmat[r] = [x - f * y for x, y in zip(dmat[r], dmat[rk])]
        pivs.append(c)
        rk += 1
    assert all(r[-1] == 0 for r in dmat[rk:])
    op = {unknowns[c]: dmat[i][-1] for i, c in enumerate(pivs) if dmat[i][-1] != 0}

    def deriv_word(w):
        out = {}
        for (i, j), coeff in op.items():
            for a, n in enumerate(w):
                if not n:
                    continue
                slots, const = ibp.grad[(a, j, i)]
                if not slots and not const:
                    continue
                raised = list(w)
                raised[a] += 1
                if const:
                    tw = tuple(raised)
                    out[tw] = out.get(tw, Q(0)) - coeff * n * const
                for b, x in slots.items():
                    u = list(raised)
                    u[b] -= 1
                    tw = tuple(u)
                    out[tw] = out.get(tw, Q(0)) - coeff * n * x
        return {u: v for u, v in out.items() if v}

    v_t1, _ = check_routing_and_crossing([x + y for x, y in zip(chart, FRESH_DIR)])
    v_t2, _ = check_routing_and_crossing([x + 2 * y for x, y in zip(chart, FRESH_DIR)])
    basis_t1, basis_t2 = parse_basis_independent(v_t1), parse_basis_independent(v_t2)
    basis_deriv_terms = []
    for b0, b1, b2 in zip(basis_rows, basis_t1, basis_t2):
        basis_deriv_terms.append(
            [
                (w, p0, [(-3 * a + 4 * b - c) / 2 for a, b, c in zip(p0, p1, p2)])
                for (w, p0), (_, p1), (_, p2) in zip(
                    b0["terms"], b1["terms"], b2["terms"]
                )
            ]
        )
    ROOT_RADS = {
        "sqrtG1": lambda v: v["v12"] ** 2 - 4 * v["mTsq"] * v["qsq"],
        "sqrtG5": lambda v: (
            (v["qsq"] + v["v34"] - v["v15"]) ** 2
            - 4 * v["qsq"] * (v["mTsq"] + v["v34"])
        ),
        "sqrtC1": lambda v: v["qsq"] * (v["qsq"] - 4 * v["mTsq"]),
    }
    dlog_root = {}
    for rname, fn in ROOT_RADS.items():
        r0, r1, r2 = fn(v_paper), fn(v_t1), fn(v_t2)
        dlog_root[rname] = ((-3 * r0 + 4 * r1 - r2) / 2) / (2 * r0)
    de_words_needed = {w: deriv_word(w) for b in basis_rows for w, _ in b["terms"]}

    # Solve at 2 fresh primes x 3 rational epsilons!
    t_solve = time.perf_counter()
    direct_checks = []
    de_checks = []
    for p in FRESH_PRIMES:
        A_mats = []
        for eps_q in RATIONAL_EPS:
            eps_m = mod_Q(eps_q, p)
            pivots = sys_full.solve_mod_p(p, eps_m)
            masters, to_t1 = sys_full.make_reducer(pivots, basis_rows, p, eps_m)
            matched = 0
            matched_by_dr = {}
            for w in sorted(tab_map):
                vec = to_t1(w)
                if vec is None:
                    continue
                tvec = eval_table_word(w, eps_m, p)
                assert vec == tvec, (
                    f"FULL 13-MASTER MISMATCH at {w}, p={p}, eps={eps_q}"
                )
                matched += 1
                dr = f"d{sum(max(z - 1, 0) for z in w)}r{-sum(min(z, 0) for z in w)}"
                matched_by_dr[dr] = matched_by_dr.get(dr, 0) + 1
            direct_checks.append(
                {
                    "prime": p,
                    "rational_eps": str(eps_q),
                    "equations": len(sys_full.eqs_int),
                    "pivots": len(pivots),
                    "table_words_independently_verified_all_13_masters": matched,
                    "by_dots_rank": dict(sorted(matched_by_dr.items())),
                }
            )
            # Canonical DE
            n = 13
            M = []
            for b, dterms in zip(basis_rows, basis_deriv_terms):
                acc = [0] * n
                for w, p0, dp in dterms:
                    c = 0
                    for x in reversed(p0):
                        c = (c * eps_m + mod_Q(x, p)) % p
                    dc = 0
                    for x in reversed(dp):
                        dc = (dc * eps_m + mod_Q(x, p)) % p
                    rw = to_t1(w)
                    assert rw is not None
                    for i in range(n):
                        acc[i] = (acc[i] + dc * rw[i]) % p
                    for w2, cw in de_words_needed[w].items():
                        rw2 = to_t1(w2)
                        assert rw2 is not None, f"DE word {w2} outside pure-Python box"
                        f = c * mod_Q(cw, p) % p
                        for i in range(n):
                            acc[i] = (acc[i] + f * rw2[i]) % p
                M.append(acc)
            Nv = []
            for b in basis_rows:
                den = 0
                for x in reversed(b["denominator"]):
                    den = (den * eps_m + mod_Q(x, p)) % p
                Nv.append(pow(eps_m, b["epsilon_power"], p) * pow(den, -1, p) % p)
            dl = [
                mod_Q(dlog_root[b["root"]], p) if b["root"] else 0 for b in basis_rows
            ]
            omega = [
                [
                    (Nv[i] * M[i][j] * pow(Nv[j], -1, p) + (dl[i] if i == j else 0)) % p
                    for j in range(n)
                ]
                for i in range(n)
            ]
            inv_e = pow(eps_m, -1, p)
            A_mats.append([[(o * inv_e) % p for o in r] for r in omega])
        assert A_mats[0] == A_mats[1] == A_mats[2], (
            f"Canonical DE failed at fresh prime {p}"
        )
        de_checks.append(
            {
                "prime": p,
                "rational_epsilons": [str(x) for x in RATIONAL_EPS],
                "fresh_direction": [str(x) for x in FRESH_DIR],
                "eps_factorized_exact": True,
                "A_nonzero_entries": sum(1 for r in A_mats[0] for v in r if v),
            }
        )

    report["pure_python_full_sector_laporta"] = {
        "build_seconds": build_s,
        "solve_6_points_seconds": time.perf_counter() - t_solve,
        "direct_table_comparisons": direct_checks,
        "zero_rustred_canonical_DE": de_checks,
    }

    # 5. Full-13-master intra-table IBP identity verification (including higher-rank words!)
    # Solve lower sectors (<= 4 lines) up to dots=2, rank=2 (and 3-line dots=3, rank=2) once!
    t_intra = time.perf_counter()
    lower_ns = {m for m in non_scaleless if m != 220}
    lower_specs = {
        3: [(d, r) for d in range(4) for r in range(3) if d + r <= 4],
        4: [(d, r) for d in range(3) for r in range(3) if d + r <= 3],
    }
    sys_low = FastLaportaSystem(ibp, lower_ns, lower_specs)
    p0 = FRESH_PRIMES[0]
    eps0 = mod_Q(RATIONAL_EPS[0], p0)
    d0 = (4 - 2 * eps0) % p0
    piv_low = sys_low.solve_mod_p(p0, eps0)
    low_basis = [b for b in basis_rows if b["row"] not in (47, 48)]
    _, to_t1_low = sys_low.make_reducer(piv_low, low_basis, p0, eps0)

    intra_eqs = []
    for dots in range(2):
        for extra in combinations_with_replacement(MASK220_SLOTS, dots):
            for rk in range(5):
                for nums in combinations_with_replacement(NUM_SLOTS, rk):
                    w = [0] * 11
                    for s in MASK220_SLOTS:
                        w[s] = 1
                    for s in extra:
                        w[s] += 1
                    for s in nums:
                        w[s] -= 1
                    seed = tuple(w)
                    for q in ("k", "l"):
                        for v in VEC:
                            raw = ibp.ibp_eq(seed, q, v)
                            five = [u for u in raw if mask_of(u) == 220]
                            if five and all(u in tab_map for u in five):
                                intra_eqs.append(raw)

    tab_eval = {w: eval_table_word(w, eps0, p0) for w in tab_map}
    checked_full13 = skipped_low = 0
    verified_words_by_rank = {}
    for eq in intra_eqs:
        acc = [0] * 13
        ok = True
        for u, (c0, cd) in eq.items():
            c = (mod_Q(c0, p0) + mod_Q(cd, p0) * d0) % p0
            if not c:
                continue
            if mask_of(u) == 220:
                vec = tab_eval[u]
            else:
                lvec = to_t1_low(u)
                if lvec is None:
                    ok = False
                    break
                vec = lvec + [0, 0]
            for i in range(13):
                acc[i] = (acc[i] + c * vec[i]) % p0
        if not ok:
            skipped_low += 1
            continue
        assert not any(acc), "FULL 13-MASTER INTRA-TABLE IBP FAILED!"
        checked_full13 += 1
        for u in eq:
            if mask_of(u) == 220:
                rk_u = -sum(min(z, 0) for z in u)
                verified_words_by_rank.setdefault(rk_u, set()).add(u)

    report["full_13_master_intra_table_ibp"] = {
        "prime": p0,
        "rational_eps": str(RATIONAL_EPS[0]),
        "candidate_intra_table_identities": len(intra_eqs),
        "checked_full_13_master_identities": checked_full13,
        "skipped_lower_oob": skipped_low,
        "failed": 0,
        "distinct_table_words_verified_all_13_masters_by_rank": {
            str(k): len(v) for k, v in sorted(verified_words_by_rank.items())
        },
        "total_distinct_table_words_verified_all_13_masters": sum(
            len(v) for v in verified_words_by_rank.values()
        ),
        "seconds": time.perf_counter() - t_intra,
    }

    # 6. Exact characteristic-0 (NO modulo!) intra-table maximal-cut IBP + full 15,120 rank-5 max-cut check!
    t_q = time.perf_counter()
    x_q = Q(1, 7)
    d_q = 4 - 2 * x_q

    def eval_rat_Q(f, x):
        num = Q(0)
        for c in reversed(f["numerator"]):
            num = num * x + Q(c)
        den = Q(0)
        for c in reversed(f["denominator"]):
            den = den * x + Q(c)
        return num / den

    part_words = {u for eq in intra_eqs for u in eq if mask_of(u) == 220}
    tab_q_top = {
        w: [
            next(
                (
                    eval_rat_Q(t["function"], x_q)
                    for t in tab_map[w]
                    if t["T1_row"] == r
                ),
                Q(0),
            )
            for r in (47, 48)
        ]
        for w in part_words
    }
    for eq in intra_eqs:
        a47 = a48 = Q(0)
        for u, (c0, cd) in eq.items():
            if mask_of(u) != 220:
                continue
            c = c0 + cd * d_q
            a47 += c * tab_q_top[u][0]
            a48 += c * tab_q_top[u][1]
        assert a47 == 0 and a48 == 0

    cut_dump = read(HERE / "field-control.json.gz")["cut"]
    cut_idx = {tuple(w): i for i, w in enumerate(cut_dump["targets"])}
    pt0 = cut_dump["points"][0]
    p_cut, x_cut = pt0["prime"], pt0["epsilon"]
    d_cut = (4 - 2 * x_cut) % p_cut
    vals_cut = pt0["values"]
    idx47, idx48 = t1_rows.index(47), t1_rows.index(48)
    for w in tab_map:
        assert eval_table_word(w, x_cut, p_cut) == vals_cut[cut_idx[w]]
    mc_checked = 0
    for dots in range(2):
        for extra in combinations_with_replacement(MASK220_SLOTS, dots):
            for rk in range(5):
                for nums in combinations_with_replacement(NUM_SLOTS, rk):
                    w = [0] * 11
                    for s in MASK220_SLOTS:
                        w[s] = 1
                    for s in extra:
                        w[s] += 1
                    for s in nums:
                        w[s] -= 1
                    seed = tuple(w)
                    for q in ("k", "l"):
                        for v in VEC:
                            raw = ibp.ibp_eq(seed, q, v)
                            a47 = a48 = 0
                            for u, (c0, cd) in raw.items():
                                if mask_of(u) != 220:
                                    continue
                                c = (
                                    mod_Q(c0, p_cut) + mod_Q(cd, p_cut) * d_cut
                                ) % p_cut
                                row_u = vals_cut[cut_idx[u]]
                                a47 = (a47 + c * row_u[idx47]) % p_cut
                                a48 = (a48 + c * row_u[idx48]) % p_cut
                            assert a47 == 0 and a48 == 0
                            mc_checked += 1

    report["exact_Q_and_full_rank5_maxcut"] = {
        "characteristic_0_rational_eps": str(x_q),
        "char0_intra_table_identities_checked": len(intra_eqs),
        "full_rank5_maxcut_identities_checked": mc_checked,
        "table_vs_cut_dump_all_13_rows_matched": len(tab_map),
        "seconds": time.perf_counter() - t_q,
    }
    report["total_seconds"] = time.perf_counter() - t0
    return report


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--receipt", type=Path)
    args = p.parse_args()
    result = review()
    if args.receipt:
        args.receipt.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
