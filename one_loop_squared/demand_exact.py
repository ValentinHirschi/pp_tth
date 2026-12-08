"""Exact per-column IBP valuation over Q(eps) at the archived 500 GeV chart (independent demand proof).

Ported from the independent depth audit (audit_columns.py) for the 500gev-positive release. It re-implements
the ScalarBank / moments / symmetry reduction of pp_tth in exact truncated Laurent series over Q and reduces
every unique scalar target of benchmarks/numerator-targets.jsonl (39 q qbar and 164 gg graphs) onto the
ordered masters of benchmarks/master-bank-keys.json, recording the lowest eps power of each master column.

Why this bounds the demand: a projected amplitude is sum_targets c_t(eps) * target, with numerator
coefficients c_t polynomial in eps. So the lowest weight power v_j of column j is >= the minimum over targets
computed here, and M1 through eps^2 needs column j at most through eps^(2 - min). The result is that no
3-, 4- or 5-line column has a negative power (so they need eps^2 and never eps^3), and that the negative
powers sit exactly in q qbar columns 0..7, 10 and gg columns 0..7, 12. The Rust valuations stored at the
archived point confirm that each of those -1 survives the numerator weighting (release_squared.demand_proof).

Inputs: tracked benchmarks only, plus the binary64 chart from fixtures/squared_transport_500gev.json.gz.
Cost: about 40 s, one thread, pure Python.

  python -B one_loop_squared/demand_exact.py [OUT.json]
"""
import gzip
import json
import sys
from fractions import Fraction as F
from itertools import combinations, permutations
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

MASS_ORD = {"zero": 0, "top": 1, "higgs": 2}


# ---- Exact Laurent series over Q up to a fixed cutoff order MAX_ORD ----
MAX_ORD = 4  # High enough so intermediate 1/eps divisions never lose poles or leading terms


class LSeries:
    """Exact Laurent series in eps: dict[int, Fraction], truncated at MAX_ORD."""
    __slots__ = ("c",)

    def __init__(self, c=None):
        self.c = {k: v for k, v in (c or {}).items() if v != 0 and k <= MAX_ORD}

    @staticmethod
    def const(val):
        v = F(val)
        return LSeries({0: v}) if v != 0 else LSeries()

    @staticmethod
    def D_minus(k):
        """D - k = (4 - k) - 2 eps."""
        return LSeries({0: F(4 - k), 1: F(-2)})

    def is_zero(self):
        return not self.c

    def val(self):
        return min(self.c) if self.c else None

    def __neg__(self):
        return LSeries({k: -v for k, v in self.c.items()})

    def __add__(self, other):
        out = dict(self.c)
        for k, v in other.c.items():
            nv = out.get(k, F(0)) + v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return LSeries(out)

    def __sub__(self, other):
        out = dict(self.c)
        for k, v in other.c.items():
            nv = out.get(k, F(0)) - v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return LSeries(out)

    def __mul__(self, other):
        if not self.c or not other.c:
            return LSeries()
        out = {}
        for k1, v1 in self.c.items():
            for k2, v2 in other.c.items():
                k = k1 + k2
                if k <= MAX_ORD:
                    out[k] = out.get(k, F(0)) + v1 * v2
        return LSeries(out)

    def scale_q(self, q):
        q = F(q)
        if q == 0 or not self.c:
            return LSeries()
        return LSeries({k: v * q for k, v in self.c.items()})

    def inv(self):
        if not self.c:
            raise ZeroDivisionError("inverting zero Laurent series")
        v0 = min(self.c)
        a0 = self.c[v0]
        # self = a0 * eps^v0 * (1 + sum_{m>=1} r_m eps^m)
        # 1/self = (1/a0) * eps^{-v0} * sum_{n>=0} b_n eps^n
        # need -v0 + n <= MAX_ORD => n <= MAX_ORD + v0
        nmax = MAX_ORD + v0
        if nmax < 0:
            return LSeries()
        r = {k - v0: val / a0 for k, val in self.c.items() if k > v0}
        b = [F(0)] * (nmax + 1)
        b[0] = F(1)
        for n in range(1, nmax + 1):
            s = F(0)
            for m, rm in r.items():
                if m <= n:
                    s += rm * b[n - m]
            b[n] = -s
        inv_a0 = F(1) / a0
        return LSeries({n - v0: b[n] * inv_a0 for n in range(nmax + 1) if b[n] != 0})

    def __truediv__(self, other):
        return self * other.inv()


def square(shift):
    a, b, c, d = shift
    cd = c * d
    return (
        (c + d) * (a + b + c + d),
        cd,
        a * b - cd,
        -a * c - cd,
        -a * d - cd,
        -b * c - cd,
        -b * d - cd,
    )


def canonical_with_slots(props):
    n = len(props)
    if n == 0:
        return ((), ()), []
    pairs = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            diff = tuple(props[i]["shift"][k] - props[j]["shift"][k] for k in range(4))
            pairs[i][j] = pairs[j][i] = square(diff)
    best = None
    for perm in permutations(range(n)):
        masses = tuple(props[p]["mass"] for p in perm)
        masses_key = tuple(MASS_ORD[m] for m in masses)
        intervals = tuple(pairs[perm[i]][perm[j]] for i in range(n) for j in range(i + 1, n))
        cand = (masses_key, intervals)
        if best is None or cand < best[0]:
            best = (cand, (masses, intervals), list(perm))
    return best[1], best[2]


def is_scaleless(masses, intervals):
    if any(m != "zero" for m in masses):
        return False
    return all(iv == (0, 0, 0, 0, 0, 0, 0) for iv in intervals)


def inv_and_kernel_q(M):
    n = len(M)
    A = [row[:] + [F(1 if i == j else 0) for j in range(n)] for i, row in enumerate(M)]
    pivots = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, n) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        s = A[r][c]
        A[r] = [x / s for x in A[r]]
        for i in range(n):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(2 * n)]
        pivots.append(c)
        r += 1
    if len(pivots) == n:
        return [row[n:] for row in A], []
    free = [c for c in range(n) if c not in pivots]
    ker = []
    for fc in free:
        v = [F(0)] * n
        v[fc] = F(1)
        for row_idx, pc in enumerate(pivots):
            v[pc] = -A[row_idx][fc]
        ker.append(v)
    return None, ker


def solve_lseries_system(block, n):
    """Gaussian elimination over LSeries for an n x (n + m) augmented matrix."""
    # Because diagonal entries can be O(eps) while off-diagonal are O(1), pick pivot with MINIMUM valuation!
    ncols = len(block[0])
    A = [[x for x in row] for row in block]
    for c in range(n):
        best_r = None
        best_v = None
        for r in range(c, n):
            v = A[r][c].val()
            if v is not None and (best_v is None or v < best_v):
                best_v = v
                best_r = r
        assert best_r is not None, f"singular LSeries matrix at col {c}"
        A[c], A[best_r] = A[best_r], A[c]
        inv_piv = A[c][c].inv()
        A[c] = [x * inv_piv for x in A[c]]
        for r in range(n):
            if r != c and not A[r][c].is_zero():
                fac = A[r][c]
                A[r] = [A[r][j] - fac * A[c][j] for j in range(ncols)]
    return A


def compositions(total, length):
    out = []
    def rec(rem, n, pref):
        if n == 1:
            out.append(tuple(pref + [rem]))
            return
        for x in range(1, rem + 2 - n):
            rec(rem - x, n - 1, pref + [x])
    rec(total, length, [])
    return out


def add_scaled(dst, src, w):
    if w.is_zero():
        return
    for col, val in src.items():
        nv = dst.get(col, LSeries()) + val * w
        if nv.is_zero():
            dst.pop(col, None)
        else:
            dst[col] = nv


def coordinate_layout(props):
    """Match src/numerator.rs ProjectionFrame::coordinate_layout."""
    # Build the 5 linear rows for propagators: each propagator is k^2 + 2 k.r + r^2 - m^2
    # Wait: let's check how ProjectionFrame::coordinate_layout chooses coordinates!
    # Actually for n=5 all 5 are Propagator(0..5); for n<5, Propagator(0..n) + needed ISPs
    # We'll verify linearly independent rows in (k^2, 2k.p1, 2k.p2, 2k.p3, 2k.p4).
    rows = []
    coords = []
    def indep(cand, basis):
        M = [r[:] for r in basis] + [cand[:]]
        r = 0
        for c in range(5):
            piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
            if piv is None:
                continue
            M[r], M[piv] = M[piv], M[r]
            s = M[r][c]
            M[r] = [x / s for x in M[r]]
            for i in range(len(M)):
                if i != r and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [M[i][j] - f * M[r][j] for j in range(5)]
            r += 1
        return r == len(basis) + 1

    for i, p in enumerate(props):
        cand = [F(1)] + [F(x) for x in p["shift"]]
        if indep(cand, rows):
            rows.append(cand)
            coords.append(("Prop", i))
    for i in range(5):
        if len(coords) == 5:
            break
        cand = [F(1 if j == i else 0) for j in range(5)]
        if indep(cand, rows):
            rows.append(cand)
            coords.append(("Isp", i))
    assert len(coords) == 5
    return coords


def build_sym_relations():
    def make_key(c_family, beam_cross, top_cross, sel):
        if c_family:
            q2, q3, m3 = ([1, 0, 0, 0], [1, 1, 0, 0], "top")
        else:
            q2, q3, m3 = ([0, 1, 0, 0], [0, 1, 0, -1], "zero")
        all_p = [
            ([0, 0, 0, 0], "top"),
            (q2, "top"),
            (q3, m3),
            ([1, 1, 0, -1], "zero"),
            ([1, 1, -1, -1], "top"),
        ]
        props = []
        for idx in sel:
            sh, m = list(all_p[idx][0]), all_p[idx][1]
            if beam_cross:
                sh[0], sh[1] = sh[1], sh[0]
            if top_cross:
                sh[2], sh[3] = sh[3], sh[2]
            props.append({"shift": sh, "mass": m})
        return canonical_with_slots(props)[0]

    rels = []
    for top_cross in (False, True):
        b = lambda beam, slots: make_key(False, beam, top_cross, slots)
        one = (1, 0, 0, 0, 0, 0, 0)
        rels.append([(b(False, [0, 1, 2, 3]), one), (b(True, [0, 1, 2, 3]), tuple(-x for x in one))])
        w = [1, 0, -1, 0, 0, 0, -1]
        v = [-1, 0, 0, 0, 0, 0, 1]
        u = [-1, 0, 1, 0, 1, 0, 0]
        t = [1, 0, 0, 0, -1, 0, 0]
        if top_cross:
            for c in (w, v, u, t):
                c[3], c[4] = c[4], c[3]
                c[5], c[6] = c[6], c[5]
        rels.append([
            (b(False, [0, 1, 3]), tuple(w)),
            (b(False, [0, 1, 2]), tuple(v)),
            (b(True, [0, 1, 3]), tuple(u)),
            (b(True, [0, 1, 2]), tuple(t)),
        ])
    rels.append([
        (make_key(False, False, False, [0, 1, 4]), (-2, 0, 1, 0, 0, 1, 1)),
        (make_key(False, True, False, [0, 1, 4]), (2, 0, -1, -1, -1, 0, 0)),
        (make_key(True, False, False, [1, 2, 4]), (2, 0, 0, 0, 0, -1, -1)),
        (make_key(True, True, False, [1, 2, 4]), (-2, 0, 0, 1, 1, 0, 0)),
    ])
    return rels


class ExactBank:
    def __init__(self, inv, families_list, ref_keys):
        self.inv = inv
        # Build sector catalog
        reps = {}
        for props in families_list:
            for r in range(1, len(props) + 1):
                for comb in combinations(props, r):
                    key, perm = canonical_with_slots(comb)
                    sort_key = (len(key[0]), tuple(MASS_ORD[m] for m in key[0]), key[1])
                    if sort_key not in reps:
                        reps[sort_key] = (key, [comb[i] for i in perm])
        ordered = [reps[k] for k in sorted(reps)]
        self.sectors = []
        self.index = {}
        for idx, (key, props) in enumerate(ordered):
            self.index[key] = idx
            self.sectors.append((key, props))
        # Build pinches
        self.pinches = []
        for key, props in self.sectors:
            p_list = []
            for drop in range(len(props)):
                orig = [i for i in range(len(props)) if i != drop]
                sub = [props[i] for i in orig]
                skey, perm = canonical_with_slots(sub)
                if len(sub) == 0:
                    p_list.append((None, []))
                else:
                    p_list.append((self.index[skey], [orig[i] for i in perm]))
            self.pinches.append(p_list)
        # Classify sectors
        self.geometry = []
        self.local_masters = []
        for idx, (key, props) in enumerate(self.sectors):
            masses, intervals = key
            n = len(masses)
            if is_scaleless(masses, intervals):
                self.geometry.append(("Scaleless", None, None))
                continue
            Y = [[F(0)] * n for _ in range(n)]
            p = 0
            for i in range(n):
                for j in range(i, n):
                    val = self.mass(masses[i]) + self.mass(masses[j])
                    if i != j:
                        val -= self.lin(intervals[p])
                        p += 1
                    Y[i][j] = Y[j][i] = val
            Minv, ker = inv_and_kernel_q(Y)
            if Minv is not None:
                row_sums = [sum(row) for row in Minv]
                if sum(row_sums) == 0:
                    self.geometry.append(("VanishingGram", Minv, row_sums))
                else:
                    col = len(self.local_masters)
                    self.local_masters.append(idx)
                    self.geometry.append(("Master", Minv, col))
            else:
                vec = min(ker, key=lambda v: sum(1 for x in v if x != 0))
                if sum(vec) == 0:
                    self.geometry.append(("Translation", None, vec))
                else:
                    self.geometry.append(("CayleyNull", None, vec))
        # Build symmetry projection (CommonBank)
        local_key_to_col = {self.sectors[s][0]: i for i, s in enumerate(self.local_masters)}
        nloc = len(self.local_masters)
        block = []
        for rel in build_sym_relations():
            if all(k in local_key_to_col for k, _ in rel):
                row = [F(0)] * nloc
                for k, iv in rel:
                    row[local_key_to_col[k]] += self.lin(iv)
                block.append(row)
        # RREF of block to eliminate pivot columns (choose rightmost or leftmost? Let's match ref_keys!)
        # Actually ref_keys gives the exact kept columns! Let's check which columns are eliminated.
        ref_set = set(ref_keys)
        self.kept_local = [i for i, s in enumerate(self.local_masters) if self.sectors[s][0] in ref_set]
        assert [self.sectors[self.local_masters[i]][0] for i in self.kept_local] == ref_keys, "kept order mismatch"
        elim_local = [i for i in range(nloc) if i not in set(self.kept_local)]
        # Express each eliminated local master in terms of kept_local using block
        self.proj = [{self.kept_local.index(i): F(1)} if i in set(self.kept_local) else {} for i in range(nloc)]
        if elim_local:
            assert len(block) == len(elim_local)
            # Solve block[:, elim] * x_elim = -block[:, kept] * x_kept
            m = len(elim_local)
            A = [[block[r][c] for c in elim_local] + [-block[r][c] for c in self.kept_local] for r in range(m)]
            for c in range(m):
                piv = next(i for i in range(c, m) if A[i][c] != 0)
                A[c], A[piv] = A[piv], A[c]
                s = A[c][c]
                A[c] = [x / s for x in A[c]]
                for i in range(m):
                    if i != c and A[i][c] != 0:
                        f = A[i][c]
                        A[i] = [A[i][j] - f * A[c][j] for j in range(m + len(self.kept_local))]
            for r, ec in enumerate(elim_local):
                self.proj[ec] = {j: A[r][m + j] for j in range(len(self.kept_local)) if A[r][m + j] != 0}
        self.cache = {}
        self.shifted_corners = {}

    def mass(self, m):
        return F(0) if m == "zero" else (F(1) if m == "top" else self.inv[1])

    def lin(self, iv):
        return sum(F(c) * x for c, x in zip(iv, self.inv))

    def twice_dot(self, a, b):
        ab = tuple(a[i] + b[i] for i in range(4))
        s, x, y = square(ab), square(a), square(b)
        return self.lin(tuple(s[i] - x[i] - y[i] for i in range(7)))

    def reduce_id(self, shift, sid, a):
        if 0 in a:
            drop = a.index(0)
            psid, slots = self.pinches[sid][drop]
            if psid is None:
                return {}
            return self.reduce_id(shift, psid, tuple(a[s] for s in slots))
        key = (shift, sid, a)
        if key in self.cache:
            return dict(self.cache[key])
        kind, Minv, aux = self.geometry[sid]
        ans = {}
        if kind == "Scaleless":
            pass
        elif kind == "Translation":
            vec = aux
            j = next(i for i, x in enumerate(vec) if x != 0)
            for i, w in enumerate(vec):
                if i == j or w == 0:
                    continue
                b = list(a)
                b[i] -= 1
                b[j] += 1
                row = self.reduce_id(shift, sid, tuple(b))
                add_scaled(ans, row, LSeries.const(-w / vec[j]))
        elif kind == "CayleyNull":
            vec = aux
            supp = [i for i, w in enumerate(vec) if w != 0]
            total = sum(a)
            if len(supp) == 1:
                i = supp[0]
                denom = LSeries.D_minus(total + a[i] - 2 * shift)
                inv_d = denom.inv()
                for j in range(len(a)):
                    if j == i:
                        continue
                    b = list(a)
                    b[i] -= 1
                    b[j] += 1
                    row = self.reduce_id(shift, sid, tuple(b))
                    add_scaled(ans, row, inv_d.scale_q(a[j]))
            else:
                self._reduce_null_level(shift, sid, total, vec)
                return dict(self.cache[key])
        else:
            dot_j = next((j for j, p in enumerate(a) if p > 1), None)
            if dot_j is not None:
                base = list(a)
                base[dot_j] -= 1
                total = sum(base)
                inv_row = Minv[dot_j]
                ij = F(1, base[dot_j])
                base_row = self.reduce_id(shift, sid, tuple(base))
                for i, q in enumerate(inv_row):
                    if q == 0:
                        continue
                    scale = ij * q
                    diag = LSeries.D_minus(total + base[i] - 2 * shift).scale_q(scale)
                    add_scaled(ans, base_row, diag)
                    for k in range(len(base)):
                        if k == i:
                            continue
                        b = list(base)
                        b[i] -= 1
                        b[k] += 1
                        row = self.reduce_id(shift, sid, tuple(b))
                        add_scaled(ans, row, LSeries.const(-scale * base[k]))
            else:
                if kind == "Master":
                    ans[aux] = LSeries.const(1)
                elif kind == "VanishingGram":
                    for i, w in enumerate(aux):
                        if w == 0:
                            continue
                        b = list(a)
                        b[i] = 0
                        row = self.reduce_id(shift, sid, tuple(b))
                        add_scaled(ans, row, LSeries.const(-w))
                else:
                    raise RuntimeError(kind)
        self.cache[key] = ans
        return dict(ans)

    def _reduce_null_level(self, shift, sid, total, vec):
        all_c = compositions(total, len(vec))
        pos = {a: i for i, a in enumerate(all_c)}
        n = len(all_c)
        nloc = len(self.local_masters)
        block = [[LSeries() for _ in range(n + nloc)] for _ in range(n)]
        vsum = sum(vec)
        common = LSeries.D_minus(total - 2 * shift).scale_q(vsum)
        for r, a in enumerate(all_c):
            block[r][r] = common
            for i, w in enumerate(vec):
                if w == 0:
                    continue
                for j, p in enumerate(a):
                    wt = LSeries.const(w * p)
                    b = list(a)
                    b[i] -= 1
                    b[j] += 1
                    bt = tuple(b)
                    if bt in pos:
                        block[r][pos[bt]] = block[r][pos[bt]] - wt
                    else:
                        lower = self.reduce_id(shift, sid, bt)
                        for col, val in lower.items():
                            block[r][n + col] = block[r][n + col] + wt * val
        sol = solve_lseries_system(block, n)
        for a, row in zip(all_c, sol):
            ans = {col: row[n + col] for col in range(nloc) if not row[n + col].is_zero()}
            self.cache[(shift, sid, a)] = ans

    def lower_corner(self, shift, col):
        if shift == 0:
            return {col: LSeries.const(1)}
        if (shift, col) in self.shifted_corners:
            return dict(self.shifted_corners[(shift, col)])
        sid = self.local_masters[col]
        n = len(self.sectors[sid][0][0])
        _, Minv, _ = self.geometry[sid]
        b = [sum(r) for r in Minv]
        bsum = sum(b)
        lower = shift - 1
        denom = LSeries.D_minus(n - 1 - 2 * lower).scale_q(bsum)
        factor = -denom.inv()
        out = dict(self.lower_corner(lower, col))
        for i, c in enumerate(b):
            if c == 0:
                continue
            a = [1] * n
            a[i] = 0
            row = self.reduce_to_base(lower, sid, tuple(a))
            add_scaled(out, row, LSeries.const(c))
        out = {k: v * factor for k, v in out.items() if not (v * factor).is_zero()}
        self.shifted_corners[(shift, col)] = out
        return dict(out)

    def reduce_to_base(self, shift, sid, a):
        local = self.reduce_id(shift, sid, a)
        if shift == 0:
            return local
        out = {}
        for col, v in local.items():
            row = self.lower_corner(shift, col)
            add_scaled(out, row, v)
        return out

    def tensor_moment(self, props, a, vectors, shift):
        if not vectors:
            pos = [i for i, e in enumerate(a) if e > 0]
            sub = [props[i] for i in pos]
            key, perm = canonical_with_slots(sub)
            sid = self.index[key]
            return self.reduce_to_base(shift, sid, tuple(a[pos[i]] for i in perm))
        first, rest = vectors[0], vectors[1:]
        nxt = shift + 1
        out = {}
        for j, b in enumerate(a):
            if b == 0:
                continue
            c = self.twice_dot(first, props[j]["shift"]) * b
            if c == 0:
                continue
            dot = list(a)
            dot[j] += 1
            row = self.tensor_moment(props, tuple(dot), rest, nxt)
            add_scaled(out, row, LSeries.const(c))
        for j, other in enumerate(rest):
            c = -self.twice_dot(first, other)
            if c == 0:
                continue
            rem = rest[:j] + rest[j + 1:]
            row = self.tensor_moment(props, a, rem, nxt)
            add_scaled(out, row, LSeries.const(c))
        return out

    def polynomial(self, props, a, factors, lin_facs):
        anchor = next((i for i, e in enumerate(a) if e > 0), None)
        if anchor is None:
            return {}
        if not factors:
            return self.tensor_moment(props, a, lin_facs, 0)
        kind, payload = factors[0]
        rest = factors[1:]
        if kind == "Lin":
            return self.polynomial(props, a, rest, lin_facs + [payload])
        r, m = payload
        lower = list(a)
        lower[anchor] -= 1
        out = self.polynomial(props, tuple(lower), rest, lin_facs)
        base = props[anchor]
        v = tuple(r[i] - base["shift"][i] for i in range(4))
        if v != (0, 0, 0, 0):
            row = self.polynomial(props, a, rest, lin_facs + [v])
            add_scaled(out, row, LSeries.const(1))
        s, t = square(r), square(base["shift"])
        const = self.lin(tuple(s[i] - t[i] for i in range(7))) + self.mass(base["mass"]) - self.mass(m)
        if const != 0:
            row = self.polynomial(props, a, rest, lin_facs)
            add_scaled(out, row, LSeries.const(const))
        return out

    def reduce_target(self, props, coords, powers):
        n = len(props)
        factors = []
        for a, p in zip(powers[:n], props):
            if a < 0:
                factors.extend([("Quad", (tuple(p["shift"]), p["mass"]))] * (-a))
        isps = iter(powers[n:])
        for ckind, idx in coords:
            if ckind == "Isp":
                a = next(isps)
                assert a <= 0
                if idx == 0:
                    q = ("Quad", ((0, 0, 0, 0), "zero"))
                else:
                    sh = tuple(1 if j + 1 == idx else 0 for j in range(4))
                    q = ("Lin", sh)
                factors.extend([q] * (-a))
        phys = tuple(max(a, 0) for a in powers[:n])
        local = self.polynomial(props, phys, factors, [])
        # Project local masters onto CommonBank kept masters
        common = {}
        for lcol, val in local.items():
            for gcol, coeff in self.proj[lcol].items():
                add_scaled(common, {gcol: val}, LSeries.const(coeff))
        return common


def chart():
    tr = json.loads(gzip.decompress((HERE / "fixtures/squared_transport_500gev.json.gz").read_bytes()))
    pts = [tr["channels"][ch]["solution"]["point"] for ch in ("qqbar", "gg")]
    assert pts[0] == pts[1]
    return pts[0], tr


def valuations(verbose=False):
    point, tr = chart()
    inv = [F(1), F(point["h"])] + [F(x) for x in point["coordinates"]]
    fams = json.loads((ROOT / "benchmarks/one-loop-families.json").read_text())
    keys_json = json.loads((ROOT / "benchmarks/master-bank-keys.json").read_text())
    diag_fam = {}
    for ch in ("qqbar", "gg"):
        for entry in fams["channels"][ch]["inventory"]["diagram_families"]:
            for name in entry["diagram_names"]:
                diag_fam[(ch, name)] = entry["family"]["propagators"]
    raw_targets = {"qqbar": [], "gg": []}
    for line in (ROOT / "benchmarks/numerator-targets.jsonl").read_text().splitlines():
        row = json.loads(line)
        raw_targets[row["channel"]].append((row["graph"], row["target_powers"]))
    summary = {}
    for ch in ("qqbar", "gg"):
        fam_list = [e["family"]["propagators"] for e in fams["channels"][ch]["inventory"]["diagram_families"]]
        ref_keys = [(tuple(x["masses"]), tuple(tuple(iv) for iv in x["intervals"])) for x in keys_json[ch]]
        masters = tr["channels"][ch]["solution"]["masters"]
        same_order = [(tuple(m["masses"]), tuple(tuple(iv) for iv in m["intervals"])) for m in masters] == ref_keys
        bank = ExactBank(inv, fam_list, ref_keys)
        min_val = [None] * len(ref_keys)
        count = [0] * len(ref_keys)
        seen = set()
        for g, tps in raw_targets[ch]:
            props = diag_fam[(ch, g)]
            coords = coordinate_layout(props)
            fkey = (tuple((p["mass"], tuple(p["shift"])) for p in props), tuple(coords))
            for tp in tps:
                ukey = (fkey, tuple(tp))
                if ukey in seen:
                    continue
                seen.add(ukey)
                for col, ls in bank.reduce_target(props, coords, tp).items():
                    v = ls.val()
                    if v is not None:
                        count[col] += 1
                        min_val[col] = v if min_val[col] is None else min(min_val[col], v)
        cols = [{"column": j, "lines": len(k[0]), "min_target_eps_power": min_val[j],
                 "required_through_at_most": None if min_val[j] is None else 2 - min_val[j],
                 "active_unique_targets": count[j]} for j, k in enumerate(ref_keys)]
        summary[ch] = {"unique_targets": len(seen), "masters": len(ref_keys),
                       "master_order_equals_transport": same_order,
                       "negative_power_columns": [c["column"] for c in cols if (c["min_target_eps_power"] or 0) < 0],
                       "multi_line_negative_power_columns": [c["column"] for c in cols if c["lines"] >= 3 and (c["min_target_eps_power"] or 0) < 0],
                       "unused_columns": [c["column"] for c in cols if c["min_target_eps_power"] is None],
                       "columns": cols}
        if verbose:
            print(ch, {k: v for k, v in summary[ch].items() if k != "columns"})
    return summary


def main():
    out = valuations(verbose=True)
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
