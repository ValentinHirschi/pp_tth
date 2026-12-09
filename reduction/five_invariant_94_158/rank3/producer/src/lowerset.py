"""Exact multivariate polynomial interpolation mod p on a LOWER (downward-closed) set of a
tensor grid -- the sparse-grid replacement of the dense tensor interpolation of recon.py.

For a lower set L in N^d and distinct nodes x_v[0..] per axis, the points {x(k) : k in L}
are unisolvent for span{z^k : k in L}.  Coefficients follow from 1-D Newton divided
differences applied successively along each axis (every axis line of a lower set is a
prefix 0..m), then Newton -> monomial conversion axis by axis.  Vectorised over many
entries (rows of C).  All arithmetic is int64 mod p, p < 2^31.
"""

import numpy as np


class LowerSet:
    def __init__(self, K, nodes, p):
        """K: (n, d) int array of exponent vectors forming a lower set; nodes: list of d int lists."""
        self.K = np.ascontiguousarray(K, dtype=np.int64)
        self.n, self.d = self.K.shape
        self.p = p
        self.nodes = [np.array([int(x) % p for x in nv], dtype=np.int64) for nv in nodes]
        self.box = self.K.max(axis=0) + 2  # room for +1 lookups
        self.rad = np.cumprod(np.concatenate([[1], self.box[:-1]])).astype(np.int64)
        self.lut = np.full(int(np.prod(self.box)), -1, dtype=np.int64)
        self.lut[self.K @ self.rad] = np.arange(self.n)
        # lower-set property
        for j in range(self.d):
            m = self.K[:, j] > 0
            prev = self.lut[(self.K[m] - np.eye(self.d, dtype=np.int64)[j]) @ self.rad]
            if (prev < 0).any():
                raise ValueError("not a lower set")

    def points(self):
        """(n, d) residues of the interpolation points."""
        return np.stack([self.nodes[j][self.K[:, j]] for j in range(self.d)], axis=1)

    def interpolate(self, V, block=64):
        """V: (m, n) values at points() -> (m, n) monomial coefficients on K (mod p).

        Points-major internally (contiguous row gathers), entries processed in column blocks
        of `block` to bound temporaries; inverses of node differences from a small table."""
        p = self.p
        V = np.asarray(V)
        out = np.empty(V.shape, dtype=np.int64)
        e = np.eye(self.d, dtype=np.int64)
        plan = []  # precomputed index sets, shared by all entry blocks
        for stage in ("dd", "mono"):
            for j in range(self.d):
                x = self.nodes[j]
                kj = self.K[:, j]
                mx = int(kj.max())
                if mx == 0:
                    continue
                if stage == "dd":
                    pred = np.full(self.n, -1, dtype=np.int64)
                    m = kj > 0
                    pred[m] = self.lut[(self.K[m] - e[j]) @ self.rad]
                    tab = np.zeros((mx + 1, mx + 1), dtype=np.int64)  # tab[i, k] = 1/(x_i - x_{i-k})
                    for i in range(1, mx + 1):
                        for k in range(1, i + 1):
                            tab[i, k] = pow(int((x[i] - x[i - k]) % p), -1, p)
                    for k in range(1, mx + 1):
                        sel = np.nonzero(kj >= k)[0]
                        plan.append(("dd", sel, pred[sel], tab[kj[sel], k][:, None]))
                else:
                    succ = np.full(self.n, -1, dtype=np.int64)
                    sk = self.K + e[j]
                    inbox = (sk < self.box).all(axis=1)
                    succ[inbox] = self.lut[sk[inbox] @ self.rad]
                    for k in range(mx - 1, -1, -1):
                        sel = np.nonzero((kj >= k) & (succ >= 0))[0]
                        if len(sel):
                            plan.append(("mono", sel, succ[sel], int(x[k])))
        for c0 in range(0, V.shape[0], block):
            C = np.ascontiguousarray(V[c0:c0 + block].T, dtype=np.int64) % p  # (n, b)
            for kind, sel, other, f in plan:
                if kind == "dd":
                    C[sel] = (C[sel] - C[other]) % p * f % p
                else:
                    C[sel] = (C[sel] - f * C[other]) % p
            out[c0:c0 + block] = C.T
        return out

    def evaluate(self, C, Z):
        """C: (m, n) monomial coefficients; Z: (q, d) residues -> (m, q) values."""
        p = self.p
        mon = np.ones((len(Z), self.n), dtype=np.int64)
        for j in range(self.d):
            mx = int(self.K[:, j].max())
            pw = np.ones((len(Z), mx + 1), dtype=np.int64)
            for k in range(1, mx + 1):
                pw[:, k] = pw[:, k - 1] * (Z[:, j] % p) % p
            mon = mon * pw[:, self.K[:, j]] % p
        out = np.zeros((C.shape[0], len(Z)), dtype=np.int64)
        for i in range(C.shape[0]):  # exact: accumulate products mod p
            out[i] = (C[i][None, :] * mon % p).sum(axis=1) % p
        return out


def _inv_vec(a, p):
    e, r, b = p - 2, np.ones_like(a), a % p
    while e:
        if e & 1:
            r = r * b % p
        b = b * b % p
        e >>= 1
    return r


def lower_set_from_constraints(boxdeg, groups):
    """All k with k_v <= boxdeg[v] and sum_{v in g} k_v <= bound for each (g, bound) in groups."""
    d = len(boxdeg)
    grids = np.indices([b + 1 for b in boxdeg]).reshape(d, -1).T
    ok = np.ones(len(grids), dtype=bool)
    for g, bound in groups:
        ok &= grids[:, list(g)].sum(axis=1) <= bound
    return grids[ok]


def self_test(p=2147483647, seed=1):
    rng = np.random.default_rng(seed)
    K = lower_set_from_constraints([4, 3, 5], [((0, 1, 2), 6), ((1, 2), 5)])
    nodes = [rng.integers(2, p - 1, size=8).tolist() for _ in range(3)]
    L = LowerSet(K, nodes, p)
    Ctrue = rng.integers(0, p, size=(3, L.n))
    V = L.evaluate(Ctrue, L.points())
    C = L.interpolate(V)
    assert (C == Ctrue).all(), "lower-set interpolation self-test failed"
    return L.n


if __name__ == "__main__":
    print("self-test points:", self_test())
