"""Unit tests of the dimensionally scaled polynomial extraction (calc/boxes.py), degrees 0..3, numpy only.

A synthetic 'numerator' with the dimensions of the class-D boxes (GeV^3 constant, GeV^2 linear, GeV quadratic, GeV^0
cubic coefficients, all in D = 4 + n with the HV extra-dimensional pieces) is extracted with
  * step = m_t, unit directions    -> every structure to <= 1e-13 relative (degree 0..3, trace pieces included)
  * step = 2 m_t, rotated directions -> the same to <= 1e-13 (consistent inverse scale step^-r and basis inverse);
    step = m_t / 2 to <= 1e-12
  * step = 1 GeV (the original)    -> rank-2/3 structures lose >= 1e-9 relative (the defect this release fixes)
  * step = 1.0 reproduces the original producer formula bit for bit.
Run: python -B tests/test_extraction.py   (or pytest)
"""
import itertools
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calc"))
import boxes  # noqa: E402
import dirac  # noqa: E402

MT = 173.3


def original_homogeneous_parts(f, v):
    ts = [1, 1j, -1, -1j]
    vals = [f(t * v) for t in ts]
    return [sum(vals[i] * ts[i] ** (-r) for i in range(4)) / 4 for r in range(4)]


class Poly:
    """N(k) = c0 + c1_M k^M + G2_MN k^M k^N + G3_MNR k^M k^N k^R in D = 4 + n (covariant coefficients, k contravariant).
    Extra-dimensional components (index >= 4) are isotropic, as for the boxes: G2_ab = x2 delta_ab,
    G3_{ab rho} = x3_rho delta_ab (and permutations), no odd extra-dim pieces."""

    def __init__(self, n, seed=1, shape=(2,)):
        rng = np.random.default_rng(seed)
        z = lambda *s: rng.normal(size=s + shape) + 1j * rng.normal(size=s + shape)  # noqa: E731
        self.n, self.D, self.shape = n, 4 + n, shape
        self.c0 = 3e10 * z()
        self.c1 = 2e7 * z(4)
        c2 = 1e4 * z(4, 4)
        self.c2 = (c2 + np.swapaxes(c2, 0, 1)) / 2
        c3 = 7.0 * z(4, 4, 4)
        self.c3 = sum(np.transpose(c3, p + (3,)) for p in itertools.permutations(range(3))) / 6
        self.x2 = 5e3 * z()
        self.x3 = 3.0 * z(4)
        self.mt = MT

    def numerator(self, C, k, rows, cols):
        k4, kx = k[:4], k[4:]
        kk = np.sum(kx * kx)          # sum over extra components (Euclidean delta)
        val = (self.c0 + np.tensordot(k4, self.c1, axes=(0, 0))
               + np.einsum("m,n,mn...->...", k4, k4, self.c2) + kk * self.x2
               + np.einsum("m,n,r,mnr...->...", k4, k4, k4, self.c3) + 3 * kk * np.tensordot(k4, self.x3, axes=(0, 0)))
        return val

    def expected(self):
        eta = np.diag([1.0, -1, -1, -1])
        # extracted structures use the original conventions: g00 = sum_m eta_mm N2(e_m,e_m) + n eta_44 N2(e4,e4) etc.
        g00 = sum(eta[m, m] * self.c2[m, m] for m in range(4)) + self.n * (-1) * self.x2
        gV = np.array([3 * (sum(eta[m, m] * self.c3[m, m, r] for m in range(4)) + self.n * (-1) * self.x3[r])
                       for r in range(4)])
        return {"T0": self.c0, "T1": self.c1, "t2": self.c2, "g00": g00, "t3": self.c3, "gV": gV}


def worst(got, exp):
    out = {}
    for k, e in exp.items():
        out[k] = float(np.max(np.abs(got[k] - e)) / np.max(np.abs(e)))
    return out


def run(n, step, basis):
    p = Poly(n)
    C = dirac.Cliff(n) if n <= 4 else type("C", (), {"D": 4 + n, "n": n, "eta": np.diag([1.0] + [-1.0] * (3 + n))})()
    got = boxes.contraction_coefficients(p, C, None, None, step=step, basis=basis)
    return worst(got, p.expected())


def test_scaled_unit():
    for n in (0, 2, 4, 6):
        w = run(n, MT, None)
        assert max(w.values()) < 1e-13, (n, w)


def test_step_and_direction_change():
    for n in (0, 2, 6):
        w = run(n, 2 * MT, boxes.probe_basis("skew", MT))
        assert max(w.values()) < 1e-13, (n, w)
        w = run(n, 0.5 * MT, None)          # a smaller radius costs ~ (2)^3 in the cubic part, still fine
        assert max(w.values()) < 1e-12, (n, w)


def test_unscaled_loses_digits():
    w = run(2, 1.0, None)
    assert w["t3"] > 1e-9 and w["gV"] > 1e-9, w        # the original defect is real and detectable
    assert w["T0"] < 1e-15


def test_step1_bit_identical_to_original():
    p = Poly(2)
    rng = np.random.default_rng(5)
    for _ in range(5):
        v = rng.normal(size=6) + 0j
        a = boxes.homogeneous_parts(lambda k: p.numerator(None, k, None, None), v, 1.0)
        b = original_homogeneous_parts(lambda k: p.numerator(None, k, None, None), v)
        assert all(np.array_equal(x, y) for x, y in zip(a, b))


def test_parse_step():
    assert boxes.parse_step("mt", MT) == MT and boxes.parse_step("2mt", MT) == 2 * MT and boxes.parse_step("1", MT) == 1.0


if __name__ == "__main__":
    rep = {}
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            rep[name] = "ok"
    rep["worst_rel_step_mt_n2"] = run(2, MT, None)
    rep["worst_rel_step_1GeV_n2"] = run(2, 1.0, None)
    rep["worst_rel_step_2mt_skew_n6"] = run(6, 2 * MT, boxes.probe_basis("skew", MT))
    import json
    print(json.dumps(rep, indent=1))
