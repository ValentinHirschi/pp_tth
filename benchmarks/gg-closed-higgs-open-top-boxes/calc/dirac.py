"""Clifford algebra in integer dimension Dn = 4 + n (n even) with the 4D algebra embedded (HV: externals 4D).

Gamma^mu = gamma^mu (x) 1          (mu = 0..3, Dirac representation, same as k7q2 kin.GAMMA)
Gamma^{4+a} = gamma5 (x) i E^a     (a = 0..n-1, E^a Hermitian Euclidean Clifford generators, (E^a)^2 = 1)
so {Gamma^mu, Gamma^nu} = 2 eta^{mu nu},  eta = diag(+, -, ..., -).  External spinors u (x) chi, chi = first basis vector.
Every fully contracted quantity is a polynomial in n; we evaluate it at n = 0, 2, 4, 6 (and 8 as a degree check) and
continue to n = -2 eps.
"""
import numpy as np

S1 = np.array([[0, 1], [1, 0]], complex)
S2 = np.array([[0, -1j], [1j, 0]], complex)
S3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)


def _blk(a, b, c, d):
    return np.block([[a, b], [c, d]])


Z2 = np.zeros((2, 2), complex)
G4 = [_blk(I2, Z2, Z2, -I2)] + [_blk(Z2, s, -s, Z2) for s in (S1, S2, S3)]
G5 = 1j * G4[0] @ G4[1] @ G4[2] @ G4[3]


def euclid_clifford(n):
    """n Hermitian matrices of size 2^(n/2) with {E^a, E^b} = 2 delta."""
    if n == 0:
        return [], 1
    k = n // 2
    mats = []
    for j in range(k):
        for s in (S1, S2):
            m = np.array([[1]], complex)
            for i in range(k):
                m = np.kron(m, S3 if i < j else (s if i == j else I2))
            mats.append(m)
    return mats, 2 ** k


class Cliff:
    def __init__(self, n):
        assert n % 2 == 0 and n >= 0
        self.n, self.D = n, 4 + n
        E, de = euclid_clifford(n)
        self.de = de
        Ie = np.eye(de, dtype=complex)
        G = [np.kron(g, Ie) for g in G4] + [np.kron(G5, 1j * e) for e in E]
        self.G = np.array(G)                       # [D, d, d]
        self.d = self.G.shape[1]
        self.eta = np.diag([1.0] + [-1.0] * (self.D - 1))
        self.Ie = Ie
        chi = np.zeros(de, complex)
        chi[0] = 1
        self.chi = chi

    def slash(self, v):
        """v: contravariant components, length <= D (padded with zeros); returns Gamma^mu v_mu."""
        vv = np.zeros(self.D, complex)
        vv[:len(v)] = v
        return np.einsum("m,mab->ab", self.eta @ vv, self.G)

    def ext_row(self, ubar4):
        return np.kron(np.asarray(ubar4, complex).reshape(1, 4), self.chi.reshape(1, -1).conj())[0]

    def ext_col(self, v4):
        return np.kron(np.asarray(v4, complex).reshape(4, 1), self.chi.reshape(-1, 1))[:, 0]

    def selfcheck(self):
        D, G, eta = self.D, self.G, self.eta
        err = 0.0
        for a in range(D):
            for b in range(D):
                ac = G[a] @ G[b] + G[b] @ G[a] - 2 * eta[a, b] * np.eye(self.d)
                err = max(err, float(np.max(np.abs(ac))))
        # gamma^mu gamma_mu = D ;  gamma^mu gamma^nu gamma_mu = -(D-2) gamma^nu
        gg = sum(eta[a, a] * G[a] @ G[a] for a in range(D))
        err = max(err, float(np.max(np.abs(gg - D * np.eye(self.d)))))
        for nu in range(D):
            x = sum(eta[a, a] * G[a] @ G[nu] @ G[a] for a in range(D))
            err = max(err, float(np.max(np.abs(x + (D - 2) * G[nu]))))
        return err
