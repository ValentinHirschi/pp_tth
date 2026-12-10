"""HV numerator engine for a product of two Dirac traces joined by D-dimensional indices.

Exact in D.  Every D-dimensional index (gluon indices, loop-momentum pairings) is split into its 4-dimensional
(hat) and (D-4)-dimensional (tilde) parts.  External vectors, the Born index and the closing spin sums are
4-dimensional.  For a string with tilde gammas, each tilde gamma is moved to the right end; a 4x4 object to the
right of n tilde gammas is conjugated by gamma5^n (gamma5 X gamma5 flips the sign of the odd part).  Then
  Tr[X~] = Tr_4[X^] * sum_{pairings} sign * prod g~ ,
and the g~ contracted across both traces close into cycles, each worth (D-4).  Hat indices are summed
explicitly with numpy einsum.  Output tables have the format of the public topline engine:
  {r: {w-monomial (tuple): complex array over powers of D}},   the loop momentum after the Feynman shift
  k = l - P,  P = sum_t w_t q_t, with l^{2r} replaced by the sum over pairings (the (-1/2)^r Gamma weights are
  applied by the integrator).

A string is a list of slots; a slot is a list of alternatives (coef, wmono, atom), atom one of
  ('M', 4x4 array)            constant matrix
  ('A', label, (4,4,4) array)  labelled 4-dim array X^{label} (upper index), e.g. gamma^beta or a Born bar string
  ('I', name)                 D-dimensional gamma^name
  ('L',)                      loop momentum l (slashed), D-dimensional
"""
from itertools import product
import numpy as np

I2 = np.eye(2)
SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
G0 = np.block([[I2, 0 * I2], [0 * I2, -I2]]).astype(complex)
GAM = np.array([G0] + [np.block([[0 * I2, s], [-s, 0 * I2]]) for s in SIG])     # gamma^mu, upper
METRIC = np.diag([1.0, -1.0, -1.0, -1.0])
GAMLO = np.einsum('mn,nij->mij', METRIC, GAM)                                     # gamma_mu
G5 = 1j * GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
I4 = np.eye(4, dtype=complex)


def slash(p):
    p = np.asarray(p)
    return GAM[0] * p[0] - GAM[1] * p[1] - GAM[2] * p[2] - GAM[3] * p[3]


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


# ---------------- slot builders ----------------
def M(mat, coef=1.0):
    return [(coef, None, ('M', np.asarray(mat, complex)))]


def Idx(name):
    return [(1.0, None, ('I', name))]


def Lab(label, arr):
    return [(1.0, None, ('A', label, np.asarray(arr, complex)))]


def loopslot(a, const_vec, qs, mass=0.0, mass_coef=1.0):
    """slot  (a k + c)slash + mass_coef*mass,  k = l - sum_t w_t q_t :
    alternatives  a*L,  -a w_t qslash_t,  cslash + mass."""
    n = len(qs)
    alts = [(a, None, ('L',))]
    for t, q in enumerate(qs):
        if np.any(np.asarray(q) != 0):
            e = [0] * n; e[t] = 1
            alts.append((-a, tuple(e), ('M', slash(q))))
    alts.append((1.0, None, ('M', slash(const_vec) + mass_coef * mass * I4)))
    return alts


def pairings(pos):
    """list of (sign, [(i,j),...]) for the ordered positions pos (trace sign convention)."""
    if not pos:
        return [(1, [])]
    out = []
    a = pos[0]
    for k in range(1, len(pos)):
        rest = pos[1:k] + pos[k + 1:]
        s = (-1) ** (k - 1)
        for s2, p in pairings(rest):
            out.append((s * s2, [(a, pos[k])] + p))
    return out


def _cycles(edges, nodes):
    par = {n: n for n in nodes}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in edges:
        par[f(a)] = f(b)
    return len({f(n) for n in nodes})


LETTERS = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'


def _contract(strings_items):
    """strings_items: two lists of items; item = ('m', 4x4) or ('g', label, (4,4,4) array upper, sign).
    Each label appears exactly twice overall; the second occurrence is lowered with the metric.
    Returns the scalar sum of Tr[string1] * Tr[string2]."""
    seen = {}
    lab_letter = {}
    ops, subs = [], []
    li = iter(LETTERS)
    for items in strings_items:
        if not items:
            return 0.0  # never happens (closing matrices always present)
        first = next(li)
        cur = first
        for k, it in enumerate(items):
            nxt = first if k == len(items) - 1 else next(li)
            if it[0] == 'm':
                ops.append(it[1]); subs.append(cur + nxt)
            else:
                _, label, arr, sgn = it
                if label in seen:
                    arr = np.einsum('mn,nij->mij', METRIC, arr)
                    L = lab_letter[label]
                else:
                    seen[label] = 1
                    L = next(li); lab_letter[label] = L
                ops.append(sgn * arr); subs.append(L + cur + nxt)
            cur = nxt
    return np.einsum(','.join(subs) + '->', *ops, optimize='greedy')


def two_trace_table(s1, s2, nmono, dmax=6):
    """s1, s2: lists of slots.  nmono: length of the w-monomial tuples.  Returns {r: {mono: D-array}}."""
    out = {}
    zero = (0,) * nmono
    for choice1 in product(*s1):
        for choice2 in product(*s2):
            coef = 1.0
            mono = [0] * nmono
            atoms = []
            for ch in (choice1, choice2):
                aa = []
                for c, wm, atom in ch:
                    coef = coef * c
                    if wm is not None:
                        mono = [x + y for x, y in zip(mono, wm)]
                    aa.append(atom)
                atoms.append(aa)
            if coef == 0:
                continue
            lpos = [(si, k) for si in (0, 1) for k, a in enumerate(atoms[si]) if a[0] == 'L']
            if len(lpos) % 2:
                continue
            r = len(lpos) // 2
            for _unused_sign, pr in pairings(lpos):     # loop-momentum pairings carry no sign
                at = [list(atoms[0]), list(atoms[1])]
                for n, (p, q) in enumerate(pr):
                    at[p[0]][p[1]] = ('I', 'l%d' % n)
                    at[q[0]][q[1]] = ('I', 'l%d' % n)
                dnames = sorted({a[1] for s in at for a in s if a[0] == 'I'})
                dpoly = np.zeros(dmax + 1, complex)
                for hat in product((True, False), repeat=len(dnames)):
                    ishat = dict(zip(dnames, hat))
                    items = []
                    tl = []
                    for si, s in enumerate(at):
                        ntil = 0
                        its = []
                        til = []
                        for a in s:
                            odd = ntil % 2 == 1
                            if a[0] == 'M':
                                its.append(('m', G5 @ a[1] @ G5 if odd else a[1]))
                            elif a[0] == 'A':
                                arr = np.einsum('ij,mjk,kl->mil', G5, a[2], G5) if odd else a[2]
                                its.append(('g', a[1], arr, 1.0))
                            elif a[0] == 'I':
                                if ishat[a[1]]:
                                    its.append(('g', a[1], GAM, -1.0 if odd else 1.0))
                                else:
                                    til.append((si, len(til), a[1]))
                                    ntil += 1
                        items.append(its)
                        tl.append(til)
                    if len(tl[0]) % 2 or len(tl[1]) % 2:
                        continue
                    # tilde factor
                    tf = {}
                    if tl[0] or tl[1]:
                        nodes = [(x[0], x[1]) for x in tl[0] + tl[1]]
                        name_pos = {}
                        for x in tl[0] + tl[1]:
                            name_pos.setdefault(x[2], []).append((x[0], x[1]))
                        ident = [tuple(v) for v in name_pos.values()]
                        for s1sign, p1 in pairings([(0, k) for k in range(len(tl[0]))]):
                            for s2sign, p2 in pairings([(1, k) for k in range(len(tl[1]))]):
                                c = _cycles(p1 + p2 + ident, nodes)
                                tf[c] = tf.get(c, 0) + s1sign * s2sign
                    else:
                        tf = {0: 1}
                    if all(v == 0 for v in tf.values()):
                        continue
                    val = _contract(items)
                    if val == 0:
                        continue
                    for c, mult in tf.items():
                        if mult == 0:
                            continue
                        # (D-4)^c
                        poly = np.array([1.0 + 0j])
                        for _ in range(c):
                            poly = np.convolve(poly, [-4.0, 1.0])
                        dpoly[:len(poly)] += mult * val * poly
                tab = out.setdefault(r, {})
                key = tuple(mono)
                tab[key] = tab.get(key, np.zeros(dmax + 1, complex)) + coef * dpoly
    # trim
    for r in out:
        for k in list(out[r]):
            a = out[r][k]
            nz = np.nonzero(np.abs(a) > 0)[0]
            out[r][k] = a[:nz[-1] + 1] if len(nz) else np.zeros(1, complex)
    return out


def eval_tab(tab_r, w, D):
    """same convention as the public integ.eval_tab: arr[k] multiplies D^k, w-monomial over the given w list."""
    out = 0
    for mono, arr in tab_r.items():
        c = np.polyval(arr[::-1], D)
        if np.all(c == 0):
            continue
        term = c
        for wt, e in zip(w, mono):
            if e:
                term = term * wt ** e
        out = out + term
    return out
