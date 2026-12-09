"""[single-heavy-gluon-ghost-28 copy of the k7q2 engine: ring/field extended by M = m_t^2,
plus integrate_massive_loop for the closed top; massless integration unchanged.]

Minimal exact D-dimensional Lorentz/Dirac algebra and massless one-loop tensor integration.

Expressions are sums of products of "pairs".  A pair joins two atoms; an atom is a Lorentz index
(string starting with '#') or a vector name.  Repeated indices are contracted with the
D-dimensional metric, g^mu_mu = D.  Coefficients live in the exact polynomial ring
QQ[x..., D, s] while numerators are built, and in the field QQ(D, s) after loop integration.

One-loop integrals use the measure d^Dk/(i pi^{D/2}), Feynman propagators 1/(k^2+i0), Feynman
parameters and the symmetric tensor replacement for the shifted loop momentum.  Every integral
is returned as an exact rational function of D and s times the massless bubble

    I2(s) = Gamma(2-D/2) Gamma(D/2-1)^2 / Gamma(D-2) * (-s-i0)^(D/2-2),

which is exact because the only non-vanishing invariant of each subgraph is s.
"""

from itertools import product as iproduct

from fractions import Fraction

from sympy import QQ
from sympy.polys.fields import field
from sympy.polys.rings import ring

FEYNMAN_VARS = [f"x{i}" for i in range(1, 5)] + [f"y{i}" for i in range(1, 5)]
R, *_gens = ring(",".join(FEYNMAN_VARS + ["D", "s", "M"]), QQ)
X = {name: g for name, g in zip(FEYNMAN_VARS, _gens[: len(FEYNMAN_VARS)])}
DR, SR, MR = _gens[len(FEYNMAN_VARS)], _gens[len(FEYNMAN_VARS) + 1], _gens[len(FEYNMAN_VARS) + 2]
F, DF, SF, MF = field("D,s,M", QQ)

# Known external scalar products (all four-dimensional external vectors).
# p1, p2: massless incoming gluon momenta, s = (p1+p2)^2; e1, e2: their physical polarizations.
KNOWN = {("p1", "p1"): 0, ("p2", "p2"): 0, ("p1", "p2"): "s/2", ("e1", "p1"): 0, ("e2", "p2"): 0}


def is_index(a):
    return a.startswith("#")


def pair(a, b):
    return (a, b) if a <= b else (b, a)


class Expr:
    """dict: tuple(sorted pairs) -> coefficient (ring or field element)."""

    __slots__ = ("terms", "known")

    def __init__(self, terms=None, known=True):
        self.terms = terms or {}
        self.known = known

    @staticmethod
    def scalar(c):
        return Expr({(): c})

    def copy(self):
        return Expr(dict(self.terms), self.known)

    def __add__(self, other):
        out = dict(self.terms)
        for k, v in other.terms.items():
            w = out.get(k)
            w = v if w is None else w + v
            if w:
                out[k] = w
            else:
                out.pop(k, None)
        return Expr(out, self.known)

    def __neg__(self):
        return Expr({k: -v for k, v in self.terms.items()}, self.known)

    def __sub__(self, other):
        return self + (-other)

    def scale(self, c):
        if not c:
            return Expr({}, self.known)
        return Expr({k: v * c for k, v in self.terms.items()}, self.known)

    def __mul__(self, other):
        out = {}
        for (ka, va), (kb, vb) in iproduct(self.terms.items(), other.terms.items()):
            for kc, f in normalise(ka + kb, self.known):
                c = coerce(va, vb) * coerce(vb, va) * coerce(f, va, vb)
                w = out.get(kc)
                w = c if w is None else w + c
                if w:
                    out[kc] = w
                else:
                    out.pop(kc, None)
        return Expr(out, self.known)

    def open_indices(self):
        idx = set()
        for k in self.terms:
            for p in k:
                idx.update(a for a in p if is_index(a))
        return idx

    def __len__(self):
        return len(self.terms)


def _known_value(p):
    v = KNOWN.get(p)
    if v is None:
        return None
    return SR / 2 if v == "s/2" else R(v)


def normalise(pairs, known=True):
    """Contract repeated indices and substitute known external products.

    Returns a list of (canonical pair tuple, coefficient factor)."""
    pairs = list(pairs)
    factor = R(1)
    changed = True
    while changed:
        changed = False
        seen = {}
        for i, (a, b) in enumerate(pairs):
            for atom in (a, b):
                if not is_index(atom):
                    continue
                if a == b:  # metric trace
                    pairs.pop(i)
                    factor *= DR
                    changed = True
                    break
                if atom in seen:
                    j = seen[atom]
                    pa, pb = pairs[j], pairs[i]
                    oa = pa[1] if pa[0] == atom else pa[0]
                    ob = pb[1] if pb[0] == atom else pb[0]
                    for k in sorted((i, j), reverse=True):
                        pairs.pop(k)
                    pairs.append(pair(oa, ob))
                    changed = True
                    break
                seen[atom] = i
            if changed:
                break
    if known:
        keep = []
        for p in pairs:
            v = _known_value(pair(*p))
            if v is None:
                keep.append(pair(*p))
            else:
                factor *= v
                if not factor:
                    return []
        pairs = keep
    else:
        pairs = [pair(*p) for p in pairs]
    return [(tuple(sorted(pairs)), factor)]


# ---------------------------------------------------------------- vectors and Lorentz objects

def vec(**atoms):
    return {k: R(v) if not hasattr(v, "ring") else v for k, v in atoms.items() if v}


def vadd(*vs):
    out = {}
    for v in vs:
        for k, c in v.items():
            out[k] = out.get(k, R(0)) + c
    return {k: c for k, c in out.items() if c}


def vscale(v, c):
    return {k: c * x for k, x in v.items() if c * x}


def slot_atoms(slot):
    """A slot is an index/vector-atom string or a vector dict. Yield (atom, coeff)."""
    if isinstance(slot, str):
        return [(slot, R(1))]
    return list(slot.items())


def dot(a, b):
    out = Expr()
    for (x, cx), (y, cy) in iproduct(slot_atoms(a), slot_atoms(b)):
        out = out + Expr(dict(normalise([pair(x, y)]))).scale(cx * cy)
    return out


def metric(a, b):
    return dot(a, b)


_TRACE_CACHE = {}


def _trace_atoms(atoms):
    atoms = tuple(atoms)
    if atoms in _TRACE_CACHE:
        return _TRACE_CACHE[atoms]
    n = len(atoms)
    if n == 0:
        res = [((), 4)]
    elif n % 2:
        res = []
    else:
        res = []
        first = atoms[0]
        for j in range(1, n):
            sign = 1 if j % 2 == 1 else -1
            rest = atoms[1:j] + atoms[j + 1:]
            for ps, c in _trace_atoms(rest):
                res.append((ps + (pair(first, atoms[j]),), sign * c))
    _TRACE_CACHE[atoms] = res
    return res


def trace(slots):
    """D-dimensional Dirac trace with Tr 1 = 4 of gamma^slot products."""
    out = {}
    choices = [slot_atoms(s) for s in slots]
    for combo in iproduct(*choices):
        atoms = [a for a, _ in combo]
        coeff = R(1)
        for _, c in combo:
            coeff *= c
        for ps, c in _trace_atoms(atoms):
            for kc, f in normalise(ps):
                w = out.get(kc, R(0)) + coeff * c * f
                if w:
                    out[kc] = w
                else:
                    out.pop(kc, None)
    return Expr(out)


# ---------------------------------------------------------------- loop integration

def _gshift(base, m):
    """Gamma(base+m)/Gamma(base) for integer m, base in the field."""
    out = F(1)
    if m >= 0:
        for j in range(m):
            out *= base + j
    else:
        for j in range(1, -m + 1):
            out /= base - j
    return out


def _pairings(items):
    if not items:
        yield []
        return
    a = items[0]
    for i in range(1, len(items)):
        rest = items[1:i] + items[i + 1:]
        for p in _pairings(rest):
            yield [(a, items[i])] + p


def loop_momentum(lname, shifts, xs):
    """k = l - sum_i x_i r_i for propagators (k + r_i)^2."""
    k = {lname: R(1)}
    for r, x in zip(shifts, xs):
        k = vadd(k, vscale(r, -X[x]))
    return k


def _sq_value(v):
    """Square of a vector made of p1, p2 only, as a ring element (uses KNOWN)."""
    e = dot(v, v)
    if any(k for k in e.terms if k):
        raise ValueError(f"shift difference contains unknown products: {e.terms}")
    return e.terms.get((), R(0))


def integrate_loop(expr, lname, shifts, xs):
    """Integrate d^Dl/(i pi^{D/2}) over the shifted loop momentum of one massless subgraph.

    `shifts` are the r_i of the N unit-power propagators (k+r_i)^2, `xs` their Feynman
    parameter names.  Returns (Expr over the field QQ(D,s), scaleless flag).  The result
    multiplies I2(s); s must be the only non-zero invariant."""
    N = len(shifts)
    nonzero = []
    for i in range(N):
        for j in range(i + 1, N):
            v = _sq_value(vadd(shifts[i], vscale(shifts[j], R(-1))))
            if v:
                if v != SR:
                    raise ValueError(f"unexpected invariant {v}")
                nonzero.append((i, j))
    if not nonzero:
        return Expr({}), True
    if len(nonzero) != 1:
        raise ValueError(f"more than one invariant: {nonzero}")
    ia, ib = nonzero[0]
    xvars = [X[x] for x in xs]
    xidx = [R.gens.index(x) for x in xvars]
    Dh = DF / 2
    out = {}
    for key, coeff in expr.terms.items():
        lpairs = [p for p in key if lname in p]
        rest = [p for p in key if lname not in p]
        a0 = sum(1 for p in lpairs if p == (lname, lname))
        others = [p[0] if p[1] == lname else p[1] for p in lpairs if p != (lname, lname)]
        if len(others) % 2:
            continue
        m = len(others) // 2
        a = a0 + m
        denom = F(1)
        for j in range(m):
            denom *= DF + 2 * j
        # symmetric tensor replacement
        tensor_terms = {}
        for pr in _pairings(others):
            for kc, f in normalise(rest + [pair(u, v) for u, v in pr]):
                tensor_terms[kc] = tensor_terms.get(kc, R(0)) + f
        # x-integration, monomial by monomial
        poly = coeff
        for mono, c in poly.terms():
            n = [mono[i] for i in xidx]
            other_exps = list(mono)
            for i in xidx:
                other_exps[i] = 0
            # remaining dependence on D and s (from the numerator)
            dpow = mono[R.gens.index(DR)]
            spow = mono[R.gens.index(SR)]
            mpow = mono[R.gens.index(MR)]
            if any(e for i, e in enumerate(other_exps) if i not in (R.gens.index(DR), R.gens.index(SR), R.gens.index(MR))):
                raise ValueError("Feynman parameter from another loop in this term")
            val = F(c) * DF**dpow * SF**spow * MF**mpow
            val *= (-1) ** (a + N)
            val *= _gshift(Dh, a)                     # Gamma(a+D/2)/Gamma(D/2)
            val *= _gshift(2 - Dh, N - a - 2)         # Gamma(N-a-D/2)/Gamma(2-D/2)
            for i in range(N):
                if i in (ia, ib):
                    val *= _gshift(Dh - 1, n[i] + a - N + 2)  # Gamma(alpha_i+1)/Gamma(D/2-1)
                else:
                    val *= _fact(n[i])
            val /= _gshift(DF - 2, sum(n) + 2 * a - N + 2)  # Gamma(D-2)/Gamma(sum alpha + N)
            p = a - N + 2
            val *= (-SF) ** p if p >= 0 else 1 / (-SF) ** (-p)
            val /= denom
            for kc, f in tensor_terms.items():
                w = out.get(kc, F(0)) + val * _ring_to_field(f)
                if w:
                    out[kc] = w
                else:
                    out.pop(kc, None)
    return Expr(out), False


def _fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def _ring_to_field(f):
    out = F(0)
    di, si, mi = R.gens.index(DR), R.gens.index(SR), R.gens.index(MR)
    for mono, c in f.terms():
        if any(e for i, e in enumerate(mono) if i not in (di, si, mi)):
            raise ValueError("Feynman parameter left in tensor coefficient")
        out += F(c) * DF ** mono[di] * SF ** mono[si] * MF ** mono[mi]
    return out


def is_field(c):
    return hasattr(c, "field")


def coerce(c, *others):
    """Bring a ring coefficient into QQ(D,s) when any partner coefficient is a field element."""
    if any(is_field(o) for o in others) and not is_field(c):
        if isinstance(c, int):
            return F(c)
        return _ring_to_field(c)
    return c


def to_field(expr):
    return Expr({k: _ring_to_field(v) if hasattr(v, "ring") and v.ring == R else v for k, v in expr.terms.items()})


def uv_residue(expr, lname, shifts, xs):
    """Exact UV 1/eps residue of the one-loop integral (measure d^Dk/(i pi^{D/2})).

    In the Feynman-parameter form, only terms with a >= N-2 powers of l^2 have a UV pole, from
    Gamma(N-a-D/2) = Gamma(N-a-2+eps); their Delta exponent is non-negative so no IR pole mixes in.
    The residue is evaluated at D = 4.  Scaleless integrals keep their UV part.  Returns an Expr with
    field coefficients (functions of s only)."""
    N = len(shifts)
    xvars = [X[x] for x in xs]
    xidx = [R.gens.index(x) for x in xvars]
    di, si = R.gens.index(DR), R.gens.index(SR)
    # Delta = -sum_{i<j} x_i x_j (r_i - r_j)^2 as a ring polynomial in the x's and s
    delta = R(0)
    for i in range(N):
        for j in range(i + 1, N):
            delta -= X[xs[i]] * X[xs[j]] * _sq_value(vadd(shifts[i], vscale(shifts[j], R(-1))))
    out = {}
    for key, coeff in expr.terms.items():
        lpairs = [p for p in key if lname in p]
        rest = [p for p in key if lname not in p]
        a0 = sum(1 for p in lpairs if p == (lname, lname))
        others = [p[0] if p[1] == lname else p[1] for p in lpairs if p != (lname, lname)]
        if len(others) % 2:
            continue
        m = len(others) // 2
        a = a0 + m
        mm = N - a - 2
        if mm > 0:
            continue
        res_gamma = Fraction(1) if mm == 0 else Fraction((-1) ** (-mm), _fact(-mm))
        denom = 1
        for j in range(m):
            denom *= 4 + 2 * j
        tensor_terms = {}
        for pr in _pairings(others):
            for kc, f in normalise(rest + [pair(u, v) for u, v in pr]):
                tensor_terms[kc] = tensor_terms.get(kc, R(0)) + f
        # (-1)^{a+N} Gamma(a+2)/Gamma(2) * residue * Delta^{a-N+2} * Gamma(N) * Dirichlet / Gamma(N)
        poly = coeff * (delta ** (a - N + 2) if a - N + 2 else R(1))
        val = F(0)
        for mono, c in poly.terms():
            n = [mono[i] for i in xidx]
            if any(e for i, e in enumerate(mono) if i not in xidx and i not in (di, si)):
                raise ValueError("foreign Feynman parameter")
            dirichlet = Fraction(1)
            for k in n:
                dirichlet *= _fact(k)
            dirichlet /= _fact(sum(n) + N - 1)
            v = F(c) * F(4) ** mono[di] * SF ** mono[si]
            val += v * F(dirichlet.numerator) / dirichlet.denominator
        val *= (-1) ** (a + N) * _fact(a + 1) * F(res_gamma.numerator) / res_gamma.denominator / denom
        if not val:
            continue
        for kc, f in tensor_terms.items():
            fv = F(0)
            for mono, c in f.terms():
                fv += F(c) * F(4) ** mono[di] * SF ** mono[si]
            w = out.get(kc, F(0)) + val * fv
            if w:
                out[kc] = w
            else:
                out.pop(kc, None)
    return Expr(out), False


# ---------------------------------------------------------------- massive closed-top loop (this campaign)

def massive_atom(N, pa, pb, n, p):
    """Name of the numerical atom G = Gamma(eps) * int_simplex prod x_i^{n_i} (M - x_a x_b s - i0)^{p - eps}
    (mu^{2eps} applied at evaluation).  Stored as a scalar pseudo-pair so it survives Expr products."""
    return pair("~G", f"N{N}|{pa},{pb}|{','.join(map(str, n))}|{p}")


def integrate_massive_loop(expr, lname, shifts, xs):
    """One-loop integral with all N propagators massive (mass^2 = M), measure d^Dk/(i pi^{D/2}).

    Denominators ((k+r_i)^2 - M + i0); Delta = M - sum_{i<j} x_i x_j (r_i-r_j)^2 = M - x_a x_b s since exactly
    one pair has (r_a-r_b)^2 = s and all others vanish (on-shell massless gluons).  Returns an Expr whose
    terms carry exact QQ(D,s,M) coefficients times one atom pseudo-pair (see massive_atom)."""
    N = len(shifts)
    nonzero = []
    for i in range(N):
        for j in range(i + 1, N):
            v = _sq_value(vadd(shifts[i], vscale(shifts[j], R(-1))))
            if v:
                if v != SR:
                    raise ValueError(f"unexpected invariant {v}")
                nonzero.append((i, j))
    if len(nonzero) != 1:
        raise ValueError(f"massive loop needs exactly one s pair: {nonzero}")
    ia, ib = nonzero[0]
    xvars = [X[x] for x in xs]
    xidx = [R.gens.index(x) for x in xvars]
    gi = {g: R.gens.index(g) for g in (DR, SR, MR)}
    Dh = DF / 2
    out = {}
    for key, coeff in expr.terms.items():
        lpairs = [p for p in key if lname in p]
        rest = [p for p in key if lname not in p]
        a0 = sum(1 for p in lpairs if p == (lname, lname))
        others = [p[0] if p[1] == lname else p[1] for p in lpairs if p != (lname, lname)]
        if len(others) % 2:
            continue
        m = len(others) // 2
        a = a0 + m
        denom = F(1)
        for j in range(m):
            denom *= DF + 2 * j
        tensor_terms = {}
        for pr in _pairings(others):
            for kc, f in normalise(rest + [pair(u, v) for u, v in pr]):
                tensor_terms[kc] = tensor_terms.get(kc, R(0)) + f
        p = 2 - N + a
        for mono, c in coeff.terms():
            n = tuple(mono[i] for i in xidx)
            if any(e for i, e in enumerate(mono) if i not in xidx and i not in gi.values()):
                raise ValueError("Feynman parameter from another loop in this term")
            val = F(c) * DF ** mono[gi[DR]] * SF ** mono[gi[SR]] * MF ** mono[gi[MR]]
            val *= (-1) ** (a + N)
            val *= _gshift(Dh, a)              # Gamma(a+D/2)/Gamma(D/2)
            val *= _gshift(2 - Dh, -p)         # Gamma(N-a-D/2)/Gamma(eps)
            val /= denom
            atom = massive_atom(N, ia, ib, n, p)
            for kc, f in tensor_terms.items():
                kk = tuple(sorted(kc + (atom,)))
                w = out.get(kk, F(0)) + val * _ring_to_field(f)
                if w:
                    out[kk] = w
                else:
                    out.pop(kk, None)
    return Expr(out), False
