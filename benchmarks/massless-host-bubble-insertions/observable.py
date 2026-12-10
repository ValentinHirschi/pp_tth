"""Charts: exact graph forms x Born overlaps -> Laurent coefficients of 2 <B|M> (standard library only).

    2 <B|M_G> = 2 sum_{h,c} B^* M_G      summed (not averaged) over the 16 helicities and all colours, GeV^-2
    measure   raw: (mu^2)^eps/(16 pi^2) d^Dk/(i pi^{D/2}) with the factor i of int d^Dk/(2pi)^D kept in the phase;
              exp: raw x e^{gamma_E eps} per loop
    time-like (-s - i0)^{-2 eps} = s^{-2 eps} e^{2 pi i eps}
"""
from decimal import Decimal, getcontext
import math

import exact as X
import colour as C
import kinematics as K

PREC = 50


def cseries_mul(a, b, nmax):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= nmax:
                out[i + j] = out.get(i + j, 0) + x * y
    return out


def scale_series(mu2, s, measure, nmax):
    """series of (mu^2/s)^{2 eps} e^{2 pi i eps} [e^{2 gamma eps}] as complex floats (via Decimal)"""
    getcontext().prec = PREC
    Cst = X.constants(PREC)
    L = (Decimal(repr(mu2)) / Decimal(repr(s))).ln()
    a_re = {1: 2 * L}
    if measure == "exp":
        a_re[1] += 2 * Cst["gamma"]
    re = X.series_exp(a_re, nmax + 8)
    # e^{2 pi i eps}
    ph = {}
    for n in range(nmax + 9):
        v = (2 * Cst["pi"]) ** n / math.factorial(n)
        ph[n] = complex(float(v.real if hasattr(v, 'real') else v), 0) * (1j ** n)
    rr = {k: complex(float(v), 0) for k, v in re.items()}
    return cseries_mul(rr, ph, nmax + 8)


def form_series(form, nmax):
    return {k: complex(float(v), 0) for k, v in form.laurent(nmax, PREC).items()}


def kappa_su3(kap):
    ov, nn = kap
    return C.n_eval(ov, 3) / C.n_eval(nn, 3)


def graph_series(g, part_names, coeffs_by_mono_fn, nmax):
    """sum over parts and colour keys: kappa * sum_mono form * coefficient(mono) -> complex series"""
    tot = {}
    for pn in part_names:
        for ckey, res in g["parts"][pn].items():
            kap = kappa_su3(g["kappas"][ckey])
            for mono, form in res.items():
                c = coeffs_by_mono_fn(mono) * kap
                if c == 0:
                    continue
                for k, v in form_series(form, nmax).items():
                    tot[k] = tot.get(k, 0) + c * v
    return tot


def chart_value(g, ev, side_overlap_fn, mu2, measure, nmax=0, parts=None, mono_coeff=None):
    """complex Laurent coefficients of 2 <B|M_G>"""
    q = K.vadd((1, ev["p1"]), (1, ev["p2"]))
    s = K.dot(q, q).real
    pre = (1j ** (g["phase"] % 4)) * g["sign"] / g["aut"] / (16 * math.pi ** 2) ** 2 * 2
    parts = parts or list(g["parts"])
    ser = graph_series(g, parts, mono_coeff, nmax + 6)
    sc = scale_series(mu2, s, measure, nmax + 6)
    out = cseries_mul(ser, sc, nmax)
    return {k: pre * v for k, v in out.items()}


class GGOverlap:
    """Omega_side(mono) = sum_h W(h) mono(h)  with W = -i (C11 - C12) conj(A1 - A2), cached per monomial"""

    def __init__(self, ev, side):
        q = K.vadd((1, ev["p1"]), (1, ev["p2"]))
        self.Y = -K.dot(q, q).real
        self.rows = K.gg_overlap_vectors(ev, side)
        self.ev = ev
        self.cache = {}

    def __call__(self, mono):
        if mono not in self.cache:
            tot = 0j
            for W, e1, e2, j in self.rows:
                vecs = {"e1": e1, "e2": e2, "j": j, "p1": self.ev["p1"], "p2": self.ev["p2"]}
                tot += W * K.eval_monomial(mono, vecs, self.Y)
            self.cache[mono] = tot
        return self.cache[mono]
