"""Class C data model, exact scale/measure transport and per-component error model (standard library only).

Values.  For each event the released base is the bare 2<B|M2> at mu = m_t (raw and exp measure) per graph and per
helicity, i.e. the producer's frozen production run, except that at the archived event the six V1 box graphs come from
the focused near-threshold box refinement (same engine, same everything, finer box rule; every other graph is
bit-identical to production, which the verifier checks).  mu^2 = 1 GeV^2 is the exact transport
    M(mu^2 = 1) = exp(2 eps ln(1/m_t^2)) M(mu = m_t)          (mu^{2 eps} per loop, two loops)
computed in 50-digit decimal arithmetic; the producer's separate mu^2 = 1 runs are a check.  exp = e^{2 gamma_E eps} raw.

Uncertainty per cell (event, scale, measure, order n, component c in {2Re, 2Im}, aggregate A = set of graphs, helicity
selection H = one helicity or all 16), absolute GeV^-2:
  quadrature sources s, each a SIGNED complex Laurent series per graph x helicity at mu = m_t (raw):
     vertex        fine - coarse vertex moments (replay export)
     vertex_method V3 graphs only: replay with the V3 vertex moments replaced by an independent, method-different
                   evaluation (mpmath 2-D tanh-sinh, 25 digits) minus the nominal replay
     real_atoms    production (n = 40) - variation (n = 56) for real-Delta closed-top atoms
     complex_atoms production (m, m4) = (48, 64) - variation (36, 48) for complex-Delta (deformed) atoms; for the archived
                   box graphs: refined (m4 top) - refined (previous m4) of the box refinement sequence
  every Delta is projected through the exact transport series (scale and measure) BEFORE taking components;
     signed      u_s^signed(A, H) = | c( sum_{g in A, h in H} T x Delta_{s,g,h} ) |        (shared-input, correlated)
     per-graph   u_s^graph(A, H)  = sum_{g in A} | c( sum_{h in H} T x Delta_{s,g,h} ) |   (non-cancelling over graphs)
  rounding (arithmetic, storage and cancellation), per graph x helicity x order from the factorised cells C(o, k):
     r_{g,h}(n) = RHO * sum_{o+k=n} |C(o, k)|, transported as sum_k |T_k| r(n - k), summed without cancellation
  model terms (only where the evidence requires them; see MODEL_TERMS)
  u_conservative = sum_s u_s^graph + u_round + u_model   (published headline)
  u_signed       = sum_s u_s^signed + u_round + u_model   (shared-input estimate, always <= u_conservative)
Proved structural zeros carry value 0 and u = 0 (only in the basis and aggregation where they are proved).
"""
import gzip
import hashlib
import json
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

getcontext().prec = 50
HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"
BENCH = HERE.parent
EVENTS = ("archived", "authors1TeV")
ORDERS = (-2, -1, 0, 1)
TAGS = ("raw", "exp")
SCALES = ("mt", "mu1")
COMPS = ("2Re", "2Im")
GAMMA_E = Decimal("0.57721566490153286060651209008240243104215933593992")
RHO = 5e-15                      # rounding/arithmetic allowance per graph x helicity x order, relative to sum |C(o,k)|
HELS = ["".join("+" if (i >> j) & 1 else "-" for j in (3, 2, 1, 0)) for i in range(16)]


# ---------------------------------------------------------------------------------------------------------- io
def sha256(b):
    return hashlib.sha256(b).hexdigest()


_CACHE = {}


def raw_fixture(rel):
    if rel not in _CACHE:
        _CACHE[rel] = gzip.decompress((FIX / (rel + ".gz")).read_bytes())
    return _CACHE[rel]


def fixture(rel):
    key = ("json", rel)
    if key not in _CACHE:
        _CACHE[key] = json.loads(raw_fixture(rel))
    return _CACHE[key]


def pins():
    return json.loads((FIX / "pins.json").read_text())


# ---------------------------------------------------------------------------------------------------------- series
def D(x):
    """Exact decimal of a float or a decimal string."""
    return Decimal(x) if isinstance(x, str) else Decimal(float(x))


class C:
    """Complex decimal (re, im)."""
    __slots__ = ("re", "im")

    def __init__(self, re=Decimal(0), im=Decimal(0)):
        self.re, self.im = re, im

    def __add__(self, o):
        return C(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return C(self.re - o.re, self.im - o.im)

    def scale(self, s):
        return C(self.re * s, self.im * s)

    def __neg__(self):
        return C(-self.re, -self.im)

    def abs(self):
        return (self.re * self.re + self.im * self.im).sqrt()

    def comp(self, c):
        """component of 2 M: 2Re or 2Im"""
        return 2 * (self.re if c == "2Re" else self.im)


def cser(d):
    """{order: [re, im]} -> {int order: C} (orders -2..1)"""
    return {n: C(D(d[str(n)][0]), D(d[str(n)][1])) for n in ORDERS if str(n) in d}


def sadd(a, b, sign=1):
    out = dict(a)
    for n, v in b.items():
        out[n] = out.get(n, C()) + (v if sign > 0 else -v)
    return out


def mt_of(event):
    return {"archived": Fraction(1733, 10), "authors1TeV": Fraction(3078632557772803, 17592186044416)}[event]


def transport_coeffs(event, scale, tag, kmax=3):
    """Taylor coefficients T_k of exp(a eps), a = 2 ln(mu^2/m_t^2) [+ 2 gamma_E for exp]."""
    a = Decimal(0)
    if scale == "mu1":
        m = mt_of(event)
        a += 2 * (Decimal(m.denominator) ** 2 / Decimal(m.numerator) ** 2).ln()
    if tag == "exp":
        a += 2 * GAMMA_E
    out, t = [], Decimal(1)
    for k in range(kmax + 1):
        out.append(t)
        t = t * a / (k + 1)
    return out


def transport(ser, T):
    return {n: sum((ser.get(n - k, C()).scale(T[k]) for k in range(len(T)) if n - k in ser), C()) for n in ORDERS}


def transport_abs(r, T):
    """non-cancelling transport of a non-negative per-order bound"""
    return {n: sum((r.get(n - k, Decimal(0)) * abs(T[k]) for k in range(len(T))), Decimal(0)) for n in ORDERS}


def fmt(x, digits=16):
    x = float(x)
    if x == 0:
        return "0"
    return f"{x:.{digits - 1}e}"


def fmtu(x):
    x = float(x)
    return "0" if x == 0 else f"{x:.3e}"


# ---------------------------------------------------------------------------------------------------------- runs
def run_graphs(run):
    """graph -> tag -> {"hel": [16 x {n: C}], "tot": {n: C} from the 20-digit spin-summed strings}"""
    out = {}
    for g, rec in run["graphs"].items():
        out[g] = {}
        for tag in TAGS:
            hel = [cser(h["complex"]) for h in rec["helicity_" + tag]]
            t = rec[tag]
            tot = {n: C(D(t["two_re_20digits"][str(n)]) / 2, D(t["two_im_20digits"][str(n)]) / 2) for n in ORDERS}
            out[g][tag] = {"hel": hel, "tot": tot}
    return out


def cell_scale(run):
    """graph -> tag -> [16 x {n: sum_{o+k=n} |C(o,k)|}] from the factorised export"""
    out = {}
    for g, rec in run["factorised"].items():
        out[g] = {}
        for tag in TAGS:
            hs = []
            for cells in rec[tag]:
                s = {n: Decimal(0) for n in ORDERS}
                for key, (re_, im_) in cells.items():
                    o, k = (int(x) for x in key.split(","))
                    if o + k in s:
                        s[o + k] += C(D(re_), D(im_)).abs()
                hs.append(s)
            out[g][tag] = hs
    return out


def cells_sum(run):
    """graph -> tag -> [16 x {n: sum_{o+k=n} C(o,k)}] (closure check against the series)"""
    out = {}
    for g, rec in run["factorised"].items():
        out[g] = {}
        for tag in TAGS:
            hs = []
            for cells in rec[tag]:
                s = {}
                for key, (re_, im_) in cells.items():
                    o, k = (int(x) for x in key.split(","))
                    if o + k in ORDERS:
                        s[o + k] = s.get(o + k, C()) + C(D(re_), D(im_))
                hs.append(s)
            out[g][tag] = hs
    return out


def hel_delta(a, b, tag="raw"):
    """graph -> [16 x (a - b) series] for two runs"""
    return {g: [sadd(x, y, -1) for x, y in zip(a[g][tag]["hel"], b[g][tag]["hel"])] for g in a}


def vq_delta(run, tag="raw"):
    return {g: [cser(h) for h in rec[tag]] for g, rec in run["vertex_quadrature_signed_helicity"].items()}


# ---------------------------------------------------------------------------------------------------------- model
class Model:
    """Values, transports and uncertainties for one event.

    base: run_graphs of the released mu = m_t run; scale: cell_scale of the factorised export of that run;
    deltas: {source: graph -> [16 x signed raw Delta series at mu = m_t]}; kinds: graph -> vertex type;
    model_terms: graph -> kappa (relative to the cell scale, transported non-cancelling)."""

    def __init__(self, event, base, scale, deltas, kinds, model_terms=None):
        self.event, self.base, self.scale, self.deltas, self.kinds = event, base, scale, deltas, kinds
        self.model_terms = model_terms or {}
        self.T = {(s, t): transport_coeffs(event, s, t) for s in SCALES for t in TAGS}
        self._tv = {}

    def value_hel(self, g, h, scale, tag):
        k = ("v", g, h, scale, tag)
        if k not in self._tv:
            if scale == "mt":
                self._tv[k] = self.base[g][tag]["hel"][h]
            else:
                self._tv[k] = transport(self.base[g]["raw"]["hel"][h], self.T[(scale, tag)])
        return self._tv[k]

    def value_tot(self, g, scale, tag):
        k = ("t", g, scale, tag)
        if k not in self._tv:
            if scale == "mt":
                self._tv[k] = self.base[g][tag]["tot"]
            else:
                self._tv[k] = transport(self.base[g]["raw"]["tot"], self.T[(scale, tag)])
        return self._tv[k]

    def delta(self, src, g, h, scale, tag):
        k = ("d", src, g, h, scale, tag)
        if k not in self._tv:
            self._tv[k] = transport(self.deltas[src][g][h], self.T[(scale, tag)])
        return self._tv[k]

    def rnd(self, g, h, scale, tag):
        k = ("r", g, h, scale, tag)
        if k not in self._tv:
            s = self.scale[g]["raw"][h]
            kap = Decimal(repr(RHO)) + Decimal(repr(self.model_terms.get(g, 0.0)))
            self._tv[k] = transport_abs({n: kap * s[n] for n in ORDERS}, self.T[(scale, tag)])
        return self._tv[k]

    def cell(self, graphs, hsel, scale, tag):
        """hsel: None (spin summed) or a helicity index.  Returns per order: value C, per-source signed/graph-wise
        component bounds, rounding (+model) bound."""
        H = range(16) if hsel is None else [hsel]
        out = {}
        val = {n: C() for n in ORDERS}
        for g in graphs:
            src = self.value_tot(g, scale, tag) if hsel is None else self.value_hel(g, hsel, scale, tag)
            for n in ORDERS:
                val[n] = val[n] + src.get(n, C())
        for n in ORDERS:
            rec = {"value": val[n], "sources": {}, "round": Decimal(0)}
            for s in self.deltas:
                signed = C()
                gw = {c: Decimal(0) for c in COMPS}
                for g in graphs:
                    gs = C()
                    for h in H:
                        gs = gs + self.delta(s, g, h, scale, tag)[n]
                    signed = signed + gs
                    for c in COMPS:
                        gw[c] += abs(gs.comp(c))
                rec["sources"][s] = {"signed": {c: abs(signed.comp(c)) for c in COMPS}, "graph": gw}
            for g in graphs:
                for h in H:
                    rec["round"] += 2 * self.rnd(g, h, scale, tag)[n]     # bound on |2 M| components
            out[n] = rec
        return out
