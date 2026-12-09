"""Data model, exact transport and error model of the Class-B release (standard library only).

Values.  2<B|M2> (GeV^-2, colour summed, per helicity or summed over the 16 helicities) at mu = m_t in the raw
measure come from the factorised cells of the nominal run; mu^2 = 1 GeV^2 and the exp measure follow by the exact
series maps  M -> exp(a eps) M,  a = 2 ln(mu^2/m_t^2) (scale) and a = 2 gamma_E (exp = raw x e^{2 gamma_E eps}),
evaluated in 50-digit decimal arithmetic.

Uncertainties.  Per graph g, helicity h, order n and component c (2Re or 2Im), at mu = m_t raw:

    u(g,h,n,c) = sum_sources max_{lev in (L0, chart)} |c(Delta_{s,lev}(g,h,n))|  +  rho * sum_{o+k=n} |C_{o,k}(g,h)|

with Delta = (series with source s at level lev) - nominal, sources = on-shell vertex, Compton vertex, real closed
triangles, TriangleS, boxes.  Each variation changes the parent (or vertex) at every order with its own size, so
the parent errors are order specific.  The per-cell u is carried to the other scales and measures by the
non-cancelling linear map  u'_n = sum_j |a|^j/j! u_{n-j}  ("abs transport"), per graph x helicity x component,
before any aggregation.  Sets are aggregated without cancellation over graphs, helicities and sources (u_cons).
The signed (correlated) alternative transports Delta itself and sums before taking components (u_signed); both
are published, u_cons is the quoted one.  Exact zeros carry value 0 and u 0 after a numerical proof.
"""
import builtins as _builtins
import gzip
import json
import math
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

getcontext().prec = 50


def sum(items, start=0):  # noqa: A001 -- exactly rounded float/complex sums: identical bytes on every Python version
    xs = list(items)
    vals = xs + ([start] if start != 0 or not xs else [])
    if all(type(x) in (int, bool) for x in vals):
        return _builtins.sum(xs, start)
    if all(type(x) in (int, float, bool) for x in vals):
        return math.fsum(vals)
    if all(type(x) in (int, float, complex, bool) for x in vals):
        return complex(math.fsum(complex(x).real for x in vals), math.fsum(complex(x).imag for x in vals))
    return _builtins.sum(xs, start)
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
ORDERS = (-2, -1, 0, 1)
POINTS = ("archived", "authors1TeV")
TAGS = (("mt", "raw"), ("mt", "exp"), ("mu1", "raw"), ("mu1", "exp"))
SOURCES = ("onshell", "compton", "triR", "triS", "box")
U_LEVELS = ("L0", "chart")      # levels whose differences define u
CONV_LEVEL = "L2"               # refined level: measures the actual error of L1 (coverage control)
EULER = Decimal("0.57721566490153286060651209008240243104215933593992359880576723")
TAGNAMES = ("F1", "F2", "G")
RHO = 2.0 ** -45                # float floor per unit sum|cells| (256 ulp); calibrated: the largest need of any
                                # refined-rule / direct mu^2=1 / second-stack difference is 1.1e-14 (README)


def load_json_gz(p):
    return json.loads(gzip.decompress(Path(p).read_bytes()))


def mt_fraction(point):
    pts = json.loads((REPO / "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json").read_text())
    return Fraction(pts[point]["mt"])


def alphas(point):
    """Exact (50-digit) transport exponents a for each tag: M_tag = exp(a eps) M_(mt,raw)."""
    mt = mt_fraction(point)
    lnm2 = (Decimal(mt.numerator) / Decimal(mt.denominator)).ln() * 2
    a_mu1 = -2 * lnm2            # 2 ln(1 / m_t^2)
    a_exp = 2 * EULER
    return {("mt", "raw"): Decimal(0), ("mt", "exp"): a_exp, ("mu1", "raw"): a_mu1, ("mu1", "exp"): a_mu1 + a_exp}


def coeffs(a, nmax=3):
    out, t = [], Decimal(1)
    for j in range(nmax + 1):
        if j:
            t = t * a / j
        out.append(t)
    return out


def transport_dec(ser, a):
    """Exact map of a Laurent series {n: complex} through exp(a eps), in Decimal; returns {n: (Dre, Dim)}."""
    c = coeffs(a)
    out = {}
    for n in ORDERS:
        re = im = Decimal(0)
        for j in range(0, n - ORDERS[0] + 1):
            z = ser[n - j]
            re += c[j] * Decimal(z.real)
            im += c[j] * Decimal(z.imag)
        out[n] = (re, im)
    return out


def transport_f(ser, cf):
    """Same map in floats (for variations), cf = float coefficients."""
    return {n: sum(cf[j] * ser[n - j] for j in range(0, n - ORDERS[0] + 1)) for n in ORDERS}


def transport_abs(u, cfa):
    """Non-cancelling map of a non-negative per-order allowance: u'_n = sum_j |a|^j/j! u_{n-j}."""
    return {n: sum(cfa[j] * u[n - j] for j in range(0, n - ORDERS[0] + 1)) for n in ORDERS}


def comp(z, c):
    return z.real if c == 0 else z.imag


class Run:
    """One point: nominal cells, variations, parents, controls, anchors."""

    def __init__(self, data):
        self.d = data
        self.graphs = data["graphs"]
        self.nh = len(data["helicities"])
        # nominal per graph x helicity series and sum|cells| per order
        self.V, self.A, self.cells = {}, {}, {}
        for g in self.graphs:
            vs, as_, cs = [], [], []
            for cl in data["nominal_cells"][g]:
                s = {n: 0j for n in ORDERS}
                a = {n: 0.0 for n in ORDERS}
                cc = []
                for o, k, t, re, im in cl:
                    z = complex(re, im)
                    cc.append((o, k, TAGNAMES[t], z))
                    if o + k in s:
                        s[o + k] += z
                        a[o + k] += abs(z.real) + abs(z.imag)
                vs.append(s)
                as_.append(a)
                cs.append(cc)
            self.V[g], self.A[g], self.cells[g] = vs, as_, cs

    @staticmethod
    def ser_list(js):
        return [{n: complex(*js[h][i]) for i, n in enumerate(ORDERS)} for h in range(len(js))]

    def var(self, key):
        return {g: self.ser_list(self.d["variations"][key][g]) for g in self.graphs}

    def block(self, name, sub=None):
        src = self.d[name] if sub is None else self.d[name][sub]
        return {g: self.ser_list(src[g]) for g in self.graphs}

    def cells_series(self, name):
        out = {}
        for g in self.graphs:
            vs = []
            for cl in self.d[name][g]:
                s = {n: 0j for n in ORDERS}
                for o, k, t, re, im in cl:
                    if o + k in s:
                        s[o + k] += complex(re, im)
                vs.append(s)
            out[g] = vs
        return out

    def parents(self, key=None):
        src = self.d["parent_series"] if key is None else self.d["parent_variations"][key]
        return {g: [{k: complex(*src[g][h][k]) for k in (0, 1, 2)} for h in range(self.nh)] for g in self.graphs}


def per_cell_u(run, cf_abs_by_tag, rho=RHO, sources=SOURCES, levels=U_LEVELS, drop=None):
    """u[tag][g][h][n] = (u_re, u_im): per graph x helicity allowance, abs-transported to every tag.

    drop: optional mutation hook (source name to discard)."""
    base = {}
    dl = {}
    for s in sources:
        for lev in levels:
            key = f"{s}_{lev}"
            if key in run.d["variations"]:
                dl[key] = run.var(key)
    for g in run.graphs:
        base[g] = []
        for h in range(run.nh):
            u = {n: [0.0, 0.0] for n in ORDERS}
            for s in sources:
                if s == drop:
                    continue
                for n in ORDERS:
                    for c in (0, 1):
                        m = 0.0
                        for lev in levels:
                            key = f"{s}_{lev}"
                            if key in dl:
                                m = max(m, abs(comp(dl[key][g][h][n] - run.V[g][h][n], c)))
                        u[n][c] += m
            for n in ORDERS:
                for c in (0, 1):
                    u[n][c] += rho * run.A[g][h][n]
            base[g].append(u)
    out = {}
    for tag, cfa in cf_abs_by_tag.items():
        out[tag] = {}
        for g in run.graphs:
            out[tag][g] = []
            for h in range(run.nh):
                ure = transport_abs({n: base[g][h][n][0] for n in ORDERS}, cfa)
                uim = transport_abs({n: base[g][h][n][1] for n in ORDERS}, cfa)
                out[tag][g].append({n: (ure[n], uim[n]) for n in ORDERS})
    return base, out


def fmt(x, d=10):
    if x == 0:
        return "0"
    return f"{x:.{d}e}"


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")


def is_finite(x):
    return isinstance(x, float) and math.isfinite(x)
