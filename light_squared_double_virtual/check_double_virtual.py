"""Independent checks of the n_l^2 NNLO double virtual for q qbar, g g -> t tbar H.

Input: the native export fixtures/native_double_virtual.json written by
    cargo run --release --locked --offline --example light_squared_double_virtual -- OUT.json
and, as a separate route, the one_loop_squared fixtures (exporter one-loop light
amplitudes L from LightQuarkCalculator, Born colour vectors, kinematics).

The scalar route here uses only exact Gamma functions evaluated at complex epsilon
(Lanczos) and Cauchy circles, never the fitted dimension weights or the RustFlow bubble.

    python -B light_squared_double_virtual/check_double_virtual.py            # summary
    python -B light_squared_double_virtual/check_double_virtual.py --out F    # full report
    python -B light_squared_double_virtual/check_double_virtual.py --native F # other export

Exit status 1 if any check exceeds its tolerance.
"""
import argparse
import cmath
import copy
import gzip
import hashlib
import json
import math
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
NATIVE = HERE / "fixtures" / "native_double_virtual.json.gz"
ONE_LOOP = {"archived_500gev": ROOT / "one_loop_squared/fixtures/squared_amplitudes_500gev.json",
            "authors_1tev": ROOT / "one_loop_squared/fixtures/squared_amplitudes_1tev.json"}
EXPECTED_SQUARED = ROOT / "one_loop_squared/fixtures/squared_expected.json"
# Optional later campaign (complete 500 GeV |M1|^2, mu^2 = 1 GeV^2); used when present.
CAMPAIGN_500 = ROOT / "checks/native-campaign/pp-loop-squared-500gev-20261208/results/final_500gev.json"
EXPECTED_KEY = {"archived_500gev": "archived", "authors_1tev": "authors"}

POWERS = list(range(-4, 2))
EULER = 0.57721566490153286
K = 0.5 / (16 * math.pi ** 2)          # T_F / (16 pi^2)
C = 4 * K / 3                          # n_l part of the one-loop coupling counterterm / IR Z1
STRIPPED = (16 * math.pi ** 2) ** 2
N_LIGHT = 5
GRAM = {"qqbar": [[2.0, 0.0], [0.0, 9.0]],
        "gg": [[16 / 3, -2 / 3, 4.0], [-2 / 3, 16 / 3, 4.0], [4.0, 4.0, 24.0]]}

# ---------------------------------------------------------------- Laurent series
# A series is a dict {power: complex}.


def smul(a, b, lo=-4, hi=1):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if lo <= i + j <= hi:
                out[i + j] = out.get(i + j, 0) + x * y
    return out


def sadd(*xs):
    out = {}
    for x in xs:
        for k, v in x.items():
            out[k] = out.get(k, 0) + v
    return out


def sscale(a, f):
    return {k: v * f for k, v in a.items()}


def sconj(a):
    return {k: v.conjugate() for k, v in a.items()}


# ---------------------------------------------------------------- exact scalars
_G = 7
_LC = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
       -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6,
       1.5056327351493116e-7]


def cgamma(z):
    if z.real < 0.5:
        return math.pi / (cmath.sin(math.pi * z) * cgamma(1 - z))
    z -= 1
    x = _LC[0]
    for i in range(1, _G + 2):
        x += _LC[i] / (z + i)
    t = z + _G + 0.5
    return math.sqrt(2 * math.pi) * t ** (z + 0.5) * cmath.exp(-t) * x


class Scalars:
    """Exact one-loop light factors per n_l (T_F, 1/(16pi^2) and S_eps included).

    flip_absorptive=True is a negative control: it uses the wrong sheet, +i pi -> -i pi.
    """

    def __init__(self, s_hat, mt, mu2, flip_absorptive=False):
        self.lx = math.log(s_hat / mt ** 2)
        self.lmu = math.log(mu2 / mt ** 2)
        self.sign = -1.0 if flip_absorptive else 1.0

    def bubble(self, e):
        b = cgamma(e) * cgamma(1 - e) ** 2 / cgamma(2 - 2 * e)
        return b * cmath.exp(-e * (self.lx - self.sign * 1j * math.pi))

    def p(self, e):
        d = 4 - 2 * e
        return K * cmath.exp(e * (EULER + self.lmu)) * self.bubble(e) * (-2 * (d - 2) / (d - 1))

    def w(self, e):
        d = 4 - 2 * e
        return K * cmath.exp(e * (EULER + self.lmu)) * self.bubble(e) * (2 * (d - 4) / ((d - 1) * (d - 2)))

    @staticmethod
    def z(e):
        return C / e


def laurent(f, lo, hi, radius=0.25, n=128):
    """Cauchy-circle Laurent coefficients of f from lo to hi."""
    pts = [radius * cmath.exp(2j * math.pi * (k + 0.5) / n) for k in range(n)]
    vals = [f(e) for e in pts]
    return {m: sum(v * e ** (-m) for v, e in zip(vals, pts)) / n for m in range(lo, hi + 1)}


# ---------------------------------------------------------------- inputs
def cx(v):
    if isinstance(v, dict):
        return complex(v["re"], v["im"])
    return complex(v[0], v[1])


def colour_ip(a, b, g):
    return sum(a[i].conjugate() * g[i][j] * b[j] for i in range(len(a)) for j in range(len(b)))


def read_native(path):
    path = Path(path)
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    return json.loads(raw)


def load(native_path=NATIVE):
    native = read_native(native_path)
    events = {}
    for row in native["events"]:
        ref = json.loads(ONE_LOOP[row["event"]].read_text())
        events[row["event"]] = (row, ref)
    return native, events


def fixture_helicities(ref, ch):
    """Born and light vectors from the one_loop_squared exporter, keyed by helicity."""
    c = ref["channels"][ch]
    pw = c["light"]["epsilon_powers"]
    out = {}
    for h in c["helicities"]:
        born = [cx(v) for v in h["born"]]
        lb = {p: [cx(v) for v in h["light_bare"][i]] for i, p in enumerate(pw)}
        lr = {p: [cx(v) for v in h["light_renormalized"][i]] for i, p in enumerate(pw)}
        out[tuple(h["helicities"])] = (born, lb, lr)
    return out


def vec_series_ip(a, b, g, hi=1):
    """sum_{i+j=n} a_i^dag G b_j for vector-valued series (dict power -> vector)."""
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if -4 <= i + j <= hi:
                out[i + j] = out.get(i + j, 0) + colour_ip(x, y, g)
    return out


def vscale(series, vec):
    """series (scalar) times constant vector -> vector series."""
    return {k: [v * x for x in vec] for k, v in series.items()}


def vmul(series, vser, hi=1):
    out = {}
    for i, s in series.items():
        for j, v in vser.items():
            if i + j <= hi:
                acc = out.setdefault(i + j, [0j] * len(v))
                for k, x in enumerate(v):
                    acc[k] += s * x
    return out


def vadd(*xs):
    out = {}
    for x in xs:
        for k, v in x.items():
            acc = out.setdefault(k, [0j] * len(v))
            for i, y in enumerate(v):
                acc[i] += y
    return out


# ---------------------------------------------------------------- independent route
def independent_route(row, ref, ch, scheme, sc, mutate=None):
    """2<B|M2> and |L|^2 per helicity and HV sum from exact scalars x exporter L.

    M2 is formed as a product of the exact polarization P(eps) and the exporter's
    one-loop light amplitude:  qq bare P.L, ren (P+z).L_ren;  gg bare P.L, ren
    (P+2z).L_bare + z^2 B. |L|^2 uses the exporter L directly.
    """
    mutate = mutate or set()
    g = GRAM[ch]
    p = laurent(lambda e: sc.p(e), -1, 3)
    zser = {-1: C}
    hel = fixture_helicities(ref, ch)
    rows = {}
    tot_b2 = {}
    tot_sq = {}
    for key, (born, lb, lr) in hel.items():
        if ch == "qqbar":
            m2 = vmul(p, lb) if scheme == "bare" else vmul(sadd(p, zser), lr)
        else:
            if scheme == "bare":
                m2 = vmul(p, lb)
            else:
                m2 = vadd(vmul(sadd(p, sscale(zser, 2)), lb), vscale({-2: C * C}, born))
        l = lb if scheme == "bare" else lr
        b2 = {n: 2 * colour_ip(born, v, g) for n, v in m2.items()}
        if "no_conjugation" in mutate:
            lc = {k: [x.conjugate() for x in v] for k, v in l.items()}
            sq = vec_series_ip(lc, l, g)
        else:
            sq = vec_series_ip(l, l, g)
        rows[key] = (b2, sq)
        tot_b2 = sadd(tot_b2, b2)
        tot_sq = sadd(tot_sq, sq)
    return rows, tot_b2, tot_sq


def max_rel(a, b, scale):
    return max(abs(a.get(n, 0) - b.get(n, 0)) for n in POWERS) / scale


def series_from(values, complex_values=False):
    return {POWERS[i]: (cx(v) if complex_values else v) for i, v in enumerate(values)}


# ---------------------------------------------------------------- checks
def check_event(row, ref, mutate=None):
    """Return {name: (value, tolerance)} for one event."""
    mutate = mutate or set()
    res = {}
    mt, mu2 = row["top_mass"], row["mu_squared"]
    for ch in ("qqbar", "gg"):
        nat = row[ch]
        born = nat["born_hv"]
        unit = C * C * born          # natural size of every n_l^2 coefficient
        sc = Scalars(nat["s_hat"], mt, mu2, flip_absorptive="flip_absorptive" in mutate)
        res[f"{ch}/born_same_event"] = (abs(ref["channels"][ch]["born_spin_colour_sum"] - born) / born, 1e-13)

        nat_hel = {tuple(h["helicities"]): h for h in nat["helicities"]}
        for scheme in ("bare", "renormalized"):
            pieces = nat[scheme]
            b2n = series_from(pieces["born_two_loop_complex"]["hv"], True)
            sqn = series_from(pieces["one_loop_squared"]["hv"])
            dvn = series_from(pieces["double_virtual"]["hv"])

            # 1. separate route for both pieces, per helicity and summed
            rows, b2i, sqi = independent_route(row, ref, ch, scheme, sc, mutate)
            res[f"{ch}/{scheme}/born_two_loop_vs_exact_scalars_x_exporter_L"] = (max_rel(b2n, b2i, unit), 1e-10)
            res[f"{ch}/{scheme}/one_loop_squared_vs_exporter_L"] = (max_rel(sqn, sqi, unit), 1e-10)
            worst = 0.0
            for key, (b2h, sqh) in rows.items():
                h = nat_hel[key]
                b = series_from(h[f"born_two_loop_{scheme}"], True)
                s = series_from(h[f"one_loop_squared_{scheme}"])
                worst = max(worst, max_rel(b, b2h, unit), max_rel(s, sqh, unit))
            res[f"{ch}/{scheme}/helicity_rows_vs_separate_route"] = (worst, 1e-10)

            # 2. native L colour vectors equal the exporter's
            hel = fixture_helicities(ref, ch)
            worst = 0.0
            for key, (bv, lb, lr) in hel.items():
                mine = nat_hel[key]["light_bare" if scheme == "bare" else "light_renormalized"]
                theirs = lb if scheme == "bare" else lr
                ncol = len(mine[0])
                for i, pw in enumerate(range(-1, 3)):
                    for j in range(ncol):
                        worst = max(worst, abs(cx(mine[i][j]) - theirs[pw][j]))
                worst = max(worst, max(abs(x) for x in theirs[-2]))
            res[f"{ch}/{scheme}/native_L_vs_exporter_L_abs_over_c_sqrt_born"] = (worst / (C * math.sqrt(born)), 1e-10)

            # 3. signed sum, n_l = 5 contribution
            dv_sum = sadd(b2n_re(b2n), sqn)
            res[f"{ch}/{scheme}/sum_equals_parts"] = (max_rel(dvn, dv_sum, unit), 1e-14)

            # 4. positivity: |L_trunc(eps)|^2 >= 0, and its leading coefficient
            lead = min(n for n in POWERS if abs(sqn[n]) > 1e-12 * unit) if any(abs(sqn[n]) > 1e-12 * unit for n in POWERS) else None
            neg = 0.0 if lead is None or sqn[lead] > 0 else -sqn[lead] / unit
            res[f"{ch}/{scheme}/one_loop_square_leading_coefficient_negativity"] = (neg, 0.0)
            # |L_trunc(eps)|^2 >= 0 at real eps, helicity by helicity, and the native
            # coefficients are the exact coefficients of that polynomial product
            g = GRAM[ch]
            lkey = "light_bare" if scheme == "bare" else "light_renormalized"
            worst_neg, worst_coef = 0.0, 0.0
            for h in nat["helicities"]:
                vecs = {pw: [cx(v) for v in h[lkey][i]] for i, pw in enumerate(range(-1, 3))}
                g2 = [row[:len(vecs[0])] for row in g[:len(vecs[0])]]
                for e in (-0.2, -0.1, -0.05, 0.05, 0.1, 0.2):
                    lt = [sum(vecs[pw][j] * e ** pw for pw in vecs) for j in range(len(vecs[0]))]
                    val = colour_ip(lt, lt, g2).real * e ** 4
                    worst_neg = max(worst_neg, -val)
                exact = vec_series_ip(vecs, vecs, g2)
                s_n = h[f"one_loop_squared_{scheme}"]
                worst_coef = max(worst_coef, max(abs(exact.get(n, 0).real - s_n[i]) for i, n in enumerate(POWERS)))
            res[f"{ch}/{scheme}/truncated_square_negativity_at_real_eps"] = (worst_neg / unit, 0.0)
            res[f"{ch}/{scheme}/helicity_square_equals_conjugate_convolution_of_native_L"] = (worst_coef / unit, 1e-12)
            imag = pieces["one_loop_squared_max_imaginary"]
            res[f"{ch}/{scheme}/one_loop_square_imaginary"] = (imag / unit, 1e-12)

        # 5. analytic pole identities of the signed sum (HV)
        b = nat["bare"]["double_virtual"]["hv"]
        r = nat["renormalized"]["double_virtual"]["hv"]
        hd = nat["hard"]["double_virtual"]["hv"]
        light = fixture_helicities(ref, ch)
        # V(eps) = 2 Re<B|L_bare> from the exporter (HV)
        v = {}
        for key, (bv, lb, lr) in light.items():
            for pw, vec in lb.items():
                v[pw] = v.get(pw, 0) + 2 * colour_ip(bv, vec, GRAM[ch]).real
        if ch == "qqbar":
            res["qqbar/renormalized_poles_vanish"] = (max(abs(x) for x in r[:4]) / unit, 1e-10)
            res["qqbar/bare_double_pole_equals_3c2_born"] = (abs(b[2] - 3 * C * C * born) / unit, 1e-10)
            res["qqbar/bare_leading_eps-4_eps-3_zero"] = (max(abs(b[0]), abs(b[1])) / unit, 1e-12)
            a = complex(5 / 3 + math.log(mu2 / nat["s_hat"]), math.pi)
            res["qqbar/renormalized_finite_closed_form"] = (
                abs(r[4] - C * C * born * (2 * (a * a).real + abs(a) ** 2)) / unit, 1e-10)
            res["qqbar/one_loop_square_finite_closed_form"] = (
                abs(nat["renormalized"]["one_loop_squared"]["hv"][4] - C * C * born * abs(a) ** 2) / unit, 1e-10)
            res["qqbar/hard_equals_renormalized"] = (max(abs(x - y) for x, y in zip(hd, r)) / unit, 1e-12)
        else:
            # D_ren - D_hard = (c/eps) 2 V(eps) + 3 c^2/eps^2 B, order by order
            worst = 0.0
            for i, n in enumerate(POWERS):
                pred = 2 * C * v.get(n + 1, 0.0) + (3 * C * C * born if n == -2 else 0.0)
                worst = max(worst, abs(r[i] - hd[i] - pred))
            res["gg/renormalized_minus_hard_equals_Z_expansion"] = (worst / unit, 1e-10)
            res["gg/renormalized_double_pole_equals_3c2_born"] = (abs(r[2] - 3 * C * C * born) / unit, 1e-10)
            res["gg/bare_simple_pole_equals_minus_c_V0"] = (abs(b[3] + C * v.get(0, 0.0)) / unit, 1e-10)
            res["gg/bare_eps-4_to_eps-2_zero"] = (max(abs(x) for x in b[:3]) / unit, 1e-12)
            res["gg/hard_poles_vanish"] = (max(abs(x) for x in hd[:4]) / unit, 1e-12)
            res["gg/ir_operator_nl2_residual_over_born"] = (row["gg_ir_operator_nl2_max_residual_over_born"], 1e-12)
            # hard one-loop square is a norm at eps^0 helicity by helicity
            negs = [-h["hard_one_loop_squared"][4] for h in nat["helicities"] if h["hard_one_loop_squared"][4] < 0]
            res["gg/hard_one_loop_square_negativity"] = (max(negs, default=0.0) / unit, 0.0)

        hc = nat["hard"]["double_virtual"]["cdr"]
        res[f"{ch}/hard_finite_hv_equals_cdr"] = (abs(hc[4] - hd[4]) / unit, 1e-12)

        # 6. finite-regulator products (exact functions at complex eps, then Cauchy)
        res[f"{ch}/finite_regulator_hv_renormalized"] = (finite_regulator(row, ref, ch, nat, sc, mutate), 1e-10)

        # 7. pinned one_loop_squared nl2 values (HV) at the same event
        exp = json.loads(EXPECTED_SQUARED.read_text())
        worst = 0.0
        for scheme in ("bare", "renormalized"):
            sq = nat[scheme]["one_loop_squared"]["hv"]
            for i, n in enumerate(POWERS[:5]):
                key = f"{EXPECTED_KEY[row['event']]}/{ch}/{scheme}/nl2/{n}"
                val = exp[key][0]
                if isinstance(val, str):
                    continue
                worst = max(worst, abs(sq[i] - val))
        res[f"{ch}/one_loop_squared_vs_pinned_nl2"] = (worst / unit, 1e-10)

        # 8. later complete 500 GeV campaign, n_l^2 entries in both schemes (scale must be mu^2 = 1 GeV^2)
        if row["event"] == "archived_500gev" and CAMPAIGN_500.exists():
            camp = json.loads(CAMPAIGN_500.read_text())
            same_scale = "mu^2 = 1 GeV^2" in camp["point"] and "m_t = 173.3" in camp["point"]
            res[f"{ch}/campaign_500gev_same_scale_and_mass"] = (0.0 if (same_scale and mu2 == 1.0 and mt == 173.3) else 1.0, 0.0)
            worst = 0.0
            for scheme in ("bare", "renormalized"):
                sq = nat[scheme]["one_loop_squared"]["hv"]
                for i, n in enumerate(POWERS[:5]):
                    worst = max(worst, abs(sq[i] - camp["results"][ch][scheme]["nl2"][str(n)]["value_native"]))
            res[f"{ch}/one_loop_squared_vs_campaign_500gev_nl2"] = (worst / unit, 1e-10)
    return res


def b2n_re(b2n):
    return {k: v.real for k, v in b2n.items()}


def finite_regulator(row, ref, ch, nat, sc, mutate):
    """Form the renormalized amplitudes at finite complex eps from exact P, W, z and
    four-dimensional colour/spin overlaps, build 2 Re<B|M2> + <L|L> with real-eps
    conjugation, extract Laurent coefficients on a circle, and compare with native HV."""
    g = GRAM[ch]
    bb = bj = jb = jj = 0j
    w0 = laurent(sc.w, 0, 0)[0]
    for key, (born, lb, lr) in fixture_helicities(ref, ch).items():
        bb += colour_ip(born, born, g)
        if ch == "gg":
            j = [x / w0 for x in lb[0]]      # J_c from the exporter at eps^0
            bj += colour_ip(born, j, g)
            jb += colour_ip(j, born, g)
            jj += colour_ip(j, j, g)

    def amps(e):
        p, w, z = sc.p(e), sc.w(e), sc.z(e)
        if ch == "qqbar":
            x = p + z
            return (x * x, 0j), (x, 0j)            # (born, commutator) weights of M2 and L
        return (z * z, (p + 2 * z) * w), (z, w)

    def bar(f):
        return lambda e: tuple(v.conjugate() for v in f(e.conjugate()))

    def d(e):
        (m2b, m2c), (lb_, lc_) = amps(e)
        (cm2b, cm2c), (clb, clc) = amps(e.conjugate())
        cm2b, cm2c, clb, clc = (v.conjugate() for v in (cm2b, cm2c, clb, clc))
        inter = 2 * (bb * m2b + bj * m2c)
        inter_bar = 2 * (bb.conjugate() * cm2b + bj.conjugate() * cm2c)
        two_re = 0.5 * (inter + inter_bar)          # analytic continuation of 2 Re
        if "no_conjugation" in mutate:
            clb, clc = lb_, lc_
        sq = clb * lb_ * bb + clb * lc_ * bj + clc * lb_ * jb + clc * lc_ * jj
        return two_re + sq

    coeff = laurent(lambda e: d(e), -4, 1, radius=0.3, n=256)
    native = nat["renormalized"]["double_virtual"]["hv"]
    return max(abs(coeff[n] - native[i]) for i, n in enumerate(POWERS)) / (C * C * nat["born_hv"])


def summary_table(native):
    out = []
    for row in native["events"]:
        for ch in ("qqbar", "gg"):
            nat = row[ch]
            for scheme in ("bare", "renormalized", "hard"):
                p = nat[scheme]
                out.append({
                    "event": row["event"], "channel": ch, "scheme": scheme,
                    "born_two_loop_hv": p["born_two_loop"]["hv"],
                    "one_loop_squared_hv": p["one_loop_squared"]["hv"],
                    "double_virtual_hv": p["double_virtual"]["hv"],
                    "double_virtual_cdr": p["double_virtual"]["cdr"],
                    "double_virtual_hv_abs_error": nat[f"{scheme}_errors"]["double_virtual"]["hv"],
                    "double_virtual_hv_alpha_s_over_4pi_squared": [x * STRIPPED for x in p["double_virtual"]["hv"]],
                    "nl5_contribution_hv": [x * N_LIGHT ** 2 for x in p["double_virtual"]["hv"]],
                    "born_hv": nat["born_hv"],
                })
    return out


def _recompute_sum(p):
    for spin in ("hv", "cdr"):
        p["double_virtual"][spin] = [a + b for a, b in zip(p["born_two_loop"][spin], p["one_loop_squared"][spin])]


def mutate_native(native, name):
    """Negative controls: corrupt a deep copy of the native export in one physical way."""
    native = copy.deepcopy(native)
    for row in native["events"]:
        for ch in ("qqbar", "gg"):
            nat = row[ch]
            for scheme in ("bare", "renormalized", "hard"):
                p = nat[scheme]
                if name == "duplicated_square":       # |M1|^2 added twice
                    for spin in ("hv", "cdr"):
                        p["double_virtual"][spin] = [d + s for d, s in zip(p["double_virtual"][spin], p["one_loop_squared"][spin])]
                elif name == "yukawa_sqrt2_on_square":  # y_t=1 on |M1|^2 but y_t/sqrt2=1 on 2Re<M0|M2>
                    for spin in ("hv", "cdr"):
                        p["one_loop_squared"][spin] = [2 * x for x in p["one_loop_squared"][spin]]
                    _recompute_sum(p)
                elif name == "flavour_nl_instead_of_nl2":  # two-loop piece counted with n_l, not n_l^2
                    for spin in ("hv", "cdr"):
                        p["born_two_loop"][spin] = [x / N_LIGHT for x in p["born_two_loop"][spin]]
                        p["born_two_loop_complex"][spin] = [{"re": z["re"] / N_LIGHT, "im": z["im"] / N_LIGHT}
                                                            for z in p["born_two_loop_complex"][spin]]
                    _recompute_sum(p)
                elif name == "square_without_conjugation":  # sum L.L instead of L^dag.L
                    if scheme == "hard":
                        continue
                    lkey = "light_bare" if scheme == "bare" else "light_renormalized"
                    g = GRAM[ch]
                    tot = {}
                    for h in nat["helicities"]:
                        vecs = {pw: [cx(v) for v in h[lkey][i]] for i, pw in enumerate(range(-1, 3))}
                        n = len(vecs[0])
                        g2 = [r[:n] for r in g[:n]]
                        lc = {k: [x.conjugate() for x in v] for k, v in vecs.items()}
                        sq = vec_series_ip(lc, vecs, g2)
                        h[f"one_loop_squared_{scheme}"] = [sq.get(k, 0).real for k in POWERS]
                        tot = sadd(tot, sq)
                    p["one_loop_squared"]["hv"] = [tot.get(k, 0).real for k in POWERS]
                    _recompute_sum(p)
                elif name == "stripped_factor_on_square_only":  # (16 pi^2) loop factor applied once too often
                    for spin in ("hv", "cdr"):
                        p["one_loop_squared"][spin] = [16 * math.pi ** 2 * x for x in p["one_loop_squared"][spin]]
                    _recompute_sum(p)
            if name == "swap_bare_renormalized":
                nat["bare"], nat["renormalized"] = nat["renormalized"], nat["bare"]
            if name == "phase_blind_magnitude":   # Re dropped: use |2<M0|M2>| phase-blind magnitude
                for scheme in ("bare", "renormalized", "hard"):
                    p = nat[scheme]
                    for spin in ("hv", "cdr"):
                        p["born_two_loop"][spin] = [math.copysign(math.hypot(z["re"], z["im"]), z["re"])
                                                    for z in p["born_two_loop_complex"][spin]]
                    _recompute_sum(p)
    return native


MUTATIONS = ("duplicated_square", "yukawa_sqrt2_on_square", "flavour_nl_instead_of_nl2",
             "square_without_conjugation", "stripped_factor_on_square_only", "swap_bare_renormalized",
             "phase_blind_magnitude")
ROUTE_MUTATIONS = ("flip_absorptive",)   # wrong sheet in the independent scalar route itself


def run(native_path=NATIVE, mutate=None, native_obj=None):
    native, events = load(native_path)
    if native_obj is not None:
        native = native_obj
        events = {row["event"]: (row, events[row["event"]][1]) for row in native["events"]}
    checks = {}
    for name, (row, ref) in events.items():
        for k, v in check_event(row, ref, mutate).items():
            checks[f"{name}/{k}"] = v
    return native, checks


def failures(checks):
    return {k: v for k, v in checks.items() if not (v[0] <= v[1])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--native", default=str(NATIVE))
    ap.add_argument("--out")
    ap.add_argument("--summary", help="write the deterministic results table")
    args = ap.parse_args()
    t = time.perf_counter()
    native, checks = run(args.native)
    seconds = time.perf_counter() - t
    bad = failures(checks)
    fmt = lambda x: f"{x: .9e}"
    for r in summary_table(native):
        print(f"{r['event']:16s} {r['channel']:5s} {r['scheme']:12s} HV  2Re<M0|M2> eps^-2..0:",
              " ".join(fmt(x) for x in r["born_two_loop_hv"][2:5]))
        print(f"{'':35s} |M1|^2      eps^-2..0:", " ".join(fmt(x) for x in r["one_loop_squared_hv"][2:5]))
        print(f"{'':35s} sum         eps^-2..0:", " ".join(fmt(x) for x in r["double_virtual_hv"][2:5]))
    print(f"{len(checks)} checks, {len(bad)} failures, {seconds:.2f} s")
    for k, (v, tol) in bad.items():
        print(f"FAIL {k}: {v:.3e} > {tol:.1e}")
    if args.out:
        report = {"native_sha256": hashlib.sha256(Path(args.native).read_bytes()).hexdigest(),
                  "checks": {k: {"value": v, "tolerance": t} for k, (v, t) in checks.items()},
                  "summary": summary_table(native), "seconds": seconds}
        Path(args.out).write_text(json.dumps(report, indent=1) + "\n")
    if args.summary:
        Path(args.summary).write_text(json.dumps({
            "schema": "pp_tth.light_squared_double_virtual.summary/1",
            "epsilon_powers": POWERS,
            "units": "native GeV^-2 per n_l^2 (see README); *_alpha_s_over_4pi_squared multiplies by (16 pi^2)^2; "
                     "nl5_contribution multiplies by 25",
            "rows": summary_table(native)}, indent=1) + "\n")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
