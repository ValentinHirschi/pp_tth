"""Replay the one-loop squared component |M^(1)|^2 for q qbar, g g -> t tbar H.

COMPONENT "one_loop_squared": sum over colours and the 16 helicities of <M^(1)|M^(1)>.
It is NOT the Born-two-loop interference 2 Re<M^(0)|M^(2)> ("born_two_loop_interference",
"full_gluon_poles", "two_loop_light_poles" elsewhere in pp_tth). The NNLO double virtual is
(alpha_s/4pi)^2 [2 Re<M0|M2> + |M1|^2]; add each term exactly once.

Inputs: the archived complex colour/helicity amplitudes in one_loop_squared/fixtures
(checked against squared_manifest.json before use). No Rust, Symbolica or permit needed.

  python -B one_loop_squared/replay_squared.py                 summary on stdout
  python -B one_loop_squared/replay_squared.py --out FILE.json full report
  python -B one_loop_squared/replay_squared.py --check         compare with squared_expected.json
  python -B one_loop_squared/replay_squared.py --verify-masters DIR
                                                    check unpacked 1 TeV masters against the manifest
Maintainer only: --write-expected, --write-manifest.
"""
import csv
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FIXTURES = HERE / "fixtures"
MANIFEST = FIXTURES / "squared_manifest.json"
EXPECTED = FIXTURES / "squared_expected.json"
ORACLE = ROOT / "benchmarks/oracle"
POINTS = {"archived": "500gev", "authors": "1tev"}
CHANNELS = ("qqbar", "gg")
SCHEMES = ("bare", "renormalized")
PIECES = ("total", "nl0", "nl1", "nl2")

N_LIGHT = 5          # physical massless flavours; one massive top (n_h = 1) sits in A
LOOP = 1.0 / (16.0 * math.pi ** 2)
CF, CA, TF = 4.0 / 3.0, 3.0, 0.5
EULER = 0.5772156649015329
ULP_ALLOWANCE = 16 * np.finfo(float).eps     # binary64 allowance on light-loop entries (estimate)

QQ_GRAM = np.array([[2.0, 0.0], [0.0, 9.0]])
GG_GRAM = np.array([[16 / 3, -2 / 3, 4.0], [-2 / 3, 16 / 3, 4.0], [4.0, 4.0, 24.0]])
# Structural leading power of the per-flavour light loop L (analytic power counting; the
# entries below it are checked numerically to vanish, see light_*_vanishing_below_*).
LIGHT_LEAD = {("qqbar", "bare"): -1, ("qqbar", "renormalized"): 0,
              ("gg", "bare"): 0, ("gg", "renormalized"): -1}

CONVENTIONS = {
    "component": "one_loop_squared",
    "definition": "sum over colours and 16 helicities of <M^(1)|M^(1)>, no initial-state average; "
                  "distinct from born_two_loop_interference 2Re<M^(0)|M^(2)>, which is not computed here",
    "double_virtual": "(alpha_s/4pi)^2 [2Re<M0|M2> + |M1|^2]; this file supplies only |M1|^2",
    "channels": {
        "qqbar": "q qbar -> t tbar H for ONE massless initial-state flavour (quark first); "
                 "identical for every light flavour at this order; no b-quark Yukawa",
        "gg": "g g -> t tbar H",
        "not_present": "q g and qbar g have no one-loop virtual |M1|^2 in t tbar H production",
    },
    "couplings": "native: g_s = 1 and unit Higgs-top vertex coupling (y_t/sqrt2 = 1), 1/(16 pi^2) per loop, "
                 "S_eps = (4pi)^eps exp(-eps gamma_E) extracted per loop; units GeV^-2. "
                 "native * (16 pi^2)^2 = coefficient of (alpha_s/4pi)^2 with the Born couplings stripped "
                 "(column alpha_s_over_4pi_squared_coefficient). Average: divide by 36 (qqbar) or 256 (gg)",
    "scheme": {"external": "HV, four-dimensional external helicities",
               "bare": "unrenormalized one-loop amplitude",
               "renormalized": "MS-bar alpha_s^(5)(mu), top decoupled at zero momentum; on-shell top mass, "
                               "Yukawa and external top residue; IR poles NOT subtracted"},
    "flavour": "M1 = A + n_l L, n_l = 5. A: all n_l-independent graphs incl. one closed massive top "
               "(n_h = 1). |M1|^2 = nl0 + n_l nl1 + n_l^2 nl2 with nl0 = |A|^2, nl1 = 2Re<A|L> "
               "(factor 2 included), nl2 = |L|^2. In 'renormalized', L includes the n_l part of -beta0, "
               "a pure (4/3) T_F/(16 pi^2 eps) Born counterterm",
    "conjugation": "Laurent coefficients are complex on the +i0 sheet and conjugated coefficientwise "
                   "(eps real): |M|^2_n = sum_{i+j=n} M_i^dag G M_j",
    "colour": {"qqbar": {"basis": ["T^a_ji T^a_kl", "delta_ji delta_kl"], "gram": QQ_GRAM.tolist()},
               "gg": {"basis": ["(T^a T^b)_kl", "(T^b T^a)_kl", "delta^ab delta_kl"],
                      "gram": GG_GRAM.tolist()}},
}

ERROR_SCOPE = {
    "modelled_abs_error": "linear worst-case sum of the modelled components below, no covariance assumption. "
                          "It is a MODELLED error, conditional on the stated source uncertainty models and on "
                          "rounding estimates; it is NOT a global or certified bound and not a standard deviation. "
                          "exact_pole_identities compares it with residuals of identities known in closed form",
    "modelled": {
        "scalar_sources": {
            "class": "conditional on the source's own uncertainty model",
            "detail": "500 GeV: OneLOop scalar errors (ordered_scalar_errors.csv) and elementary positive orders; "
                      "1 TeV: Buccioni AMFlow conditioned-fit uncertainty (input decimal roundoff through the fit "
                      "matrix plus twice the largest leave-one-out change), propagated through the IBP weights per "
                      "colour component. Terms with exactly one universal double-pole factor use the signed "
                      "spin-summed interference error of the other factor instead (counted once); the eps^-4 term "
                      "uses only the colour-component errors of M_-2 (no second spin-summed V_-2 term)"},
        "projection_roundoff": {"class": "rounding diagnostic (estimate, not a proof)",
                                "detail": "projector roundoff estimate reported by the exporter"},
        "numerator_roundoff": {"class": "rounding diagnostic (estimate, not a proof)",
                               "detail": "colour_numerator_roundoff_sensitivity per colour component and the "
                                         "spin-summed numerator_roundoff_sensitivity, as reported by the exporter; "
                                         "dominant at the pole orders, where it covers the binary64 residual of "
                                         "the exact eps^-4 and nl1 eps^-3 identities"},
        "light_source": {"class": "reported source error plus rounding diagnostic",
                         "detail": "per-flavour light loop: the error the light source reported (massless-bubble "
                                   "RustFlow DE transport compared against a refinement; master_ratio_abs_error for "
                                   "q qbar, master_weight_abs_error for gg) times the exact prefactor, plus a "
                                   "binary64 allowance of 16 ulp per entry (estimate). Enters nl0, nl1 and nl2; "
                                   "every nonzero light piece carries a nonzero modelled error"},
    },
    "unmeasured": {
        "reported_zero_light_errors": "a light error field the source reported as 0.0 is stored as null and is NOT "
                                      "a certified zero; light_error_unestimated_orders_used lists any such order "
                                      "that enters a value (none do: they sit below the structural leading power "
                                      "of L)",
        "source_systematics": "errors of the scalar sources beyond their own stated models (OneLOop error column, "
                              "fit leave-one-out model) and of the light transport beyond its refinement comparison",
        "correlations": "no covariance between components or orders is modelled; the linear sum is used instead",
        "structural_zeros": "coefficients below the structural leading power (M below eps^-2, L below LIGHT_LEAD) "
                            "are set to zero by power counting and checked numerically, not bounded",
        "truncation": "orders that need missing Laurent coefficients are not estimated: status 'incomplete', "
                      "value null",
    },
}


# --------------------------------------------------------------------------- integrity
def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def verify_manifest(fixtures=FIXTURES):
    m = json.loads((fixtures / "squared_manifest.json").read_text())
    bad = {}
    for name, want in m["files"].items():
        got = sha256_bytes((fixtures / name).read_bytes())
        if got != want["sha256"]:
            bad[name] = got
    if bad:
        raise SystemExit(f"fixture hash mismatch (edited or corrupted fixtures): {sorted(bad)}")
    return m


def verify_masters(directory):
    import gzip
    m = json.loads(MANIFEST.read_text())
    for ch in CHANNELS:
        name = f"squared_masters_{ch}_1tev.json.gz"
        want = m["files"][name]["decompressed_sha256"]
        got = sha256_bytes(Path(directory, f"master-bank-{ch}-conditioned-values.json").read_bytes())
        packed = sha256_bytes(gzip.decompress((FIXTURES / name).read_bytes()))
        if not got == packed == want:
            raise SystemExit(f"{ch}: unpacked masters do not match the manifest")
        print(f"masters {ch} ok {got}")


# --------------------------------------------------------------------------- colour
def gell_mann():
    l = np.zeros((8, 3, 3), dtype=complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1], l[1][1, 0] = -1j, 1j
    l[2][0, 0], l[2][1, 1] = 1, -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2], l[4][2, 0] = -1j, 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2], l[6][2, 1] = -1j, 1j
    l[7][0, 0] = l[7][1, 1] = 1 / math.sqrt(3)
    l[7][2, 2] = -2 / math.sqrt(3)
    return l / 2


def colour_tensors(channel):
    """Explicit SU(3) tensors of the ordered basis, independent of the Gram constants."""
    T = gell_mann()
    d = np.eye(3)
    if channel == "qqbar":  # indices (i: quark, j: antiquark, k: top, l: antitop)
        return np.array([np.einsum("aji,akl->ijkl", T, T), np.einsum("ji,kl->ijkl", d, d)])
    ab = np.einsum("akm,bml->abkl", T, T)
    ba = np.einsum("bkm,aml->abkl", T, T)
    return np.array([ab, ba, np.einsum("ab,kl->abkl", np.eye(8), d)])


def gram(channel):
    return QQ_GRAM if channel == "qqbar" else GG_GRAM


def explicit_gram(channel):
    C = colour_tensors(channel)
    return np.array([[np.vdot(C[m], C[k]) for k in range(len(C))] for m in range(len(C))])


def r_universal(channel):
    """M_{-2} = r B with r = -sum_massless C_i / (16 pi^2)."""
    return -(2 * CF if channel == "qqbar" else 2 * CA) * LOOP


# --------------------------------------------------------------------------- series
class Series:
    """Laurent series in eps of colour vectors, coef[k] for k = lo..hi; `lead` is the structural
    leading power (coefficients below it vanish identically)."""

    def __init__(self, coef, lo, lead=None, err=None):
        self.coef = {lo + i: np.asarray(c, dtype=complex) for i, c in enumerate(coef)}
        self.lo, self.hi = lo, lo + len(coef) - 1
        self.lead = lo if lead is None else lead
        self.err = None if err is None else {lo + i: np.asarray(e, float) for i, e in enumerate(err)}
        self.n = len(next(iter(self.coef.values())))

    def get(self, k):
        return np.zeros(self.n, complex) if k < self.lead else self.coef[k]

    def geterr(self, k):
        if self.err is None or k < self.lead or k not in self.err:
            return np.zeros(self.n)
        return self.err[k]

    def __sub__(self, other):
        lo, hi = min(self.lo, other.lo), min(self.hi, other.hi)
        return Series([self.get(k) - other.get(k) for k in range(lo, hi + 1)], lo,
                      min(self.lead, other.lead),
                      [self.geterr(k) + other.geterr(k) for k in range(lo, hi + 1)])

    def __add__(self, other):
        lo, hi = min(self.lo, other.lo), min(self.hi, other.hi)
        return Series([self.get(k) + other.get(k) for k in range(lo, hi + 1)], lo,
                      min(self.lead, other.lead),
                      [self.geterr(k) + other.geterr(k) for k in range(lo, hi + 1)])

    def scaled(self, s):
        return Series([s * self.coef[k] for k in range(self.lo, self.hi + 1)], self.lo, self.lead,
                      None if self.err is None else [abs(s) * self.err[k] for k in range(self.lo, self.hi + 1)])


def product_complete_through(x, y):
    """Highest n for which sum_{i+j=n} x_i^dag G y_j uses only available coefficients."""
    return min(x.hi + y.lead, y.hi + x.lead)


def inner(x, y, G, n, refine=None, refine_extra=None):
    """Coefficient of eps^n in <x|y> = sum_{i+j=n} x_i^dag G y_j (complex) and an error bound.
    refine=dev (only for |M|^2-type products with x_{-2} = y_{-2} = r B + dev): the terms with
    exactly one index -2 sum to r Re V_k with V_k = 2<B|M_k>; their scalar error is added once on
    the spin sum from the signed interference error, so only |dev| is bounded here, plus
    refine_extra[k] (error of the other factor not covered by V_k, e.g. n_l times the light error)."""
    tot, err = 0j, 0.0
    aG = np.abs(G)
    for i in range(x.lead, n - y.lead + 1):
        j = n - i
        xi, yj = x.get(i), y.get(j)
        tot += np.conj(xi) @ G @ yj
        ex, ey = x.geterr(i), y.geterr(j)
        if refine is not None and (i == -2) != (j == -2):
            other, k = (yj, j) if i == -2 else (xi, i)
            err += refine @ aG @ np.abs(other)
            if refine_extra is not None:
                err += np.abs(x.get(-2)) @ aG @ refine_extra(k)
        else:
            err += ex @ aG @ np.abs(yj) + np.abs(xi) @ aG @ ey + ex @ aG @ ey
    return tot, err


# --------------------------------------------------------------------------- inputs
def cvec(rows):
    return [np.array([complex(*z) for z in row]) for row in rows]


def hel_label(h):
    return "".join("+" if x > 0 else "-" for x in h)


def load_fixture(point, fixtures=FIXTURES):
    return json.loads((fixtures / f"squared_amplitudes_{POINTS[point]}.json").read_text())


def channel_data(doc, ch):
    c = doc["channels"][ch]
    lo = c["epsilon_powers"][0]
    light = c["light"]
    lerr = light["reported_abs_error"]
    rows = []
    for h in c["helicities"]:
        scale = abs(complex(*h["light_error_scale"]))
        comp = [1.0, 0.0] if ch == "qqbar" else [1.0, 1.0, 0.0]
        rep = [np.array(comp) * scale * (0.0 if e is None else e) for e in lerr]
        Lb, Lr = cvec(h["light_bare"]), cvec(h["light_renormalized"])
        rows.append(dict(
            helicity=hel_label(h["helicities"]), born=np.array([complex(*z) for z in h["born"]]),
            born_sq=h["born_colour_sum"],
            amps={"bare": cvec(h["bare"]), "renormalized": cvec(h["renormalized"])},
            err_scalar=[np.array(e) for e in h["colour_master_abs_error"]],
            err_round=[np.array(e) for e in h["colour_projection_roundoff_estimate"]],
            err_numer=[np.array(e) for e in h["colour_numerator_roundoff_sensitivity"]],
            light={"bare": Lb, "renormalized": Lr},
            light_err_reported=rep,
            light_err_ulp={"bare": [ULP_ALLOWANCE * np.abs(v) for v in Lb],
                           "renormalized": [ULP_ALLOWANCE * np.abs(v) for v in Lr]}))
    return dict(meta=c, rows=rows, lo=lo, hi=c["epsilon_powers"][-1], light_null=[e is None for e in lerr],
                mu_squared=doc["kinematics"]["mu_squared"], momenta=doc["kinematics"]["momenta"])


# Which error components feed the bound: name -> (colour M error, spin-summed V error, light error)
ERROR_MODELS = {
    "all": ("scalar+round+numer", "master+round+numer", "reported+ulp"),
    "scalar_sources": ("scalar", "master", None),
    "projection_roundoff": ("round", "round", None),
    "numerator_roundoff": ("numer", "numer", None),
    "light_source": (None, None, "reported+ulp"),
}
BREAKDOWN = ("scalar_sources", "projection_roundoff", "numerator_roundoff", "light_source")


def m_error(r, kind):
    if kind is None:
        return None
    parts = {"scalar": r["err_scalar"], "round": r["err_round"], "numer": r["err_numer"]}
    names = kind.split("+")
    return [sum(parts[p][k] for p in names) for k in range(len(r["err_scalar"]))]


def v_error(meta, kind, lo):
    if kind is None:
        return {}
    e = meta["spin_summed_interference_error"]
    parts = {"master": e["master_abs_error"], "round": e["projection_roundoff_estimate"],
             "numer": e["numerator_roundoff_sensitivity"]}
    names = kind.split("+")
    return {lo + k: sum(parts[p][k] for p in names) for k in range(len(e["master_abs_error"]))}


def l_error(r, s, kind):
    if kind is None:
        return None
    return [(r["light_err_reported"][k] if "reported" in kind else 0) + (r["light_err_ulp"][s][k] if "ulp" in kind else 0)
            for k in range(len(r["light_err_ulp"][s]))]


# --------------------------------------------------------------------------- analytic
def massless_bubble_ratio(s, mu2, order=2):
    """Per-flavour closed light-quark loop on the s-channel gluon as a multiple of the q qbar Born,
    through eps^order, native S_eps measure:
      L/B = -(1/16pi^2) 2 T_F (D-2)/(D-1) e^{eps gamma} Gamma(eps)Gamma(1-eps)^2/Gamma(2-2eps)
            (-s/mu^2 - i0)^{-eps}."""
    N = order + 2
    zeta = {2: math.pi ** 2 / 6, 3: 1.2020569031595942, 4: math.pi ** 4 / 90, 5: 1.0369277551433699,
            6: math.pi ** 6 / 945}

    def lngamma1p(scale):
        c = np.zeros(N + 1, complex)
        c[1] = -EULER * scale
        for k in range(2, N + 1):
            c[k] = (-1) ** k * zeta[k] * scale ** k / k
        return c

    def exp_series(a):
        out = np.zeros(N + 1, complex)
        out[0] = 1
        for n in range(1, N + 1):
            out[n] = sum(k * a[k] * out[n - k] for k in range(1, n + 1)) / n
        return out

    def mul(a, b):
        return np.array([sum(a[i] * b[n - i] for i in range(n + 1)) for n in range(N + 1)])

    L = math.log(s / mu2) - 1j * math.pi
    log = lngamma1p(1) + 2 * lngamma1p(-1) - lngamma1p(-2)
    log[1] += EULER
    for k in range(1, N + 1):
        log[k] += (2.0 ** k) / k
    g = exp_series(log)
    power = np.array([(-L) ** k / math.factorial(k) for k in range(N + 1)], complex)
    geo = np.array([(2 / 3) ** k for k in range(N + 1)], complex)
    one_minus = np.zeros(N + 1, complex)
    one_minus[0], one_minus[1] = 1, -1
    pref = (4 * TF / 3) * mul(one_minus, geo)
    series = -LOOP * mul(mul(g, power), pref)
    coeffs = {n - 1: complex(series[n]) for n in range(N + 1) if n - 1 <= order}
    coeffs[-2] = 0j
    return coeffs


# --------------------------------------------------------------------------- core
def channel_result(ch, d, model="all"):
    G = gram(ch)
    rows, lo = d["rows"], d["lo"]
    mk, vk, lk = ERROR_MODELS[model]
    r_exact = r_universal(ch)
    vsum = v_error(d["meta"], vk, lo)
    out = {}
    for s in SCHEMES:
        lead_L = LIGHT_LEAD[(ch, s)]
        sums = {p: {} for p in PIECES}
        per_hel, complete = [], {}
        null_used = set()
        for r in rows:
            M = Series(r["amps"][s], lo, -2, m_error(r, mk))
            Lerr = l_error(r, s, lk)
            L = Series(r["light"][s], -2, lead_L, Lerr)
            A = M - L.scaled(N_LIGHT)
            complete = {"total": product_complete_through(M, M), "nl0": product_complete_through(A, A),
                        "nl1": product_complete_through(A, L), "nl2": product_complete_through(L, L)}
            extra_A = (lambda k: N_LIGHT * L.geterr(k))
            hrow = {"helicity": r["helicity"], "born": r["born_sq"]}
            dev = np.abs(r["amps"][s][0] - r_exact * r["born"])
            for name, (x, y, fac) in {"total": (M, M, 1), "nl0": (A, A, 1), "nl1": (A, L, 2),
                                      "nl2": (L, L, 1)}.items():
                for n in range(-4, complete[name] + 1):
                    if name in ("nl0", "nl1", "nl2"):
                        for k in range(lead_L, min(n + 2, L.hi) + 1):
                            if d["light_null"][k + 2]:
                                null_used.add(f"{name}:eps^{k}")
                    if name == "total":
                        z, e = inner(x, y, G, n, dev)
                    elif name == "nl0":
                        z, e = inner(x, y, G, n, dev, extra_A)
                    else:
                        z, e = inner(x, y, G, n)
                    val = fac * z.real
                    hrow[f"{name}_{n}"] = val
                    acc = sums[name].setdefault(n, [0.0, 0.0, 0.0])
                    acc[0] += val
                    acc[1] += fac * e
                    if name != "nl1":
                        acc[2] = max(acc[2], abs(z.imag) / max(abs(z), 1e-300))
            per_hel.append(hrow)
        for name in ("total", "nl0"):
            for n in sums[name]:
                # eps^-4 is |M_-2|^2: its error is the colour-component error of M_-2 alone; adding the
                # spin-summed V_-2 error as well would count the leading uncertainty twice.
                if vsum and n > -4:
                    sums[name][n][1] += abs(r_exact) * vsum[n + 2]
        out[s] = dict(complete=complete, sums=sums, per_hel=per_hel, light_null_used=sorted(null_used))
    return out


def flavour_reconstruction(ch, d):
    """Independent route to the n_l split: evaluate the full square |A + n L|^2 at n = 0, 1, 2,
    solve the quadratic in n, compare its coefficients with nl0, nl1, nl2 and predict n = 5
    against |M1|^2 computed directly from the exported amplitude."""
    G = gram(ch)
    out = {}
    for s in SCHEMES:
        S = {n: {} for n in (0, 1, 2)}
        direct, pieces = {}, {"nl0": {}, "nl1": {}, "nl2": {}}
        cmax = None
        for r in d["rows"]:
            M = Series(r["amps"][s], d["lo"], -2)
            L = Series(r["light"][s], -2, LIGHT_LEAD[(ch, s)])
            A = M - L.scaled(N_LIGHT)
            reach = min(product_complete_through(A + L.scaled(n), A + L.scaled(n)) for n in (0, 1, 2))
            reach = min(reach, product_complete_through(A, L), product_complete_through(L, L))
            cmax = reach if cmax is None else min(cmax, reach)
            for order in range(-4, reach + 1):
                for n in (0, 1, 2):
                    X = A + L.scaled(n)
                    S[n][order] = S[n].get(order, 0.0) + inner(X, X, G, order)[0].real
                direct[order] = direct.get(order, 0.0) + inner(M, M, G, order)[0].real
                pieces["nl0"][order] = pieces["nl0"].get(order, 0.0) + inner(A, A, G, order)[0].real
                pieces["nl1"][order] = pieces["nl1"].get(order, 0.0) + 2 * inner(A, L, G, order)[0].real
                pieces["nl2"][order] = pieces["nl2"].get(order, 0.0) + inner(L, L, G, order)[0].real
        worst_piece, worst_pred = 0.0, 0.0
        for order in range(-4, cmax + 1):
            c0 = S[0][order]
            c2 = (S[2][order] - 2 * S[1][order] + S[0][order]) / 2
            c1 = S[1][order] - S[0][order] - c2
            scale = abs(S[0][order]) + abs(S[1][order]) + abs(S[2][order]) + 1e-300
            for got, want in ((c0, pieces["nl0"][order]), (c1, pieces["nl1"][order]), (c2, pieces["nl2"][order])):
                worst_piece = max(worst_piece, abs(got - want) / scale)
            pred = c0 + N_LIGHT * c1 + N_LIGHT ** 2 * c2
            worst_pred = max(worst_pred, abs(pred - direct[order]) / (abs(direct[order]) + 1e-300))
        out[s] = {"orders": [-4, cmax], "pieces_from_n_0_1_2_max_rel": worst_piece,
                  "prediction_n_5_vs_direct_total_max_rel": worst_pred}
    return out


def partial_incomplete(ch, d, s, n):
    """Known part of an incomplete total order n and the inputs it still needs:
    value = known + r Re V_{n+2}, V_k = 2<B|M_k> colour-summed."""
    G = gram(ch)
    r_exact = r_universal(ch)
    known, missing = 0.0, set()
    for r in d["rows"]:
        M = Series(r["amps"][s], d["lo"], -2)
        for i in range(-2, n + 3):
            j = n - i
            if j < -2:
                continue
            if (i == -2 or j == -2) and max(i, j) > M.hi:
                missing.add(f"V_{max(i, j)} = 2<B|M1_{max(i, j)}> (colour-summed, times r = {r_exact:.6e})")
                continue
            if i > M.hi or j > M.hi:
                missing.add(f"colour-resolved M1_{max(i, j)}")
                continue
            known += (np.conj(M.get(i)) @ G @ M.get(j)).real
    return known, sorted(missing)


# --------------------------------------------------------------------------- checks
def structure_checks(ch, d):
    G = gram(ch)
    rows = d["rows"]
    r_exact = r_universal(ch)
    bsum = sum(r["born_sq"] for r in rows)
    floor = 1e-12 * bsum
    out = {}
    dp, bs = [], []
    for r in rows:
        B = r["born"]
        bsq = float(np.real(np.conj(B) @ G @ B))
        bs.append(abs(bsq - r["born_sq"]) / max(r["born_sq"], floor))
        for s in SCHEMES:
            dp.append(np.linalg.norm(r["amps"][s][0] - r_exact * B)
                      / (abs(r_exact) * max(np.linalg.norm(B), math.sqrt(floor))))
    out["double_pole_colour_vector_equals_universal_r_times_born_max_rel"] = max(dp)
    out["born_square_from_colour_vector_max_rel"] = max(bs)
    for s in SCHEMES:
        lead = LIGHT_LEAD[(ch, s)]
        below = max((np.linalg.norm(r["light"][s][k + 2]) for r in rows for k in range(-2, lead)), default=0.0)
        scale = max(np.linalg.norm(r["light"][s][k + 2]) for r in rows for k in range(lead, 3))
        out[f"light_{s}_vanishing_below_eps^{lead}_over_scale"] = below / scale
    if ch == "gg":
        out["light_singlet_component_max"] = max(abs(v[2]) for r in rows for v in r["light"]["bare"])
        out["light_furry_TaTb_plus_TbTa_over_norm_max"] = max(
            abs(v[0] + v[1]) / (abs(v[0]) + abs(v[1])) for r in rows for v in r["light"]["bare"]
            if abs(v[0]) + abs(v[1]) > 0)
    ct = []
    for r in rows:
        B = r["born"]
        for k in range(5):
            want = (4 / 3) * TF * LOOP * B if k == 1 else 0 * B
            ct.append(np.linalg.norm(r["light"]["renormalized"][k] - r["light"]["bare"][k] - want)
                      / (LOOP * max(np.linalg.norm(B), math.sqrt(floor))))
    out["light_counterterm_pure_pole_max_rel"] = max(ct)
    return out


# Leading light-loop coefficient c with L_lead = c B exactly (per flavour): the closed-form
# massless-bubble pole for bare q qbar, the n_l counterterm for renormalized gg.
LIGHT_LEADING_RATIO = {("qqbar", "bare"): -(4 / 3) * TF * LOOP, ("gg", "renormalized"): (4 / 3) * TF * LOOP}


def exact_pole_identities(ch, d, schemes):
    """Residuals of identities known in closed form, compared with the modelled error:
      |M1|^2_-4 = nl0_-4 = r^2 sum Born                       (M_-2 = r B)
      nl1_-3   = 2 r c sum Born, or exactly 0 if L starts at eps^0
      nl2_-2   = c^2 sum Born                                 (where L starts at eps^-1)"""
    r = r_universal(ch)
    born = sum(row["born_sq"] for row in d["rows"])
    out = []
    for s in SCHEMES:
        orders = schemes[s]["orders"]
        c = LIGHT_LEADING_RATIO.get((ch, s), 0.0)
        cases = [("total", "-4", r * r * born), ("nl0", "-4", r * r * born), ("nl1", "-3", 2 * r * c * born)]
        if c:
            cases.append(("nl2", "-2", c * c * born))
        for piece, n, exact in cases:
            o = orders[piece][n]
            residual = abs(o["value"] - exact)
            out.append({"scheme": s, "identity": f"{piece} eps^{n}", "exact": exact, "value": o["value"],
                        "residual": residual, "modelled_abs_error": o["modelled_abs_error"],
                        "residual_over_modelled": residual / o["modelled_abs_error"] if o["modelled_abs_error"] else
                        (0.0 if residual == 0 else math.inf)})
    return out


def explicit_checks(ch, d):
    """Explicit SU(3) colour sum and finite-regulator checks, independent of the Gram constants."""
    C = colour_tensors(ch)
    out = {"explicit_gram_max_abs_difference": float(np.max(np.abs(explicit_gram(ch) - gram(ch))))}
    lo, hi = d["lo"], d["hi"]
    N = 2 * (hi + 2) + 1
    worst_dft, pos_min = 0.0, math.inf
    bsum = sum(r["born_sq"] for r in d["rows"])
    r_exact = r_universal(ch)
    G = gram(ch)
    for r in d["rows"]:
        coef = r["amps"]["renormalized"]
        P = lambda e: sum(c * e ** k for k, c in enumerate(coef))
        Q = lambda e: sum(np.conj(c) * e ** k for k, c in enumerate(coef))
        vals = []
        for m in range(N):
            e = np.exp(2j * math.pi * m / N)
            vals.append(np.sum(np.tensordot(Q(e), np.conj(C), axes=1) * np.tensordot(P(e), C, axes=1)))
        coeffs = np.fft.fft(vals) / N
        M = Series(coef, lo, -2)
        for p in range(N):
            n = p - 4
            if n <= hi - 2:
                z, _ = inner(M, M, G, n)
                worst_dft = max(worst_dft, abs(coeffs[p] - z) / max(abs(z), 1e-300))
        if r["born_sq"] > 1e-12 * bsum:
            for e in (-0.4, -0.2, -0.1, 0.1, 0.2, 0.4):
                Tp = np.tensordot(P(e), C, axes=1)
                pos_min = min(pos_min, float(np.sum(np.abs(Tp) ** 2)) / (r_exact ** 2 * r["born_sq"]))
    out["finite_regulator_dft_vs_convolution_max_rel"] = float(worst_dft)
    out["finite_regulator_positivity_min_over_real_eps"] = pos_min
    return out


def madloop_anchor(ch, d, point):
    """2 Re<M_{-2}|M_k> = r Re V_k with V_k from independent MadLoop runs (archived point only)."""
    if point != "archived":
        return None
    ml = {}
    with open(ORACLE / "full_laurent.csv") as f:
        table = list(csv.DictReader(f))
    for row in table:
        if row["point"] == "archived" and row["channel"] == ch:
            v = {}
            for s, tag in (("bare", "full_bare"), ("renormalized", "full_ren")):
                z = [complex(float(row[f"{tag}_re_eps_{t}"]), float(row[f"{tag}_im_eps_{t}"]))
                     for t in ("m2", "m1", "0")]
                v[s] = [z[0], z[1], z[2] - math.pi ** 2 / 12 * z[0]]   # K_MG/S_eps = 1 - pi^2 eps^2/12
            ml[row["helicity"]] = dict(born=float(row["born"]), **v)
    r_exact = r_universal(ch)
    G = gram(ch)
    worst, worst_int = 0.0, 0.0
    floor = 1e-12 * sum(r["born_sq"] for r in d["rows"])
    for r in d["rows"]:
        ref = ml[r["helicity"]]
        for s in SCHEMES:
            for k in range(-2, 1):
                Mk = r["amps"][s][k + 2]
                m2k = (np.conj(r["amps"][s][0]) @ G @ Mk).real
                native = 2 * m2k if k > -2 else m2k
                want = r_exact * ref[s][k + 2].real if k > -2 else r_exact * ref[s][0].real / 2
                worst = max(worst, abs(native - want) / max(abs(want), r_exact ** 2 * max(r["born_sq"], floor)))
                vi = 2 * (np.conj(r["born"]) @ G @ Mk)
                worst_int = max(worst_int, abs(vi - ref[s][k + 2]) / max(ref["born"], floor))
    return {"M_minus2_row_vs_MadLoop_max_rel": worst, "born_interference_vs_MadLoop_max_over_born": worst_int}


def light_checks(point, data):
    out = {}
    q = data["qqbar"]
    p = np.array(q["momenta"])
    s = (p[0][0] + p[1][0]) ** 2 - sum((p[0][i] + p[1][i]) ** 2 for i in (1, 2, 3))
    ref = massless_bubble_ratio(s, q["mu_squared"])
    worst, worst_ratio = 0.0, 0.0
    for r in q["rows"]:
        b = r["born"][0]
        if abs(b) == 0:
            continue
        for k in range(-1, 3):
            worst = max(worst, abs(r["light"]["bare"][k + 2][0] - ref[k] * b) / (abs(ref[k]) * abs(b)))
    out["qqbar_light_amplitude_vs_closed_form_max_rel_eps^-1..2"] = worst
    G = gram("qqbar")
    bsum = sum(r["born_sq"] for r in q["rows"])
    for n in range(-2, 1):
        analytic = bsum * sum((np.conj(ref[i]) * ref[n - i]).real for i in range(-1, n + 2) if -1 <= n - i <= 2)
        native = sum(inner(Series(r["light"]["bare"], -2, -1), Series(r["light"]["bare"], -2, -1), G, n)[0].real
                     for r in q["rows"])
        worst_ratio = max(worst_ratio, abs(native - analytic) / abs(analytic))
    out["qqbar_bare_nl2_spin_sum_vs_closed_form_max_rel_eps^-2..0"] = worst_ratio
    if point == "archived":
        ml = {}
        for name, scheme in (("gg_light.csv", "bare"), ("gg_light_ren.csv", "renormalized")):
            with open(ORACLE / name) as f:
                table = list(csv.DictReader(f))
            for row in table:
                if row.get("point") == point:
                    ml.setdefault(row["helicity"], {})[scheme] = row
        g = data["gg"]
        G = gram("gg")
        worst = {}
        for r in g["rows"]:
            for sch, row in ml.get(r["helicity"], {}).items():
                for k, tag in ((-2, "m2"), (-1, "m1"), (0, "0")):
                    cols = [c for c in row if c.endswith(f"re_eps_{tag}")]
                    if not cols:
                        continue
                    imc = [c for c in row if c.endswith(f"im_eps_{tag}")]
                    v = 2 * (np.conj(r["born"]) @ G @ r["light"][sch][k + 2])
                    ref_v = complex(float(row[cols[0]]), float(row[imc[0]]) if imc else 0.0)
                    dd = abs(v - ref_v) if imc else abs(v.real - ref_v.real)
                    worst[sch] = max(worst.get(sch, 0.0), dd / r["born_sq"])
        out["gg_light_interference_vs_MadLoop_max_over_born"] = worst
    return out


def benchmark_reproduction(data):
    """1 TeV gg: |M1|^2 from benchmarks/full-virtual-buccioni.json (the project's own example with
    the same conditioned masters) versus the archived amplitudes. Reproducibility, NOT an
    independent source check."""
    path = "benchmarks/full-virtual-buccioni.json"
    b = json.loads((ROOT / path).read_text())["result"]
    G = gram("gg")
    ours = {r["helicity"]: r for r in data["gg"]["rows"]}
    out = {"file": path, "max_abs_difference_over_value": 0.0}
    for s in SCHEMES:
        for n in range(-4, 1):
            zb = zo = 0.0
            for h in b["helicities"]:
                Mb = Series([np.array([complex(z["re"], z["im"]) for z in row]) for row in h[f"{s}_amplitudes"]],
                            b["epsilon_powers"][0], -2)
                Mo = Series(ours[hel_label(h["helicities"])]["amps"][s], data["gg"]["lo"], -2)
                zb += inner(Mb, Mb, G, n)[0].real
                zo += inner(Mo, Mo, G, n)[0].real
            out["max_abs_difference_over_value"] = max(out["max_abs_difference_over_value"], abs(zo - zb) / abs(zo))
    return out


# --------------------------------------------------------------------------- report
def report(fixtures=FIXTURES, verify=True):
    t0 = time.perf_counter()
    manifest = verify_manifest(fixtures) if verify else None
    rep = {"conventions": CONVENTIONS, "error_scope": ERROR_SCOPE, "points": {}}
    if manifest:
        rep["fixtures_sha256"] = {k: v["sha256"] for k, v in manifest["files"].items()}
    for point, tag in POINTS.items():
        doc = load_fixture(point, fixtures)
        data = {ch: channel_data(doc, ch) for ch in CHANNELS}
        pr = {"description": doc["description"], "mu_squared": doc["kinematics"]["mu_squared"],
              "top_mass": doc["kinematics"]["top_mass"], "channels": {}}
        for ch in CHANNELS:
            d = data[ch]
            models = {m: channel_result(ch, d, m) for m in ERROR_MODELS}
            res = models["all"]
            c = {"amplitude_complete_through_epsilon_power": d["meta"]["complete_through_epsilon_power"],
                 "amplitude_epsilon_powers": d["meta"]["epsilon_powers"],
                 "r_universal_double_pole": r_universal(ch),
                 "scalar_source": d["meta"]["scalar_source"],
                 "missing_for_epsilon_2": d["meta"]["requirements_for_epsilon_2"]["by_propagator_count"],
                 "schemes": {}}
            for s in SCHEMES:
                sc = res[s]
                orders = {}
                for piece in PIECES:
                    orders[piece] = {}
                    for n in range(-4, 1):
                        if n in sc["sums"][piece]:
                            v = sc["sums"][piece][n]
                            orders[piece][str(n)] = {
                                "status": "complete", "value": v[0], "modelled_abs_error": v[1],
                                "alpha_s_over_4pi_squared_coefficient": v[0] * (16 * math.pi ** 2) ** 2,
                                "error_breakdown": {m: models[m][s]["sums"][piece][n][1] for m in BREAKDOWN}}
                        else:
                            entry = {"status": "incomplete", "value": None, "modelled_abs_error": None,
                                     "reason": f"needs Laurent coefficients beyond the exported "
                                               f"eps^{d['hi']} amplitude"}
                            if piece == "total":
                                known, missing = partial_incomplete(ch, d, s, n)
                                entry["partial"] = {"known_part": known, "missing_inputs": missing,
                                                    "value_is": "known_part + r Re V_(n+2), NOT known_part alone"}
                            orders[piece][str(n)] = entry
                cmax = min(sc["complete"].values())
                closure = max(abs(sc["sums"]["total"][n][0] - sum(N_LIGHT ** i * sc["sums"][p][n][0]
                                                                  for i, p in enumerate(("nl0", "nl1", "nl2"))))
                              / abs(sc["sums"]["total"][n][0]) for n in range(-4, cmax + 1))
                herm = max(v[2] for p in ("total", "nl0", "nl2") for v in sc["sums"][p].values())
                c["schemes"][s] = {"complete_through": sc["complete"], "orders": orders,
                                   "flavour_closure_max_rel": closure, "hermiticity_imag_over_abs_max": herm,
                                   "light_error_unestimated_orders_used": sc["light_null_used"],
                                   "finite": orders["total"]["0"]["status"],
                                   "helicities": sc["per_hel"]}
            c["exact_pole_identities"] = exact_pole_identities(ch, d, c["schemes"])
            c["checks"] = structure_checks(ch, d)
            c["checks"].update(explicit_checks(ch, d))
            c["madloop_anchor"] = madloop_anchor(ch, d, point)
            c["flavour_reconstruction_from_n_0_1_2"] = flavour_reconstruction(ch, d)
            pr["channels"][ch] = c
        pr["light_checks"] = light_checks(point, data)
        if point == "authors":
            pr["gg_benchmark_reproduction"] = benchmark_reproduction(data)
        rep["points"][point] = pr
    rep["timing_seconds"] = time.perf_counter() - t0
    return rep


def compact(rep):
    """Numbers that the archived expectation pins down."""
    out = {}
    for p, pr in rep["points"].items():
        for ch, c in pr["channels"].items():
            for s, sc in c["schemes"].items():
                for piece, orders in sc["orders"].items():
                    for n, v in orders.items():
                        out[f"{p}/{ch}/{s}/{piece}/{n}"] = (
                            [v["value"], v["modelled_abs_error"]] if v["status"] == "complete"
                            else ["incomplete", v.get("partial", {}).get("known_part")])
    return out


def summary(rep):
    s = {"component": "one_loop_squared", "units": "native GeV^-2, spin and colour summed, no average",
         "timing_seconds": rep["timing_seconds"], "finite_eps0_total": {}}
    for p, pr in rep["points"].items():
        for ch, c in pr["channels"].items():
            for sc, v in c["schemes"].items():
                o = v["orders"]["total"]["0"]
                s["finite_eps0_total"][f"{p}/{ch}/{sc}"] = (
                    {"value": o["value"], "modelled_abs_error": o["modelled_abs_error"]} if o["status"] == "complete"
                    else {"status": "incomplete", "missing": o["partial"]["missing_inputs"]})
    return s


HISTORICAL_FIXTURES = ("squared_amplitudes_500gev.json", "squared_amplitudes_1tev.json",
                       "squared_masters_qqbar_1tev.json.gz", "squared_masters_gg_1tev.json.gz")


def write_manifest():
    files = {}
    import gzip
    for f in sorted(FIXTURES.iterdir()):
        # only the historical fixtures; the 500gev-positive release has its own manifest
        if f.name not in HISTORICAL_FIXTURES:
            continue
        entry = {"sha256": sha256_bytes(f.read_bytes()), "bytes": f.stat().st_size}
        if f.suffix == ".gz":
            entry["decompressed_sha256"] = sha256_bytes(gzip.decompress(f.read_bytes()))
        files[f.name] = entry
    prov = json.loads((HERE / "squared_provenance.json").read_text())
    MANIFEST.write_text(json.dumps({"files": files, "provenance": prov}, indent=1, sort_keys=True) + "\n")


def main(argv):
    if "--verify-masters" in argv:
        verify_masters(argv[argv.index("--verify-masters") + 1])
        return 0
    if "--write-manifest" in argv:
        write_manifest()
        return 0
    rep = report()
    if "--out" in argv:
        Path(argv[argv.index("--out") + 1]).write_text(json.dumps(rep, indent=1, default=float) + "\n")
    if "--write-expected" in argv:
        EXPECTED.write_text(json.dumps(compact(rep), indent=1, sort_keys=True) + "\n")
    if "--check" in argv:
        want = json.loads(EXPECTED.read_text())
        got = compact(rep)
        bad = [k for k in want if not same(want[k], got.get(k))]
        print(json.dumps({"compared": len(want), "differences": bad}, indent=1))
        return 1 if bad or set(got) != set(want) else 0
    print(json.dumps(summary(rep), indent=1, default=float))
    return 0


def same(a, b, rel=1e-12):
    if a is None or b is None or isinstance(a, str) or isinstance(b, str):
        return a == b
    if isinstance(a, list):
        return isinstance(b, list) and len(a) == len(b) and all(same(x, y, rel) for x, y in zip(a, b))
    return abs(a - b) <= rel * max(abs(a), abs(b)) + 1e-300


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
