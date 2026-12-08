"""Bank-independent native values of the phase-carrying T1 rows of sectors 122/124 (masks 94/158),
and the per-sector H11 probe built on them.

Nothing here reads a transported T1 value to produce a number: the rows are integrated from
their definitions (the pinned basis extract: propagators and insertion), the 500 GeV chart and
the Feynman i0 prescription.  Convention (fixed by row 1, which is real): propagator z = q^2 - m^2
+ i0 per line, d^Dk/(i pi^(D/2)) per loop, D = 4-2eps, mt = mu = 1, no exp(gamma_E eps).

  row 1  {d7, C, B}       massless k-bubble x on-shell massive bubble: Gamma functions, weights 0..4.
  row 4  {l^2, C, B}      massless sunset: Gamma functions times (-s-i0)^(-2eps), weights 0..4.
  row 14 {d7, l^2, C^2, B} (sector 122, root sqrtG3) and
  row 16 {d8, l^2, C^2, B} (sector 124, root sqrtG4): the dotted massless k-bubble gives
         (-(l-P)^2-i0)^(-1-eps); the outer triangle then reads
             row = eps^2 sqrtG Gamma(1-eps)^2 Gamma(1+2eps)/Gamma(1-2eps) J(eps),
             J(eps) = int_simplex x_P^eps (F - i0)^(-1-2eps),
         F = x3^2 + (1-R^2) x1 x3 - s x1 x2 in the labelling (x1, x2, x3) = (line next to the mass
         term, other massless line, top line); R^2 = (P-tb)^2 (row 14) or (P-t)^2 (row 16), and x_P
         (the line carrying the extra eps power, (l-P)^2) is x2 for row 14 and x1 for row 16.
         Weight 2 = sqrtG J0 (inner x1 integral in closed form, outer by mpmath, ~30 digits);
         weight 3 = sqrtG (J1 - 2 gamma_E J0), J1 = int (log x_P - 2 log(F-i0))/(F-i0), by a
         deformed inner contour x1 -> x1 - i lam x1(L-x1) dF/dx1 and double-exponential
         quadrature in binary64 at two levels (their difference is the quoted error).

Both upper-threshold rows have Im parts of O(1) at weights 2 and 3, so a conjugated transport
(or a wrong i0) fails these comparisons by O(1); the Born interference of these masks is nearly
blind to that (its kernels are almost purely imaginary), the H11 amplitudes are not.

  rows  OUT.json                      native rows vs the s4/s0 transports (hard failures), plus
                                      controls that must fail: conjugated bank, F + i0, flipped root
  probe WEIGHTS MAP94 MAP158 ROWS OUT per sector: finite-order H11/Born contribution carried by the
                                      natively known row coefficients, native vs bank vs conjugated
                                      bank; full new-word H11 amplitude under the conjugated bank

python -B; needs mpmath.
"""

import argparse
import cmath
import json
import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import sector126_pinned  # noqa: E402
from sector94_158_map import CHARTS  # noqa: E402

CHART = [Q(x) for x in CHARTS["500_GeV"]]
ROW_DEFINITIONS = {  # verbatim pinned basis entries these formulas implement
    1: ("0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0", "((1 - 3*ep)*(2 - 3*ep)*(1 - 2*ep)*ep^2)/((1 - 4*ep)*mTsq)"),
    4: ("0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0", "((1 - 3*ep)*(2 - 3*ep)*(1 - 2*ep)*ep)/v45"),
    14: ("0, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0", "(ep^3*sqrtG3)/z5"),
    16: ("0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0", "(ep^3*sqrtG4)/z5"),
}
ROOT_DEFINITIONS = {"sqrtG3": "(qsq+v23-v45)^2 - 4*mTsq*v45", "sqrtG4": "(qsq+v12-v45)^2 - 4*mTsq*v45"}
CONVENTION = ("z = q^2 - m^2 + i0 per line, d^Dk/(i pi^(D/2)) per loop, D = 4-2eps, mt = mu = 1, "
              "no exp(gamma_E eps); T1 row = insertion x integral, coefficient of eps^weight")
SECTOR_ROWS = {94: (1, 4, 14), 158: (4, 16)}
THRESHOLD_ROW = {94: 14, 158: 16}
WEIGHTS = range(5)
DPS = 40
LEVELS = (7, 8)
LAM = 0.3


def mpq(q):
    return mp.mpf(q.numerator) / q.denominator


def invariants(chart=CHART):
    h, s, t13, t14, t23, t24 = chart
    return {"s": s, "R2_row14": s + t14 + t24 - 1, "R2_row16": s + t13 + t23 - 1, "h": h}


# ---------------------------------------------------------------- truncated Laurent series in eps
N = 7  # coefficients kept beyond the valuation


class Ser:
    def __init__(self, v, c):
        self.v, self.c = v, list(c)[:N]

    def __mul__(self, o):
        if not isinstance(o, Ser):
            return Ser(self.v, [x * o for x in self.c])
        c = [mp.mpc(0)] * N
        for i, a in enumerate(self.c):
            for j, b in enumerate(o.c):
                if i + j < N:
                    c[i + j] += a * b
        return Ser(self.v + o.v, c)

    def inv(self):
        a0 = self.c[0]
        c = [1 / a0]
        for n in range(1, N):
            c.append(-sum(self.c[k] * c[n - k] for k in range(1, n + 1) if k < len(self.c)) / a0)
        return Ser(-self.v, c)

    def __truediv__(self, o):
        return self * o.inv()

    def coeff(self, n):
        k = n - self.v
        return self.c[k] if 0 <= k < N else mp.mpc(0)


def ser_exp(c1):
    """exp(sum_{k>=1} c1[k-1] eps^k) as a series."""
    out = [mp.mpc(1)] + [mp.mpc(0)] * (N - 1)
    for n in range(1, N):
        out[n] = sum(k * c1[k - 1] * out[n - k] for k in range(1, n + 1)) / n
    return Ser(0, out)


def linear(a, b):
    """a + b eps (a, b rational); valuation 1 if a == 0."""
    return Ser(0, [mpq(Q(a)), mpq(Q(b))] + [0] * (N - 2)) if a else Ser(1, [mpq(Q(b))] + [0] * (N - 1))


def gamma1(a):
    """Gamma(1 + a eps) = exp(-gamma a eps + sum_k (-1)^k zeta(k) (a eps)^k / k)."""
    a = mpq(Q(a))
    return ser_exp([-mp.euler * a] + [(-1) ** k * mp.zeta(k) * a ** k / k for k in range(2, N + 1)])


def gamma(n, a):
    """Gamma(n + a eps) for integer n."""
    g = gamma1(a)
    if n >= 1:
        for k in range(1, n):
            g = g * linear(k, a)
        return g
    for k in range(n, 1):
        g = g / linear(k, a)
    return g


def power(z, a, b):
    """z^(a + b eps) on the principal branch of z (z carries its i0 already)."""
    lz = mp.log(z)
    return ser_exp([b * lz] + [0] * (N - 1)) * (z ** a)


# ---------------------------------------------------------------- analytic rows 1 and 4
def massless_bubble(a, b):
    """G(a,b): int d^Dk/(i pi^(D/2)) (-k^2)^-a (-(k+q)^2)^-b = G (-q^2)^(D/2-a-b); a, b = (n, m) means n + m eps."""
    (a0, a1), (b0, b1) = a, b
    num = gamma(a0 + b0 - 2, a1 + b1 + 1) * gamma(2 - a0, -1 - a1) * gamma(2 - b0, -1 - b1)
    den = gamma(a0, a1) * gamma(b0, b1) * gamma(4 - a0 - b0, -2 - a1 - b1)
    return num / den


def row1():
    ins = linear(0, 1) * linear(0, 1) * linear(1, -3) * linear(2, -3) * linear(1, -2) / linear(1, -4)
    # (-1)^3 from z -> -(-z); outer: massive on-shell line (power 1) with (-(l-P)^2)^-eps:
    # Gamma(-1+2eps)/Gamma(eps) B(eps, 3-4eps) = Gamma(-1+2eps) Gamma(3-4eps)/Gamma(3-3eps)
    outer = gamma(-1, 2) * gamma(3, -4) / gamma(3, -3)
    return ins * massless_bubble((1, 0), (1, 0)) * outer * mp.mpf(-1)


def row4(s):
    ins = linear(0, 1) * linear(1, -3) * linear(2, -3) * linear(1, -2)
    minus_s = mp.mpc(-mpq(s), -mp.mpf(10) ** (-3 * DPS))  # -s - i0
    outer = massless_bubble((1, 0), (0, 1)) * power(minus_s, 1, -2)
    return ins * massless_bubble((1, 0), (1, 0)) * outer * (mp.mpf(-1) / mpq(s))


# ---------------------------------------------------------------- upper-threshold rows 14 / 16
def j0_inner(a, b, c, L, sign):
    """int_0^L dx / (a x^2 + b x + c + sign*i0), closed form (roots kept off the real axis)."""
    cc = c + sign * 1j * mp.mpf(10) ** (-int(1.5 * mp.mp.dps))
    d = mp.sqrt(b * b - 4 * a * cc)
    r1, r2 = (-b + d) / (2 * a), (-b - d) / (2 * a)
    f = lambda x: mp.log(x - r1) - mp.log(x - r2)  # noqa: E731  (Im(x - r) is constant on the path)
    return (f(L) - f(0)) / (a * (r1 - r2))


def breakpoints(S, B1, q):
    """x3 where the inner discriminant vanishes or an inner root reaches x1 = 1-x3."""
    pts = [0, 1]
    A2, A1, A0 = B1 * B1 - 4 * S, -2 * B1 * S, S * S
    disc = A1 * A1 - 4 * A2 * A0
    if disc >= 0:
        pts += [z for z in ((-A1 + disc ** 0.5) / (2 * A2), (-A1 - disc ** 0.5) / (2 * A2)) if 0 < z < 1]
    z = q / (q - 1)
    if 0 < z < 1:
        pts.append(z)
    return sorted(pts)


def weight2(s, R2, sign=-1, dps=DPS):
    """J0 = int_simplex 1/(F + sign i0); exact rationals in, mpmath out."""
    with mp.workdps(dps):
        S, B1, q = mpq(s), mpq(1 - R2 + s), mpq(1 - R2)
        pts = [mp.mpf(p) for p in breakpoints(S, B1, q)]
        return mp.quad(lambda x3: j0_inner(S, B1 * x3 - S, x3 * x3, 1 - x3, sign), pts)


def _ts_rule(level):
    h, out, k = 2.0 ** (-level), [], 0
    while True:
        t = k * h
        u = math.pi / 2 * math.sinh(t)
        w = h * math.pi / 2 * math.cosh(t) / math.cosh(u) ** 2
        if w < 1e-20:
            return out
        d = 2 / (math.exp(2 * u) + 1)  # 1 - tanh(u) without cancellation
        out.append((1 - d, d, w))
        k += 1


def _nodes(a, b, rule):
    """(x, x-a, b-x, weight) of the double-exponential rule on [a, b]."""
    c, r = (a + b) / 2, (b - a) / 2
    yield c, r, r, rule[0][2] * r
    for x, d, w in rule[1:]:
        yield c + r * x, r * (2 - d), r * d, w * r
        yield c - r * x, r * d, r * (2 - d), w * r


def _inner_deformed(S, b, c, L, rule, xp_is_x1, sign):
    j0 = j1 = 0
    for t, da, db, w in _nodes(0.0, L, rule):
        F1 = 2 * S * t + b
        d = -sign * LAM * da * db  # sign=-1 (F - i0): x -> x - i lam x(L-x) F'
        x = t - 1j * d * F1
        dx = 1 - 1j * (-sign) * LAM * (db - da) * F1 - 1j * d * 2 * S
        F = S * x * x + b * x + c
        xp = (da - 1j * d * F1) if xp_is_x1 else (db + 1j * d * F1)
        if F == 0 or xp == 0:
            continue  # underflowed endpoint node
        g = w * dx / F
        j0 += g
        j1 += g * (cmath.log(xp) - 2 * cmath.log(F))
    return j0, j1


def weight3_parts(s, R2, xp_is_x1, level, sign=-1):
    S, B1, q = float(s), float(1 - R2 + s), float(1 - R2)
    ri = _ts_rule(level)
    j0 = j1 = 0
    pts = breakpoints(S, B1, q)
    for a, b in zip(pts, pts[1:]):
        for x3, _, _, w in _nodes(a, b, ri):
            u0, u1 = _inner_deformed(S, B1 * x3 - S, x3 * x3, 1 - x3, ri, xp_is_x1, sign)
            j0 += w * u0
            j1 += w * u1
    return j0, j1


def threshold_row(r, sign=-1):
    inv = invariants()
    s, R2 = inv["s"], inv[f"R2_row{r}"]
    G = (R2 - 1 - s) ** 2 - 4 * s
    if G <= 0:
        raise ValueError("Gram root not real at this chart")
    with mp.workdps(DPS):
        root = mp.sqrt(mpq(G))
        w2 = root * weight2(s, R2, sign)
        w2_error = abs(w2 - root * weight2(s, R2, sign, DPS - 12))
    t = time.perf_counter()
    w3 = []
    for lev in LEVELS:
        j0, j1 = weight3_parts(s, R2, r == 16, lev, sign)
        w3.append(float(root) * (j1 - 2 * float(mp.euler) * j0))
    return {"radicand": str(G), "w2": w2, "w2_error": mp.nstr(w2_error, 3), "w3": w3[-1], "w3_error": abs(w3[-1] - w3[-2]),
            "w3_levels": [[x.real, x.imag] for x in w3], "w3_seconds": time.perf_counter() - t}


# ---------------------------------------------------------------- comparison with the bank
def load_bank_rows(rows):
    from sector94_158_physical import load_bank
    bank, sha = load_bank(CHART, list(rows))
    return bank, sha


def cs(z):
    return [mp.nstr(mp.re(z), 30), mp.nstr(mp.im(z), 30)]


def compare(native, bank):
    """native: {row: {weight: (value, abs_error)}} vs bank {b: {row: (coeffs, errs)}} -> worst ratio."""
    worst, table = mp.mpf(0), {}
    for r, ws in native.items():
        for j, (v, err) in ws.items():
            for b in bank:
                ref, rerr = bank[b][r][0][j], bank[b][r][1][j]
                d = abs(mp.mpc(v) - ref)
                allow = mp.mpf(err) + rerr + mp.mpf(10) ** -25
                worst = max(worst, d / allow)
                table[f"row{r}|w{j}|{b}"] = {"native": cs(mp.mpc(v)), "bank": cs(ref), "difference": mp.nstr(d, 5),
                                             "allowance": mp.nstr(allow, 5)}
    return worst, table


def native_rows(sign=-1):
    mp.mp.dps = DPS
    inv = invariants()
    out = {1: {j: (row1().coeff(j), 0) for j in WEIGHTS}, 4: {j: (row4(inv["s"]).coeff(j), 0) for j in WEIGHTS}}
    if sign == 1:  # the analytic rows with the wrong i0 are the conjugates
        out = {r: {j: (mp.conj(v), e) for j, (v, e) in ws.items()} for r, ws in out.items()}
    meta = {}
    for r in (14, 16):
        t = threshold_row(r, sign)
        out[r] = {2: (t["w2"], 10 * mp.mpf(t["w2_error"]) + mp.mpf(10) ** -25), 3: (mp.mpc(t["w3"]), 10 * t["w3_error"] + 1e-12)}
        meta[r] = {k: v for k, v in t.items() if k not in ("w2", "w3")}
    return out, meta


def check_definitions():
    pinned = sector126_pinned.load()
    for r, (powers, ins) in ROW_DEFINITIONS.items():
        got = pinned["rows"][str(r)]
        if (got["powers"], got["insertion"]) != (powers, ins):
            raise SystemExit(f"row {r}: pinned basis entry differs from the integrated definition")
    for lab, rad in ROOT_DEFINITIONS.items():
        if pinned["roots"][lab].replace(" ", "") != rad.replace(" ", ""):
            raise SystemExit(f"{lab}: pinned radicand differs from the one integrated here")


def cmd_rows(a):
    t0 = time.perf_counter()
    check_definitions()
    native, meta = native_rows()
    bank, bank_sha = load_bank_rows(sorted(native))
    worst, table = compare(native, bank)
    if worst > 1:
        bad = {k: v for k, v in table.items() if mp.mpf(v["difference"]) > mp.mpf(v["allowance"])}
        raise SystemExit(f"native rows disagree with the transported bank: {json.dumps(bad, indent=1)}")
    controls = {}
    conj = {b: {r: ([mp.conj(z) for z in v[0]], v[1]) for r, v in bank[b].items()} for b in bank}
    controls["conjugated_bank"] = compare(native, conj)[0]
    wrong, _ = native_rows(sign=+1)
    controls["native_with_F_plus_i0"] = compare(wrong, bank)[0]
    flipped = {r: {j: (-v if r in (14, 16) else v, e) for j, (v, e) in ws.items()} for r, ws in native.items()}
    controls["flipped_root_sign"] = compare(flipped, bank)[0]
    for k, v in controls.items():
        if v < 1e3:
            raise SystemExit(f"control {k} is not rejected ({v})")
    doc = {
        "schema": "ttH-sector94-158-native-rows-v1",
        "chart": [str(c) for c in CHART], "convention": CONVENTION,
        "definitions": {str(r): {"powers": p, "insertion": i} for r, (p, i) in ROW_DEFINITIONS.items()},
        "independent_of_T1_bank": "every 'native' number (rows 1,4 weights 0-4; rows 14,16 weights 2,3)",
        "T1_bank_sha256": bank_sha, "comparisons": table,
        "max_difference_over_allowance": mp.nstr(worst, 6),
        "controls_max_difference_over_allowance_must_exceed_1e3": {k: mp.nstr(v, 6) for k, v in controls.items()},
        "threshold_rows": {str(r): {**m, "w3_seconds": round(m["w3_seconds"], 3)} for r, m in meta.items()},
        "seconds": round(time.perf_counter() - t0, 3),
    }
    Path(a.out).write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("max_difference_over_allowance",
                                          "controls_max_difference_over_allowance_must_exceed_1e3", "seconds")}))


# ---------------------------------------------------------------- per-sector H11 probe
def cmd_probe(a):
    from sector94_158_map import CORNERS, ROWS, mask
    from sector94_158_physical import physical_roots, read_map, signed, word_series
    from sector94_158_weights import load as load_weights
    from sector213_fast import Prepared, contract_columns
    from sector213_rational import Laurent
    from sector213_release_weights import COLUMNS, FLAVOURS
    mp.mp.dps = 60
    Laurent.CAP = 10
    t0 = time.perf_counter()
    rows_doc = json.loads(Path(a.rows).read_text())
    native = {}
    for key, v in rows_doc["comparisons"].items():
        r, j, b = key.split("|")
        if b == "s4":
            native.setdefault(int(r[3:]), {})[int(j[1:])] = mp.mpc(*v["native"])
    W = load_weights(a.weights)
    cols = [FLAVOURS[f]["Born"] for f in FLAVOURS] + [34, 35]
    out = {"schema": "ttH-sector94-158-native-probe-v1", "columns": [COLUMNS[c] for c in cols], "masks": {}}
    for m, path in ((94, a.map94), (158, a.map158)):
        rows_T1 = ROWS[m]
        _, den, entries, rootlab, _ = read_map(path, m)
        bank, _ = load_bank_rows(rows_T1)
        rootvals, _ = physical_roots(CHART, rootlab.values())
        rv = {r: (rootvals[lab] if lab else mp.mpc(1)) for r, lab in rootlab.items()}
        wrows = [r for r in W["rows"] if mask(r[0]) == m]
        new = {tuple(r[0]) for r in wrows} - set(CORNERS[m])
        prep = Prepared(word_series(entries, den, rows_T1), W["factors"], len(rows_T1))
        K = contract_columns(prep, wrows, cols, new)
        known = {r: native[r] for r in SECTOR_ROWS[m]}
        conj = {"s4": {r: ([z.conjugate() for z in v[0]], v[1]) for r, v in bank["s4"].items()}}
        res = {}
        for c in cols:
            Kr, Ki = K[c]
            part = {"native": mp.mpc(0), "bank": mp.mpc(0), "conjugated_bank": mp.mpc(0)}
            for ri, r in enumerate(rows_T1):
                if r not in known:
                    continue
                for j, val in known[r].items():
                    kr, ki = Kr[ri].coeff(-j), Ki[ri].coeff(-j)
                    k = mp.mpc(mp.mpf(kr.numerator) / kr.denominator, mp.mpf(ki.numerator) / ki.denominator)
                    part["native"] += k * val / rv[r]
                    part["bank"] += k * bank["s4"][r][0][j] / rv[r]
                    part["conjugated_bank"] += k * conj["s4"][r][0][j] / rv[r]
            full = signed(Kr, Ki, {"s4": bank["s4"]}, rows_T1, rv)["s4"][0][-1]
            fconj = signed(Kr, Ki, conj, rows_T1, rv)["s4"][0][-1]
            entry = {k: cs(v) for k, v in part.items()}
            entry["native_vs_bank_relative"] = mp.nstr(abs(part["native"] - part["bank"]) / abs(part["bank"]), 5)
            entry["conjugated_bank_relative_change"] = mp.nstr(abs(part["conjugated_bank"] - part["native"]) / abs(part["native"]), 5)
            entry["full_finite_new_words_bank"] = cs(full)
            entry["full_finite_new_words_conjugated_bank_relative_change"] = mp.nstr(abs(fconj - full) / abs(full), 5)
            entry["native_part_over_full_magnitude"] = mp.nstr(abs(part["bank"]) / abs(full), 5)
            if c in (16, 33):
                fname = next(f for f in FLAVOURS if FLAVOURS[f]["Born"] == c)
                mt = W["mt_GeV"] if fname.startswith("n_l^1") else W["mt_GeV_D0496"]
                ph = -mp.j / ((16 * mp.pi ** 2) ** 2 * mt)
                i_nat, i_conj = 2 * mp.re(ph * part["native"]), 2 * mp.re(ph * part["conjugated_bank"])
                entry["Born_interference_native_part_GeV_minus2"] = mp.nstr(i_nat, 20)
                entry["Born_interference_conjugated_relative_change"] = mp.nstr(abs(i_conj - i_nat) / abs(i_nat), 5)
            res[COLUMNS[c]] = entry
            rel = abs(part["native"] - part["bank"]) / abs(part["bank"])
            if rel > mp.mpf("1e-4"):
                raise SystemExit(f"mask {m} {COLUMNS[c]}: native part differs from the bank part ({rel})")
            if c in (34, 35) and abs(part["conjugated_bank"] - part["native"]) < mp.mpf("0.1") * abs(part["native"]):
                raise SystemExit(f"mask {m} {COLUMNS[c]}: conjugated bank not rejected by the native H11 probe")
        out["masks"][str(m)] = {"native_rows": list(SECTOR_ROWS[m]), "threshold_row": THRESHOLD_ROW[m],
                                "new_words": len(new), "orders": "finite part (eps^0) of S_c restricted to the natively known "
                                "row coefficients: sum_r sum_j K_{c,r}[eps^-j] T1_r[eps^j]/root_r", "columns": res}
    out["seconds"] = round(time.perf_counter() - t0, 3)
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out)[:3000])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rows")
    r.add_argument("out")
    p = sub.add_parser("probe")
    for k in ("weights", "map94", "map158", "rows", "out"):
        p.add_argument(k)
    a = ap.parse_args()
    {"rows": cmd_rows, "probe": cmd_probe}[a.cmd](a)


if __name__ == "__main__":
    main()
