"""Signed 500 GeV contraction of native masks 94 / 158 onto transported literal T1 rows.

For column c (36 columns of sector94_158_weights) and word set X:

    S_c(eps) = sum_r K_{c,r}(eps) T1[r](eps)/root_r,   K_{c,r} = sum_{w in X} W_{w,c}(eps) b_{w,r}(eps),

with b_{w,r} the exact eps-rational map (sector94_158_map.py) and T1[r] the published
canonical rows transported to the event (weights 0..4, boundaries s4 and s0).
K is formed exactly over Q (sector213_fast.contract_columns) through eps^0.
If K_{c,r} has an eps^-5 (or lower) coefficient, the finite part would need
canonical weight 5: that coefficient is reported exactly for every column and
word set, and the result is only produced where it vanishes.

Word sets per mask (disjoint): new_daughters (open labels of the six-line
chains), direct_only (native words that are not daughters), known_corners (the
two T1 corner words already counted in NONPLANAR_FIVE_LINE_T1.md; reported, not
added).  new = new_daughters + direct_only; new_direct_native_part uses only the
direct native weights of the new words; new_induced_part = new - direct part.

Checks (hard failures): corners reduce to their own literal row and agree with
the published kernels; s4 vs s0 inside the propagated transport bound; explicit
16-helicity sum = Born-first column; D0496 helicity 11 = H11 column; complex
regulator contour of the unexpanded functions vs the exact Laurent route;
principal-sheet roots equal the stored physical-sheet values.

usage: python -B sector94_158_physical.py WEIGHTS MASK:MAP [MASK:MAP ...] OUT.json.gz --timing T.json
"""

import argparse
import gzip
import hashlib
import json
import sys
import time
from fractions import Fraction as Q
from math import gcd
from multiprocessing import get_context
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import sector126_pinned  # noqa: E402
from dotted_null_pair_scalars import weight_parts  # noqa: E402
from project_undotted_daughters import interference  # noqa: E402
from sector94_158_map import CORNER_ROWS, CORNERS, PAPER, ROWS, mask  # noqa: E402
from sector94_158_weights import load as load_weights  # noqa: E402
from sector126_rows import root_radicands  # noqa: E402
from sector213_fast import Prepared, add, contract_columns  # noqa: E402
from sector213_rational import Laurent, rational_laurent  # noqa: E402
from sector213_release_weights import COLUMNS, FLAVOURS  # noqa: E402

ORDERS = tuple(range(-4, 1))
BANK = ROOT / "benchmarks/two-loop-D0937-planar-daughters.json"
STORED_ROOTS = ROOT / "benchmarks/two-loop-D0409-subsector-roots.json"
T1_PHYSICAL = ROOT / "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json"
SLOT_TO_RHO = {0: 1, 1: 4, 2: 7, 3: 6, 4: 5, 6: 2, 7: 3}
EDGES = (7, 8, 9, 10, 12, 11, 5, 6)  # native slot i <-> graph edge
SETS = ("new_daughters", "direct_only", "known_corners")


def text(z):
    return [mp.nstr(z.real, 38), mp.nstr(z.imag, 38)]


def crossed(chart):
    h, s, t13, t14, t23, t24 = chart
    return [s + t13 + t23 - 2 - h, s + t14 + t24 - 2 - h, t13 - 1, s, t24 - 1, Q(1), h]


# ---------------------------------------------------------------- inputs
def read_map(path, m):
    raw = Path(path).read_bytes()
    doc = json.loads(gzip.decompress(raw))
    if doc["schema"] != "ttH-sector94-158-rational-map-v1" or doc["mask"] != m or doc["chart_name"] != "500_GeV":
        raise ValueError(f"{path}: not the 500 GeV map of mask {m}")
    den = [int(c) for c in doc["universal_denominator_ascending"]]
    entries = {}
    for w, r, d, n in doc["entries"]:
        d, n = int(d), [int(c) for c in n]
        if d <= 0 or gcd(d, *n) != 1:
            raise ValueError("map entry not in reduced integer form")
        entries.setdefault(tuple(w), {})[r] = (n, d)
    roots = {int(r): lab for r, lab in doc["rows_and_roots"].items()}
    return doc, den, entries, roots, hashlib.sha256(raw).hexdigest()


def load_bank(chart, rows):
    raw = BANK.read_bytes()
    bank = json.loads(raw)
    w = bank["native_routing_witness"]
    perm = {e["edge"]: e["rho"] for e in w["edges"]}
    if (
        list(map(Q, bank["native_event"]["coordinates"])) != list(chart)
        or list(map(Q, bank["top_crossed_paper_chart"])) != crossed(chart)
        or bank["ordering"] != ["v12", "v23", "v34", "v45", "v15", "mt²", "q²"]
        or (w["parent"], w["beam_exchange"], w["top_exchange"]) != ("T1", False, True)
        or [perm.get(e) for e in EDGES] != [SLOT_TO_RHO.get(i) for i in range(8)]
        or [x["source"] for x in bank["sources"]] != ["s4", "s0"]
        or not all(x["all_physical_destination_sheets_checked"] for x in bank["sources"])
    ):
        raise ValueError("T1 bank has a different event, crossing, routing or sheet")
    canon = {r["published_row"]: r["coefficients"] for r in bank["canonical"]}
    out = {}
    for b, pre, err in (("s4", "", "primary_error"), ("s0", "alternate_", "alternate_error")):
        out[b] = {}
        for r in rows:
            co = canon[r]
            if [x["weight"] for x in co] != list(range(5)):
                raise ValueError(f"T1 row {r} lacks weights 0-4")
            out[b][r] = ([mp.mpc(x[pre + "re"], x[pre + "im"]) for x in co], [mp.mpf(x[err]) for x in co])
    return out, hashlib.sha256(raw).hexdigest()


def physical_roots(chart, labels):
    """Principal-sheet values of the needed published roots; compared with the stored physical sheet."""
    rad = root_radicands(sector126_pinned.load(), chart)
    stored = {r["root"]: r for r in json.loads(STORED_ROOTS.read_bytes())["roots"]}
    values, report = {}, {}
    for lab in sorted({x for x in labels if x}):
        q = rad[lab]
        v = mp.sqrt(mp.mpf(q.numerator) / q.denominator) if q > 0 else mp.mpc(0, mp.sqrt(mp.mpf(-q.numerator) / q.denominator))
        s = stored[lab]
        if Q(s["radicand"]) != q or s["physical_sheet"] != "principal":
            raise ValueError(f"{lab}: radicand or sheet differs from the stored physical value")
        ref = mp.mpc(s["re"], s["im"])
        if abs(mp.mpc(v) - ref) > mp.mpf("1e-80"):
            raise ValueError(f"{lab}: principal value differs from the stored one")
        values[lab] = mp.mpc(v)
        report[lab] = {"radicand": str(q), "value": text(mp.mpc(v)), "stored_physical_sheet": "principal",
                       "agreement": mp.nstr(abs(mp.mpc(v) - ref), 3)}
    return values, report


# ---------------------------------------------------------------- exact kernels
def word_series(entries, den, rows):
    """b_{w,r} as exact Laurent series (prec Laurent.CAP), in ROWS order."""
    out = {}
    for w, e in entries.items():
        out[w] = [rational_laurent(e[r][0], [e[r][1] * c for c in den], Laurent.CAP) if r in e
                  else Laurent(0, [], Laurent.CAP) for r in rows]
    return out


def contract(prep, rows, sel, cols):
    """Exact kernels; also the eps^-5.. coefficients (weight >= 5) for every column."""
    K = contract_columns(prep, rows, cols, sel)
    deep = {}
    for c, (Kr, Ki) in K.items():
        for part, KK in (("re", Kr), ("im", Ki)):
            for ri, s in enumerate(KK):
                if s.c and s.v < -4:
                    deep[(c, part, ri)] = {k: s.coeff(k) for k in range(s.v, -4)}
    return K, deep


def signed(Kr, Ki, bank, rows, rv):
    out = {}
    for b in bank:
        vals, errs = [], []
        for n in ORDERS:
            z, e = mp.mpc(0), mp.mpf(0)
            for sr, si, r in zip(Kr, Ki, rows):
                can, err = bank[b][r]
                for j in range(5):
                    k = n - j
                    a, bb = sr.coeff(k), si.coeff(k)
                    if a or bb:
                        c = mp.mpc(mp.mpf(a.numerator) / a.denominator, mp.mpf(bb.numerator) / bb.denominator)
                        z += c * can[j] / rv[r]
                        e += abs(c) * err[j] / abs(rv[r])
            vals.append(z)
            errs.append(e)
        out[b] = (vals, errs)
    return out


# ---------------------------------------------------------------- contour
_C = {}


def _ev(p, e):
    v = mp.mpc(0)
    for c in reversed(p):
        v = v * e + (c if isinstance(c, int) else mp.mpf(c.numerator) / c.denominator)
    return v


def _node(j):
    c = _C
    mp.mp.dps = c["dps"]
    e = c["radius"] * c["phases"][j]
    Dv = _ev(c["den"], e)
    canon = {b: {r: mp.fsum(cf * e**k for k, cf in enumerate(c["bank"][b][r][0])) / c["rv"][r] for r in c["rows"]}
             for b in c["bank"]}
    acc = {}
    for row in c["wrows"]:
        w = tuple(row[0])
        ent = c["entries"][w]
        bval = {r: _ev(ent[r][0], e) / (ent[r][1] * Dv) for r in ent}
        scal = {b: mp.fsum(bval[r] * canon[b][r] for r in bval) for b in c["bank"]}
        for col in c["columns"]:
            (nr, dr), (ni, di) = weight_parts([w, row[1], row[2 + col]], c["factors"])
            W = _ev(nr, e) / _ev(dr, e) + mp.j * _ev(ni, e) / _ev(di, e)
            for b in c["bank"]:
                acc[col, b] = acc.get((col, b), 0) + W * scal[b]
    return {k: (str(v.real), str(v.imag)) for k, v in acc.items()}


def contour(wrows, entries, den, factors, bank, rv, rows, columns, workers, radius="0.0003", nodes=24):
    phases = [mp.expj(2 * mp.pi * (j + mp.mpf("0.29")) / nodes) for j in range(nodes)]
    _C.update(wrows=wrows, entries=entries, den=den, factors=factors, bank=bank, rv=rv, rows=rows,
              columns=columns, phases=phases, radius=mp.mpf(radius), dps=mp.mp.dps)
    with get_context("fork").Pool(min(workers, nodes)) as pool:
        vals = pool.map(_node, range(nodes))
    rad = mp.mpf(radius)
    out = {}
    for key in vals[0]:
        seq = [mp.mpc(*v[key]) for v in vals]
        out[key] = [mp.fsum(v * ph ** (-n) for v, ph in zip(seq, phases)) / (nodes * rad**n) for n in ORDERS]
    return out


def scaled(a, b):
    return abs(a - b) / max(1, abs(b))


# ---------------------------------------------------------------- per mask
def run_mask(m, W, map_path, workers, clock):
    t = time.perf_counter()
    rows_T1 = ROWS[m]
    chart = [Q(x) for x in W["chart"]]
    doc, den, entries, rootlab, map_sha = read_map(map_path, m)
    if [Q(x) for x in doc["chart_h_s_t13_t14_t23_t24"]] != chart:
        raise ValueError("map chart differs from the weights")
    if sorted(rootlab) != rows_T1:
        raise ValueError("map rows differ")
    bank, bank_sha = load_bank(chart, rows_T1)
    rootvals, root_report = physical_roots(chart, rootlab.values())
    rv = {r: (rootvals[lab] if lab else mp.mpc(1)) for r, lab in rootlab.items()}
    wrows = [r for r in W["rows"] if mask(r[0]) == m]
    words = {tuple(r[0]) for r in wrows}
    if set(entries) != words:
        raise ValueError("map and weights cover different words")
    corners = set(CORNERS[m])
    daughters = {w for w in W["daughters"] if mask(w) == m}
    direct_only = {w for w in W["direct_only"] if mask(w) == m}
    sets = {"new_daughters": daughters - corners, "direct_only": direct_only, "known_corners": corners}
    if not corners <= daughters or set.union(*sets.values()) != words or sum(map(len, sets.values())) != len(words):
        raise ValueError("word sets do not partition the mask")
    new = sets["new_daughters"] | sets["direct_only"]
    direct_rows = [r for r in W["direct_rows"] if tuple(r[0]) in new]
    clock[f"{m}_load_map_bank_roots_seconds"] = time.perf_counter() - t

    t = time.perf_counter()
    S = word_series(entries, den, rows_T1)
    word_val = {w: min((s.v for s in S[w] if s.c), default=None) for w in S}
    prep = Prepared(S, W["factors"], len(rows_T1))
    cols = list(range(len(COLUMNS)))
    K, deep = {}, {}
    for label, sel in sets.items():
        K[label], deep[label] = contract(prep, wrows, sel, cols)
    K["new_direct_native_part"], deep["new_direct_native_part"] = contract(
        prep, direct_rows, {tuple(r[0]) for r in direct_rows}, cols)
    for label in ("new", "all"):
        parts = ("new_daughters", "direct_only") if label == "new" else ("new_daughters", "direct_only", "known_corners")
        acc = K[parts[0]]
        for p in parts[1:]:
            acc = {c: add(acc[c], K[p][c]) for c in cols}
        K[label] = acc
        deep[label] = {}
        for c, (Kr, Ki) in acc.items():
            for part, KK in (("re", Kr), ("im", Ki)):
                for ri, s in enumerate(KK):
                    if s.c and s.v < -4:
                        deep[label][(c, part, ri)] = {k: s.coeff(k) for k in range(s.v, -4)}
    clock[f"{m}_exact_kernels_seconds"] = time.perf_counter() - t

    # Individual-word depth: how many words alone would need canonical weight >= 5.
    t = time.perf_counter()
    per_word_weight5 = 0
    for r in wrows:
        w = tuple(r[0])
        lowW = None
        for c in cols:
            for (num, dd) in weight_parts([w, r[1], r[2 + c]], W["factors"]):
                if any(num):
                    s = rational_laurent(num, dd, 2)
                    lowW = s.v if lowW is None else min(lowW, s.v)
        if lowW is not None and word_val[w] is not None and lowW + word_val[w] < -4:
            per_word_weight5 += 1

    # Explicit canonical-weight-5 terms of single words in the two Born columns: eps^-5 coefficient of
    # W_{w,c} b_{w,r}; their exact sum over each word set is the (vanishing) kernel coefficient above.
    born_cols = {FLAVOURS[f]["Born"]: f for f in FLAVOURS}
    explicit = {}
    for c, fname in born_cols.items():
        tot = {lab: [[Q(0), Q(0)] for _ in rows_T1] for lab in SETS}
        nz, biggest = 0, Q(0)
        for r in wrows:
            w = tuple(r[0])
            lab = next(l for l in SETS if w in sets[l])
            parts = weight_parts([w, r[1], r[2 + c]], W["factors"])
            ser = [rational_laurent(num, dd, 2) for num, dd in parts]
            for ri, b in enumerate(S[w]):
                if not b.c:
                    continue
                for pi, wsr in enumerate(ser):
                    if not wsr.c:
                        continue
                    v = sum((wsr.coeff(i) * b.coeff(-5 - i) for i in range(wsr.v, -5 - b.v + 1)), Q(0))
                    if v:
                        nz += 1
                        biggest = max(biggest, abs(v))
                        tot[lab][ri][pi] += v
        if any(x for lab in tot for row in tot[lab] for x in row):
            raise ValueError("explicit eps^-5 sum does not cancel")
        explicit[fname] = {"nonzero_single_word_row_part_terms": nz, "largest_single_term": float(biggest),
                           "exact_sum_per_word_set_and_row": "0"}

    weight5 = {label: {"nonzero_entries": len(d),
                       "columns": sorted({COLUMNS[c] for c, _, _ in d})} for label, d in deep.items()}
    results, numeric = {}, {}
    for c, name in enumerate(COLUMNS):
        entry = {}
        for label in (*SETS, "new", "all", "new_direct_native_part"):
            if any(k[0] == c for k in deep[label]):
                entry[label] = {"requires_canonical_weight_5": True}
                continue
            Kr, Ki = K[label][c]
            ser = signed(Kr, Ki, bank, rows_T1, rv)
            numeric[c, label] = ser
            entry[label] = {b: ({"laurent": [text(z) for z in v], "L1_transport_error": [mp.nstr(x, 6) for x in e]})
                            for b, (v, e) in ser.items()}
        if (c, "new") in numeric and (c, "new_direct_native_part") in numeric:
            entry["new_induced_part"] = {b: {"laurent": [text(a - d) for a, d in zip(numeric[c, "new"][b][0],
                                                                                    numeric[c, "new_direct_native_part"][b][0])]}
                                         for b in bank}
        results[name] = entry
    clock[f"{m}_signed_series_seconds"] = time.perf_counter() - t

    # ---- checks
    t = time.perf_counter()
    checks = {}
    # corners: own literal row only, and equal to the published kernels
    pub = json.loads(T1_PHYSICAL.read_bytes())["points"]["500_GeV"]
    if [Q(x) for x in pub["native_chart"]] != chart:
        raise ValueError("published T1 kernels use another event")
    kern = {tuple(r["word"]): r for r in pub["two_boundary_scalar_integrals"]}
    kgap = mp.mpf(0)
    for w, row in zip(CORNERS[m], CORNER_ROWS[m]):
        if set(entries[w]) != {row}:
            raise ValueError(f"corner {w} is not a single literal row")
        ref = kern[w]
        for b in bank:
            s = S[w][rows_T1.index(row)]
            for n, zref in zip(range(ref["first_order"], ref["last_order"] + 1), ref[b]):
                z = mp.fsum(mp.mpf(s.coeff(n - j).numerator) / s.coeff(n - j).denominator * bank[b][row][0][j]
                            for j in range(5) if n - j >= s.v) / rv[row]
                if n <= s.v + 4 and n <= 0:
                    kgap = max(kgap, scaled(z, mp.mpc(*zref)))
    if kgap > mp.mpf("1e-30"):
        raise ValueError(f"corners differ from the published kernels: {kgap}")
    checks["corners_vs_published_kernels_max_scaled_difference"] = mp.nstr(kgap, 6)
    checks["new_words_overlapping_archived_T1_words"] = len(new & set(kern))
    if new & set(kern):
        raise ValueError("double counting: a new word is an archived T1 word")
    # boundaries
    worst = mp.mpf(0)
    for (c, label), ser in numeric.items():
        for i in range(len(ORDERS)):
            d = abs(ser["s4"][0][i] - ser["s0"][0][i])
            bound = ser["s4"][1][i] + ser["s0"][1][i]
            if d > bound + mp.mpf("1e-45"):
                raise ValueError(f"s4/s0 differ beyond the bound: {COLUMNS[c]} {label} order {ORDERS[i]}")
            if bound:
                worst = max(worst, d / bound)
    checks["max_s4_s0_difference_over_combined_L1_bound"] = mp.nstr(worst, 6)
    # helicity closure
    closure = {}
    for fname, f in FLAVOURS.items():
        proj = [mp.mpc(mp.mpf(u.numerator) / u.denominator, mp.mpf(v.numerator) / v.denominator) for u, v in W["born"][fname]]
        wst = mp.mpf(0)
        for label in (*SETS, "new", "all", "new_direct_native_part"):
            if (f["Born"], label) not in numeric:
                continue
            for b in bank:
                for i in range(len(ORDERS)):
                    terms = [p * numeric[h, label][b][0][i] for p, h in zip(proj, f["helicities"])]
                    z = numeric[f["Born"], label][b][0][i]
                    wst = max(wst, abs(z - mp.fsum(terms)) / max(1, sum(map(abs, terms))))
        closure[fname] = wst
    if max(closure.values()) > mp.mpf("1e-34"):
        raise ValueError(f"explicit helicity sum disagrees with a Born-first column: {closure}")
    checks["helicity_closure_max_scaled_residual"] = {k: mp.nstr(v, 6) for k, v in closure.items()}
    h11 = all(results["D0496_helicity_11"][lab] == results["n_l^0_D0496_H11"][lab] for lab in results["n_l^0_D0496_H11"])
    if not h11:
        raise ValueError("D0496 helicity 11 differs from the H11 column")
    checks["D0496_helicity11_identical_to_H11_column"] = h11
    clock[f"{m}_corner_boundary_closure_checks_seconds"] = time.perf_counter() - t

    t = time.perf_counter()
    ccols = [16, 33, 34, 35]
    cont = contour(wrows, entries, den, W["factors"], bank, rv, rows_T1, ccols, workers)
    cgap = mp.mpf(0)
    for (c, b), vals in cont.items():
        if (c, "all") not in numeric:
            continue
        for a_, z in zip(vals, numeric[c, "all"][b][0]):
            cgap = max(cgap, scaled(a_, z))
    if cgap > mp.mpf("1e-30"):
        raise ValueError(f"regulator contour disagrees: {cgap}")
    checks["regulator_contour_columns"] = [COLUMNS[c] for c in ccols]
    checks["regulator_contour_max_scaled_difference"] = mp.nstr(cgap, 6)
    clock[f"{m}_regulator_contour_seconds"] = time.perf_counter() - t

    # Sheet controls: the result must depend on the physical sheet (wrong root sign, conjugated masters).
    sheet = {}
    for fname, f in FLAVOURS.items():
        mt = W["mt_GeV"] if fname.startswith("n_l^1") else W["mt_GeV_D0496"]
        Kr, Ki = K["new"][f["Born"]]
        ref = numeric[f["Born"], "new"]["s4"][0][-1]
        ctrl = {}
        flipped = {r: (-v if rootlab[r] else v) for r, v in rv.items()}
        if any(rootlab.values()):
            ctrl["root_sign_flipped"] = signed(Kr, Ki, {"s4": bank["s4"]}, rows_T1, flipped)["s4"][0][-1]
        conj = {"s4": {r: ([z.conjugate() for z in v[0]], v[1]) for r, v in bank["s4"].items()}}
        ctrl["conjugated_masters"] = signed(Kr, Ki, conj, rows_T1, rv)["s4"][0][-1]
        phase = -mp.j / ((16 * mp.pi**2) ** 2 * mt)
        iref = 2 * mp.re(phase * ref)
        sheet[fname] = {k: {"finite_raw_interference_GeV_minus2": mp.nstr(2 * mp.re(phase * z), 20),
                            "complex_projection_relative_change": mp.nstr(abs(z - ref) / abs(ref), 6),
                            "interference_relative_change": mp.nstr(abs(2 * mp.re(phase * z) - iref) / abs(iref), 6)}
                        for k, z in ctrl.items()}
        sheet[fname]["Born_kernel_real_over_imag_L1"] = "%.6g" % float(
            sum((abs(x) for s_ in Kr for x in s_.c), Q(0)) / max(Q(1, 10**80), sum((abs(x) for s_ in Ki for x in s_.c), Q(0))))
        for k, z in ctrl.items():
            if abs(z - ref) < mp.mpf("1e-6") * abs(ref):
                raise ValueError(f"sheet control {k} does not change the result")
    checks["sheet_controls_new_Born_finite_s4"] = sheet
    checks["explicit_weight5_terms_Born"] = explicit

    physical = {}
    for fname, f in FLAVOURS.items():
        mt = W["mt_GeV"] if fname.startswith("n_l^1") else W["mt_GeV_D0496"]
        born = results[COLUMNS[f["Born"]]]
        physical[fname] = {label: {b: interference(v[b]["laurent"], mt) for b in bank}
                           for label, v in born.items() if "s4" in v}
    min_val = min((s.v for lab in ("all",) for c in cols for KK in K[lab][c] for s in KK if s.c), default=0)
    return {
        "mask": m, "paper_sector": PAPER[m], "T1_rows": rows_T1, "corner_rows": list(CORNER_ROWS[m]),
        "root_labels": {str(r): lab for r, lab in rootlab.items()}, "roots": root_report,
        "map_sha256": map_sha, "T1_bank_sha256": bank_sha,
        "partition": {k: len(v) for k, v in sets.items()},
        "new_words": len(new), "new_words_with_direct_native_terms": len(direct_rows),
        "words_needing_weight5_individually": per_word_weight5,
        "word_map_min_valuation": min(v for v in word_val.values() if v is not None),
        "contracted_min_valuation_all_columns": min_val,
        "weight5_coefficients": weight5,
        "results": results, "Born_interference_GeV_minus2": physical, "checks": checks,
    }, deep


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("weights", type=Path)
    ap.add_argument("maps", nargs="+", help="MASK:PATH")
    ap.add_argument("output", type=Path)
    ap.add_argument("--timing", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    mp.mp.dps = 60
    Laurent.CAP = 10
    clock = {}
    t0 = time.perf_counter()
    raw_w = a.weights.read_bytes()
    W = load_weights(a.weights)
    clock["load_weights_seconds"] = time.perf_counter() - t0
    out = {
        "schema": "ttH-sector94-158-physical-v1",
        "scope": ("Native masks 94 (T1 sector 122) and 158 (T1 sector 124) at the archived 500 GeV event: daughters of the "
                  "six-line triangle chains 95/159/221 and direct-only native words. Bare amplitudes, unit couplings, one "
                  "massive top, mt^2=mu^2=1 inside the integrals, d^Dk/(i pi^(D/2)) per loop, D=4-2eps, no exp(gamma_E eps) "
                  "in 'laurent'. Born interference: 2 Re[-i/((16 pi^2)^2 mt) S] in GeV^-2 summed over 16 helicities and all "
                  "colours without averaging. Flavours: n_l^1 = D0937+D0939 per light flavour; n_l^0 = D0496."),
        "chart": W["chart"], "columns": COLUMNS, "flavours": FLAVOURS, "regulator_orders": list(ORDERS),
        "weights_sha256": hashlib.sha256(raw_w).hexdigest(),
        "weights_inputs": {"packets_logical_sha256": W["packet_logical_sha256"], "shared_chain_sha256": W["shared_chain_sha256"]},
        "mt_GeV": {"n_l^1": W["mt_GeV"], "n_l^0": W["mt_GeV_D0496"]},
        "masks": {},
    }
    deeps = {}
    for spec in a.maps:
        m, path = spec.split(":", 1)
        res, deep = run_mask(int(m), W, path, a.workers, clock)
        out["masks"][m] = res
        deeps[m] = {lab: {f"{COLUMNS[c]}|{p}|row{ROWS[int(m)][ri]}": {str(k): str(v) for k, v in d.items()}
                          for (c, p, ri), d in dd.items()} for lab, dd in deep.items()}
    out["weight5_exact_coefficients"] = deeps
    payload = json.dumps(out, indent=1).encode() + b"\n"
    a.output.write_bytes(gzip.compress(payload, mtime=0))
    clock["total_seconds"] = time.perf_counter() - t0
    a.timing.write_text(json.dumps(clock, indent=1) + "\n")
    summary = {}
    for m, res in out["masks"].items():
        summary[m] = {"weight5": res["weight5_coefficients"], "checks": res["checks"],
                      "words_needing_weight5_individually": res["words_needing_weight5_individually"],
                      "contracted_min_valuation": res["contracted_min_valuation_all_columns"]}
        for f, labs in res["Born_interference_GeV_minus2"].items():
            summary[m][f] = {lab: {"raw_finite_s4": v["s4"]["twice_real_raw_measure_GeV_minus2"][-1],
                                   "raw_finite_s0": v["s0"]["twice_real_raw_measure_GeV_minus2"][-1]}
                             for lab, v in labs.items()}
    print(json.dumps({"summary": summary, "timing": clock}, indent=1))


if __name__ == "__main__":
    main()
