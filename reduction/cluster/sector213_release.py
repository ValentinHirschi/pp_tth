"""Sector-213 release: signed n_l^1 (D0937+D0939) and n_l^0 (D0496) Born and H11.

Inputs: the exact eps-rational reduction tables of the 500 GeV chart and the
per-word scalar series built from them (sector213_tables.py,
sector213_scalars.py; one raw reduction route), the published T1 canonical
transports, the tracked D0937+D0939 and D0496 packets and the archived shared
chain.

Primary route: exact weights (sector213_release_weights, 36 columns, Born
projected before the IBP chain) contracted with the exact word series first
(sector213_fast), on the disjoint word sets new daughters (551), direct-only
words (18) and the two known T1 corners; "new" and "all" are exact sums.
The contracted series must start at eps^-4 or later and be tracked through
eps^0, so canonical weights 0-4 suffice.

Checks (all hard failures):
  * per-word route: the 571 per-word scalar series (eps^-4..1, both
    boundaries) contracted with weighted_jets, per disjoint subset, all columns;
  * regulator contour with numeric complex eps for the Born and H11 columns;
  * explicit 16-helicity sums against both Born-first columns;
  * the D0496 helicity-11 column equals the H11 D0496 column;
  * the two known T1 corner words against the published kernels.

Output is deterministic (gzip mtime 0, no timings); timings go to --timing.
"""

import argparse
import gzip
import hashlib
import json
import multiprocessing as mproc
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

import sector213_family  # noqa: F401  (puts reduction/cluster on sys.path)
from dotted_null_pair_scalars import weight_parts
from project_light_box_pair import weighted_jets
from project_undotted_daughters import interference

from sector213_evaluate import ORDERS, Reduction, load_bank, row_roots, signed_series
from sector213_family import ROOT
from sector213_fast import Prepared, add, contract_columns
from sector213_masters import ORDER
from sector213_rational import Laurent
from sector213_scalars import BANKS
from sector213_release_weights import COLUMNS, FLAVOURS, build

KNOWN = ((1, 0, 1, 0, 1, 0, 1, 1, 0, 0, 0), (1, 0, 1, 0, 2, 0, 1, 1, 0, 0, 0))
T1_PHYSICAL = ROOT / "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json"
DISJOINT = ("new_daughters", "direct_only", "known_two_T1_rows")


def mpc_text(z):
    return [mp.nstr(z.real, 38), mp.nstr(z.imag, 38)]


def text(z):
    return mpc_text(z)


def column_rows(rows, c):
    return [[r[0], r[1], r[2 + c]] for r in rows]


def _ev(p, e):
    v = mp.mpc(0)
    for c in reversed(p):
        v = v * e + mp.mpf(c.numerator) / c.denominator
    return v


def scaled(a, b):
    return abs(a - b) / max(1, abs(b))


# --------------------------------------------------------------------------
# Regulator contour (numeric complex eps), parallel over nodes
# --------------------------------------------------------------------------
_CTX = {}


def _contour_node(j):
    c = _CTX
    mp.mp.dps = c["dps"]
    ph = c["phases"][j]
    e = c["radius"] * ph
    red, bank, rv = c["red"], c["bank"], c["rv"]
    Rinv = red.numeric_inverse(e)
    canon = {
        b: [mp.fsum(cf * e**k for k, cf in enumerate(rows_b[ri][0])) / rv[r] for ri, r in enumerate(ORDER)]
        for b, rows_b in bank.items()
    }
    acc = {(col, b): mp.mpc(0) for col in c["columns"] for b in bank}
    for row in c["rows"]:
        w = tuple(row[0])
        vec = red.numeric_word_vector(w, e, Rinv)
        scal = {b: mp.fsum(v * cv for v, cv in zip(vec, canon[b])) for b in bank}
        for col in c["columns"]:
            (nr, dr), (ni, di) = weight_parts([w, row[1], row[2 + col]], c["factors"])
            W = _ev(nr, e) / _ev(dr, e) + mp.j * _ev(ni, e) / _ev(di, e)
            for b in bank:
                acc[col, b] += W * scal[b]
    return {k: (str(v.real), str(v.imag)) for k, v in acc.items()}


def contour(red, rows, factors, bank, rv, columns, workers, radius="0.0003", nodes=24):
    phases = [mp.expj(2 * mp.pi * (j + mp.mpf("0.29")) / nodes) for j in range(nodes)]
    _CTX.update(dict(red=red, rows=rows, factors=factors, bank=bank, rv=rv, columns=columns,
                     phases=phases, radius=mp.mpf(radius), dps=mp.mp.dps))
    if workers > 1:
        with mproc.get_context("fork").Pool(min(workers, nodes)) as pool:
            vals = pool.map(_contour_node, range(nodes))
    else:
        vals = [_contour_node(j) for j in range(nodes)]
    rad = mp.mpf(radius)
    out = {}
    for key in vals[0]:
        seq = [mp.mpc(*v[key]) for v in vals]
        out[key] = [mp.fsum(v * ph ** (-n) for v, ph in zip(seq, phases)) / (nodes * rad**n) for n in ORDERS]
    return out


# --------------------------------------------------------------------------


def series_entry(ser, with_errors=True):
    return {
        b: ({"laurent": [text(z) for z in v], "L1_transport_error": [mp.nstr(x, 6) for x in e]} if with_errors else {"laurent": [text(z) for z in v]})
        for b, (v, e) in ser.items()
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", type=Path, required=True, help="sector213_tables.py output, 500 GeV")
    ap.add_argument("--scalars", type=Path, required=True, help="sector213_scalars.py output, 500 GeV")
    ap.add_argument("--contour-columns", default="16,33,34,35")
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("output", type=Path, help="deterministic .json.gz")
    ap.add_argument("--timing", type=Path, required=True)
    args = ap.parse_args()
    mp.mp.dps = 60
    Laurent.CAP = 10
    clock = {}
    t0 = time.perf_counter()

    W = build()
    clock.update({"weights_" + k: v for k, v in W["timing"].items()})
    t = time.perf_counter()
    tables_raw = args.tables.read_bytes()
    chart = W["chart"]
    tables_doc = json.loads(gzip.decompress(tables_raw))
    if tables_doc.get("point") != "500_GeV":
        raise ValueError("reduction tables are not those of the 500 GeV chart")
    red = Reduction(chart, tables_doc)
    bank, bank_sha = load_bank(BANKS["500_GeV"], chart)
    rv, radicands = row_roots(chart)
    words = sorted(tuple(r[0]) for r in W["rows"])
    clock["load_tables_and_master_matrix_seconds"] = time.perf_counter() - t
    t = time.perf_counter()
    S = {w: red.word_series(w) for w in words}
    clock["word_series_571_seconds"] = time.perf_counter() - t

    factors = W["factors"]
    known = set(KNOWN)
    sets = {
        "new_daughters": set(W["daughters"]) - known,
        "direct_only": set(W["direct_only"]),
        "known_two_T1_rows": known,
    }
    if (len(sets["new_daughters"]), len(sets["direct_only"]), len(known & set(W["daughters"]))) != (551, 18, 2):
        raise ValueError("unexpected 551/18/2 partition")
    if set.union(*sets.values()) != set(words) or sum(map(len, sets.values())) != len(words):
        raise ValueError("subsets do not partition the 571 words")
    new = sets["new_daughters"] | sets["direct_only"]
    direct_words = {tuple(r[0]) for r in W["direct_rows"]} & new

    # ---- primary route: fast exact contraction --------------------------
    t = time.perf_counter()
    prep = Prepared(S, factors, len(ORDER))
    cols = list(range(len(COLUMNS)))
    K = {label: contract_columns(prep, W["rows"], cols, sel) for label, sel in sets.items()}
    K["new"] = {c: add(K["new_daughters"][c], K["direct_only"][c]) for c in cols}
    K["all"] = {c: add(K["new"][c], K["known_two_T1_rows"][c]) for c in cols}
    K["new_direct_native_part"] = contract_columns(prep, W["direct_rows"], cols, direct_words)
    clock["fast_contraction_36_columns_seconds"] = time.perf_counter() - t

    t = time.perf_counter()
    results, depth = {}, {"min_valuation": 0}
    labels = [*DISJOINT, "new", "all", "new_direct_native_part"]
    numeric = {}
    for c, name in enumerate(COLUMNS):
        entry = {}
        for label in labels:
            Kr, Ki = K[label][c]
            for s in Kr + Ki:
                if s.c:
                    depth["min_valuation"] = min(depth["min_valuation"], s.v)
            ser = signed_series(Kr, Ki, bank, rv)
            numeric[c, label] = ser
            entry[label] = series_entry(ser, label != "new_direct_native_part")
        entry["new_induced_part"] = {
            b: {"laurent": [text(a - d) for a, d in zip(numeric[c, "new"][b][0], numeric[c, "new_direct_native_part"][b][0])]}
            for b in bank
        }
        results[name] = entry
    clock["signed_series_from_contractions_seconds"] = time.perf_counter() - t

    # ---- check: per-word route from the 571 per-word scalar series -------
    t = time.perf_counter()
    scalars_raw = args.scalars.read_bytes()
    sdoc = json.loads(gzip.decompress(scalars_raw))
    if sdoc["reduction_tables_sha256"] != hashlib.sha256(tables_raw).hexdigest():
        raise ValueError("scalar series were built from other reduction tables")
    if sdoc["chart"] != [str(Q(x)) for x in chart] or sdoc["point"] != "500_GeV":
        raise ValueError("scalars belong to another event")
    if sdoc["T1_bank_sha256"] != bank_sha or sdoc["scalar_orders"] != list(range(-4, 2)):
        raise ValueError("scalars use another T1 bank or orders")
    tables = {tuple(x["word"]): {b: (-4, [mp.mpc(*z) for z in x[b]["laurent"]]) for b in bank} for x in sdoc["words"]}
    if set(tables) != set(words):
        raise ValueError("scalars do not cover exactly the 571 words")
    gap = mp.mpf(0)
    for c, name in enumerate(COLUMNS):
        for label, sel in sets.items():
            rows = [r for r in column_rows(W["rows"], c) if tuple(r[0]) in sel]
            for b in bank:
                jets = weighted_jets(rows, factors, {w: tables[w][b] for w in sel})
                for a, z in zip(jets, numeric[c, label][b][0]):
                    gap = max(gap, scaled(mp.mpc(*a), z))
    if gap > mp.mpf("1e-34"):
        raise ValueError(f"per-word route (scalars) differs: {gap}")
    clock["per_word_route_scalars_seconds"] = time.perf_counter() - t

    # ---- check: regulator contour ----------------------------------------
    t = time.perf_counter()
    ccols = [int(x) for x in args.contour_columns.split(",") if x]
    cont = contour(red, W["rows"], factors, bank, rv, ccols, args.workers)
    cgap = mp.mpf(0)
    for (c, b), vals in cont.items():
        for a, z in zip(vals, numeric[c, "all"][b][0]):
            cgap = max(cgap, scaled(a, z))
    if cgap > mp.mpf("1e-30"):
        raise ValueError(f"regulator contour disagrees: {cgap}")
    clock["regulator_contour_seconds"] = time.perf_counter() - t

    # ---- helicity closure, H11 controls, previous driver, known rows -----
    t = time.perf_counter()
    closure = {}
    for fname, f in FLAVOURS.items():
        proj = [mp.mpc(mp.mpf(u.numerator) / u.denominator, mp.mpf(v.numerator) / v.denominator) for u, v in W["born"][fname]]
        worst = mp.mpf(0)
        for label in labels:
            for b in bank:
                for i in range(len(ORDERS)):
                    terms = [p * numeric[h, label][b][0][i] for p, h in zip(proj, f["helicities"])]
                    z = numeric[f["Born"], label][b][0][i]
                    worst = max(worst, abs(z - mp.fsum(terms)) / max(1, sum(map(abs, terms))))
        closure[fname] = worst
    if max(closure.values()) > mp.mpf("1e-34"):
        raise ValueError(f"explicit helicity sum disagrees with a Born-first column: {closure}")
    h11_identical = all(results["D0496_helicity_11"][label] == results["n_l^0_D0496_H11"][label] for label in results["n_l^0_D0496_H11"])
    if not h11_identical:
        raise ValueError("D0496 helicity-11 results differ from the H11 D0496 column")
    pub = json.loads(T1_PHYSICAL.read_bytes())["points"]["500_GeV"]
    if pub["native_chart"] != chart:
        raise ValueError("published T1 kernels use another event")
    kern = {b: {tuple(r["word"]): (r["first_order"], [mp.mpc(*z) for z in r[b]]) for r in pub["two_boundary_scalar_integrals"] if tuple(r["word"]) in known} for b in bank}
    t1_words = {tuple(r["word"]) for r in pub["two_boundary_scalar_integrals"]}
    if not known <= t1_words or t1_words & new:
        raise ValueError("double counting: a new word is one of the archived T1 words")
    kgap = mp.mpf(0)
    known_rows = [r for r in W["rows"] if tuple(r[0]) in known]
    for c in cols:
        for b in bank:
            jets = weighted_jets(column_rows(known_rows, c), factors, kern[b])
            for a, z in zip(jets, numeric[c, "known_two_T1_rows"][b][0]):
                kgap = max(kgap, scaled(mp.mpc(*a), z))
    if kgap > mp.mpf("1e-30"):
        raise ValueError(f"known T1 rows differ from the published kernels: {kgap}")

    physical = {}
    for fname, f in FLAVOURS.items():
        mt = W["mt_GeV"] if fname.startswith("n_l^1") else W["mt_GeV_D0496"]
        born = results[COLUMNS[f["Born"]]]
        physical[fname] = {label: {b: interference(born[label][b]["laurent"], mt) for b in bank} for label in born}
    clock["closure_controls_physical_seconds"] = time.perf_counter() - t

    out = {
        "schema": "ttH-sector213-release-v2",
        "scope": (
            "Native sector 213 (paper T1 sector 87) at the archived 500 GeV event: 553 daughters of the six-line "
            "triangle chains (551 new + 2 archived T1 corner words) and 18 direct-only native words. Bare amplitudes, "
            "unit couplings, ONE massive top (no closed top loops beyond the graphs' own), mt^2=mu^2=1, "
            "d^Dk/(i pi^(D/2)) per loop, D=4-2eps, no exp(gamma_E eps) in 'laurent'. Columns: see 'columns'; "
            "Born columns are projected (complex conj(B) G m) before the IBP chain. Recombined weights include direct "
            "native terms of the same word. Flavours: n_l^1 = D0937+D0939 per light flavour; n_l^0 = D0496."
        ),
        "chart": chart,
        "columns": COLUMNS,
        "flavours": FLAVOURS,
        "helicity_labels": W["helicity_labels"],
        "Born_projectors_conj_B_G_m": {k: [[str(u), str(v)] for u, v in p] for k, p in W["born"].items()},
        "colour_multipliers": W["colour_multipliers"],
        "regulator_orders": list(ORDERS),
        "T1_rows": list(ORDER),
        "T1_bank_sha256": bank_sha,
        "root_radicands": radicands,
        "inputs_sha256": {
            "reduction_tables_500": hashlib.sha256(tables_raw).hexdigest(),
            "scalars_500": hashlib.sha256(scalars_raw).hexdigest(),
            "T1_bank_500": bank_sha,
            "shared_chain": W["shared_chain_sha256"],
            "packets_logical": W["packet_logical_sha256"],
        },
        "counts": W["counts"] | {
            "new_words": len(new),
            "new_words_with_direct_native_terms": len(direct_words),
            "partition": {k: len(v) for k, v in sets.items()},
        },
        "flavour_support": W["support"],
        "direct_only_words": [list(w) for w in W["direct_only"]],
        "known_T1_corner_words": [list(w) for w in KNOWN],
        "regulator_depth": {
            "word_series_min_valuation": min(min(s.v for s in v if s.c) for v in S.values()),
            "contracted_min_valuation": depth["min_valuation"],
            "contracted_tracked_through_order": 0,
            "canonical_weights_used": [0, 1, 2, 3, 4],
            "per_word_scalar_orders_available": [-4, 1],
        },
        "results": results,
        "Born_interference_GeV_minus2": physical,
        "checks": {
            "per_word_route_scalars_max_scaled_difference": mp.nstr(gap, 6),
            "regulator_contour_columns": [COLUMNS[c] for c in ccols],
            "regulator_contour_max_scaled_difference": mp.nstr(cgap, 6),
            "helicity_closure_max_scaled_residual": {k: mp.nstr(v, 6) for k, v in closure.items()},
            "D0496_helicity11_results_identical_to_H11_column": h11_identical,
            "known_rows_vs_published_kernels_max_scaled_difference": mp.nstr(kgap, 6),
        },
    }
    payload = json.dumps(out, indent=1).encode() + b"\n"
    args.output.write_bytes(gzip.compress(payload, mtime=0))
    clock["total_seconds"] = time.perf_counter() - t0
    args.timing.write_text(json.dumps(clock, indent=1) + "\n")
    summary = {
        f: {
            label: {
                "raw_finite": physical[f][label]["s4"]["twice_real_raw_measure_GeV_minus2"][-1],
                "exp_finite": physical[f][label]["s4"]["finite_with_exp_2gammaE_epsilon_GeV_minus2"],
            }
            for label in ("new_daughters", "direct_only", "new", "known_two_T1_rows")
        }
        for f in FLAVOURS
    }
    print(json.dumps({"summary_s4": summary, "checks": out["checks"], "depth": out["regulator_depth"], "timing": clock}, indent=1))


if __name__ == "__main__":
    main()
