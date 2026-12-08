"""Sector-87 release: signed n_l^1 (D0937+D0939) and n_l^0 (D0496) Born and H11.

Inputs: the exact eps-rational reduction tables of the 500 GeV chart and the
per-word scalar series built from them (sector87_tables.py, sector87_scalars.py;
one raw reduction route), the published T1 canonical transports (rows 5, 6, 20,
21, 41, 42), the tracked D0937+D0939 and D0496 packets and the archived shared
chain.

Primary route: exact weights (sector87_weights, 37 columns, Born projected
before the IBP chain) contracted with the exact word series first, with the
generic integer contraction of sector213_fast, on the disjoint word sets new
daughters (551), direct-only words (18) and the two known T1 corners (rows
41/42); "new" and "all" are exact sums.  The contracted series must start at
eps^-4 or later and be tracked through eps^0, so canonical weights 0-4 suffice.

Checks (all hard failures):
  * per-word route: the 571 per-word scalar series (eps^-4..1, both
    boundaries) contracted with weighted_jets, per disjoint subset, all columns;
  * regulator contour with numeric complex eps for both Born and H11 columns;
  * explicit 16-helicity sums against both Born-first columns;
  * D0496 Cartesian-level route C against route A (binary64 level);
  * the two known T1 corner words against the published kernels;
  * no new word is one of the twelve published T1 words;
  * the campaign run (Laurent contraction, pinned in
    two-loop-gg-sector87-first-run.json) equals this run on every Born and
    H11 series of every subset (--first-run).

Outputs are deterministic (gzip mtime 0, no timings); timings go to --timing.
--words writes the raw signed input: the 571 labels, their partition, the
pivot factors and the exact packed eps-rational weights of all 37 columns
(recombined, and direct native terms alone).
"""

import argparse
import gzip
import hashlib
import json
import multiprocessing as mproc
import time
from pathlib import Path

import mpmath as mp

import sector87_family  # noqa: F401  (puts reduction/cluster on sys.path)
from dotted_null_pair_scalars import weight_parts
from project_light_box_pair import weighted_jets
from project_undotted_daughters import interference

from sector213_fast import Prepared, add, contract_columns
from sector213_rational import Laurent
from sector213_release import column_rows, mpc_text, scaled, series_entry
from sector87_evaluate import ORDERS, Reduction, load_bank, row_roots, signed_series
from sector87_family import ROOT, SECTOR, mask
from sector87_masters import KNOWN, ORDER, verify_basis
from sector87_tables import BANKS
from sector87_weights import BORN, COLUMNS, H11, HELICITIES, ROUTE_C, build

T1_PHYSICAL = ROOT / "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json"
DISJOINT = ("new_daughters", "direct_only", "known_two_T1_rows")
FLAVOURS = {
    "n_l^1_D0937+D0939": {"key": "n_l^1", "helicities": list(HELICITIES["n_l^1"]), "Born": BORN["n_l^1"], "H11": H11["n_l^1"]},
    "n_l^0_D0496": {"key": "n_l^0", "helicities": list(HELICITIES["n_l^0"]), "Born": BORN["n_l^0"], "H11": H11["n_l^0"]},
}


def _ev(p, e):
    v = mp.mpc(0)
    for c in reversed(p):
        v = v * e + mp.mpf(c.numerator) / c.denominator
    return v


# Regulator contour (numeric complex eps), parallel over nodes; same scheme as
# sector213_release.contour but over the six sector-87 T1 rows.
_CTX = {}


def _contour_node(j):
    c = _CTX
    mp.mp.dps = c["dps"]
    e = c["radius"] * c["phases"][j]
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


def first_run_gap(results, physical, path):
    """Max scaled difference to the pinned campaign Born/H11 series (all subsets, both boundaries)."""
    pin = json.loads(path.read_bytes())
    gap, n = mp.mpf(0), 0
    for name, labels in pin["results"].items():
        for label, bds in labels.items():
            for b, v in bds.items():
                for x, y in zip(v, results[name][label][b]["laurent"], strict=True):
                    gap = max(gap, scaled(mp.mpc(*x), mp.mpc(*y)))
                    n += 1
    pgap = mp.mpf(0)
    for fl, labels in pin["Born_interference_GeV_minus2"].items():
        for label, bds in labels.items():
            for b, v in bds.items():
                mine = physical[fl][label][b]
                xs = [*v["twice_real_raw_measure_GeV_minus2"], v["finite_with_exp_2gammaE_epsilon_GeV_minus2"]]
                ys = [*mine["twice_real_raw_measure_GeV_minus2"], mine["finite_with_exp_2gammaE_epsilon_GeV_minus2"]]
                pgap = max(pgap, max(abs(mp.mpf(x) - mp.mpf(y)) for x, y in zip(xs, ys, strict=True)))
    return gap, pgap, n, pin["campaign_signed_sha256"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("output", type=Path, help="deterministic .json.gz")
    ap.add_argument("--tables", type=Path, required=True, help="sector87_tables.py output, 500 GeV")
    ap.add_argument("--scalars", type=Path, required=True, help="sector87_scalars.py output, 500 GeV")
    ap.add_argument("--words", type=Path, required=True, help="raw signed input (labels + exact weights), .json.gz")
    ap.add_argument("--first-run", type=Path, default=ROOT / "reduction/fixtures/two-loop-gg-sector87-first-run.json")
    ap.add_argument("--contour-columns", default=",".join(map(str, (BORN["n_l^1"], BORN["n_l^0"], H11["n_l^0"], H11["n_l^1"]))))
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--timing", type=Path, required=True)
    args = ap.parse_args()
    mp.mp.dps = 60
    Laurent.CAP = 10
    clock = {}
    t0 = time.perf_counter()

    basis = verify_basis()  # literal T1 rows 5,6,20,21,41,42, completeness, sqrtG3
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
    if any(mask(w) != SECTOR for w in words):
        raise ValueError("a word outside mask 87")
    new = sets["new_daughters"] | sets["direct_only"]
    direct_words = {tuple(r[0]) for r in W["direct_rows"]} & new

    # ---- primary route: fast exact contraction (sector213_fast) ----------
    t = time.perf_counter()
    prep = Prepared(S, factors, len(ORDER))
    cols = list(range(len(COLUMNS)))
    K = {label: contract_columns(prep, W["rows"], cols, sel) for label, sel in sets.items()}
    K["new"] = {c: add(K["new_daughters"][c], K["direct_only"][c]) for c in cols}
    K["all"] = {c: add(K["new"][c], K["known_two_T1_rows"][c]) for c in cols}
    K["new_direct_native_part"] = contract_columns(prep, W["direct_rows"], cols, direct_words)
    clock["fast_contraction_37_columns_seconds"] = time.perf_counter() - t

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
            b: {"laurent": [mpc_text(a - d) for a, d in zip(numeric[c, "new"][b][0], numeric[c, "new_direct_native_part"][b][0])]}
            for b in bank
        }
        results[name] = entry
    if depth["min_valuation"] < -4:
        raise ValueError("a contracted series starts below eps^-4")
    clock["signed_series_from_contractions_seconds"] = time.perf_counter() - t

    # ---- check: per-word route from the 571 per-word scalar series -------
    t = time.perf_counter()
    scalars_raw = args.scalars.read_bytes()
    sdoc = json.loads(gzip.decompress(scalars_raw))
    if sdoc["reduction_tables_sha256"] != hashlib.sha256(tables_raw).hexdigest():
        raise ValueError("scalar series were built from other reduction tables")
    if sdoc["point"] != "500_GeV" or sdoc["T1_bank_sha256"] != bank_sha or sdoc["scalar_orders"] != list(range(-4, 2)):
        raise ValueError("scalars belong to another event, bank or orders")
    tables = {tuple(x["word"]): {b: (-4, [mp.mpc(*z) for z in x[b]["laurent"]]) for b in bank} for x in sdoc["words"]}
    if set(tables) != set(words):
        raise ValueError("scalars do not cover exactly the 571 words")
    gap = mp.mpf(0)
    for c in cols:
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

    # ---- helicity closure, route C, known rows, overlap, first run -------
    t = time.perf_counter()
    closure = {}
    for fname, f in FLAVOURS.items():
        proj = [mp.mpc(mp.mpf(u.numerator) / u.denominator, mp.mpf(v.numerator) / v.denominator) for u, v in W["born"][f["key"]]]
        worst = mp.mpf(0)
        for label in labels:
            for b in bank:
                for i in range(len(ORDERS)):
                    terms = [p * numeric[h, label][b][0][i] for p, h in zip(proj, f["helicities"], strict=True)]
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
    if len(t1_words) != 12 or not known <= t1_words or t1_words & new:
        raise ValueError("double counting: a new word is one of the twelve archived T1 words")
    kgap = mp.mpf(0)
    known_rows = [r for r in W["rows"] if tuple(r[0]) in known]
    for c in cols:
        for b in bank:
            jets = weighted_jets(column_rows(known_rows, c), factors, kern[b])
            for a, z in zip(jets, numeric[c, "known_two_T1_rows"][b][0]):
                kgap = max(kgap, scaled(mp.mpc(*a), z))
    if kgap > mp.mpf("1e-30"):
        raise ValueError(f"known T1 rows differ from the published kernels: {kgap}")

    mt = W["mt_GeV"]
    physical = {}
    for fname, f in FLAVOURS.items():
        born = results[COLUMNS[f["Born"]]]
        physical[fname] = {label: {b: interference(born[label][b]["laurent"], mt) for b in bank} for label in born}
    route_c = {label: {b: interference(results[COLUMNS[ROUTE_C]][label][b]["laurent"], mt) for b in bank} for label in results[COLUMNS[ROUTE_C]]}
    cdiff = mp.mpf(0)
    for label in route_c:
        for b in bank:
            xa = physical["n_l^0_D0496"][label][b]["twice_real_raw_measure_GeV_minus2"]
            xc = route_c[label][b]["twice_real_raw_measure_GeV_minus2"]
            sc = max(mp.mpf("1e-12"), max(abs(mp.mpf(v)) for v in xa))
            cdiff = max(cdiff, max(abs(mp.mpf(u) - mp.mpf(v)) for u, v in zip(xa, xc)) / sc)
    if cdiff > mp.mpf("1e-12"):
        raise ValueError(f"D0496 route C differs from route A: {cdiff}")
    fgap, fpgap, fn, fsha = first_run_gap(results, physical, args.first_run)
    if fgap > mp.mpf("1e-36") or fpgap > mp.mpf("1e-36"):
        raise ValueError(f"this run differs from the pinned campaign run: {fgap} {fpgap}")
    clock["closure_controls_physical_seconds"] = time.perf_counter() - t

    out = {
        "schema": "ttH-sector87-release-v1",
        "scope": (
            "Native sector 87 (paper T1 sector 91) at the archived 500 GeV event: 553 daughters of the six-line "
            "triangle chains (551 new + 2 archived T1 corner words of rows 41/42) and 18 direct-only native words. "
            "Bare amplitudes, unit couplings, ONE massive top, mt^2=mu^2=1, d^Dk/(i pi^(D/2)) per loop, D=4-2eps, no "
            "exp(gamma_E eps) in 'laurent'. Born columns are projected (complex conj(B) G m) before the IBP chain. "
            "Recombined weights include direct native terms of the same word. Flavours: n_l^1 = D0937+D0939 per light "
            "flavour; n_l^0 = D0496 (colour-projected packet, graph colour (0,0,1)). Standalone sector-87 values: no "
            "other sector is added here."
        ),
        "chart": chart,
        "columns": list(COLUMNS),
        "flavours": {k: {kk: vv for kk, vv in f.items() if kk != "key"} for k, f in FLAVOURS.items()},
        "route_C_column": ROUTE_C,
        "helicity_labels": W["helicity_labels"],
        "Born_projectors_conj_B_G_m": {n: [[str(u), str(v)] for u, v in W["born"][f["key"]]] for n, f in FLAVOURS.items()},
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
            "packets_logical": {
                "n_l^1_D0937+D0939": W["D0937_D0939_packet_logical_sha256"],
                "n_l^0_D0496": W["D0496_packet_logical_sha256"],
            },
        },
        "counts": W["counts"] | {
            "new_words": len(new),
            "new_words_with_direct_native_terms": len(direct_words),
            "partition": {k: len(v) for k, v in sets.items()},
        },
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
        "D0496_route_C_Born_interference_GeV_minus2": route_c,
        "checks": {
            "per_word_route_scalars_max_scaled_difference": mp.nstr(gap, 6),
            "regulator_contour_columns": [COLUMNS[c] for c in ccols],
            "regulator_contour_max_scaled_difference": mp.nstr(cgap, 6),
            "helicity_closure_max_scaled_residual": {k: mp.nstr(v, 6) for k, v in closure.items()},
            "D0496_helicity11_results_identical_to_H11_column": h11_identical,
            "D0496_route_C_minus_route_A_max_relative": mp.nstr(cdiff, 6),
            "known_rows_vs_published_kernels_max_scaled_difference": mp.nstr(kgap, 6),
            "new_words_among_twelve_T1_words": 0,
            "verify_basis": basis,
            "first_run": {
                "campaign_signed_sha256": fsha,
                "compared_complex_entries": fn,
                "max_scaled_difference_series": mp.nstr(fgap, 6),
                "max_abs_difference_Born_GeV_minus2": mp.nstr(fpgap, 6),
            },
        },
    }
    payload = json.dumps(out, indent=1).encode() + b"\n"
    args.output.write_bytes(gzip.compress(payload, mtime=0))

    raw_in = {
        "schema": "ttH-sector87-signed-input-v1",
        "scope": (
            "Raw signed input of the sector-87 release: the 571 word labels (11-slot native exponents), their "
            "partition, and the exact packed eps-rational weights of all 37 columns. A row is [word, powers, "
            "*columns]; each column is [[scale, re_poly], [scale, im_poly]] with integer polynomial coefficients in "
            "eps (ascending), divided by scale and by prod_i factor_i^powers_i, factor_i = factors[i] as an "
            "ascending linear polynomial in eps (dotted_null_pair_scalars.weight_parts). 'rows' are the recombined "
            "weights (direct native + induced); 'direct_rows' hold the direct native terms alone."
        ),
        "chart": chart,
        "columns": list(COLUMNS),
        "partition": {k: [list(w) for w in sorted(v)] for k, v in sets.items()},
        "labels_571": [list(w) for w in words],
        "labels_sha256": hashlib.sha256(json.dumps([list(w) for w in words]).encode()).hexdigest(),
        "factors": factors,
        "rows": [[list(r[0]), *r[1:]] for r in W["rows"]],
        "direct_rows": [[list(r[0]), *r[1:]] for r in W["direct_rows"]],
    }
    args.words.write_bytes(gzip.compress(json.dumps(raw_in, separators=(",", ":")).encode(), mtime=0))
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
