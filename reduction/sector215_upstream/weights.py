"""Exact all-helicity mask-215 (T1 sector 95) weights for the sector-215 upstream release.

The tracked all-helicity numerator packets are reduced through the exact ordinary chain of the
archived H11 ledgers (the 81 eight-line rows, then the mask-223 triangle IBP).  Mask-215 labels
(direct native words and mask-223 daughters) are kept; every other open sector is dropped exactly as
in the earlier releases. This stage also records the following quantities:

* n_l^0 column 20 is c', exactly half of the eps^0 part of packet column 18, so that the full
  downstream fold can form the transported D0496 shift as col19 + eps^2 col20 and compute both
  alternative affine fits from the same coefficients used by the sector-126/151 releases.
* The other seven-line parent of 215 (mask 247) and the eight-line masters left open (mask 255) are
  recounted: structural candidates from all 81 rows, active inputs from the rows that fire on the
  physical support, and words that carry a nonzero exact weight in at least one column.
* The rational-function export for the outer stage (formerly export215.py) is written here.

Columns
  n_l^1 (D0937+D0939, colour (-6,-6,1)): 0..15 helicity singlets, 16 Born route A, 17 D0937 H11,
         18 D0939 H11, 19 Born route A of D0939-D0937
  n_l^0 (D0496, colour (0,0,1)): 0..15 helicities, 16 route A, 17 route C, 18 vanishing colour
         components, 19 packed affine-spin shift (intercept 2c' and separately converted slope), 20 c'
Each column exists in the 'total' class and in the 'induced' (from-223) class, where the native
mask-215 entries are removed before the chain.

Usage: python -B weights.py OUTDIR
Writes OUTDIR/weights.pkl (checks only), weights-n_l1.json, weights-n_l0.json, weights-receipt.json.
"""

import gzip
import hashlib
import json
import pickle
import sys
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "reduction/cluster"))

from light_box_born import born_projectors  # noqa: E402
from light_box_direct import fixture  # noqa: E402
from project_light_box_helicities import decode as decode_pair  # noqa: E402
from project_light_box_helicities import project_native, project_reduced  # noqa: E402
from reduce_shared_triangle_chain import ZERO, eliminate, start_weights  # noqa: E402
from sector126_allspin import combine, decode_d0496, envelope_series, laurent_poly, quadratic_column  # noqa: E402
from shared_nonplanar_requests import mask  # noqa: E402
from shared_triangle_chain import chain, load_sources, native_weights, path_denominator  # noqa: E402

H = 16
PAIR = ROOT / "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz"
DIFF = ROOT / "benchmarks/two-loop-D0939-minus-D0937-all-helicity-numerator.json.gz"
D0496 = ROOT / "benchmarks/two-loop-D0496-all-helicity-numerator.json.gz"
HIGH = 6  # Laurent coefficients of every weight are kept through eps^HIGH (checks only)
SPIN_PACKET_COLUMN = 18  # D0496 Cartesian shift after native conversion


def read(path):
    raw = gzip.decompress(path.read_bytes())
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def fired_upper_rows(columns, upper):
    """Replay the eight-line stage of shared_triangle_chain.chain and record which rows fire."""
    labels = set().union(*(set(c) for c in columns))
    fired = []
    for seed, row in upper:
        if seed in labels:
            fired.append(seed)
            labels.remove(seed)
            labels.update(w for w in row if w != seed)
    return fired, labels


def reduce_flavour(columns, upper, chart):
    equations, daughters, counts = chain(columns, chart, upper, (223,))
    roots = path_denominator(equations)
    seeds = {w for w, _ in equations}
    native = set().union(*columns)
    direct215 = {w for w in native if mask(w) == 215}
    labels = direct215 | {w for w in daughters[223] if mask(w) == 215}
    if labels & seeds:
        raise ValueError("a mask-215 label is an IBP pivot")
    weights = start_weights(columns, seeds | labels, roots)
    divisions = eliminate(weights, equations, seeds | labels)
    stripped = [{w: v for w, v in c.items() if mask(w) != 215} for c in columns]
    induced = start_weights(stripped, seeds | labels, roots)
    eliminate(induced, equations, seeds | labels)
    # Open parents of 215: mask 247 (other seven-line parent) and unreduced mask-255 masters.
    fired, after_upper = fired_upper_rows(columns, upper)
    upper_seeds = [s for s, _ in upper]
    structural247 = {w for w in native if mask(w) == 247} | {
        k for _, row in upper for k in row if mask(k) == 247}
    active247 = {w for w in native if mask(w) == 247} | {
        k for s, row in upper if s in set(fired) for k in row if mask(k) == 247}
    open255 = {w for w in after_upper if mask(w) == 255}
    if active247 != {w for w in after_upper if mask(w) == 247}:
        raise ValueError("active mask-247 set differs from the chain's label set after the eight-line rows")
    if any(mask(w) in (247, 255) for w in seeds - set(upper_seeds)):
        raise ValueError("a mask-247/255 word is a triangle pivot")
    keep = seeds | labels | active247 | open255
    exact_open = start_weights(columns, keep, roots)
    eliminate(exact_open, equations, keep)
    nz = lambda w: any(v != ZERO for v in exact_open.get(w, ()))  # noqa: E731
    open_accounting = {
        "upper_rows": len(upper),
        "upper_rows_fired_on_physical_support": len(fired),
        "upper_rows_never_fired": len(upper) - len(fired),
        "mask247_structural_candidates_native_plus_all_81_row_tails": len(structural247),
        "mask247_native_words": len({w for w in native if mask(w) == 247}),
        "mask247_tails_of_all_rows": len({k for _, row in upper for k in row if mask(k) == 247}),
        "mask247_tails_of_fired_rows": len({k for s, row in upper if s in set(fired) for k in row if mask(k) == 247}),
        "mask247_active_inputs": len(active247),
        "mask247_active_inputs_with_nonzero_exact_weight_in_some_column": sum(map(nz, active247)),
        "mask247_structural_only_from_unfired_rows": len(structural247 - active247),
        "mask255_masters_open_after_eight_line_rows": sorted(list(w) for w in open255),
        "mask255_masters_with_nonzero_exact_weight_in_some_column": sum(map(nz, open255)),
        "mask247_and_mask255_are_supersectors_of_215": (247 & 215) == 215 and (255 & 215) == 215,
        "active_mask247_sha256": hashlib.sha256(json.dumps(sorted(map(list, active247))).encode()).hexdigest(),
    }
    return dict(equations=equations, daughters=daughters, counts=counts, roots=roots, seeds=seeds,
                direct=direct215, labels=labels, weights=weights, induced=induced,
                divisions=divisions, native=native, open=open_accounting)


def expand(red, ncols):
    m, inv = envelope_series(red["roots"], HIGH + 40)
    out, ind = {}, {}
    for target, src in ((out, red["weights"]), (ind, red["induced"])):
        for w in red["labels"]:
            vals = src.get(w, (ZERO,) * (2 * ncols))
            target[w] = [(laurent_poly(vals[2 * i], m, inv, HIGH), laurent_poly(vals[2 * i + 1], m, inv, HIGH))
                         for i in range(ncols)]
    return out, ind, m


def exact_commutation(red, projectors, route=16):
    w = red["weights"]
    present = {k for k in red["labels"] if k in w}
    late = project_reduced({k: w[k][: 2 * H] for k in present}, projectors, present)
    checked = 0
    for k in present:
        for (da, a), (db, b) in zip(w[k][2 * route: 2 * route + 2], late[k], strict=True):
            if len(a) != len(b) or any(x * db != y * da for x, y in zip(a, b, strict=True)):
                raise ValueError(f"projection and IBP do not commute at {k}")
            checked += len(a)
    return checked


def convolve(left, right):
    out = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i + j] += x * y
    return out


def export(fl, chart, flav, path):
    envelope = [1]
    for r, count in fl["roots"]:
        r = Q(r)
        for _ in range(count):
            envelope = convolve(envelope, [-r.numerator, r.denominator])
    words = sorted(fl["labels"])
    cols = []
    for cls, table in (("total", fl["exact"]), ("induced", fl["exact_induced"])):
        for i, name in enumerate(fl["columns"]):
            terms = []
            for k, w in enumerate(words):
                vals = table.get(w)
                if vals is None:
                    continue
                pair = vals[2 * i: 2 * i + 2]
                if all(not coeffs for _, coeffs in pair):
                    continue
                enc = []
                for den, coeffs in pair:
                    enc.append([[], ["1"]] if not coeffs else
                               [[str(c) for c in coeffs], [str(den * e) for e in envelope]])
                terms.append([k, enc])
            cols.append({"class": cls, "index": i, "name": name, "terms": terms})
    doc = {"schema": "ttH-S95-mask215-exact-weights-v1", "flavour": flav, "event": chart,
           "words": [list(w) for w in words], "envelope_roots": [[str(r), c] for r, c in fl["roots"]],
           "ncolumns_per_class": len(fl["columns"]), "columns": cols}
    raw = (json.dumps(doc, separators=(",", ":")) + "\n").encode()
    path.write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    t0 = perf_counter()
    pair, pair_sha = read(PAIR)
    diff, diff_sha = read(DIFF)
    d496, d496_sha = read(D0496)
    S = decode_pair(pair)
    Dif = decode_pair(diff, orientation_difference=True)
    N0 = decode_d0496(d496)
    (a937,), chart1, upper1, meta1 = load_sources((("d0937", "n_l^1"),))
    (a496,), chart0, upper0, meta0 = load_sources((("d0496", "n_l^0"),))
    if not (chart1 == chart0 == pair["chart"] == d496["chart"] == diff["chart"]):
        raise ValueError("different events")
    h11_939, _ = read(ROOT / "benchmarks/two-loop-D0939-uncut-scalar-numerator.json.gz")
    a939 = native_weights(h11_939)
    if (h11_939["exact_kinematic_chart"] != chart1 or h11_939["native_id"] != pair["native_graphs"][1]
            or (h11_939["helicity_index"], h11_939["ordered_colour_index"]) != (11, 2)):
        raise ValueError("D0939 H11 anchor has a different event, graph, helicity or colour")
    if upper1 != upper0:
        raise ValueError("flavours use different eight-line rows")
    spins, born1, born_checks = born_projectors(pair["point"], fixture("light-box-born.json"))
    comps = [[(Q(u), Q(v)) for u, v in p] for p in d496["component_projectors_conj_B_G"]]
    gp = lambda m: [(sum(p[c][0] * x for c, x in enumerate(m)), sum(p[c][1] * x for c, x in enumerate(m)))  # noqa: E731
                    for p in comps]
    if gp([Q(-6), Q(-6), Q(1)]) != born1:
        raise ValueError("general projector does not reproduce the pair projector")
    born0 = gp([Q(0), Q(0), Q(1)])
    if born0 != [(Q(u), Q(v)) for u, v in d496["reference_projectors_conj_B_G_m"]]:
        raise ValueError("stored D0496 projector differs")
    ratio = {u / a for (u, v), (a, b) in zip(born0, born1)} | {v / b for (u, v), (a, b) in zip(born0, born1)}
    d937 = [combine(s, d, Q(1, 2), Q(-1, 2)) for s, d in zip(S, Dif)]
    d939 = [combine(s, d, Q(1, 2), Q(1, 2)) for s, d in zip(S, Dif)]
    if len(N0) != 19 or not d496["columns"][SPIN_PACKET_COLUMN].endswith("removed by the affine spin bound"):
        raise ValueError("unexpected D0496 packet columns")
    cprime = quadratic_column(N0[SPIN_PACKET_COLUMN])
    if set(cprime) != set(N0[SPIN_PACKET_COLUMN]):
        raise ValueError("packed spin-fit column has a word with zero intercept")
    # Each Cartesian order is converted separately. Native-word slopes carry the
    # accumulated rounding of that conversion, including sums over monomials.
    errors = []
    exact_triples = binary64_triples = 0
    for word, (intercept, slope) in N0[SPIN_PACKET_COLUMN].items():
        curv = cprime[word][0]
        expected = tuple(3 * x for x in curv)
        rounded = tuple(Q.from_float(3.0 * float(x)) for x in curv)
        one_norm = abs(curv[0]) + abs(curv[1])
        error = sum(abs(a - b) for a, b in zip(slope, expected, strict=True))
        rounded_error = sum(abs(a - b) for a, b in zip(slope, rounded, strict=True))
        errors.append((error, rounded_error, one_norm))
        exact_triples += slope == expected
        binary64_triples += slope == rounded
    worst_3c = max(e / scale for e, _, scale in errors)
    anchors = {
        "D0937_H11_equals_archived_native_numerator_exactly": d937[11] == {w: v[:2] for w, v in a937.items()},
        "D0939_H11_equals_archived_native_numerator_exactly": d939[11] == {w: v[:2] for w, v in a939.items()},
        "D0496_H11_equals_archived_native_numerator_exactly": N0[11] == {w: v[:2] for w, v in a496.items()},
        "archived_D0937_has_no_eps2_terms": not any(any(any(x) for x in v[2:]) for v in a937.values()),
        "archived_D0939_has_no_eps2_terms": not any(any(any(x) for x in v[2:]) for v in a939.values()),
        "archived_D0496_has_no_eps2_terms": not any(any(any(x) for x in v[2:]) for v in a496.values()),
        "D0937_plus_D0939_equals_pair_in_every_helicity": all(combine(x, y, Q(1), Q(1)) == s for x, y, s in zip(d937, d939, S)),
        "spin_fit_eps1_part_is_3cprime_within_2^-40_relative_per_word": worst_3c < Q(1, 2**40),
    }
    if not all(anchors.values()):
        raise ValueError(f"anchor failure {anchors}")
    t_read = perf_counter()
    cols1 = [*S, project_native(S, born1, S[0].keys()), d937[11], d939[11],
             project_native(Dif, born1, Dif[0].keys())]
    cols0 = [*N0[:H], project_native(N0[:H], born0, N0[0].keys()), *N0[H:], cprime]
    names1 = [f"helicity {h} singlet, D0937+D0939" for h in range(H)] + [
        "Born route A (-24 conj(B1+B2) before IBP), D0937+D0939", "D0937 helicity 11", "D0939 helicity 11",
        "Born route A of D0939-D0937 (orientation sensitivity: pair - 2 D0937)"]
    names0 = [f"helicity {h} singlet colour 2, D0496" for h in range(H)] + [
        "Born route A (conj(B)G(0,0,1) before IBP), D0496", *d496["columns"][H:],
        "c' = exactly half of the eps^0 part of packet column 18 (spin-fit coefficient)"]
    graph_supports = {"D0937": set().union(*d937), "D0939": set().union(*d939), "D0496": set().union(*N0)}
    t_cols = perf_counter()
    result, receipt, hashes = {}, {}, {}
    for flav, tag, cols, names, proj in (("n_l^1", "n_l1", cols1, names1, born1), ("n_l^0", "n_l0", cols0, names0, born0)):
        c0 = perf_counter()
        red = reduce_flavour(cols, upper1, chart1)
        c1 = perf_counter()
        commuting = exact_commutation(red, proj)
        c2 = perf_counter()
        W, I, m = expand(red, len(cols))
        c3 = perf_counter()
        helsupport = [set(c) for c in cols[:H]]
        lab = red["labels"]
        fl = {"columns": names, "weights": W, "induced": I, "direct_words": sorted(red["direct"]),
              "labels": sorted(lab), "roots": red["roots"], "projectors": proj,
              "exact": {w: red["weights"].get(w) for w in lab},
              "exact_induced": {w: red["induced"].get(w) for w in lab}}
        result[flav] = fl
        hashes[tag] = export(fl, chart1, flav, out / f"weights-{tag}.json")
        c4 = perf_counter()
        nonzero = [sum(1 for w in lab if W[w][i][0] or W[w][i][1]) for i in range(len(cols))]
        induced215 = {w for w in red["daughters"][223] if mask(w) == 215}
        receipt[flav] = {
            "columns": names,
            "native_union_support": len(red["native"]),
            "helicity_supports_identical": all(s == helsupport[0] for s in helsupport),
            "mask223_triangle": red["counts"][223],
            "path_denominator_roots": [[str(r), c] for r, c in red["roots"]],
            "pole_multiplicity_at_eps0_allowed_by_path_bound": m,
            "mask215_labels": len(lab),
            "mask215_labels_sha256": hashlib.sha256(json.dumps(sorted(map(list, lab))).encode()).hexdigest(),
            "mask215_direct_native_words": len(red["direct"]),
            "mask215_induced_daughters": len(induced215),
            "mask215_direct_and_induced_overlap": len(red["direct"] & induced215),
            "mask215_induced_only": len(induced215 - red["direct"]),
            "mask215_direct_only": len(red["direct"] - induced215),
            "open_parents_of_215": red["open"],
            "nonzero_mask215_weights_per_column": nonzero,
            "nonzero_ordinary_divisions": red["divisions"],
            "exact_projection_IBP_commutation_integer_coefficients": commuting,
            "seconds": {"chain_reduce_total_induced_and_open_accounting": c1 - c0, "commutation": c2 - c1,
                        "laurent_expansion": c3 - c2, "export": c4 - c3},
        }
        print(flav, json.dumps({k: v for k, v in receipt[flav].items() if k not in ("columns", "open_parents_of_215")}), flush=True)
        print(flav, "open parents", json.dumps(red["open"]), flush=True)
    per_graph = {}
    for g, sup in graph_supports.items():
        flav = "n_l^0" if g == "D0496" else "n_l^1"
        per_graph[g] = {"native_support": len(sup),
                        "native_mask215_words": len({w for w in sup if mask(w) == 215}),
                        "native_mask215_words_inside_flavour_labels": len({w for w in sup if mask(w) == 215} - set(result[flav]["labels"])) == 0}
    doc = {"schema": "ttH-S215-upstream-weights-receipt-v1", "chart": chart1,
           "inputs_logical_sha256": {"pair": pair_sha, "difference": diff_sha, "d0496": d496_sha},
           "upper_metadata": {**meta1, **meta0},
           "Born_checks": born_checks, "spins": spins,
           "D0496_projector_over_pair_projector": sorted(str(x) for x in ratio),
           "anchors": anchors,
           "spin_fit_packed_eps1_minus_3cprime": {
               "words": len(errors), "words_equal_to_exact_3cprime": exact_triples,
               "words_equal_to_binary64_3_times_binary64_cprime": binary64_triples,
               "relative_scale": "one-norm of cprime for each complex native word",
               "absolute_scale": "one-norm of the difference in native packet coefficient units",
               "max_relative_per_word": f"{float(worst_3c):.6e}",
               "max_absolute": f"{float(max(e for e, _, _ in errors)):.6e}",
               "max_relative_to_binary64_triple": f"{float(max(e / scale for _, e, scale in errors)):.6e}",
               "max_absolute_to_binary64_triple": f"{float(max(e for _, e, _ in errors)):.6e}"},
           "per_graph": per_graph, "flavours": receipt,
           "export_sha256": hashes,
           "seconds": {"read_decode": t_read - t0, "build_columns": t_cols - t_read, "total": perf_counter() - t0}}
    with open(out / "weights.pkl", "wb") as f:
        pickle.dump({"chart": chart1, "spins": spins, "flavours": result}, f, protocol=4)
    (out / "weights-receipt.json").write_text(json.dumps(doc, indent=1, default=str) + "\n")
    print(json.dumps(doc["seconds"]))


if __name__ == "__main__":
    main()
