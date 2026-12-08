"""Integrate the six-line S126 unit corner with numerator Z=l.p2 using two T1 boundaries."""

import argparse
import gzip
import hashlib
import json
from decimal import Decimal as D, getcontext
from fractions import Fraction
from pathlib import Path

from s126_sources import ROOT

WORD = [0, 1, 1, 1, 1, 0, 1, 1, 0, 0, -1]
UNIT = WORD[:-1] + [0]
getcontext().prec = 90


def check_basis(path):
    # Check the one-based definition order and the exact published insertions.
    rows = ["".join(line.split()).rstrip(",") for line in path.read_text().splitlines()
            if line.lstrip().startswith("Topology[")]
    if len(rows) != 111:
        raise ValueError("expected 111 rows in the published T1 basis")
    for slot, mask, factor in [(37, 62, "(1-2*ep)*ep^3*sqrtG2"),
                               (45, 94, "(1-2*ep)*ep^3*sqrtG2"), (80, 126, "ep^4*sqrtR2")]:
        indices = ",".join(str((mask >> k) & 1) for k in range(11))
        if rows[slot - 1] != f"Topology[{{{indices}}},Insertion[{factor}]]":
            raise ValueError(f"canonical row {slot} differs from its expected sector or insertion")


def decimal(value):
    q = Fraction(value)
    return D(q.numerator) / D(q.denominator)


def norm(pair):
    return sum(v * v for v in pair).sqrt()


def times(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def from_masters(path):
    table = json.loads(path.read_bytes())
    v12, v23, v34, v45, v15, mt, h = map(Fraction, table["top_crossed_paper_chart"])
    native_h, native_s, *_ = map(Fraction, table["native_event"]["coordinates"])
    if (mt, h, v45) != (1, native_h, native_s) or not all(
        v["all_physical_destination_sheets_checked"] and {"sqrtR2", "sqrtG2"} <= set(v["root_labels"])
        for v in table["sources"]
    ):
        raise ValueError("the crossed T1 chart or physical root sheets disagree")
    s = decimal(native_s)
    g2 = v23**2 - 4 * mt * h
    r2 = ((h + v23) * (h + v12 - v34))**2 - 2 * (h + v23) * (
        h**2 + h * (-2 * mt + v12 - v34) - 2 * mt * (v12 + v15 - v34)
    ) * v45 + h * (h - 4 * mt) * v45**2
    if min(r2, g2) <= 0:
        raise ValueError("these two physical endpoints require positive real ordinary roots")
    g, r = decimal(g2).sqrt(), decimal(r2).sqrt()
    unit = next(v for v in table["six_line_targets"] if v["master"] == 80)
    if (r2 != Fraction(unit["independent_native_radicand"]) or D(unit["root_im"]) != 0
        or abs(r - D(unit["root_re"])) > D("1e-38")):
        raise ValueError("independent native S126 radicand or branch disagrees")
    rows = {v["published_row"]: v["coefficients"] for v in table["canonical"]}
    out, plain = [], []
    # Also construct J_111 and each bubble separately, keeping its (1-2ε) factor.
    previous = {m: [D(0), D(0)] for m in (37, 45)}
    previous_difference = [D(0), D(0)]
    for w in range(5):
        for m in (80, 45, 37):
            if rows[m][w]["weight"] != w:
                raise ValueError("incorrect canonical weight order")
        sides = []
        for prefix in ("", "alternate_"):
            sides.append(tuple((
                s * D(rows[80][w][prefix + part]) / r
                + (D(rows[45][w][prefix + part]) - D(rows[37][w][prefix + part])) / g
            ) / 2 for part in ("re", "im")))
        recovered = []
        for j, part in enumerate(("re", "im")):
            for m in (37, 45):
                previous[m][j] = D(rows[m][w][part]) / g + 2 * previous[m][j]
            delta = previous[45][j] - previous[37][j]
            unit_value = D(unit["raw_integral_laurent"][w][part])
            recovered.append(s * unit_value / 2 + delta / 2 - previous_difference[j])
            previous_difference[j] = delta
        if norm([a - b for a, b in zip(recovered, sides[0])]) > D("1e-36"):
            raise ValueError("unexpanded triangle and bubble Laurent convolution disagrees")
        error = (abs(s) * D(rows[80][w]["absolute_error"]) / r
                 + (D(rows[45][w]["absolute_error"]) + D(rows[37][w]["absolute_error"])) / g) / 2
        error += D("1e-80") * (1 + norm(sides[0]))
        difference = norm([a - b for a, b in zip(*sides)])
        if difference > error:
            raise ValueError("the two boundary evaluations exceed the propagated scalar errors")
        out.append({"power": w - 4, "value": sides[0], "alternate": sides[1],
                    "boundary_difference": difference, "conditional_scalar_bound": error})
        unit_row = unit["raw_integral_laurent"][w]
        primary = tuple(D(unit_row[q]) for q in ("re", "im"))
        alternate = tuple(D(rows[80][w]["alternate_" + q]) / r for q in ("re", "im"))
        gap = norm([a - b for a, b in zip(primary, alternate)])
        if gap > D(unit_row["absolute_error"]):
            raise ValueError("the unit scalar exceeds its propagated two-boundary uncertainty")
        plain.append({"power": w - 4, "value": primary, "alternate": alternate,
                      "boundary_difference": gap, "conditional_scalar_bound": D(unit_row["absolute_error"])})
    return table, {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                   "native_chart": table["native_event"], "source_labels": [v["source"] for v in table["sources"]],
                   "sqrtG2_positive": g, "sqrtR2_positive": r, "unit_raw_laurent": plain, "Z_raw_laurent": out}


def graph_contribution(graph, table, endpoint):
    path = ROOT / "reduction/fixtures" / f"two-loop-gg-{graph}-mask223-physical.json.gz"
    with gzip.open(path, "rt") as src:
        source = json.load(src)
    if source["chart"] != table["native_event"]["coordinates"] or (source["helicity"], source["colour"]) != (11, 2):
        raise ValueError("numerator and physical scalar chart or projection disagree")
    if source["paper_parent"] != {"beam_exchange": False, "native_mask": 223, "paper_T1_mask": 127,
                                  "top_exchange": True}:
        raise ValueError("wrong planar crossing")
    # Native A,B are edges 9,10 in the shared D0937 routing. Pinching A gives
    # paper sector 62 (T1[37]); pinching B gives paper sector 94 (T1[45]).
    routing = next(v for v in source["parent_native_routings"] if v["name"] == "D0937")
    paper = {e["edge"]: e["rho"] for e in table["native_routing_witness"]["edges"]}
    slots = routing["line_order"]
    if graph == "d0496":
        matching = json.loads((ROOT / "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json").read_bytes())
        witness = matching["canonical_D0937_family"]
        if (matching["native_id"] != source["graph"] or witness["matched_closed_light_graph_id"] != routing["native_id"]
            or witness["ordered_inverse_propagator_native_edges"] != [v["native_edge"] for v in slots]
            or witness["isp_names"][-1] != "Z = l_can·p2"):
            raise ValueError("zero-light numerator is not in the D0937 canonical routing")
    elif source["graph"] != routing["native_id"]:
        raise ValueError("incorrect native graph identity")
    for mask, expected in ((222, 126), (218, 62), (214, 94)):
        actual = sum(1 << (paper[v["native_edge"]] - 1) for i, v in enumerate(slots) if mask & (1 << i))
        if actual != expected:
            raise ValueError(f"native sector {mask} does not map to T1 sector {expected}")
    ledger = source["physical_regulator_weights"]
    if ledger["columns"][2] != "after_adding_preexisting_full_source_weight":
        raise ValueError("signed graph weight must include both known sources")
    native_path = ROOT / "reduction/fixtures" / f"two-loop-gg-{graph}-complete-native-physical.json.gz"
    with gzip.open(native_path, "rt") as src:
        uncut = json.load(src)
    if uncut["source_graph"] != source["graph"] or uncut["chart"] != source["chart"]:
        raise ValueError("uncut and mask-223 inputs use different numerators")
    direct = uncut["exact_uncut"]["uncut_physical_laurent"]
    terms = {}
    for label, word in (("unit", UNIT), ("Z", WORD)):
        row, = [r for r in ledger["weights"] if r[0] == word]
        direct_row, = [r for r in direct["top_and_proper_laurent_weights_binary64"] if r[0] == word]
        by_power = dict(enumerate(direct_row[1], direct["min_laurent_order"]))
        residual = max(abs(a + b - c) for power, (induced, combined) in
                       enumerate(zip(row[1], row[2], strict=True), ledger["first_stored_laurent_order"])
                       for a, b, c in zip(by_power.get(power, (0., 0.)), induced, combined, strict=True))
        scale = max(abs(q) for v in row[2] for q in v)
        if residual > 5e-15 * max(1, scale):
            raise ValueError("preexisting and induced graph weights do not reproduce the combined word")
        terms[label] = weighted(ledger, row, endpoint[label + "_raw_laurent"])
        terms[label]["largest_binary64_recombination_residual"] = residual
        shifts = []
        for scalar in endpoint[label + "_raw_laurent"]:
            power = -scalar["power"]
            index = power - ledger["first_stored_laurent_order"]
            delta = tuple(D.from_float(a) + D.from_float(b) - D.from_float(c) for a, b, c in
                          zip(by_power.get(power, (0., 0.)), row[1][index], row[2][index], strict=True))
            shifts.append(times(delta, scalar["value"]))
        if any(a != -b for power, induced in enumerate(row[1], ledger["first_stored_laurent_order"])
               if power < 0 for a, b in zip(by_power.get(power, (0., 0.)), induced, strict=True)):
            raise ValueError("separate direct and induced weights require more scalar orders")
        terms[label]["finite_shift_adding_direct_and_induced_at_90_digits"] = tuple(map(sum, zip(*shifts)))
    together = []
    for a, b in zip(terms["unit"]["raw_contribution"], terms["Z"]["raw_contribution"], strict=True):
        together.append({"power": a["power"], **{label: [x + y for x, y in zip(a[label], b[label], strict=True)]
                         for label in ("value", "alternate")},
                         "conditional_scalar_bound": a["conditional_scalar_bound"] + b["conditional_scalar_bound"]})
    combined_shift = tuple(map(sum, zip(*(v["finite_shift_adding_direct_and_induced_at_90_digits"] for v in terms.values()))))
    return {"stable_id": source["graph"], "numerator_file": path.name,
            "numerator_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "direct_numerator_sha256": hashlib.sha256(native_path.read_bytes()).hexdigest(),
            "finite_two_word_recombination_shift": combined_shift,
            "finite_two_word_recombination_shift_magnitude": norm(combined_shift),
            "words": terms, "sum_of_two_words": together}


def weighted(ledger, row, scalar):
    first, last = ledger["first_stored_laurent_order"], ledger["last_stored_laurent_order"]
    weights = {p: tuple(D.from_float(v) for v in c) for p, c in zip(range(first, last + 1), row[2], strict=True)}
    if last < 4 or any(any(c) for p, c in weights.items() if p < 0):
        raise ValueError("known scalar depth is insufficient for this signed finite term")
    out = []
    for power in range(-4, 1):
        terms = [(weights[power - v["power"]], v) for v in scalar if v["power"] <= power]
        primary, alternate = [
            [sum(pair[j] for pair in (times(c, v[label]) for c, v in terms)) for j in (0, 1)]
            for label in ("value", "alternate")
        ]
        out.append({"power": power, "value": primary, "alternate": alternate,
                    "conditional_scalar_bound": sum(norm(c) * v["conditional_scalar_bound"] for c, v in terms)})
    return {"native_word": row[0], "recombined_weight_epsilon_0_to_4": [weights[p] for p in range(5)],
            "raw_contribution": out}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-basis", type=Path, help="also verify the definitions in the published T1/basis.m")
    args = parser.parse_args()
    if args.check_basis:
        check_basis(args.check_basis)
    directory = ROOT / "benchmarks"
    table, physical = from_masters(directory / "two-loop-D0937-planar-daughters.json")
    _, fixed = from_masters(directory / "two-loop-D0937-fixed-mass-paper1-T1.json")
    results = {g: graph_contribution(g, table, physical) for g in ("d0937", "d0496")}
    print(json.dumps({
        "schema": "ttH-S126-unit-and-Z-integrated-corners-v2",
        "measure": table["measure"], "colour": "H11, ordered colour component 2 (singlet)",
        "canonical_identity": "2 epsilon^4 J[Z] = s T1[80]/sqrtR2 + (T1[45]-T1[37])/sqrtG2",
        "scope": "Two bare scalar words per graph, including the native and mask-223 weights at 500 GeV. Other rows, mask-254 descendants and other graphs remain open.",
        "uncertainty": "Scalar bounds condition on the stored binary64 numerator weights. The recombination shift measures adding the two binary64 input weights at 90 decimal digits before multiplication. Additional digits in signed outputs retain arithmetic replay precision.",
        "scalar_endpoints": [physical, fixed], "single_light": results["d0937"],
        "zero_light": results["d0496"], "double_light": "No graph from this class",
    }, indent=2, default=lambda value: "0" if isinstance(value, D) and value.is_zero() else str(value)))


if __name__ == "__main__":
    main()
