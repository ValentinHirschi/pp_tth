"""Rebuild the common D0496 weights and its quadratic spin-fit variation at 500 GeV."""
import gzip
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "reduction/cluster"))
from family_request_mapping import Chart, Registry, SourceMapping, gram_from_chart

bench = root / "benchmarks"


def read(name):
    with gzip.open(bench / name, "rt") as stream:
        return json.load(stream)


def complex_product(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def main():
    packet = read("two-loop-D0496-all-helicity-numerator.json.gz")
    fixture = read("two-loop-family-sharing-common-born-fixture.json.gz")
    chart_coordinates = packet["chart"]
    if fixture["kinematic_chart"] != chart_coordinates or packet["point"] != fixture["event"]:
        raise ValueError("The two packets refer to different events")
    gram = gram_from_chart(chart_coordinates)
    charts = {}
    for name in ("D0496", "D0937"):
        doc = read(f"two-loop-{name}-uncut-scalar-numerator.json.gz")
        graph = packet["colour_graphs"][doc["native_id"]]["native_graph"]
        if doc["exact_kinematic_chart"] != chart_coordinates:
            raise ValueError(f"Chart mismatch for {name}")
        charts[name] = Chart.from_native(name, graph, doc["physical_edge_order"], doc["isp_forms"], doc["isp_constants"], gram)
    # The shared subset lies entirely in the identity crossing of the first target chart.
    mapping = SourceMapping(charts["D0496"], Registry([charts["D0937"]]))
    targets = {tuple(row["word"]): row for row in fixture["requests"]}
    if len(targets) != 925 or any(row["target"] != "D0937/id" for row in targets.values()):
        raise ValueError("Invalid common request set")
    projectors = [tuple(map(Fraction, v)) for v in packet["reference_projectors_conj_B_G_m"]]
    if len(projectors) != 16 or list(map(int, packet["colour_multipliers_of_reference"])) != [0, 0, 1]:
        raise ValueError("Unexpected zero-light spin or colour projection")
    central = {word: [0]*4 for word in targets}
    variation = {word: [0]*4 for word in targets}
    source_count = 0
    for word, cells in packet["words"]:
        mapped = mapping.map_word(tuple(word))
        if mapped is None:
            continue
        selected = [(w, c) for w, c in mapped[2].items() if w in targets]
        if not selected:
            continue
        source_count += 1
        value = [0]*4
        for h, projector in enumerate(projectors):
            exponent, *v = cells[5*h:5*h+5]
            for j in (0, 2):
                re, im = complex_product(projector, v[j:j+2])
                value[j] += re / (1 << exponent)
                value[j+1] += im / (1 << exponent)
        exponent, *v = cells[90:95]  # column 18 stores (2c, 3c) after native conversion
        delta = [Fraction(x, 1 << exponent) for x in v]
        for w, coeff in selected:
            for j in range(4):
                central[w][j] += coeff * value[j]
                variation[w][j] += coeff * delta[j]
    orders = fixture["orders"]
    affine = {order: [0, 0] for order in orders}
    quadratic = {order: [0, 0] for order in orders}
    for word, row in targets.items():
        expected = [Fraction(x) for value in row["born_weights"]["D0496"] for x in value]
        if central[word] != expected:
            raise ValueError(f"Incorrect native-to-common Born map at {word}")
        v = variation[word]
        kernels = {int(p): tuple(map(Fraction, k)) for p, k in row["kernel"].items()}
        for order in orders:
            for shift, value, dest in ((0, v[:2], affine), (1, v[2:], affine),
                                       (2, [Fraction(v[0], 2), Fraction(v[1], 2)], quadratic)):
                if order - shift in kernels:
                    re, im = complex_product(value, kernels[order-shift])
                    dest[order][0] += re
                    dest[order][1] += im
    factor = 2 / ((16 * math.pi**2)**2 * packet["point"]["top_mass_GeV"])
    gamma = 0.5772156649015328606
    def physical(parts):
        raw = {p: factor * float(parts[p][1]) for p in orders}
        return {"raw_by_order_GeV_minus2": raw, "finite_with_exp_2gammaE_epsilon_GeV_minus2":
                math.fsum(raw[p]*(2*gamma)**(-p)/math.factorial(-p) for p in orders)}
    full = {p: [x+y for x, y in zip(affine[p], quadratic[p])] for p in orders}
    if quadratic[0] == [0, 0] or physical(full) == physical(affine):
        raise ValueError("The omitted quadratic term must be resolved in this diagnostic")
    print(json.dumps({
        "canonical_requests_checked_exactly": len(targets), "native_source_words_reaching_subset": source_count,
        "fitted_numerator_variation": "unconstrained quadratic minus affine through Ds = 6, 8",
        "affine_terms_2c_plus_3c_epsilon": physical(affine),
        "additional_c_epsilon_squared": physical(quadratic), "full_empirical_shift": physical(full),
        "scope": "One D0496 all-spin subset at the archived event. Common numerator-fit bias is unmeasured.",
    }, indent=2))


if __name__ == "__main__":
    main()
