"""Contract unintegrated graph weights with the dimensionful one-loop kernel sets using Python's standard library."""
import json
import math
from collections import defaultdict

from inventory import by_id, require

LO, HI = -4, 4
ORDERS = tuple(range(-4, 2))
GAMMA = 0.577215664901532860606512090082402431


def csum(terms):
    terms = list(terms)
    return complex(math.fsum(z.real for z in terms), math.fsum(z.imag for z in terms))


def exponential(values, coefficient):
    return [csum(values[j]*coefficient**(i-j)/math.factorial(i-j) for j in range(i+1))
            for i in range(len(values))]


def complex_rows(pairs):
    return [complex(*map(float, pair)) for pair in pairs]


def scalar_product(series_a, series_b):
    # The original arithmetic truncates each convolution to -4..4.
    terms = defaultdict(list)
    for a, x in series_a.items():
        for b, y in series_b.items():
            if LO <= a+b <= HI:
                terms[a+b].append(x*y)
    return {order: csum(xs) for order, xs in terms.items()}


def coefficient_vectors(raw, size):
    converted = {}
    for order, v in raw.items():
        n = int(order)
        require(LO <= n <= HI and len(v) == size, "Wrong kernel or graph weight shape")
        converted[n] = complex_rows(v)
        require(all(math.isfinite(z.real) and math.isfinite(z.imag) for z in converted[n]), "Non-finite kernel or weight")
    return converted


def contract_terms(records, kernel, prefactors):
    """Add graph weights with the same tensor rank, HV power, epsilon order and monomial, then integrate."""
    n = len(kernel["A_GeV2"])
    count = math.comb(n + 2, 3)
    kernels = {power: coefficient_vectors(series, count) for power, series in kernel["powers"].items()}
    tags = {tag for record in records for tag in record["weights"]}
    result = defaultdict(list)
    for tag in sorted(tags):
        dimension, rank, evanescent = map(int, tag.split(","))
        require(dimension == n and rank in (0, 2) and evanescent >= 0, "Invalid HV tensor tag")
        factor = prefactors[tag]
        expected_power = (2 if rank == 0 else 3)-n
        require(factor["power"] == expected_power, "Incorrect power of the Feynman quadratic")
        pref = {int(k): complex(*v) for k,v in factor["series"].items()}
        weights = [coefficient_vectors(record["weights"][tag], count) for record in records if tag in record["weights"]]
        weight_orders = {k for w in weights for k in w}
        summed = {k: [csum(w[k][i] for w in weights if k in w) for i in range(count)] for k in weight_orders}
        contractions = defaultdict(list)
        for a, kv in kernels[str(expected_power)].items():
            for b, wv in summed.items():
                if LO <= a+b <= HI:
                    contractions[a+b].append(csum(x*y for x, y in zip(kv, wv)))
        for k, z in scalar_product({k: csum(v) for k, v in contractions.items()}, pref).items():
            result[k].append(z)
    return [csum(result[k]) for k in ORDERS]


def sum_rows(rows):
    return [csum(row[i] for row in rows) for i in range(len(rows[0]))]


def check_physical_family(name, kernel, top_mass):
    matrix = kernel["A_GeV2"]
    n = len(matrix)
    require(n in (2, 3, 4) and all(len(row) == n for row in matrix), "Wrong physical kernel topology")
    require(all(abs(matrix[i][j] - matrix[j][i]) < 1e-7 for i in range(n) for j in range(n)),
            "Nonsymmetric physical quadratic")
    masses = [matrix[i][i] for i in range(n)]
    require(all(min(abs(m), abs(m - top_mass**2)) < 1e-7 for m in masses) and
            any(abs(m - top_mass**2) < 1e-7 for m in masses), "Kernel mass differs from the event")
    invariants = [masses[i] + masses[j] - 2*matrix[i][j] for i in range(n) for j in range(n)]
    scale = max(1., *masses, *map(abs, invariants))
    signature = [[round(v/scale, 6) for v in values] for values in (masses, invariants)]
    require(signature == json.loads(name), "Physical quadratic disagrees with its routed propagator family")


def replay(doc, selected, expected_words):
    require(doc["schema"] == "gg-top-current-weights-v1" and doc["orders"] == list(ORDERS), "Unknown weighted kernel schema")
    inventory = by_id(selected)
    rows = doc["graphs"]
    require(inventory.keys() == rows.keys(), "Incorrect graph ID membership in the weight file")
    families = defaultdict(list)
    separate = {}
    for name, kernel in doc["families"].items():
        check_physical_family(name, kernel, doc["event"]["mt_GeV"])
    for gid, g in rows.items():
        require(g["word"] == expected_words[gid], "Graph weight attached to the wrong directed word")
        top_n = inventory[gid]["top_lines"]
        kernel = doc["families"][g["family"]]
        require(len(kernel["A_GeV2"]) == top_n, "Wrong physical kernel topology")
        separate[gid] = contract_terms([g], kernel, doc["prefactors"])
        families[g["family"]].append(gid)
    require(families.keys() == doc["families"].keys(), "Unused or missing physical kernel")
    joined = {}
    errors = []
    for name, ids in families.items():
        joined[name] = contract_terms([rows[g] for g in ids],doc["families"][name],doc["prefactors"])
        separate_sum = sum_rows([separate[g] for g in ids])
        errors.append([abs(a-b) for a,b in zip(separate_sum, joined[name])])
    return separate, sum_rows(list(joined.values())), [max(r[i] for r in errors) for i in range(len(ORDERS))]
