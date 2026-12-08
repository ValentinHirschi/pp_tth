"""Combine the disjoint two-face and lower light-bubble contributions at helicity 5."""
import gzip
import json
from collections import Counter
from math import factorial, fsum, isclose, pi
from pathlib import Path

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures"


def read(name):
    return json.loads((FIXTURES / name).read_bytes())


def combined():
    faces = read("two-loop-gg-d0409-d0410-two-face-interference.json")
    bubble = read("two-loop-gg-d0409-next-e9-daughters-pair.json")
    census = read("two-loop-gg-d0409-next-e9-daughters-census.json")
    born = read("two-loop-gg-light-box-born.json")
    spin = born["helicities"][5]
    if (faces["event"] != bubble["event"]
            or not faces["helicity"] == bubble["helicity"] == spin["helicities"]):
        raise ValueError("Incompatible events or spin projections")

    # The two pinches and their common top sector are the three earlier sectors.
    top = frozenset(range(5, 13))
    old_sectors = {top, top - {9}, top - {12}}
    new_sectors = {frozenset(row["native_edges"]) for row in census["selected_sectors"]}
    if new_sectors & old_sectors or any(9 in sector or not {10, 11} <= sector for sector in new_sectors):
        raise ValueError("Overlapping or unexpected physical sectors")
    classes = census["classes"]
    totals = {key: classes[key]["words"] for key in classes}
    if sum(totals.values()) != census["native_words"]:
        raise ValueError("Incomplete numerator partition")
    covered = totals["committed_e9_e12_faces"] + totals["selected_e9_cancelled_light_bubble_e10_e11"]
    for graph in ("D0409", "D0410"):
        path = FIXTURES.parents[1] / "benchmarks" / f"two-loop-{graph}-uncut-scalar-numerator.json.gz"
        with gzip.open(path, "rt") as stream:
            numerator = json.load(stream)
        edges = numerator["physical_edge_order"]
        words = {tuple(row["powers"]) for row in numerator["rows"]}
        sectors = Counter(frozenset(edge for edge, exponent in zip(edges, word) if exponent > 0)
                          for word in words)
        if (len(words) != census["native_words"]
                or sum(sectors[s] for s in old_sectors) != totals["committed_e9_e12_faces"]
                or sum(sectors[s] for s in old_sectors | new_sectors) != covered):
            raise ValueError(f"Coverage disagrees with {graph}'s native numerator")
    tree = [complex(z["re"], z["im"]) for z in spin["ordered"]]
    gram = ((16 / 3, -2 / 3, 4), (-2 / 3, 16 / 3, 4))
    phase = -1j / ((16 * pi**2)**2 * born["point"]["top_mass_GeV"])
    laurent = {}
    for face_row, bubble_row in zip(faces["laurent"], bubble["laurent"], strict=True):
        order = face_row["epsilon"]
        if order != bubble_row["epsilon"] or order in laurent:
            raise ValueError("Incompatible Laurent orders")
        components = zip(face_row["pair_ordered_raw"], bubble_row["pair_ordered_raw"], strict=True)
        ordered = [complex(*a) + complex(*b) for a, b in components]
        contraction = sum(amplitude.conjugate() * sum(g * a for g, a in zip(line, ordered, strict=True))
                          for amplitude, line in zip(tree, gram, strict=True))
        laurent[order] = 2 * (phase * contraction).real
        per_class = sum(row["twice_real_Born_interference_GeV_minus2"]["pair"] for row in (face_row, bubble_row))
        if not isclose(laurent[order], per_class, rel_tol=3e-14, abs_tol=1e-34):
            raise ValueError(f"Ordered colour sum disagrees with the two Born projections at order {order}")
    if set(laurent) != set(range(-4, 1)):
        raise ValueError("Incomplete Laurent series")
    finite_exp = fsum(laurent[-n] * (2 * 0.5772156649015329)**n / factorial(n) for n in range(5))
    per_class_exp = sum(packet["finite_pair_with_exp_2gammaE_epsilon_GeV_minus2"] for packet in (faces, bubble))
    if not isclose(finite_exp, per_class_exp, rel_tol=3e-14):
        raise ValueError("Measure convolution disagrees with the two published finite parts")
    return {
        "event": faces["event"], "helicity": faces["helicity"], "flavour": "n_l^1 n_h^0",
        "evaluated_non_scaleless_words_per_orientation": covered,
        "open_words_per_orientation": sum(v for k, v in totals.items() if k.startswith("open_")),
        "fourth_order_pole": "The bubble is exactly zero; the physical pole of the two faces remains unresolved.",
        "raw_bare_twice_real_Born_interference_GeV_minus2": laurent,
        "bare_finite_with_exp_2gammaE_epsilon_GeV_minus2": finite_exp,
    }


if __name__ == "__main__":
    print(json.dumps(combined(), indent=2, allow_nan=False))
