"""Combine both light-bubble reductions and the two earlier faces at helicity 5."""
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
    e9 = read("two-loop-gg-d0409-next-e9-daughters-pair.json")
    e10 = read("two-loop-gg-d0409-e10-bubble-pair.json")
    census = read("two-loop-gg-d0409-next-e9-daughters-census.json")
    next_census = read("two-loop-gg-d0409-e10-bubble-census.json")
    born = read("two-loop-gg-light-box-born.json")
    spin = born["helicities"][5]
    packets = faces, e9, e10
    if any(d["event"] != faces["event"] or d["helicity"] != spin["helicities"] for d in packets):
        raise ValueError("Incompatible events or spin projections")

    # The two pinches and their common top sector are the three earlier sectors.
    top = frozenset(range(5, 13))
    old_sectors = {top, top - {9}, top - {12}}
    e9_sectors = {frozenset(row["native_edges"]) for row in census["selected_sectors"]}
    e10_sectors = {frozenset(row["native_edges"]) for row in next_census["selected_sectors"]}
    selected = old_sectors | e9_sectors | e10_sectors
    if (len(selected) != len(old_sectors) + len(e9_sectors) + len(e10_sectors)
            or any(9 in s or not {10, 11} <= s for s in e9_sectors)
            or any(10 in s or not {9, 11} <= s for s in e10_sectors)):
        raise ValueError("Overlapping or unexpected physical sectors")
    zero = {frozenset(s["native_edges"]) for s in
            read("two-loop-gg-d0409-scaleless-sectors.json")["scaleless_sector_certificates"]}
    classes = census["classes"]
    totals = {key: classes[key]["words"] for key in classes}
    if (next_census["classes"] != classes or selected & zero
            or sum(totals.values()) != census["native_words"]):
        raise ValueError("Incomplete numerator partition")
    covered = totals["committed_e9_e12_faces"] + e9["selected_words_per_orientation"] + e10["selected_words_per_orientation"]
    open_class = classes["open_full_light_triangle_e9_e10_e11"]
    for graph in ("D0409", "D0410"):
        path = FIXTURES.parents[1] / "benchmarks" / f"two-loop-{graph}-uncut-scalar-numerator.json.gz"
        with gzip.open(path, "rt") as stream:
            numerator = json.load(stream)
        edges = numerator["physical_edge_order"]
        words = {tuple(row["powers"]) for row in numerator["rows"]}
        sectors = Counter(frozenset(edge for edge, exponent in zip(edges, word) if exponent > 0)
                          for word in words)
        remaining = sectors.keys() - selected - zero
        if (len(words) != census["native_words"] or len(remaining) != open_class["sectors"]
                or not all({9, 10, 11} <= s for s in remaining)
                or sum(sectors[s] for s in remaining) != open_class["words"]
                or sum(sectors[s] for s in zero) != totals["scaleless"]
                or sum(sectors[s] for s in e10_sectors) != e10["selected_words_per_orientation"]
                or sum(sectors[s] for s in old_sectors) != totals["committed_e9_e12_faces"]
                or sum(sectors[s] for s in selected) != covered):
            raise ValueError(f"Coverage disagrees with {graph}'s native numerator")
    tree = [complex(z["re"], z["im"]) for z in spin["ordered"]]
    gram = ((16 / 3, -2 / 3, 4), (-2 / 3, 16 / 3, 4))
    phase = -1j / ((16 * pi**2)**2 * born["point"]["top_mass_GeV"])
    # The e10 reduction starts at epsilon^-3 for both independent numerators.
    # Its 19 canonically normalized functions are regular at epsilon=0.
    if (e10["highest_canonical_order_needed"] != {"D0409": 3, "D0410": 3}
            or [row["epsilon"] for row in e10["laurent"]] != [-3,-2,-1,0]):
        raise ValueError("Unexpected pole depth in the second bubble class")
    e10_rows = [{"epsilon": -4, "pair_ordered_raw": [[0, 0]] * 3,
                 "twice_real_Born_interference_GeV_minus2": {"pair": 0}}] + e10["laurent"]
    laurent = {}
    for rows in zip(faces["laurent"], e9["laurent"], e10_rows, strict=True):
        order = rows[0]["epsilon"]
        if any(row["epsilon"] != order for row in rows) or order in laurent:
            raise ValueError("Incompatible Laurent orders")
        components = zip(*(row["pair_ordered_raw"] for row in rows), strict=True)
        ordered = [complex(fsum(z[0] for z in col), fsum(z[1] for z in col)) for col in components]
        contraction = sum(amplitude.conjugate() * sum(g * a for g, a in zip(line, ordered, strict=True))
                          for amplitude, line in zip(tree, gram, strict=True))
        laurent[order] = 2 * (phase * contraction).real
        per_class = fsum(row["twice_real_Born_interference_GeV_minus2"]["pair"] for row in rows)
        if not isclose(laurent[order], per_class, rel_tol=3e-14, abs_tol=1e-34):
            raise ValueError(f"Ordered colour sum disagrees with the separate Born projections at order {order}")
    if set(laurent) != set(range(-4, 1)):
        raise ValueError("Incomplete Laurent series")
    finite_exp = fsum(laurent[-n] * (2 * 0.5772156649015329)**n / factorial(n) for n in range(5))
    per_class_exp = fsum(packet["finite_pair_with_exp_2gammaE_epsilon_GeV_minus2"] for packet in packets)
    if not isclose(finite_exp, per_class_exp, rel_tol=3e-14):
        raise ValueError("Measure convolution disagrees with the separately projected finite parts")
    return {
        "event": faces["event"], "helicity": faces["helicity"], "flavour": "n_l^1 n_h^0",
        "evaluated_non_scaleless_words_per_orientation": covered,
        "certified_scaleless_words_per_orientation": totals["scaleless"],
        "open_words_per_orientation": open_class["words"],
        "open_sectors_per_orientation": open_class["sectors"],
        "fourth_order_pole": "Both bubble classes vanish exactly. The physical pole of the two earlier faces remains unresolved.",
        "raw_bare_twice_real_Born_interference_GeV_minus2": laurent,
        "bare_finite_with_exp_2gammaE_epsilon_GeV_minus2": finite_exp,
    }


if __name__ == "__main__":
    print(json.dumps(combined(), indent=2, allow_nan=False))
