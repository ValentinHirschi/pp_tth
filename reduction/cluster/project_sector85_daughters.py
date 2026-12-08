"""Apply the shared higher-sector equations to the 366 previously open sector-85 weights."""

from pathlib import Path
from time import perf_counter
import argparse
import gzip
import hashlib
import json

from three_line_sunsets import ROOT
from sector85_daughters import fixture, induced_weights, mask, mp, number, text_pair
from dotted_null_pair_scalars import weight_parts
from light_box_born import born_projectors
from project_light_box_helicities import decode, project_native, project_reduced
from project_light_box_pair import ORDERS, weighted_jets
from project_undotted_daughters import interference
from reduce_shared_triangle_chain import convolve, eliminate, pack, start_weights
from shared_triangle_chain import FIVE, SIX, chain, load_sources, path_denominator


def run(scalar_path, out_path):
    start = perf_counter()
    mp.mp.dps = 82
    doc = json.loads(scalar_path.read_bytes())
    prev = fixture("undotted-massive-daughters.json")
    weights, digest = induced_weights()
    if (
        doc["point"] != "500_GeV"
        or doc["source_weights_digest"] != digest
        or doc["scalar_orders"] != list(range(-4, 2))
    ):
        raise ValueError("need all six scalar orders at the signed physical point")
    scalar = {
        tuple(row["word"]): (-4, [mp.mpc(*z) for z in row["laurent"]])
        for row in doc["words"]
    }
    rows_old = {
        tuple(r[0]): r for r in weights["four_line_induced"] if mask(r[0]) == 85
    }
    undotted = {tuple(w) for w in prev["new_labels_by_mask"]["85"]}
    if (
        scalar.keys() != rows_old.keys()
        or undotted != {w for w in scalar if max(w) == 1}
        or len(scalar) != 394
    ):
        raise ValueError("sector-85 scalar coverage does not match the signed sources")
    selected = scalar.keys() - undotted
    raw = gzip.decompress(
        (
            ROOT / "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz"
        ).read_bytes()
    )
    if hashlib.sha256(raw).hexdigest() != prev["packed_pair_logical_sha256"]:
        raise ValueError("wrong helicity packet")
    packet = json.loads(raw)
    spins = decode(packet)
    individual, chart, upper, meta = load_sources()
    if (
        not (
            chart
            == doc["chart"]
            == prev["chart"]
            == packet["chart"]
            == weights["chart"]
        )
        or meta != weights["sources"]
    ):
        raise ValueError("different kinematic charts or graph sources")
    _, born, _ = born_projectors(packet["point"], fixture("light-box-born.json"))
    mt = packet["point"]["top_mass_GeV"]
    loaded = perf_counter()
    equations, daughters, _ = chain(
        [*spins, *individual], chart, upper, (223, *SIX, *FIVE)
    )
    all_derived = set.union(*(daughters[m] for m in FIVE))
    seeds = {w for w, _ in equations}
    if scalar.keys() != {w for w in all_derived if mask(w) == 85} or selected & seeds:
        raise ValueError("five-to-four support changed")
    roots = path_denominator(equations)
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    early = project_native(spins, born, seeds & spins[0].keys())
    columns = start_weights([*spins, early, *individual], seeds, roots)
    divisions = eliminate(columns, equations, seeds | selected)
    packed = pack(columns, selected, roots)
    reduced = perf_counter()
    late = project_reduced({w: columns[w][:32] for w in selected}, born, selected)
    if any(late[w] != columns[w][32:34] for w in selected):
        raise ValueError("early and late Born projections differ")
    for w, powers, *cols in packed:
        new = weight_parts([w, powers, *cols[-2:]], factors)
        old = weight_parts(rows_old[w], weights["epsilon_factors_constant_then_linear"])
        if any(
            convolve(a, d) != convolve(b, c)
            for (a, b), (c, d) in zip(new, old, strict=True)
        ):
            raise ValueError("H11 graph weight changed")
    increments = []
    for c in range(19):
        rows = [[w, powers, cols[c]] for w, powers, *cols in packed]
        increments.append(weighted_jets(rows, factors, scalar))
    reference = prev["n_l^1_D0937_plus_D0939"]

    def add(old, inc):
        return [
            text_pair(mp.mpc(*a) + mp.mpc(*b)) for a, b in zip(old, inc, strict=True)
        ]

    born_sums = {
        key: add(terms, increments[16])
        for key, terms in reference["complex_Born_cumulative_before_phase"].items()
    }
    helicities = [
        {
            "index": h,
            "helicities": old["helicities"],
            "increment": inc,
            "cumulative": {
                key: add(terms, inc)
                for key, terms in old["selected_cumulative"].items()
            },
        }
        for h, (old, inc) in enumerate(
            zip(reference["all_helicity_singlets"], increments[:16], strict=True)
        )
    ]
    gaps = []
    for boundary, series in born_sums.items():
        for j, z in enumerate(series):
            terms = [
                mp.mpc(number(a), number(b)) * mp.mpc(*row["cumulative"][boundary][j])
                for (a, b), row in zip(born, helicities, strict=True)
            ]
            gaps.append(abs(mp.mpc(*z) - mp.fsum(terms)) / max(1, sum(map(abs, terms))))
    if max(gaps) > mp.mpf("1e-35"):
        raise ValueError("Born and explicit helicity sum disagree")
    out = {
        "schema": "pp-tth-sector85-induced-dotted-Born-v1",
        "scope": "Five-to-four induced weights only for 366 previously open repeated-denominator labels; the 28 undotted weights and direct four-line terms enter only in the previous sum. Bare unaveraged interference of D0937+D0939 per light flavour at the archived 500 GeV event.",
        "chart": chart,
        "scalar_input_sha256": hashlib.sha256(scalar_path.read_bytes()).hexdigest(),
        "flavours": weights["flavours"],
        "packed_pair_logical_sha256": prev["packed_pair_logical_sha256"],
        "five_to_four_weights_logical_sha256": digest,
        "previous_signed_sha256": hashlib.sha256(
            (
                ROOT / "reduction/fixtures/two-loop-gg-undotted-massive-daughters.json"
            ).read_bytes()
        ).hexdigest(),
        "word_count": len(selected),
        "remaining_dotted": prev["remaining_massive_daughter_labels"] - len(selected),
        "Laurent_orders": ORDERS,
        "n_l^1_Born_increment": interference(increments[16], mt),
        "n_l^1_Born_cumulative": {k: interference(z, mt) for k, z in born_sums.items()},
        "complex_Born_cumulative": born_sums,
        "n_l^1_helicities": helicities,
        "H11_singlet_increment": dict(
            zip(("n_l^0_D0496", "n_l^1_D0937"), increments[17:], strict=True)
        ),
        "colour_multipliers": packet["colour_multipliers"],
        "max_scaled_cumulative_helicity_residual": mp.nstr(max(gaps), 12),
    }
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(
        json.dumps(
            {
                "read_and_prepare_seconds": loaded - start,
                "common_reduction_and_packing_seconds": reduced - loaded,
                "validate_contract_and_write_seconds": perf_counter() - reduced,
                "ordinary_polynomial_divisions": divisions,
                "total_seconds": perf_counter() - start,
            }
        ),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scalars", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.scalars, args.output)
