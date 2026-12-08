"""Apply the shared higher-sector equations to the massive four-line daughter weights."""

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


def run(scalar_path, out_path, null_pair=False, sector149=False):
    start = perf_counter()
    mp.mp.dps = 82
    scalar_bytes = scalar_path.read_bytes()
    doc = json.loads(scalar_bytes)
    if sector149 and null_pair:
        raise ValueError("choose one set of daughter sectors")
    if sector149:
        name, masks = "induced-null-pair-dotted-born.json", (149,)
        # A fresh sector-149 run includes machine timings alongside its scalar data.
        scalar_bytes = json.dumps(
            {k: v for k, v in doc.items() if k != "timing"}, separators=(",", ":")
        ).encode()
    elif null_pair:
        name, masks = "sector85-dotted-born.json", (92, 156)
    else:
        name, masks = "undotted-massive-daughters.json", (85,)
    prev = fixture(name)
    weights, digest = induced_weights()
    if (
        doc["point"] != "500_GeV"
        or doc["source_weights_digest"] != digest
        or doc["scalar_orders"] != list(range(-4, 2))
    ):
        raise ValueError("need all six scalar orders at the signed physical point")
    rows = (
        [r for m in masks for r in doc["sectors"][str(m)]["words"]]
        if null_pair
        else doc["words"]
    )
    scalar = {
        tuple(row["word"]): (-4, [mp.mpc(*z) for z in row["laurent"]]) for row in rows
    }
    rows_old = {
        tuple(r[0]): r for r in weights["four_line_induced"] if mask(r[0]) in masks
    }
    if scalar.keys() != rows_old.keys() or len(rows) != len(scalar):
        raise ValueError("scalar support differs from the induced four-line weights")
    if null_pair:
        earlier = fixture("undotted-massive-daughters.json")
        prior_scalars = fixture("five-line-dotted-null-pair-scalars.json.gz")
        if (
            prior_scalars["five_to_four_weights_logical_sha256"] != digest
            or prev["five_to_four_weights_logical_sha256"] != digest
        ):
            raise ValueError(
                "the previous partial results use different five-to-four weights"
            )
        old = {tuple(w) for m in masks for w in earlier["new_labels_by_mask"][str(m)]}
        old.update(
            tuple(r["word"]) for r in prior_scalars["points"]["500_GeV"]["scalars"]
        )
        if old != {w for w in scalar if max(w) == 1 or min(w) >= 0}:
            raise ValueError(
                "the old scalar and undotted contributions do not cover the expected overlaps"
            )
        if len(scalar) != 714 or len(old) != 68:
            raise ValueError("unexpected null-pair word counts")
    else:
        undotted = fixture("undotted-massive-daughters.json") if sector149 else prev
        if undotted["two_flavour_H11_weight_table_logical_sha256"] != digest:
            raise ValueError("inconsistent undotted weight table")
        if sector149 and (
            prev["five_to_four_weights_logical_sha256"] != digest
            or prev["remaining_dotted"] != 366
        ):
            raise ValueError("unexpected preceding null-pair subtotal")
        old = {tuple(w) for w in undotted["new_labels_by_mask"][str(masks[0])]}
        if old != {w for w in scalar if max(w) == 1} or len(scalar) != 394:
            raise ValueError("unexpected massive sector daughter counts")
    selected = scalar.keys() - old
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
    if (
        scalar.keys() != {w for w in all_derived if mask(w) in masks}
        or selected & seeds
    ):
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

    def add(old, inc):
        return [
            text_pair(mp.mpc(*a) + mp.mpc(*b)) for a, b in zip(old, inc, strict=True)
        ]

    if null_pair or sector149:
        previous_born = prev["complex_Born_cumulative"]
        previous_spins = [
            (h["helicities"], h["cumulative"]) for h in prev["n_l^1_helicities"]
        ]
    else:
        reference = prev["n_l^1_D0937_plus_D0939"]
        previous_born = reference["complex_Born_cumulative_before_phase"]
        previous_spins = [
            (h["helicities"], h["selected_cumulative"])
            for h in reference["all_helicity_singlets"]
        ]
    born_sums = {
        key: add(terms, increments[16]) for key, terms in previous_born.items()
    }
    helicities = [
        {
            "index": h,
            "helicities": labels,
            "increment": inc,
            "cumulative": {key: add(terms, inc) for key, terms in old.items()},
        }
        for h, ((labels, old), inc) in enumerate(
            zip(previous_spins, increments[:16], strict=True)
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
        "schema": "pp-tth-null-pair-induced-dotted-Born-v1"
        if null_pair
        else f"pp-tth-sector{masks[0]}-induced-dotted-Born-v1",
        "scope": "Five-to-four induced weights for 646 new tensor terms with repeated propagators in sectors 92 and 156. The 68 prior overlaps and direct four-line terms enter through the previous subtotal. Bare unaveraged D0937+D0939 interference per light flavour at 500 GeV."
        if null_pair
        else "Five-to-four induced weights only for 366 previously open repeated-denominator labels; the 28 undotted weights and direct four-line terms enter only in the previous sum. Bare unaveraged interference of D0937+D0939 per light flavour at the archived 500 GeV event.",
        "chart": chart,
        "scalar_input_sha256": hashlib.sha256(scalar_bytes).hexdigest(),
        "flavours": weights["flavours"],
        "packed_pair_logical_sha256": prev["packed_pair_logical_sha256"],
        "five_to_four_weights_logical_sha256": digest,
        "previous_signed_sha256": hashlib.sha256(
            (ROOT / "reduction/fixtures" / ("two-loop-gg-" + name)).read_bytes()
        ).hexdigest(),
        "word_count": len(selected),
        "remaining_dotted": (
            prev["remaining_dotted"]
            if null_pair or sector149
            else prev["remaining_massive_daughter_labels"]
        )
        - len(selected),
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
    if null_pair:
        by_sector = {}
        subtotals = []
        for m in masks:
            part = [row for row in packed if mask(row[0]) == m]
            if len(part) != 323:
                raise ValueError("unexpected new repeated-propagator tensor count")
            series = []
            for c in (16, 17, 18):
                component = [[w, powers, cols[c]] for w, powers, *cols in part]
                series.append(weighted_jets(component, factors, scalar))
            subtotals.append(series)
            by_sector[str(m)] = {
                "word_count": len(part),
                "n_l^1_Born_increment": interference(series[0], mt),
                "H11_singlet_increment": dict(
                    zip(("n_l^0_D0496", "n_l^1_D0937"), series[1:], strict=True)
                ),
            }
        residual = max(
            abs(mp.mpc(*a) + mp.mpc(*b) - mp.mpc(*z))
            / max(1, abs(mp.mpc(*a)) + abs(mp.mpc(*b)))
            for first, second, total in zip(*subtotals, increments[16:], strict=True)
            for a, b, z in zip(first, second, total, strict=True)
        )
        if residual > mp.mpf("2e-36"):
            raise ValueError("individual sector projections do not recombine")
        out["sector_increments"] = by_sector
        out["max_scaled_sector_recombination"] = mp.nstr(residual, 12)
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
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--null-pair",
        action="store_true",
        help="contract the 646 new tensors in sectors 92 and 156",
    )
    group.add_argument(
        "--sector149",
        action="store_true",
        help="contract the 366 remaining massive daughters",
    )
    args = parser.parse_args()
    run(args.scalars, args.output, args.null_pair, args.sector149)
