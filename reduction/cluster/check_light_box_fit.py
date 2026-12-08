"""Measure the two-orientation fit sensitivity and compare sector 31 with its two T1 boundary transports."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import mpmath as mp
from evaluate_massless_five_line import (
    CANONICAL,
    MASKS,
    boundary_data,
    canonical_jets,
    collect,
    gamma_contraction,
    outer_geometry,
)
from light_box_born import born_projectors
from light_box_direct import fixture, low_sector_kernels
from project_light_box_helicities import integrated, physical, project_native
from project_light_box_pair import IDS, ORDERS, sum_numerators
from reduce_shared_triangle_chain import ZERO, eliminate, pack, start_weights
from shared_nonplanar_requests import mask
from shared_triangle_chain import (
    FIVE,
    ROOT,
    SIX,
    chain,
    load_sources,
    native_weights,
    path_denominator,
)
from sunset_integrals import number


def compare_transports(weights, roots, labels, expected, endpoint):
    massless = fixture("massless-five-line-sector-31.json.gz")["points"]["500_GeV"]
    ratios = {tuple(w): v for w, v in massless["scalar_ratios_to_unit"]}
    rows = pack(
        weights,
        {
            w
            for w in labels
            if mask(w) in MASKS and any(v != ZERO for v in weights.get(w, ()))
        },
        roots,
    )
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    bank = {
        entry["published_row"]: entry["coefficients"] for entry in endpoint["canonical"]
    }
    res = {b: [mp.mpc(0) for _ in ORDERS] for b in ("s4", "s0")}
    errors = {b: [mp.mpf(0) for _ in ORDERS] for b in res}
    phases = [mp.expj(2 * mp.pi * (i + mp.mpf(".13")) / 28) for i in range(28)]
    s = Q(endpoint["native_event"]["coordinates"][1])
    analytic = [mp.mpc(0) for _ in ORDERS]
    for sector in MASKS:
        parts = collect(
            [r for r in rows if mask(r[0]) == sector],
            factors,
            ratios,
            component_count=2,
        )
        q = canonical_jets(parts)
        for i, v in enumerate(
            gamma_contraction(sector, s, parts, mp.mpf(".00032"), phases)
        ):
            analytic[i] += v
        row, sign = CANONICAL[
            outer_geometry([i for i in range(8) if sector & (1 << i)])
        ]
        for b, series in res.items():
            z, err = boundary_data(bank[row], b)
            for i, n in enumerate(ORDERS):
                for j, (val, uncertainty) in enumerate(zip(z, err, strict=True)):
                    c = sign * mp.mpc(*(number(p.get(n - j, 0)) for p in q))
                    series[i] += c * val
                    errors[b][i] += abs(c) * uncertainty
    out = {}
    reference = [mp.mpc(*v) for v in expected]
    rounding = [abs(v - r) for v, r in zip(analytic, reference, strict=True)]
    if any(
        g > mp.mpf("1e-37") * max(1, abs(v))
        for g, v in zip(rounding, analytic, strict=True)
    ):
        raise ValueError(
            "stored sector-31 Gamma result differs beyond its serialization precision"
        )
    for b, sums in res.items():
        precise = [abs(v - a) for v, a in zip(sums, analytic, strict=True)]
        if any(
            g > e + mp.mpf("1e-68") * max(1, abs(v))
            for g, e, v in zip(precise, errors[b], analytic, strict=True)
        ):
            raise ValueError(
                "transported sector 31 differs from the unrounded Gamma result"
            )
        out[b] = {
            "absolute_differences": [
                mp.nstr(abs(v - r), 14) for v, r in zip(sums, reference, strict=True)
            ],
            "absolute_differences_from_unrounded_Gamma": [
                mp.nstr(x, 14) for x in precise
            ],
            "stored_Gamma_roundoff": [mp.nstr(x, 14) for x in rounding],
            "propagated_T1_errors_L1": [mp.nstr(x, 14) for x in errors[b]],
        }
    return out


def verify(directory, signed_path):
    start = perf_counter()
    mp.mp.dps = 82
    signed = json.loads(signed_path.read_bytes())
    _, chart, upper, _ = load_sources((("d0937", "n_l^1"),))
    direct = fixture("light-box-born.json")
    _, born, _ = born_projectors(direct["point"], direct)
    mt = direct["point"]["top_mass_GeV"]
    delta, total = {}, {}
    for h, projection in enumerate(born):
        pair = []
        for name, identity in zip(("D0937", "D0939"), IDS, strict=True):
            raw = json.loads((directory / f"{name}-h{h}.json").read_bytes())
            if (
                raw["helicity_index"],
                raw["ordered_colour_index"],
                raw["exact_kinematic_chart"],
                raw["native_id"],
            ) != (h, 2, chart, identity):
                raise ValueError("wrong helicity, colour, event or graph")
            weights = native_weights(raw)
            if any(any(any(p) for p in group[2:]) for group in weights.values()):
                raise ValueError("source violates the affine spin certificate")
            pair.append({w: group[:2] for w, group in weights.items()})
        if pair[0].keys() != pair[1].keys():
            raise ValueError("different supports")
        opposite = tuple(-v for v in projection)
        delta = sum_numerators(
            delta, project_native(pair, [opposite, projection], pair[0].keys())
        )
        total = sum_numerators(
            total, project_native(pair, [projection, projection], pair[0].keys())
        )
        if h == 11:
            fixed = sum_numerators(*pair)
            fixed_delta = project_native(pair, [(-1, 0), (1, 0)], pair[0].keys())
    decoded = perf_counter()
    projections = {
        "H11_sum": fixed,
        "H11_difference": fixed_delta,
        "Born_sum": total,
        "Born_difference": delta,
    }
    equations, ds, _ = chain(projections.values(), chart, upper, (223, *SIX, *FIVE))
    roots = path_denominator(equations)
    t1 = fixture("shared-five-line-T1-physical.json")["points"]["500_GeV"]
    words_t1 = {tuple(r["word"]) for r in t1["two_boundary_scalar_integrals"]}
    seeds = {w for w, _ in equations}
    labels = set.union(*(ds[m] for m in FIVE)) | words_t1
    zeros, kernels = low_sector_kernels(chart)
    file = ROOT / "benchmarks/two-loop-D0937-planar-daughters.json"
    massless = fixture("massless-five-line-sector-31.json.gz")["points"]["500_GeV"]
    if (
        hashlib.sha256(file.read_bytes()).hexdigest()
        != massless["two_boundary_file_sha256"]
    ):
        raise ValueError("T1 source hashes differ")
    endpoint = json.loads(file.read_bytes())
    record = {}
    for name, source in projections.items():
        weights = start_weights([source], seeds | words_t1, roots)
        eliminate(weights, equations, seeds | labels)
        result = integrated(source, weights, roots, labels, zeros, kernels, chart, t1)
        analytic = result["selected_higher"]["sector31"]
        comparison = compare_transports(weights, roots, labels, analytic, endpoint)
        if (
            name == "H11_sum"
            and result["total"] != signed["all_helicity_singlets"][11]["total"]
        ):
            raise ValueError("reassembled H11 sum differs")
        if (
            name == "Born_sum"
            and result["total"] != signed["born_projected_before_IBP"]["total"]
        ):
            raise ValueError("reassembled Born projection differs")
        row = {"sector31_T1": comparison, "raw_complex_total": result["total"]}
        if name.startswith("Born"):
            boundaries = {}
            for b, raw in result["total"].items():
                re = physical(raw, mt)
                finite = mp.fsum(
                    x * (2 * mp.euler) ** (-n) / mp.factorial(-n)
                    for x, n in zip(re, ORDERS, strict=True)
                )
                boundaries[b] = {
                    "twice_real_raw_measure_GeV_minus2": [mp.nstr(x, 22) for x in re],
                    "finite_with_exp_2gammaE_epsilon_GeV_minus2": mp.nstr(finite, 22),
                }
            row.update(boundaries["s4"])
            row["physical_by_boundary"] = boundaries
        record[name] = row
    return {
        "orientation_difference": "D0939 minus D0937, equal to the pair sum minus twice D0937. Shared numerator fit error is not bounded by this comparison.",
        "point": chart,
        "orders": ORDERS,
        "data": record,
    }, {
        "read_and_project_native_32_sources_seconds": decoded - start,
        "reduce_contract_and_compare_seconds": perf_counter() - decoded,
        "driver_seconds_before_writing": perf_counter() - start,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("native_scalar_directory", type=Path)
    p.add_argument("all_spin_result", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    doc, timings = verify(a.native_scalar_directory, a.all_spin_result)
    a.output.write_text(json.dumps(doc, indent=2) + "\n")
    print(json.dumps(timings, indent=2))
