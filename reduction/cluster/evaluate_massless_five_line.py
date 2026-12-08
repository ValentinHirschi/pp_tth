"""Contract the complete sector-31 projection into two massless scalar master integrals."""

import argparse
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from time import perf_counter

import mpmath as mp
from evaluate_massless_four_line import iterated_scalar, outer_geometry
from evaluate_shared_five_masters import boundary_data
from evaluate_three_line_sunsets import POINTS, text_pair
from four_line_moments import factor_polynomial
from massless_triangle_daughters import MasslessDaughters
from reduce_five_line_triangles import write_gzip
from reduce_shared_triangle_chain import convolve, eliminate, pack, start_weights
from shared_nonplanar_requests import mask
from shared_triangle_chain import chain, load_sources, path_denominator, read_gzip
from sunset_integrals import number
from verify_massless_four_published import CANONICAL
from verify_shared_triangle_chain import value

MASKS = (23, 30)
ORDERS = tuple(range(-4, 1))


def monic_product(factors):
    return factor_polynomial(tuple(sorted((r, n) for r, n in factors.items() if n)))


def collect(rows, factors, ratios, component_count=4):
    """Collect exact Re/Im coefficients of a single scalar before evaluating it."""
    pieces = []
    envelope = Counter()
    for w, powers, *components in rows:
        rule = ratios[tuple(w)]
        if not rule:
            continue
        roots = Counter(
            {Q(-a, b): n for (a, b), n in zip(factors, powers, strict=True) if n}
        )
        roots.update({Q(r): n for r, n in rule["epsilon_denominator_roots"]})
        scale = prod(b**n for (_, b), n in zip(factors, powers, strict=True))
        pieces.append(
            (roots, tuple(map(Q, rule["epsilon_numerator"])), scale, components)
        )
        envelope |= roots
    outputs = [[] for _ in range(component_count)]
    for roots, scalar, scale, components in pieces:
        common = convolve(scalar, monic_product(envelope - roots))
        for dest, (d, p) in zip(
            outputs, (c for g in components for c in g), strict=True
        ):
            poly = convolve(p, common)
            dest.extend([Q(0)] * max(0, len(poly) - len(dest)))
            for i, v in enumerate(poly):
                dest[i] += Q(v, d * scale)
    den = monic_product(envelope)
    return [(p, den) for p in outputs]


def laurent(p, d, max_order):
    pole = next(i for i, v in enumerate(d) if v)
    den = d[pole:]
    q = []
    for i in range(max_order + pole + 1):
        v = p[i] if i < len(p) else 0
        q.append(
            Q(
                v - sum(den[j] * q[i - j] for j in range(1, min(i + 1, len(den)))),
                den[0],
            )
        )
    return {i - pole: v for i, v in enumerate(q) if v}


def canonical_jets(parts):
    # The published canonical masters include epsilon²(1-2epsilon)(1-3epsilon).
    jets = [laurent(p, convolve(d, (0, 0, 1, -5, 6)), 0) for p, d in parts]
    if any(n < ORDERS[0] for jet in jets for n in jet):
        raise ValueError("sector 31 needs canonical master weights above four")
    return jets


def direct_five_weights(sources, chart):
    subset = [{w: cs for w, cs in g.items() if mask(w) == 31} for g in sources]
    eq, ds, _ = chain(subset, chart, [], (31,))
    roots = path_denominator(eq)
    seeds = {w for w, _ in eq}
    lower = ds[31]
    ws = start_weights(subset, seeds, roots)
    eliminate(ws, eq, seeds | lower)
    return pack(ws, lower, roots), [[-r.numerator, r.denominator] for r, _ in roots]


def gamma_contraction(m, s, parts, radius, phases):
    geom = outer_geometry([i for i in range(8) if m & (1 << i)])
    polynomials = [(tuple(map(number, p)), tuple(map(number, d))) for p, d in parts]
    nodes = []
    for phase in phases:
        e = radius * phase
        re, im = (value(p, e) / value(d, e) for p, d in polynomials)
        nodes.append((re + mp.j * im) * iterated_scalar(geom, number(s), e))
    return [
        sum(z * ph ** (-n) for z, ph in zip(nodes, phases, strict=True))
        / (len(phases) * radius**n)
        for n in ORDERS
    ]


def signed(aggregate, endpoint):
    s = Q(endpoint["native_event"]["coordinates"][1])
    canonical = {r["published_row"]: r["coefficients"] for r in endpoint["canonical"]}
    phases = [mp.expj(2 * mp.pi * (j + mp.mpf(".13")) / 28) for j in range(28)]
    radius = mp.mpf(".00032")
    result = {}
    for i, flavour in enumerate(("n_l^0", "n_l^1")):
        routes = {}
        for mode, per_mask in aggregate.items():
            analytic = [mp.mpc(0) for _ in ORDERS]
            physical = {b: [mp.mpc(0) for _ in ORDERS] for b in ("s4", "s0")}
            errors = {b: [mp.mpf(0) for _ in ORDERS] for b in physical}
            leading = {}
            for m, cols in per_mask.items():
                parts = cols[2 * i : 2 * i + 2]
                geom = outer_geometry([j for j in range(8) if m & (1 << j)])
                row, sign = CANONICAL[geom]
                jets = canonical_jets(parts)
                lowest = min(set(jets[0]) | set(jets[1]), default=0)
                leading[m] = lowest
                for k, z in enumerate(gamma_contraction(m, s, parts, radius, phases)):
                    analytic[k] += z
                for b, transported in physical.items():
                    z, err = boundary_data(canonical[row], b)
                    for k, n in enumerate(ORDERS):
                        for weight, v in enumerate(z):
                            c = sign * mp.mpc(
                                *(number(jet.get(n - weight, 0)) for jet in jets)
                            )
                            transported[k] += c * v
                            errors[b][k] += abs(c) * err[weight]
            for b, transported in physical.items():
                for n, a, v, err in zip(
                    ORDERS, analytic, transported, errors[b], strict=True
                ):
                    if abs(a - v) > err + mp.mpf("1e-68") * max(1, abs(a)):
                        raise ValueError(
                            f"two-master Gamma and {b} at epsilon^{n} for {mode}, {flavour}: {mp.nstr(a, 17)}, {mp.nstr(v, 17)}, error {mp.nstr(err, 5)}, difference {mp.nstr(abs(a - v), 5)}"
                        )
            routes[mode] = (analytic, physical, errors, leading)
        full, phys, errs, leading = routes["recombined"]
        direct = routes["direct"][0]
        result[flavour] = {
            "analytic_Gamma": list(map(text_pair, full)),
            "native_five_line_only": list(map(text_pair, direct)),
            "higher_sector_feed_down": [
                text_pair(a - b) for a, b in zip(full, direct, strict=True)
            ],
            "lowest_canonical_coefficient_power_by_mask": leading,
            "transported": {
                b: {
                    "signed": list(map(text_pair, phys[b])),
                    "absolute_difference_from_Gamma": [
                        mp.nstr(abs(a - v), 14)
                        for a, v in zip(full, phys[b], strict=True)
                    ],
                    "propagated_master_error_L1": [mp.nstr(e, 14) for e in errs[b]],
                }
                for b in phys
            },
        }
    return result


def calculate(weights, output):
    mp.mp.dps = 100
    start = perf_counter()
    doc, _ = read_gzip(weights)
    sources, chart, _, meta = load_sources()
    if (
        doc["sources"] != meta
        or doc["chart"] != chart
        or doc["scaleless_daughter_sectors"] != [29]
    ):
        raise ValueError("wrong source files, event or scaleless daughter")
    direct, direct_factors = direct_five_weights(sources, chart)
    rows = doc["four_line_induced"]
    factors = doc["epsilon_factors_constant_then_linear"]
    timings = {
        "read_sources_and_prepare_native_only_weights_seconds": perf_counter() - start
    }
    points = {}
    for name, path in POINTS:
        raw = path.read_bytes()
        endpoint = json.loads(raw)
        coords = tuple(map(Q, endpoint["native_event"]["coordinates"]))
        if (name == "500_GeV" and tuple(map(Q, chart)) != coords) or (
            name == "fixed_mass_paper1" and coords[0] != Q(1562500, 3003289)
        ):
            raise ValueError("inconsistent physical mass or endpoint")
        if [src["source"] for src in endpoint["sources"]] != ["s4", "s0"] or not all(
            src["all_physical_destination_sheets_checked"]
            for src in endpoint["sources"]
        ):
            raise ValueError("unverified canonical transport")
        t = perf_counter()
        ratios = {}
        groups = {}
        for m in MASKS:
            loop = MasslessDaughters(m, coords)
            groups[m] = [r for r in rows if mask(r[0]) == m]
            for w, *_ in groups[m]:
                ratios[tuple(w)] = loop.reduction(w)
        timings[name + "_scalar_point_seconds"] = perf_counter() - t
        p = {
            "chart": list(map(str, coords)),
            "two_boundary_file_sha256": hashlib.sha256(raw).hexdigest(),
            "scalar_ratios_to_unit": [[w, rule] for w, rule in sorted(ratios.items())],
        }
        if name == "500_GeV":
            t = perf_counter()
            ag = {
                "recombined": {m: collect(groups[m], factors, ratios) for m in MASKS},
                "direct": {
                    m: collect(
                        [r for r in direct if mask(r[0]) == m], direct_factors, ratios
                    )
                    for m in MASKS
                },
            }
            p["signed_recombined_rational_multipliers_nl0_Re_Im_nl1_Re_Im"] = {
                m: [[list(map(str, num)), list(map(str, den))] for num, den in col]
                for m, col in ag["recombined"].items()
            }
            timings["exact_collection_onto_two_scalar_corners_seconds"] = (
                perf_counter() - t
            )
            t = perf_counter()
            p["signed"] = signed(ag, endpoint)
            timings["Gamma_and_two_boundary_signed_contractions_seconds"] = (
                perf_counter() - t
            )
        points[name] = p
    result = {
        "schema": "ttH-shared-single-scale-five-line-sector31-v1",
        "scope": "Complete native five-line sector 31 of the two archived bare 500 GeV H11 singlet projections after the specified upper and triangle substitutions. Only the scalar ratios are transported to fixed-mass paper1.",
        "measure": endpoint["measure"],
        "orders": ORDERS,
        "sources": meta,
        "points": points,
    }
    t = perf_counter()
    sha = write_gzip(output, result)
    return {
        **timings,
        "logical_sha256": sha,
        "output_seconds": perf_counter() - t,
        "in_process_including_output_seconds": perf_counter() - start,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("weights", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    print(json.dumps(calculate(a.weights, a.output), indent=2))
