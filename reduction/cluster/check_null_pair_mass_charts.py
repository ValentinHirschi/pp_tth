"""Evaluate the 500 GeV tensors at exact rational masses and measure the effect of the archived event mass."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import mpmath as mp
from build_massless_four_line import inputs
from evaluate_massless_four_line import jet_mul
from evaluate_three_line_sunsets import text_pair
from null_pair_tensor import point
from sunset_integrals import number
from three_line_sunsets import F
from verify_three_line_sunsets import relative


def evaluate(output):
    start = perf_counter()
    table_raw = gzip.decompress(
        (F / "two-loop-gg-null-pair-complete.json.gz").read_bytes()
    )
    table = json.loads(table_raw)
    reference = json.loads(
        (F / "two-loop-gg-null-pair-complete-physical.json").read_bytes()
    )
    sha = hashlib.sha256(table_raw).hexdigest()
    if reference["uncompressed_table_sha256"] != sha:
        raise ValueError("source table and physical reference disagree")
    record = reference["points"]["500_GeV"]
    event_mass, *invariants = map(Q, record["chart"])
    exact_mass = Q(125) ** 2 / Q("173.3") ** 2
    if (
        event_mass != Q(2343056035488559, 4503599627370496)
        or Q(reference["points"]["fixed_mass_paper1"]["chart"][0]) != exact_mass
    ):
        raise ValueError("unexpected source mass convention")
    # z(t) is independent of h. All h dependence is polynomial of degree at most two.
    for sector in table["sectors"]:
        if any(Q(endpoint[1]) for endpoint in sector["z_endpoints"]):
            raise ValueError("a scalar virtuality depends on h")
        if any(
            kin.count(0) > 2
            for row in sector["rows"]
            for _, _, _, kin, _ in row["cells"]
        ):
            raise ValueError("quadratic Higgs-mass interpolation would be insufficient")
    graphs, _ = inputs({s["mask"] for s in table["sectors"]})
    mp.mp.dps = 78
    radius = mp.mpf(".00045")
    phases = [mp.exp(2j * mp.pi * k / 20) for k in range(20)]
    eps = [radius * p for p in phases]

    def at(h):
        return point(table, (h, *invariants), eps, phases, radius)

    ready = perf_counter()
    fixed = at(exact_mass)
    fixed_done = perf_counter()
    archived = at(event_mass)
    # A well-separated three-point stencil recovers the h derivative and curvature.
    below = at(event_mass - 1)
    above = at(event_mass + 1)
    delta = number(exact_mass - event_mass)
    gaps = {
        w: [x - y for x, y in zip(jet, archived[w], strict=True)]
        for w, jet in fixed.items()
    }
    archived_gap = interp_gap = mp.mpf(0)
    count = 0
    for entry in record["tensors"]:
        w = tuple(entry["word"])
        for i, (orig, got, small) in enumerate(
            zip(archived[w], fixed[w], gaps[w], strict=True)
        ):
            check = (
                delta * (above[w][i] - below[w][i]) / 2
                + delta**2 * (above[w][i] + below[w][i] - 2 * orig) / 2
            )
            archived_gap = max(
                archived_gap, relative(orig, mp.mpc(*entry["laurent"][i]))
            )
            interp_gap = max(interp_gap, abs(check - small) / max(1, abs(got)))
            count += 1
    if count != 864 or archived_gap > mp.mpf("1e-35") or interp_gap > mp.mpf("1e-70"):
        raise ValueError("archive or fixed-mass polynomial prediction failed")
    signed = {}
    for graph, (coords, digest, weights) in graphs.items():
        if list(coords) != record["chart"] or digest != table["graphs"][graph]:
            raise ValueError("signed-weight source or event mismatch")
        shift = [mp.mpc(0)] * 3
        for w, coefficients in weights.items():
            for i, value in enumerate(
                jet_mul([mp.mpc(*coefficients[j]) for j in range(3)], gaps[w])
            ):
                shift[i] += value
        signed[graph] = {
            "archived_weight_sha256": digest,
            "fixed_weight_change": list(map(text_pair, shift)),
        }
    doc = {
        "schema": "ttH-null-pair-exact-rational-mass-500-GeV-v1",
        "scope": "Scalar tensors at exact masses with the five archived 500 GeV invariants. Signed changes below keep the archived numerator weights fixed. A physical graph at the shifted mass would require newly generated weights.",
        "symbolic_table_sha256": sha,
        "five_invariants": list(map(str, invariants)),
        "archived_event_mass_ratio": str(event_mass),
        "physical_rational_mass_ratio": str(exact_mass),
        "difference_in_mass_ratio": str(exact_mass - event_mass),
        "laurent_orders": [-2, -1, 0],
        "fixed_mass_tensors": [
            {"word": w, "laurent": list(map(text_pair, jet))}
            for w, jet in fixed.items()
        ],
        "max_absolute_scalar_change_by_order": [
            mp.nstr(max(abs(v[i]) for v in gaps.values()), 14) for i in range(3)
        ],
        "rows_with_mass_dependence": sum(
            any(0 in c[3] for c in row["cells"])
            for sec in table["sectors"]
            for row in sec["rows"]
        ),
        "fixed_weight_diagnostic": signed,
        "mass_stencil_order_checks": count,
        "mass_stencil_max_scaled_difference": mp.nstr(interp_gap, 12),
        "original_archive_max_scaled_difference": mp.nstr(archived_gap, 12),
    }
    raw = (json.dumps(doc, indent=2) + "\n").encode()
    output.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    return {
        "cold_fixed_mass_point_seconds": fixed_done - ready,
        "scope": "Read existing artifacts, evaluate the exact rational point and the three-point mass stencil, validate the event rows, contract fixed numerator weights and write output.",
        "total_seconds": perf_counter() - start,
        "logical_sha256": hashlib.sha256(raw).hexdigest(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    print(json.dumps(evaluate(parser.parse_args().output), indent=2))
