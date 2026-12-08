"""Check or regenerate the fourth-order pole of each native word of the D0409 edge-9 source."""

import argparse
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from itertools import permutations, product
from math import prod
from pathlib import Path

from replay_d0409_deep import check_fit, read, verify
from verify_d0409_scaleless import dot, external_gram

CORNER = (1,) * 8 + (0,) * 3


def source_words(bench):
    # The inner momentum occurs in three fermion slashes. After fixing the
    # other seven propagators, the numerator is cubic in D5 and the three ISPs.
    words = set()
    for degree in product(range(4), repeat=4):
        if sum(degree) <= 3:
            d5, x, y, z = degree
            words.add((1, 1, 1, 1, 1 - d5, 1, 1, 1, -x, -y, -z))
    native = set()
    for label in ("scalar-requests", "D5-contacts"):
        for row in read(bench / f"two-loop-D0409-{label}.json")["rows"]:
            if any(c for pair in row["epsilon_coefficients"] for c in pair):
                native.add(tuple(row["powers"]))
    if native != words:
        raise ValueError(
            "the measured support differs from the 35 possible cubic monomials"
        )
    return sorted(words, key=lambda k: (k != CORNER, k))


def quartic(coefficient):
    numerator = list(map(Q, coefficient["numerator"]))
    first = next((i for i, c in enumerate(numerator) if c), None)
    if first is None:
        return Q(0)
    denominator = list(map(Q, coefficient["denominator"]))
    start = next(i for i, c in enumerate(denominator) if c)
    if first - start < -4:
        raise ValueError(
            "a canonical coefficient needs a master above weight zero for the fourth-order pole"
        )
    return numerator[first] / denominator[start] if first - start == -4 else Q(0)


def slash_zero(graph, numerator):
    edges = [e for e in graph["native_graph"]["edges"] if not e["external"]]
    light = [e for e in edges if e["loops"][1]]
    if (
        [e["edge"] for e in light] != [9, 10, 11]
        or any(not e["massless"] or abs(e["pdg"]) != 1 for e in light)
        or light[0]["loops"] != [0, 1]
        or any(light[0]["shift"])
    ):
        raise ValueError(
            "the native light loop must contain the three specified massless fermion slashes"
        )
    if numerator["isp_constants"] != [0, 0, 0] or numerator["isp_forms"] != [
        [int(i == j) for i in range(11)] for j in (8, 9, 10)
    ]:
        raise ValueError("expected three unshifted inner scalar products")
    chart = graph["physical_point"]["coordinates"]
    gram = external_gram(chart)
    # det G != 0 lets us prescribe all four longitudinal components. Choose
    # a complex transverse component to make k²=0 in dimension at least five.
    det = sum(
        (-1) ** sum(i > j for pos, i in enumerate(p) for j in p[pos + 1 :])
        * prod(gram[a][p[a]] for a in range(4))
        for p in permutations(range(4))
    )
    if not det:
        raise ValueError("the physical external Gram matrix is singular")
    _, s, _, t14, _, t24 = map(Q, chart)
    k_products = [0, -s, 0, t14 + t24 - 2]
    for edge in edges:
        a, _ = edge["loops"]
        r = edge["shift"]
        den = (
            a * sum(v * w for v, w in zip(r, k_products))
            + dot(r, r, gram)
            - int(not edge["massless"])
        )
        if den:
            raise ValueError(f"the proposed l=0 cut misses native edge {edge['edge']}")
    return {
        "two_k_dot_p1_p2_t_tbar": list(map(str, k_products)),
        "external_gram_determinant": str(det),
    }


def check_certificate(root, certificate):
    bench = root / "benchmarks"
    fx = root / "reduction/fixtures"
    keys = source_words(bench)
    rows = certificate["unit_sources"]
    if [tuple(r["powers"]) for r in rows] != keys or len(keys) != 35:
        raise ValueError("incomplete unit source maps")
    corner = rows[0]
    response = Q(corner["quartic_pole"])
    if not response or any(
        r["canonical_quartic_coefficients"] or Q(r["quartic_pole"]) for r in rows[1:]
    ):
        raise ValueError(
            "a fourth-order canonical coefficient survives outside the rank-zero word"
        )
    if (
        certificate["held_out_prime"],
        certificate["held_out_epsilon"],
        certificate["raw_component_checks"],
    ) != (1300000003, "11/37", 684):
        raise ValueError("incomplete set of ordinary field controls")
    g = read(fx / "two-loop-gg-d0409-source.json")
    n = read(bench / "two-loop-D0409-uncut-scalar-numerator.json.gz")
    if certificate["l_zero_cut"] != slash_zero(g, n):
        raise ValueError("different physical l=0 cut")
    original = read(bench / "two-loop-D0409-scalar-requests.json")["rows"]
    affine = read(bench / "two-loop-D0409-spin-dimension-bound.json")["top"]["rows"]

    def coefficient_at_corner(table):
        return [
            Q(x)
            for x in next(r for r in table if tuple(r["powers"]) == CORNER)[
                "epsilon_coefficients"
            ][0]
        ]

    old, new = coefficient_at_corner(original), coefficient_at_corner(affine)
    fits = read(fx / "two-loop-gg-d0409-complete-e9-ordinary.json.gz")
    for label, c in [
        ("pinned_canonical", old),
        ("difference_canonical", [v - u for u, v in zip(old, new)]),
    ]:
        fit = fits[label]
        if [Q(x) for x in fit["exact_quartic_pole"]["exact"]] != [
            response * x for x in c
        ]:
            raise ValueError(
                "the rank-zero word does not account for the archived fourth-order pole"
            )
        if len(fit["canonical"]) != 19:
            raise ValueError("incomplete canonical basis")
        for master in fit["canonical"]:
            weight = Q(
                corner["canonical_quartic_coefficients"].get(str(master["T2_row"]), 0)
            )
            if [quartic(x) for x in master["coefficient"]] != [weight * x for x in c]:
                raise ValueError(
                    "the rank-zero response differs on an individual canonical master"
                )
    return {
        "native_unit_sources": len(rows),
        "physical_e9_quartic": ["0", "0"],
        "checked_dyadic_master_components": 76,
    }


def regenerate(root, outer, ordinary, output, workers):
    bench = root / "benchmarks"
    fx = root / "reduction/fixtures"
    bins = Path(
        os.environ.get("D0409_BIN_DIR", root / "reduction/target/release/examples")
    )
    basis = Path(os.environ["T2_BASIS"])
    weight_zero = Path(os.environ["T1_WEIGHT0"])
    output.mkdir(parents=True, exist_ok=True)
    keys = source_words(bench)
    assembly = read(outer)
    indexed = {tuple(r["source_powers"]): r for r in assembly["rows"]}
    template = read(ordinary / "pinned/physical-edge10.json")
    full = {tuple(r["powers"]) for r in template["terms"]}
    graph = read(fx / "two-loop-gg-d0409-source.json")
    plan = read(ordinary / "new-plan.json")
    scalar_header = {k: assembly[k] for k in ("schema", "graph", "event")}
    zero = {"numerator": [], "denominator": ["1"]}

    def save(file, obj):
        file.write_text(json.dumps(obj, separators=(",", ":")) + "\n")

    def run(args, log):
        with log.open("w") as target:
            subprocess.run(args, stdout=target, stderr=subprocess.STDOUT, check=True)

    for i, key in enumerate(keys):
        src = indexed[key]
        directory = output / f"word-{i:02}"
        directory.mkdir(exist_ok=True)
        terms = [
            {
                "powers": p,
                "real_numerator": v,
                "imaginary_numerator": [],
                "denominator": src["denominator"],
            }
            for p, v in src["terms"]
        ]
        file = directory / "fractional.json"
        save(file, dict(scalar_header, terms=terms))
        run(
            [
                bins / "d0409_t2_input",
                file,
                bench / "two-loop-eight-line-classification.json",
                directory,
            ],
            directory / "input.log",
        )

    def pair(i):
        directory = output / f"pair-{i // 2:02}"
        directory.mkdir(exist_ok=True)
        indices = range(i, min(i + 2, len(keys)))
        for dot_edge in ("edge10", "edge11"):
            cols = []
            hashes = []
            for j in indices:
                item = read(output / f"word-{j:02}" / f"physical-{dot_edge}.json")
                hashes.append(item["fractional_input_blake3"])
                if item["witness"] != template["witness"]:
                    raise ValueError("different T2 route")
                lane = {
                    tuple(r["powers"]): r["coefficient"][0]
                    for r in item["terms"]
                    if r["coefficient"][0]["numerator"]
                }
                if not lane.keys() <= full:
                    raise ValueError("unit source outside the ordinary plan")
                cols.append(lane)
            if len(cols) == 1:
                cols.append({})
            packed = dict(
                template,
                source_fractional_blake3_by_component=hashes,
                name=f"unit-pair-{dot_edge}",
            )
            packed.pop("fractional_input_blake3")
            packed["terms"] = [
                {"powers": k, "coefficient": [col.get(k, zero) for col in cols]}
                for k in sorted(full)
            ]
            save(directory / f"{dot_edge}.json", packed)
        fit_file = directory / "fit.json"
        canonical = directory / "canonical.json"
        run(
            [
                bins / "d0409_deep",
                "fit",
                directory / "edge10.json",
                ordinary / "new-plan.json",
                "768",
                fit_file,
            ],
            directory / "fit.log",
        )
        run(
            [
                bins / "d0409_t2_value",
                "project",
                fit_file,
                ordinary / "new-mu-fit.json",
                directory / "edge10.json",
                bench / "two-loop-D0409-matched-masters.json",
                bench / "two-loop-D0409-subsector-roots.json",
                basis,
                weight_zero,
                canonical,
            ],
            directory / "canonical.log",
        )
        fit = read(fit_file)
        probe = verify(
            graph,
            read(directory / "edge11.json"),
            plan,
            1300000003,
            "11/37",
            reverse=True,
        )
        check_fit(probe, fit, require_unused_prime=True)
        if probe["verified_exact_regulator_coefficients"] != 38:
            raise ValueError("incomplete unit-pair fit")
        bank = read(canonical)
        if sorted(r["T2_row"] for r in bank["canonical"]) != list(range(1, 20)):
            raise ValueError(
                "incomplete canonical response to a native unit-source pair"
            )
        rows = []
        for component, j in enumerate(indices):
            leading = {
                str(r["T2_row"]): q
                for r in bank["canonical"]
                if (q := quartic(r["coefficient"][component]))
            }
            rows.append(
                {
                    "powers": list(keys[j]),
                    "canonical_quartic_coefficients": {
                        k: str(q) for k, q in leading.items()
                    },
                    "quartic_pole": bank["exact_quartic_pole"]["exact"][component],
                }
            )
        return rows, len(fit["primes"])

    with ThreadPoolExecutor(max_workers=workers) as pool:
        pairs = list(pool.map(pair, range(0, len(keys), 2)))
    n = read(bench / "two-loop-D0409-uncut-scalar-numerator.json.gz")
    return {
        "l_zero_cut": slash_zero(graph, n),
        "unit_sources": [r for rows, _ in pairs for r in rows],
        "lifting_primes_per_pair": [count for _, count in pairs],
        "held_out_prime": 1300000003,
        "held_out_epsilon": "11/37",
        "raw_component_checks": len(pairs) * 38,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, default=Path(__file__).resolve().parents[2]
    )
    parser.add_argument(
        "--regenerate",
        nargs=3,
        type=Path,
        metavar=("FRACTIONAL_BASIS", "ORDINARY_REPLAY", "OUTPUT"),
    )
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    certificate = read(
        args.root / "reduction/fixtures/two-loop-gg-d0409-e9-quartic-map.json"
    )
    if (
        args.regenerate
        and regenerate(args.root, *args.regenerate, args.jobs) != certificate
    ):
        sys.exit("the regenerated quartic map differs from the archived certificate")
    print(json.dumps(check_certificate(args.root, certificate), indent=2))
