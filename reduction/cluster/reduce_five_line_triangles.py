"""Eliminate the three five-line triangle sectors of both native H11 singlets."""

import argparse
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path
from time import perf_counter

from reduce_shared_triangle_chain import eliminate, pack, start_weights
from shared_nonplanar_requests import mask
from shared_triangle_chain import (
    FIVE,
    SIX,
    F,
    chain,
    load_sources,
    path_denominator,
    read_gzip,
)

PREVIOUS = F / "two-loop-gg-d0937-d0496-shared-triangle-chain.json.gz"
MATRIX_SCHEMA = "pp-tth-triangle-five-to-four-all-invariants-v1"


def write_gzip(path, obj):
    raw = (json.dumps(obj, separators=(",", ":")) + "\n").encode()
    path.write_bytes(gzip.compress(raw, mtime=0))
    return hashlib.sha256(raw).hexdigest()


def demand(sources, chart, meta, previous):
    if previous["sources"] != meta or previous["chart"] != chart:
        raise ValueError("different higher-sector projections or native chart")
    incoming = {tuple(w) for w, *_ in previous["five_line_weights_after_95_159_221"]}
    targets, counts = {}, {}
    for m in FIVE:
        parents = {w for w in incoming if mask(w) == m}
        direct = [{w for w in g if mask(w) == m} for g in sources]
        targets[m] = sorted(parents.union(*direct))
        counts[m] = {
            "from_six_lines": len(parents),
            "direct_only_by_flavour_nl0_nl1": [len(s - parents) for s in direct],
            "union_by_flavour_nl0_nl1": [len(s | parents) for s in direct],
        }
    return {
        "schema": "ttH-shared-five-line-triangle-demand-v1",
        "chart": chart,
        "targets": targets,
        "counts": counts,
    }


def project(path):
    start = perf_counter()
    sources, chart, upper, meta = load_sources()
    loaded = perf_counter()
    eqs, daughters, counts = chain(sources, chart, upper, (223, *SIX, *FIVE))
    roots = path_denominator(eqs)
    final = set.union(*(daughters[m] for m in FIVE))
    seeds = {w for w, _ in eqs}
    prepared = perf_counter()
    # Only the direct five-line inputs and their selected ancestors contribute.
    # Direct four-line terms were previously integrated and are kept separate.
    weights = start_weights(sources, seeds, roots)
    divisions = eliminate(weights, eqs, final | seeds)
    rows = pack(weights, final, roots)
    built = perf_counter()
    census = json.loads((F / "two-loop-gg-d0937-d0496-scaleless.json").read_bytes())
    zero = {row["mask"] for row in census["sectors"] if row["scaleless_reason"]}
    if (
        {mask(w) for w in daughters[31]} != {23, 29, 30}
        or 29 not in zero
        or any(mask(w) in (23, 30) for m in FIVE if m != 31 for w in daughters[m])
    ):
        raise ValueError("the two massless four-line classes do not isolate sector 31")
    pole = next(i for i, (r, _) in enumerate(roots) if r == 0)
    obj = {
        "schema": "ttH-shared-four-line-weights-from-five-line-triangles-v1",
        "scope": "Bare 500 GeV H11 singlet with one massive top. Induced four-line weights from all direct five-line terms in masks 31,93,157 plus the upper, 223, 95,159,221 feed-down. Direct four-line contributions are separate.",
        "chart": chart,
        "sources": meta,
        "flavours": ["n_l^0", "n_l^1"],
        "epsilon_factors_constant_then_linear": [
            [-r.numerator, r.denominator] for r, _ in roots
        ],
        "row_encoding": [
            "integral",
            "denominator factor powers",
            "n_l^0 [Re,Im]",
            "n_l^1 [Re,Im]",
        ],
        "component_encoding": "[positive integer scale, ascending integer numerator] divided by the product of the row factors",
        "scaleless_daughter_sectors": sorted(zero & {mask(w) for w in final}),
        "four_line_induced": rows,
    }
    sha = write_gzip(path, obj)
    return {
        "logical_sha256": sha,
        "source_and_routing_seconds": loaded - start,
        "common_equation_and_bound_seconds": prepared - loaded,
        "exact_projected_elimination_and_packing_seconds": built - prepared,
        "serialize_and_compress_seconds": perf_counter() - built,
        "nonzero_polynomial_divisions": divisions,
        "counts": counts,
        "four_line_labels_by_mask": dict(sorted(Counter(map(mask, final)).items())),
        "weight_poles_by_mask": {
            m: dict(
                sorted(Counter(r[1][pole] for r in rows if mask(r[0]) == m).items())
            )
            for m in sorted(set(map(mask, final)))
        },
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=("demand", "pack-matrix", "project"))
    p.add_argument("output", type=Path)
    p.add_argument("--rust-report", type=Path)
    args = p.parse_args()
    start = perf_counter()
    if args.mode == "demand":
        sources, chart, _, meta = load_sources()
        doc = demand(sources, chart, meta, read_gzip(PREVIOUS)[0])
        args.output.write_text(json.dumps(doc, separators=(",", ":")) + "\n")
        receipt = {"projected_demands": doc["counts"]}
    elif args.mode == "pack-matrix":
        if not args.rust_report:
            p.error("pack-matrix requires --rust-report")
        doc = json.loads(args.rust_report.read_bytes())
        if doc["schema"] != MATRIX_SCHEMA or sorted(map(int, doc["tables"])) != list(
            FIVE
        ):
            raise ValueError("unexpected Rust five-line scalar matrices")
        receipt = {
            "checks": doc["checks"],
            "rust_seconds": doc["seconds"],
            "logical_sha256": write_gzip(
                args.output, {"schema": MATRIX_SCHEMA, "tables": doc["tables"]}
            ),
        }
    else:
        receipt = project(args.output)
    print(
        json.dumps(
            {**receipt, "in_process_including_io_seconds": perf_counter() - start},
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
