"""Collect the two native H11 singlets on one five- through eight-line scalar request list."""

import argparse
import gzip
import hashlib
import json
from collections import Counter
from math import isfinite
from pathlib import Path
from struct import Struct
from time import perf_counter

from three_line_sunsets import CHART, EDGES, F, check_routing

SOURCES = (("d0496", "n_l^0"), ("d0937", "n_l^1"))
PACK = Struct(">14d")


def mask(word):
    return sum(1 << i for i, power in enumerate(word[:8]) if power > 0)


def series_bytes(coefficients):
    return PACK.pack(*(value for pair in coefficients for value in pair))


def inputs():
    check_routing()
    census_raw = (F / "two-loop-gg-d0937-d0496-scaleless.json").read_bytes()
    census = json.loads(census_raw)
    sectors = {s["mask"]: s for s in census["sectors"]}
    graphs = {}
    charts = set()
    ids = {}
    for graph, flavour in SOURCES:
        raw = (F / f"two-loop-gg-{graph}-complete-native-physical.json.gz").read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        doc = json.loads(gzip.decompress(raw))
        if (
            digest != census["graphs"][graph]["source_sha256"]
            or tuple(doc["native_edge_order"]) != EDGES
            or (doc["helicity"], doc["colour"]) != (11, 2)
        ):
            raise ValueError(f"unexpected native source for {graph}")
        charts.add(tuple(doc["chart"]))
        ids[flavour] = {
            "graph": graph,
            "native_graph_id": doc["source_graph"],
            "sha256": digest,
        }
        source = doc["exact_uncut"]["uncut_physical_laurent"]
        if (source["min_laurent_order"], source["max_laurent_order"]) != (-2, 4):
            raise ValueError("incompatible Laurent ranges")
        weights = {}
        for indices, series in source["top_and_proper_laurent_weights_binary64"]:
            w = tuple(indices)
            if len(w) != 11 or w in weights or mask(w) not in sectors:
                raise ValueError(f"invalid or repeated scalar word in {graph}")
            if (
                len(series) != 7
                or any(len(pair) != 2 for pair in series)
                or not all(isfinite(x) for pair in series for x in pair)
                or not any(x for pair in series for x in pair)
            ):
                raise ValueError(f"invalid native coefficient series in {graph}")
            weights[w] = series
        counts = Counter(map(mask, weights))
        if any(counts[m] != s["words"][graph] for m, s in sectors.items()):
            raise ValueError(f"word counts disagree with the sector census for {graph}")
        graphs[flavour] = weights
    if len(charts) != 1 or tuple(census["canonical_edges"]) != EDGES:
        raise ValueError("incompatible scalar charts")
    header = {
        "schema": "ttH-shared-H11-singlet-direct-high-sector-requests-v1",
        "scope": "Bare 500 GeV helicity-11 colour singlet, one massive top. Direct words with at least five propagators after removal of certified scaleless sectors, before higher-sector reductions.",
        "chart_coordinates": list(CHART[1:]),
        "chart": list(charts.pop()),
        "native_edge_order": list(EDGES),
        "loop_basis": ["k_can = l_native", "l_can = k_native+p1+p2"],
        "irreducible_scalar_products": ["k_can.pt", "k_can.ptbar", "l_can.p2"],
        "epsilon_orders": list(range(-2, 5)),
        "source": ids,
        "scaleless_census_sha256": hashlib.sha256(census_raw).hexdigest(),
        "row_order": ["scalar_word", *(label for _, label in SOURCES)],
        "weights": "Real and imaginary binary64 pairs at each epsilon order. A null series denotes an absent source word.",
    }
    return graphs, sectors, header


def selected(sectors, word):
    sector = sectors[mask(word)]
    return sector["lines"] >= 5 and not sector["scaleless_reason"]


def build(path, graphs, sectors, header):
    rows = [
        [w, *(graphs[label].get(w) for _, label in SOURCES)]
        for w in sorted(set.union(*(set(src) for src in graphs.values())))
        if selected(sectors, w)
    ]
    data = (
        json.dumps({**header, "rows": rows}, separators=(",", ":"), allow_nan=False)
        + "\n"
    ).encode()
    path.write_bytes(gzip.compress(data, mtime=0))


def verify(path, graphs, sectors, header):
    raw = gzip.decompress(path.read_bytes())
    return {
        **verify_contents(json.loads(raw), graphs, sectors, header),
        "compressed_bytes": path.stat().st_size,
        "logical_sha256": hashlib.sha256(raw).hexdigest(),
    }


def verify_contents(doc, graphs, sectors, header):
    rows = doc["rows"]
    if {k: v for k, v in doc.items() if k != "rows"} != header:
        raise ValueError("different source, mass, flavour or normalization")
    found = {}
    by_line = {}
    for row in rows:
        w = tuple(row[0])
        if (
            w in found
            or not selected(sectors, w)
            or not any(v is not None for v in row[1:])
        ):
            raise ValueError("invalid shared request")
        found[w] = row
        n = mask(w).bit_count()
        counts = by_line.setdefault(n, Counter())
        counts["distinct"] += 1
        counts["both"] += int(all(v is not None for v in row[1:]))
        for (_, label), jet in zip(SOURCES, row[1:], strict=True):
            ref = graphs[label].get(w)
            if (ref is None) != (jet is None) or (
                jet is not None and series_bytes(jet) != series_bytes(ref)
            ):
                raise ValueError(
                    f"missing or altered native weights for {label} at {w}"
                )
            counts[label] += int(jet is not None)
    if list(found) != sorted(found):
        raise ValueError("noncanonical word order")
    for _, label in SOURCES:
        expected = {
            w
            for w in graphs[label]
            if mask(w).bit_count() >= 5 and not sectors[mask(w)]["scaleless_reason"]
        }
        if expected != set(graphs[label]).intersection(found):
            raise ValueError(f"incomplete high-sector support for {label}")
    return {
        "complete_raw_graph_words": {g: len(s) for g, s in graphs.items()},
        "raw_intersection": len(set.intersection(*(set(s) for s in graphs.values()))),
        "raw_union": len(set.union(*(set(s) for s in graphs.values()))),
        "surviving_by_number_of_propagators": dict(sorted(by_line.items())),
        "surviving_sectors": len({mask(w) for w in found}),
        "distinct_requests": len(found),
        "source_series_bitwise_checked": sum(
            c[label] for c in by_line.values() for _, label in SOURCES
        ),
        "weights_per_source_series": 14,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("build", "verify"))
    p.add_argument("packet", type=Path)
    args = p.parse_args()
    start = perf_counter()
    sources, sectors, header = inputs()
    ready = perf_counter()
    if args.action == "build":
        build(args.packet, sources, sectors, header)
    built = perf_counter()
    checks = verify(args.packet, sources, sectors, header)
    verified = perf_counter()
    print(
        json.dumps(
            {
                "scope": header["scope"],
                **checks,
                "read_and_validate_native_sources_seconds": ready - start,
                "collect_and_write_seconds": built - ready
                if args.action == "build"
                else None,
                "read_back_and_compare_seconds": verified - built,
                "in_process_seconds": verified - start,
            },
            indent=2,
        )
    )
