"""Test the two charts against independent scalar words and the direct lower-sector master controls."""

from fractions import Fraction as Q

import mpmath as mp
from basis import check_witness, manifest
from common import CORNERS, HERE, ROWS, TRANSPORTS, digest, read, require
from physics import check_corners, laurent, load_table, masters, number, roots_at


def word_value(series, norm, roots, bank, source, order):
    value = mp.mpc(0)
    for r, (low, coef) in series.items():
        root = norm[r][2]
        factor = roots[root][1] if root else 1
        w = order - low
        require(w <= 4, "scalar comparison would need unavailable weight five")
        for k in range(max(0, min(4, w) + 1)):
            i = w - k
            if i < len(coef):
                value += number(Q(coef[i])) * bank[r][source][0][k] / factor
    return value


def scalar_controls(point, table, reference):
    tag = "500" if point == "500_GeV" else "paper1"
    m = read(HERE / f"manifest-{tag}.json.gz")
    transport = read(TRANSPORTS[point])
    check_witness(transport)
    require(
        transport["native_event"]["coordinates"]
        == m["chart"]
        == reference["chart_h_s_t13_t14_t23_t24"],
        "scalar chart",
    )
    rebuilt = manifest(m["chart"], m["targets"])
    require(
        all(m[k] == v for k, v in rebuilt.items()),
        "native scalar family or literal basis differs",
    )
    kernels, norm = load_table(table, m)
    require(
        set(kernels) == set(map(tuple, m["targets"]))
        and len(kernels) == (520 if tag == "500" else 295),
        "scalar table census",
    )
    check_corners(kernels, m["chart"])
    roots = roots_at(m["chart"])
    bank = masters(transport, list(ROWS))
    ids = [tuple(x["word"]) for x in reference["words"]]
    require(
        len(set(ids)) == len(ids) == 10 and set(CORNERS) <= set(ids),
        "scalar-control words",
    )
    maximum = {"s4": mp.mpf(0), "s0": mp.mpf(0)}
    count = 0
    for item, w in zip(reference["words"], ids, strict=True):
        series = {r: laurent(a, b, 4) for r, (a, b) in kernels[w].items()}
        orders = set()
        for entry in item["entries"]:
            n = entry["order"]
            require(n not in orders, "duplicate scalar-control order")
            orders.add(n)
            count += 1
            for bound, current in maximum.items():
                key = "value" if bound == "s4" else "s0_value"
                actual = word_value(series, norm, roots, bank, bound, n)
                ref = mp.mpc(*entry[key])
                allowance = mp.mpf(entry["tolerance"])
                difference = abs(actual - ref) / allowance
                require(
                    difference <= 1,
                    f"independent scalar {point} {bound} {w} epsilon^{n} mismatch",
                )
                maximum[bound] = max(current, difference)
    require(count == 50, "missing one of 50 independent scalar coefficients")
    return {
        "words": len(ids),
        "orders": count,
        "both_boundaries": True,
        "max_over_intrinsic_allowance": {k: mp.nstr(v, 10) for k, v in maximum.items()},
    }


def lower_controls():
    direct = read(HERE / "lower-master-controls.json.gz")
    require(len(direct["rows"]) == 22, "direct master control count")
    result = {}
    for point, path in TRANSPORTS.items():
        m = masters(read(path), list(ROWS))
        lower = set(ROWS) - {47, 48}
        records = [r for r in direct["rows"] if r["point"] == point]
        require({r["T1_row"] for r in records} == lower, "11 proper-sector controls")
        count = 0
        maximum = {s: mp.mpf(0) for s in ("s4", "s0")}
        for row in records:
            require(
                [r["order"] for r in row["canonical_orders"]] == list(range(-4, 5)),
                "direct-control orders",
            )
            for entry in row["canonical_orders"]:
                n = entry["order"]
                ref = mp.mpc(*entry["direct"])
                for s, current in maximum.items():
                    z, err = m[row["T1_row"]][s]
                    val = z[n] if n >= 0 else 0
                    allowance = mp.mpf(entry["allowed"]) + (
                        err[n] if n >= 0 and s == "s0" else 0
                    )
                    ratio = abs(val - ref) / allowance
                    require(
                        ratio <= 1,
                        f"direct T1[{row['T1_row']}] fails at {point}/{s}/{n}",
                    )
                    maximum[s] = max(current, ratio)
                count += 1
        result[point] = {
            "rows": sorted(lower),
            "orders_per_boundary": count,
            "max_difference_over_allowed": {
                s: mp.nstr(n, 10) for s, n in maximum.items()
            },
        }
    return result


def old_tables(table):
    prod = read(HERE / "production.json")
    scalar = {tuple(v["word"]): v for v in table["targets"]}
    report = {}
    for name, count in (("v8_rank0_vs_v7_rank5", 7), ("old_rank3_vs_v7_rank5", 257)):
        reference = prod[name]
        rows = [scalar[tuple(w)] for w in reference["words"]]
        require(
            len(rows) == count and digest(rows) == reference["target_rows_sha256"],
            f"{name} exact table comparison",
        )
        report[name] = len(rows)
    f = prod["steward_rank0_cross_version_check"]
    require(
        f["v7"]["points"] == f["v8"]["points"]
        and all(x["stable_cells"] == 546 and x["reversed"] for x in f.values()),
        "solver version holdouts",
    )
    return report


def scalar_values(point, table):
    """Five available Laurent coefficients per word on each boundary, in the producer's order."""
    tag = "500" if point == "500_GeV" else "paper1"
    m = read(HERE / f"manifest-{tag}.json.gz")
    kernels, norm = load_table(table, m)
    transport = read(TRANSPORTS[point])
    require(
        transport["native_event"]["coordinates"] == m["chart"],
        "mismatched scalar endpoint",
    )
    result = {s: {"point": point, "source": s, "words": []} for s in ("s4", "s0")}
    with mp.workdps(60):
        roots = roots_at(m["chart"])
        bank = masters(transport, list(ROWS))
        for w, k in sorted(kernels.items()):
            series = {r: laurent(a, b, 4) for r, (a, b) in k.items()}
            first = min(lo for lo, cs in series.values() if cs)
            orders = list(range(first, first + 5))
            require(
                orders[-1] <= 4, "scalar polynomial needs expansion beyond fourth order"
            )
            for source, doc in result.items():
                z = [word_value(series, norm, roots, bank, source, n) for n in orders]
                doc["words"].append(
                    {
                        "word": list(w),
                        "orders": orders,
                        "laurent": [
                            [mp.nstr(v.real, 40), mp.nstr(v.imag, 40)] for v in z
                        ],
                    }
                )
    return result


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path

    from common import table_at

    parser = argparse.ArgumentParser(
        description="Export all available scalar-word coefficients, before Born weighting."
    )
    parser.add_argument("point", choices=TRANSPORTS)
    parser.add_argument("output", type=Path)
    parser.add_argument("--source", choices=("s4", "s0"), required=True)
    args = parser.parse_args()
    tables = table_at("500" if args.point == "500_GeV" else "paper1")
    document = scalar_values(args.point, tables)[args.source]
    args.output.write_text(json.dumps(document, indent=1) + "\n")
    print(f"{len(document['words'])} scalar words")
