"""Verify sector-215 proper transfers against raw derivatives of the signed native D0409 graph."""

import argparse
import json
import time
from replay_d0409_sector215 import add, axpy, ordinary, read, residue

PAPER = (2, 3, 1, 4, 7, 8, 5)


def sector(n):
    if n[7] > 0:
        raise ValueError("positive e12 index outside the seven-line routing witness")
    return sum(1 << (rho - 1) for rho, power in zip(PAPER, n) if power > 0)


def polynomial(values, e, p):
    result = 0
    for v in reversed(values):
        result = (result * e + residue(v, p)) % p
    return result


def verify(source, bank, report):
    started = time.perf_counter()
    p = report["prime"]
    e = residue(report["epsilon"], p)
    d = (4 - 2 * e) % p
    target = report["paper_sector"]
    active = [i for i, rho in enumerate(PAPER) if target & (1 << (rho - 1))]
    if (
        source["physical_point"]["coordinates"] != bank["event"]
        or bank["event"] != report["event"]
    ):
        raise ValueError(
            "the native graph and weighted proper integrals have different events"
        )
    edges = sorted(
        (x for x in source["native_graph"]["edges"] if not x["external"]),
        key=lambda x: x["edge"],
    )
    derive, _ = ordinary(edges, [residue(v, p) for v in bank["event"]], p, d)

    def unpinched(n):
        return all(n[j] > 0 for j in active)

    def ordering(n):
        return (
            sum(n[j] - 1 for j in active),
            -sum(n[j] for j in range(11) if j not in active),
            n,
        )

    basis = report["published_definitions"]
    names = [x["published_T1_row"] for x in basis]
    raw = {}
    for j, definition in enumerate(basis):
        n = tuple(definition["raw_native_indices"])
        if sector(n) != target:
            raise ValueError("published master sector mismatch")
        raw[j] = {n: 1, -1 - j: p - 1}
    ids = [j for j in report["selected_sources"] if j >= len(basis)]
    equations = report["selected_ordinary_seed_and_operator"]
    if len(ids) != len(equations):
        raise ValueError("wrong source-plan length")
    for j, (n, op) in zip(ids, equations):
        raw[j] = derive(tuple(n), op)
    targets = [t for t in bank["terms"] if sector(t["powers"]) == target]
    cols = {tuple(t["powers"]) for t in targets}
    cols.update(
        n for r in raw.values() for n in r if isinstance(n, tuple) and unpinched(n)
    )
    ordered = sorted(cols, key=ordering, reverse=True)
    index = {n: i for i, n in enumerate(ordered)}
    index.update({-j - 1: len(ordered) + j for j in range(len(basis))})
    pivots = {}
    for r in raw.values():
        values = {index[n]: v for n, v in r.items() if n in index}
        while values:
            j = min(values)
            a = values[j]
            if j in pivots:
                axpy(values, pivots[j], -a, p)
            else:
                sc = pow(a, -1, p)
                pivots[j] = {k: v * sc % p for k, v in values.items()}
                break
    if len(pivots) != len(raw):
        raise ValueError("source subset lost rank")
    forms = {tuple(t["powers"]): dict(t["master_weights"]) for t in report["resolved"]}
    if len(forms) != len(targets):
        raise ValueError("incomplete finite-field target maps")
    weighted = [{}, {}]
    for t in targets:
        n = tuple(t["powers"])
        nf = {index[n]: 1}
        for j in sorted(pivots):
            if j in nf:
                axpy(nf, pivots[j], -nf[j], p)
        if any(j < len(ordered) for j in nf):
            raise ValueError("unresolved independent target")
        result = {names[j - len(ordered)]: v for j, v in nf.items()}
        if result != forms[n]:
            raise ValueError(f"independent maximal-cut map differs for {n}")
        for z, c in enumerate(t["coefficient"]):
            a = polynomial(c["numerator"], e, p)
            b = polynomial(c["denominator"], e, p)
            add(weighted[z], n, a * pow(b, -1, p), p)
    counts = []
    for z, component in enumerate(report["physical_components"]):
        full = {n: -v % p for n, v in weighted[z].items()}
        for s, c in component["identity_multipliers"]:
            axpy(full, raw[s], c, p)
        for row, c in component["raw_master_coefficients"]:
            add(full, -names.index(row) - 1, c, p)
        for n, c in component["proper_integrals"]:
            add(full, tuple(n), c, p)
        if full:
            raise ValueError("uncut physical certificate left a residual")
        counts.append(len(component["proper_integrals"]))
    return {
        "paper_sector": target,
        "prime": p,
        "epsilon": report["epsilon"],
        "matched_weighted_integrals": len(forms),
        "independent_raw_rank": len(pivots),
        "verified_uncut_proper_cells_real_imag": counts,
        "seconds": time.perf_counter() - started,
    }


def check_packed(packed, plans):
    p = plans[0]["prime"]
    epsilon = plans[0]["epsilon"]
    e = residue(epsilon, p)
    if packed["event"] != plans[0]["event"]:
        raise ValueError("packed coefficients refer to a different event")
    expected = {}
    for plan in plans:
        if plan["prime"] != p or plan["epsilon"] != epsilon:
            raise ValueError("uncut controls use different fields or regulators")
        for lane, component in enumerate(plan["physical_components"]):
            for powers, weight in component["proper_integrals"]:
                entry = expected.setdefault(tuple(powers), [0, 0])
                entry[lane] = (entry[lane] + weight) % p
    denominators = [polynomial(q, e, p) for q in packed["denominators"]]
    found = set()
    for powers, coeffs in packed["terms"]:
        n = tuple(powers)
        if n in found:
            raise ValueError("duplicate packed integral")
        found.add(n)
        values = []
        for den, scale, integers in coeffs:
            num = 0
            for coefficient in reversed(integers):
                num = (num * e + int(coefficient)) % p
            values.append(num * residue(scale, p) * pow(denominators[den], -1, p) % p)
        if values != expected.pop(n, [0, 0]):
            raise ValueError(
                f"packed sum disagrees with the original uncut rows for {n}"
            )
    if any(v != [0, 0] for v in expected.values()):
        raise ValueError("packed sum missing an uncut control")
    return {
        "prime": p,
        "epsilon": epsilon,
        "distinct_signed_integrals": len(found),
        "rational_components": 2 * len(found),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source")
    cli.add_argument("weights")
    cli.add_argument("reports", nargs="+")
    cli.add_argument(
        "--packed",
        help="also evaluate the packed merged rational table at the independent field and regulator",
    )
    args = cli.parse_args()
    source = read(args.source)
    bank = read(args.weights)
    reports = []
    for path in args.reports:
        document = read(path)
        if document.get("schema") == "pp-tth.d0409.below215.plans.v1":
            reports.extend(document["independent_plans"])
        else:
            reports.append(document)
    items = [verify(source, bank, plan) for plan in reports]
    result = {
        "independent_method": "original signed D_i differentiated using twelve affine evaluation points and independent sparse elimination",
        "verified_targets": sum(v["matched_weighted_integrals"] for v in items),
        "sectors": items,
    }
    if args.packed:
        result["packed_rational_control"] = check_packed(read(args.packed), reports)
    print(json.dumps(result, separators=(",", ":")))
