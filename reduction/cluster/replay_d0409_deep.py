"""Verify the coupled D0409 lower-sector projection by directly differentiating every selected native equation."""

import argparse
import json
from math import isqrt
import time
from replay_d0409_sector215 import add, axpy, ordinary, read, residue
from replay_d0409_lower import polynomial, sector


def no_scale(mask, t2=False):
    def positive(rho):
        return bool(mask & (1 << (rho - 1)))

    if t2:
        return (
            mask.bit_count() <= 2
            or not (positive(5) and positive(6))
            or not any(positive(r) for r in (1, 2, 3, 4))
            or mask == 49
        )
    return (
        mask.bit_count() <= 2
        or not positive(5)
        or not (positive(7) or positive(8))
        or not any(positive(rho) for rho in (1, 2, 3, 4))
        or mask in (81, 88)
    )


def raw_source(packed, e, p, all_proper=False, classify=sector, t2=False):
    denominators = [polynomial(a, e, p) for a in packed.get("denominators", [])]
    source = [{}, {}]
    count = 0
    for term in packed["terms"]:
        if isinstance(term, dict):
            n = tuple(term["powers"])
            m = classify(n)
            if no_scale(m, t2) or (m == 209 and not all_proper):
                continue
            count += 1
            for j, c in enumerate(term["coefficient"]):
                v = polynomial(c["numerator"], e, p)
                d = polynomial(c["denominator"], e, p)
                add(source[j], n, v * pow(d, -1, p), p)
            continue
        n, pair = term
        n = tuple(n)
        m = classify(n)
        if no_scale(m, t2) or (m == 209 and not all_proper):
            continue
        count += 1
        for j, (den, scale, powers) in enumerate(pair):
            val = 0
            for v in reversed(powers):
                val = (val * e + int(v)) % p
            if denominators[den] == 0:
                raise ValueError("source pole")
            add(
                source[j], n, val * residue(scale, p) * pow(denominators[den], -1, p), p
            )
    return source, count


def verify(source, packed, plan, prime, epsilon, reverse=False):
    started = time.perf_counter()
    if (
        prime < 5
        or prime >= 2**31
        or prime % 2 == 0
        or any(prime % k == 0 for k in range(3, isqrt(prime) + 1, 2))
    ):
        raise ValueError("expected an odd prime smaller than 2^31")
    if (
        packed["event"] != source["physical_point"]["coordinates"]
        or packed["event"] != plan["event"]
    ):
        raise ValueError(
            "the physical event of the raw graph and weighted sources differs"
        )
    e = residue(epsilon, prime)
    specialized = packed.get("specialized_field")
    if specialized and (
        prime != specialized["prime"] or e != residue(specialized["epsilon"], prime)
    ):
        raise ValueError(
            "the incoming source coefficients were specialized at a different field point"
        )
    d = (4 - 2 * e) % prime
    edges = sorted(
        (z for z in source["native_graph"]["edges"] if not z["external"]),
        key=lambda e: e["edge"],
    )
    derive, _ = ordinary(edges, [residue(k, prime) for k in plan["event"]], prime, d)
    t2 = plan.get("family") == "T2"
    classify = sector
    if t2:
        witness = packed.get("witness", {})
        if (
            witness.get("parent") != "T2"
            or witness.get("paper_mask") != 63
            or witness.get("native_mask") != 235
        ):
            raise ValueError("missing signed T2 witness for the e9 projection")
        slot_order = {v["edge"] - 5: v["rho"] for v in witness["edges"]}

        def classify(n):
            if any(i not in slot_order and k > 0 for i, k in enumerate(n)):
                raise ValueError("positive denominator outside T2 witness")
            return sum(1 << (r - 1) for i, r in slot_order.items() if n[i] > 0)

    physical, count = raw_source(
        packed, e, prime, plan.get("all_proper", False), classify, t2
    )
    raw_masters = [{}, {}]
    counts = []
    fit_order = []
    for block in plan["sectors"]:
        sec = block["paper_sector"]

        def local(n):
            return isinstance(n, tuple) and classify(n) == sec

        def priority(n):
            return (sum(k - 1 for k in n if k > 0), sum(-k for k in n if k < 0), n)

        equations = []
        for definition in block["definitions"]:
            fit_order.append(definition["key"])
            row = {tuple(j): v % prime for j, v in definition["terms"]}
            row[definition["key"]] = prime - 1
            equations.append(row)
        for n, op in block["selected_ordinary_seed_and_operator"]:
            # Keep every lower-sector entry, including it in the same row as the cut coefficients.
            r = derive(tuple(n), op)
            equations.append(
                {j: c for j, c in r.items() if not no_scale(classify(j), t2)}
            )
        if reverse:
            equations.reverse()
        cols = sorted(
            {j for r in equations for j in r if local(j)}, key=priority, reverse=True
        )
        order = {j: i for i, j in enumerate(cols)}
        pivots = {}
        for row in equations:
            while True:
                active = [n for n in row if local(n)]
                if not active:
                    raise ValueError(f"independent top rows lost rank in sector {sec}")
                lead = min(active, key=order.__getitem__)
                a = row[lead]
                if lead in pivots:
                    axpy(row, pivots[lead], -a, prime)
                else:
                    iv = pow(a, -1, prime)
                    pivots[lead] = {n: c * iv % prime for n, c in row.items()}
                    break
        # Check the top normal form of every incoming tensor, including all induced lower columns.
        top_pivots = {
            n: {k: v for k, v in row.items() if local(k)} for n, row in pivots.items()
        }
        traversed = sorted(pivots, key=order.__getitem__)
        for n in block["incoming_targets"]:
            test = {tuple(n): 1}
            for j in traversed:
                c = test.get(j)
                if c:
                    axpy(test, top_pivots[j], -c, prime)
            if test:
                raise ValueError(f"unresolved independent source {n} in {sec}")
        for j in range(2):
            row = physical[j]
            for n in traversed:
                c = row.get(n)
                if c:
                    axpy(row, pivots[n], -c, prime)
            if any(local(n) for n in row):
                raise ValueError(
                    f"independent uncut relation left a same-sector integral in {sec}"
                )
            for definition in block["definitions"]:
                k = definition["key"]
                raw_masters[j][k] = row.pop(k, 0)
        counts.append(
            {
                "paper_sector": sec,
                "independent_rows_and_bindings": len(pivots),
                "verified_all_incoming_targets": len(block["incoming_targets"]),
            }
        )
    if any(physical):
        raise ValueError("unclassified proper sector remains")
    return {
        "prime": prime,
        "epsilon": epsilon,
        "source_targets": count,
        "names": fit_order,
        "weights_real_imaginary": [
            raw_masters[j][k] for k in fit_order for j in (0, 1)
        ],
        "sectors": counts,
        "reverse_source_order": reverse,
        "seconds": time.perf_counter() - started,
    }


def require_held_out_prime(prime, fit):
    previous = set(fit["primes"])
    previous.add(fit["initial_independent_constraint"]["prime"])
    previous.update(field["prime"] for field in fit["final_independent_fields"])
    if prime in previous:
        raise ValueError(f"prime {prime} already occurs in this reconstruction or its controls")


def check_fit(result, fit, *, require_unused_prime=False):
    prime = result["prime"]
    if require_unused_prime:
        require_held_out_prime(prime, fit)
        result["prime_absent_from_reconstruction_and_controls"] = True
    e = residue(result["epsilon"], prime)
    for i, r in enumerate(fit["terms"]):
        if r["raw_master"] != result["names"][i // 2] or r["component"] != (
            "real" if i % 2 == 0 else "imaginary"
        ):
            raise ValueError("fitted raw direction order differs")
        v = (
            polynomial(r["numerator"], e, prime)
            * pow(polynomial(r["denominator"], e, prime), -1, prime)
            % prime
        )
        if v != result["weights_real_imaginary"][i]:
            raise ValueError(
                "exact reconstructed weight differs from independent original-row reduction"
            )
    if len(fit["terms"]) != len(result["weights_real_imaginary"]):
        raise ValueError("incomplete fitted source directions")
    result["verified_exact_regulator_coefficients"] = len(fit["terms"])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source")
    cli.add_argument("packed")
    cli.add_argument("plan")
    cli.add_argument("prime", type=int)
    cli.add_argument("epsilon")
    cli.add_argument("--reference")
    cli.add_argument(
        "--fit", help="also check every exact complex Q(epsilon) coefficient"
    )
    cli.add_argument("--reverse", action="store_true")
    cli.add_argument("--unused-prime", action="store_true",
                     help="require the prime to be absent from the fit and its recorded controls")
    a = cli.parse_args()
    if a.unused_prime and not a.fit:
        cli.error("--unused-prime requires the fit to check")
    result = verify(
        read(a.source), read(a.packed), read(a.plan), a.prime, a.epsilon, a.reverse
    )
    if a.reference:
        control = read(a.reference)
        for k in (
            "prime",
            "epsilon",
            "source_targets",
            "names",
            "weights_real_imaginary",
        ):
            if result[k] != control[k]:
                raise ValueError(f"independent comparison failed for {k}")
        result["matched_full_Rust_probe"] = True
    if a.fit:
        check_fit(result, read(a.fit), require_unused_prime=a.unused_prime)
    print(json.dumps(result, separators=(",", ":")))


if __name__ == "__main__":
    main()
