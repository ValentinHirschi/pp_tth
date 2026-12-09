"""Reproduce the independent review's incidence counts, nonzero relative errors, Gamma control and signed crossing tests."""

import argparse
import hashlib
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, pairwise
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from born import born
from comparison import (
    ROOT,
    ROOTS,
    compare,
    gz,
    mp,
    paper,
    points,
    projected,
    real,
    require,
    transport,
)
from points import determinant

# The shared lower sectors have the same propagator definitions in the published families.
# The ancillary maps must agree symbolically through every supplied canonical order.
T2_TO_T1 = {
    1: 4,
    2: 9,
    3: 10,
    4: 1,
    6: 22,
    8: 23,
    9: 24,
    10: 25,
    11: 26,
    16: 53,
    17: 54,
}
ZT2_TO_T1 = {
    1: 4,
    2: 3,
    3: -2,
    4: 1,
    6: 16,
    8: 14,
    9: 15,
    10: 12,
    11: 13,
    16: 37,
    17: 38,
}


def summands(expr):
    """Canonical signs for the explicitly expanded opposite-sign ZT2[3] and T1[2] polynomials."""

    def unwrap(term):
        while term.startswith("(") and term.endswith(")"):
            level = 0
            for i, c in enumerate(term):
                level += (c == "(") - (c == ")")
                if level == 0:
                    break
            if i != len(term) - 1:
                break
            term = term[1:-1]
        return term

    totals = Counter()
    level = 0
    sign = 1
    pos = 0
    for i, c in enumerate(expr + "+"):
        if level == 0 and c in "+-":
            if i > pos:
                totals[unwrap(expr[pos:i].strip())] += sign
            sign = 1 if c == "+" else -1
            pos = i + 1
        else:
            level += (c == "(") - (c == ")")
    return dict(totals)


def coverage(rules, banks):
    aliases = {}
    for family, mapping in [("T2", T2_TO_T1), ("ZT2", ZT2_TO_T1)]:
        for j, target in mapping.items():
            lhs = rules[family][str(j)]
            rhs = rules["T1"][str(abs(target))]
            if target > 0:
                require(lhs == rhs, "Published shared-family substitutions differ")
            else:
                for a, b in zip(lhs, rhs, strict=True):
                    require(
                        summands(a) == {term: -n for term, n in summands(b).items()},
                        "Published sign in crossed master identity differs",
                    )
            aliases[family, j] = ("T1", abs(target))
    data = json.loads(
        (ROOT / "benchmarks/two-loop-D0409-matched-masters.json").read_bytes()
    )
    require(
        set(T2_TO_T1.values()) <= {r["published_row"] for r in data["canonical"]},
        "The eleven T2 aliases are not all in the D0409 T1 closure",
    )
    allrows = {(f, int(j)) for f, rows in rules.items() for j in rows}

    def counts(keys):
        zeros = [
            sum(
                all(c.strip() == "0" for c in rules[f][str(j)][: w + 1])
                for f, j in keys
            )
            for w in range(5)
        ]
        return {
            "rows": len(keys),
            "coefficients": len(keys) * 5,
            "zero_by_weight": zeros,
            "zero": sum(zeros),
            "nonzero": 5 * len(keys) - sum(zeros),
        }

    scopes = {}
    for label, rows in [
        ("full", allrows),
        *[(k, set(v)) for k, v in banks.items()],
        ("archived_Z_vs_native_T2", {("ZT2", j) for j in range(1, 20)}),
    ]:
        canon = {aliases.get(key, key) for key in rows}
        scopes[label] = {"labelled": counts(rows), "distinct": counts(canon)}
    closed = sorted(
        j
        for f, j in allrows
        if f == "T1" and all(c.strip() == "0" for c in rules[f][str(j)])
    )
    require(closed == [98, 108, 110], "Unexpected zero-only T1 rows")
    require(
        scopes["full"]["distinct"]["nonzero"] == 446
        and scopes["archived"]["distinct"]
        == {
            "rows": 63,
            "coefficients": 315,
            "zero_by_weight": [42, 29, 12, 0, 0],
            "zero": 83,
            "nonzero": 232,
        },
        "Deduplicated physical coverage changed",
    )
    shared = {}
    for side, source in enumerate(("s4", "s0")):
        shared[source] = compare(
            {
                f"T2[{j}]=T1[{t}],w{w}": (
                    banks["archived"]["T2", j][w][side],
                    banks["archived"]["T1", t][w][side],
                )
                for j, t in T2_TO_T1.items()
                for w in range(5)
            },
            "existing native transports of the same lower master",
        )
    return {
        "signed_T2_to_T1": T2_TO_T1,
        "signed_ZT2_to_T1": ZT2_TO_T1,
        "T1_rows_zero_through_weight4": closed,
        "scopes": scopes,
        "native_repeated_lower_sectors": shared,
        "native_T1_uncovered_at_500": sorted(
            j for f, j in allrows if f == "T1" and (f, j) not in banks["archived"]
        ),
        "native_T1_uncovered_at_paper1": sorted(
            j for f, j in allrows if f == "T1" and (f, j) not in banks["paper1"]
        ),
    }


def pure_relative(rows, sc, rules):
    best = None
    nonzero = 0
    symbolic_zero = 0
    zero_ref = 0
    for (f, j), series in rows.items():
        for w, ref in enumerate(series):
            if all(s.strip() == "0" for s in rules[f][str(j)][: w + 1]):
                symbolic_zero += 1
                continue
            if not ref:
                zero_ref += 1
                continue
            nonzero += 1
            delta = abs(sc[f, j][w] - ref)
            ratio = delta / abs(ref)
            if best is None or ratio > best[0]:
                best = (ratio, f"{f}[{j}],w{w}", abs(ref), delta)
    ratio, loc, absref, delta = best
    return {
        "nonzero_reference_coefficients": nonzero,
        "excluded_identically_zero_raw_coefficients": symbolic_zero,
        "additional_zero_references": zero_ref,
        "max_pure_relative": mp.nstr(ratio, 10),
        "at": loc,
        "reference_modulus": mp.nstr(absref, 10),
        "absolute_delta": mp.nstr(delta, 10),
    }


def massive_tadpole(mass2):
    """Coefficients of the analytic T1[1] Gamma product, in the 2024 raw measure."""
    # Gamma(1+e) Gamma(1+2e) Gamma(1-e)^2 Gamma(1-4e) / Gamma(1-2e) Gamma(1-3e).
    factors = {1: 1, 2: 1, -1: 2, -4: 1, -2: -1, -3: -1}
    logs = [0, -2 * (mp.log(real(mass2)) + mp.euler)]
    for n in (2, 3, 4):
        logs.append(mp.zeta(n) * sum(m * (-a) ** n for a, m in factors.items()) / n)
    series = [mp.mpf(1)]
    for n in range(1, 5):
        series.append(mp.fsum(i * logs[i] * series[n - i] for i in range(1, n + 1)) / n)
    return series


def straight_path_gram(geometry):
    """Bound the exact quartic Gram determinant by its Bernstein coefficients on the geometric line."""

    def gram(x):
        a, b, c, s, d, m, h = map(Q, x)
        q13 = s - a - b - 2 * m - h
        q14 = h + b - s - d
        q24 = d - h - b - c
        return [
            [2 * m, a, q13, q14],
            [a, 2 * h, b, q24],
            [q13, b, 2 * m, c],
            [q14, q24, c, 0],
        ]

    start = gram((100000, 100000, -150000, 570000, -170000, 29584, 15625))
    out = {}
    for label, point in geometry.items():
        end = gram(point["input"])
        bern = []
        # Multilinearity in the four rows gives degree-four Bernstein coefficients without fitting.
        for k in range(5):
            terms = [
                determinant([end[i] if i in selected else start[i] for i in range(4)])
                for selected in combinations(range(4), k)
            ]
            bern.append(sum(terms) / comb(4, k))
        leaves = []
        todo = [(bern, 0)]
        while todo:
            coeffs, depth = todo.pop()
            if max(coeffs) < 0:
                leaves.append(max(coeffs))
                continue
            require(depth < 32 and len(leaves) < 1024, "Unresolved geometric Gram sign")
            triangle = [coeffs]
            while len(triangle[-1]) > 1:
                last = triangle[-1]
                triangle.append([(a + b) / 2 for a, b in pairwise(last)])
            todo.extend(
                (
                    ([r[0] for r in triangle], depth + 1),
                    ([r[-1] for r in reversed(triangle)], depth + 1),
                )
            )
        out[label] = {
            "segments_in_exact_Bernstein_certificate": len(leaves),
            "strict_negative_upper_bound_on_Delta5": str(max(leaves)),
        }
    return out


def run():
    basis = gz(HERE / "public-basis.json.gz")
    records = gz(HERE / "compiled-values.json.gz")
    geometry = points()
    banks = transport(geometry)
    rules = basis["two_loop_rules"]
    out = {
        "shared_master_census": coverage(rules, banks),
        "exact_straight_path_Gram_certificates": straight_path_gram(geometry),
        "pure_relative": {},
        "massive_tadpole_T1_1": {},
        "signed_Born_control_GeV_minus2": {},
        "Z_root_parity": {},
    }
    scalars = {}
    for name, r in records.items():
        label = r["point"]
        k = geometry[label]
        sc = scalars[name] = projected(r, basis, k["scale"])
        tmp = massive_tadpole(k["chart"][5])
        out["massive_tadpole_T1_1"][name] = compare(
            {
                f"w{w}": (z, x)
                for w, (z, x) in enumerate(zip(sc["T1", 1], tmp, strict=True))
            },
            "analytic massive Gamma product in native raw measure",
        )
        if label == "s4":
            raw = basis["s4_two_loop_raw"]
            public = {
                (f, j): [mp.mpc(*z) for z in raw[f][j - 1]]
                for f, j in sc
                if (f, j) != ("ZT2", 19)
            }
            out["pure_relative"][name] = {"2024_s4": pure_relative(public, sc, rules)}
        if label in banks:
            out["pure_relative"][name] = {
                b: pure_relative(
                    {key: [v[i] for v in terms] for key, terms in banks[label].items()},
                    sc,
                    rules,
                )
                for i, b in enumerate(("s4", "s0"))
            }
    # Parities in published root order, with the three exchanged pairs and the signed nested root.
    swaps = {0: 1, 1: 0, 2: 3, 3: 2, 9: 10, 10: 9}
    for p in ("dp.8", "dd.32"):
        a = records["archived." + p]["roots"]
        b = records["archived_Z." + p]["roots"]
        out["Z_root_parity"][p] = compare(
            {
                ROOTS[j]: (
                    mp.mpc(*b[str(j)]),
                    (-1 if j == 13 else 1) * mp.mpc(*a[str(swaps.get(j, j))]),
                )
                for j in range(14)
            },
            "simultaneous top/beam exchange, fixed physical Gram orientation",
        )
    base = "archived.dd.32"
    record = records[base]
    old = scalars[base]
    k = geometry["archived"]
    weights = k["native"]
    scenarios = {}
    for nm in ("archived", "archived_Z", "archived_uncrossed", "archived_half_scale"):
        lab = nm + ".dd.32"
        scenarios[nm] = (scalars[lab], records[lab], geometry[nm]["scale"])
    scenarios["conjugate_masters"] = (
        {key: [mp.conj(z) for z in vals] for key, vals in old.items()},
        record,
        k["scale"],
    )
    for label, shift in (
        ("omit_euler_factor", 2 * mp.euler),
        ("omit_two_loop_scale", -2 * mp.log(real(k["scale"]))),
    ):
        scenarios[label] = (
            {key: paper.convert_orders(vals, shift) for key, vals in old.items()},
            record,
            k["scale"],
        )
    for i, label in ((5, "flip_sqrtD5"), (7, "flip_sqrtC2")):
        roots = dict(record["roots"])
        roots[str(i)] = [mp.nstr(-mp.mpf(x), 72) for x in roots[str(i)]]
        scenarios[label] = (old, {**record, "roots": roots}, k["scale"])

    def get(theta):
        scalar, rec, scale = theta
        return {
            channel: [
                mp.mpf(part["total"]["raw_eps_minus4_to_zero"][-1]),
                mp.mpf(part["total"]["exp_finite"]),
            ]
            for channel, part in born(weights, scalar, rec, scale, digits=60).items()
        }

    ref = get(scenarios["archived"])
    ref_qd = get((scalars["archived.qd.32"], records["archived.qd.32"], k["scale"]))
    for scenario, theta in scenarios.items():
        if scenario == "archived":
            continue
        answer = get(theta)
        out["signed_Born_control_GeV_minus2"][scenario] = {
            f: {
                "raw_finite_change": mp.nstr(z[0] - ref[f][0], 10),
                "exp_finite_change": mp.nstr(z[1] - ref[f][1], 10),
                "raw_finite_change_vs_archived_qd": mp.nstr(z[0] - ref_qd[f][0], 10),
                "exp_finite_change_vs_archived_qd": mp.nstr(z[1] - ref_qd[f][1], 10),
            }
            for f, z in answer.items()
        }
    signed = out["signed_Born_control_GeV_minus2"]
    require(
        abs(mp.mpf(signed["archived_Z"]["n_l0"]["raw_finite_change"])) < mp.mpf("2e-31")
        and abs(mp.mpf(signed["archived_uncrossed"]["n_l0"]["raw_finite_change"]))
        > mp.mpf("9e-4"),
        "Born routing sensitivity changed",
    )
    require(
        mp.mpf(out["pure_relative"]["s4.dp.8"]["2024_s4"]["max_pure_relative"])
        < mp.mpf("5.6e-12"),
        "s4 nonzero relative check failed",
    )
    require(
        max(
            mp.mpf(d["max_scaled"]["value"])
            for d in out["massive_tadpole_T1_1"].values()
        )
        < mp.mpf("2e-14"),
        "Independent massive Gamma control failed",
    )
    return out


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--check", action="store_true")
    a = arg.parse_args()
    result = run()
    encoded = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if a.check:
        supplement = json.loads((HERE / "timing-supplement.json").read_bytes())
        require(
            hashlib.sha256(encoded.encode()).hexdigest()
            == supplement["producer_rerunnable_review_controls_sha256"],
            "Reviewed checksum changed",
        )
        require(
            hashlib.sha256((HERE / "timings.json").read_bytes()).hexdigest()
            == supplement["audited_original_timing_sha256"],
            "Original timing checksum changed",
        )
        for points_by_precision in supplement["serial_counters"].values():
            for trial in points_by_precision.values():
                counters = list(trial["official_counters_by_Cpp_type"].values())
                require(
                    sum(c["function_evaluator_calls"] for c in counters) == 188
                    and sum(
                        c["whole_function_high_precision_recomputes"] for c in counters
                    )
                    == 0,
                    "Serial upstream rescue counter changed",
                )
        require(
            encoded.encode() == (HERE / "review-controls.json").read_bytes(),
            "Reviewed controls differ",
        )
        print(
            "Distinct master coverage, pure relative errors, massive Gamma control and signed crossing mutants passed."
        )
    else:
        print(encoded, end="")
