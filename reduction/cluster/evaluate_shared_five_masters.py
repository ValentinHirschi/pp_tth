"""Contract twelve five-line daughter integrals with two physical T1 boundary transports."""

import argparse
import gzip
import hashlib
import json
import re
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from time import perf_counter

import mpmath as mp
from shared_triangle_chain import EDGES, ROOT, SOURCES, read_gzip
from verify_shared_triangle_chain import value

# Native mask, published unit row, unit insertion, doubled-rho5 insertion.
MAPPING = (
    (213, 39, "(1-2*ep)*ep^3*sqrtG1", "(ep^3*(qsq+v12)*v15)/z5"),
    (87, 41, "(1-2*ep)*ep^3*sqrtG3", "(ep^3*v15*v45)/z5"),
    (151, 43, "(1-2*ep)*ep^3*sqrtG4", "(ep^3*v34*v45)/z5"),
    (220, 47, "ep^4*(qsq+v12+v15-v34)", "(ep^3*(qsq+v12)*v15)/z5"),
    (94, 49, "ep^4*(v15+v45)", "(ep^3*v15*v45)/z5"),
    (158, 51, "ep^4*(-qsq-v12+v34+v45)", "(ep^3*v34*v45)/z5"),
)
ORDERS = tuple(range(-4, 1))


def number(x):
    return mp.mpf(x.numerator) / x.denominator if isinstance(x, Q) else mp.mpf(x)


def pair(z):
    return [mp.nstr(z.real, 38), mp.nstr(z.imag, 38)]


def polynomial_product(coeff, a, b):
    result = [0] * (len(coeff) + 1)
    for i, x in enumerate(coeff):
        result[i] += a * x
        result[i + 1] += b * x
    return result


def source_series(poly, denominator, upto):
    scalar, numer = poly
    if not numer:
        return {}
    pole = next(i for i, x in enumerate(denominator) if x)
    den = denominator[pole:]
    q = []
    for i in range(pole + upto + 1):
        a = Q(numer[i], scalar) if i < len(numer) else Q(0)
        q.append(
            (a - sum(den[j] * q[i - j] for j in range(1, min(len(den), i + 1))))
            / den[0]
        )
    return {i - pole: v for i, v in enumerate(q) if v}


def kinematics(table):
    h, s, t13, t14, t23, t24 = map(Q, table["native_event"]["coordinates"])
    crossed = [
        s + t13 + t23 - 2 - h,
        s + t14 + t24 - 2 - h,
        t13 - 1,
        s,
        t24 - 1,
        Q(1),
        h,
    ]
    if (
        table["ordering"] != ["v12", "v23", "v34", "v45", "v15", "mt²", "q²"]
        or list(map(Q, table["top_crossed_paper_chart"])) != crossed
    ):
        raise ValueError("incorrect outgoing-top crossing")
    if [a["source"] for a in table["sources"]] != ["s4", "s0"] or not all(
        a["all_physical_destination_sheets_checked"] for a in table["sources"]
    ):
        raise ValueError("unverified physical endpoint or source order")
    w = table["native_routing_witness"]
    perm = {i["edge"]: i["rho"] for i in w["edges"]}
    if (
        w["parent"] != "T1"
        or w["beam_exchange"]
        or not w["top_exchange"]
        or (w["native_mask"], w["paper_mask"]) != (223, 127)
        or [perm.get(k) for k in EDGES] != [1, 4, 7, 6, 5, None, 2, 3]
    ):
        raise ValueError("incompatible T1 loop routing")
    v12, v23, v34, v45, v15, m, h = crossed
    rad = [
        v12**2 - 4 * m * h,
        (h + v23 - v45) ** 2 - 4 * m * v45,
        (h + v12 - v45) ** 2 - 4 * m * v45,
    ]
    unit = [
        *(mp.sqrt(number(x)) for x in rad),
        *(number(x) for x in (h + v12 + v15 - v34, v15 + v45, -h - v12 + v34 + v45)),
    ]
    dotted = [number(x) for x in ((h + v12) * v15, v15 * v45, v34 * v45)] * 2
    return perm, unit, dotted


def topology(mask, dot):
    w = [(mask >> i) & 1 for i in range(8)] + [0, 0, 0]
    w[4] += dot
    return tuple(w)


def verify_ancillary(directory, perm):
    basis = (directory / "T1/basis.m").read_bytes()
    roots = (directory / "roots.m").read_bytes()
    entries = re.findall(
        r"Topology\[\{([^}]+)\},\s*Insertion\[(.*?)\]\]", basis.decode(), re.DOTALL
    )
    for m, r, u, d in MAPPING:
        p = [0] * 11
        for ed, exponent in zip(EDGES, topology(m, 0)[:8], strict=True):
            if exponent:
                p[perm[ed] - 1] = exponent
        for index, expr in ((r, u), (r + 1, d)):
            powers, insertion = entries[index - 1]
            if (
                list(map(int, powers.split(","))) != p
                or re.sub(r"\s+", "", insertion) != expr
            ):
                raise ValueError(f"published basis row {index} differs")
    text = re.sub(r"\s+", "", roots.decode())
    if any(
        f"sqrtG{i}->root[{expr}]" not in text
        for i, expr in [
            (1, "v12^2-4*mTsq*qsq"),
            (3, "(qsq+v23-v45)^2-4*mTsq*v45"),
            (4, "(qsq+v12-v45)^2-4*mTsq*v45"),
        ]
    ):
        raise ValueError("unexpected published Gram definitions")
    return {
        "T1_basis_sha256": hashlib.sha256(basis).hexdigest(),
        "roots_sha256": hashlib.sha256(roots).hexdigest(),
        "literal_rows_checked": 12,
    }


def boundary_data(row, source):
    prefix = "" if source == "s4" else "alternate_"
    err = "primary_error" if source == "s4" else "alternate_error"
    if [x["weight"] for x in row] != list(range(5)):
        raise ValueError("missing canonical boundary weight")
    return (
        [mp.mpc(x[prefix + "re"], x[prefix + "im"]) for x in row],
        [mp.mpf(x[err]) for x in row],
    )


def base_weights(out, words):
    direct = {}
    for g, flavour in SOURCES:
        raw, sha = read_gzip(
            ROOT / "benchmarks" / f"two-loop-{g.upper()}-uncut-scalar-numerator.json.gz"
        )
        if sha != out["sources"][flavour]["raw_numerator_sha256"]:
            raise ValueError("native coefficient source mismatch")
        for r in raw["rows"]:
            w = tuple(r["powers"])
            if w in words:
                direct[flavour, w] = [
                    [Q(h) + Q(l) for h, l in zip(a, b, strict=True)]
                    for a, b in zip(
                        r["epsilon_coefficients"],
                        r["epsilon_coefficients_low"],
                        strict=True,
                    )
                ]
    return direct


def kernels(table):
    perm, unit, dotted = kinematics(table)
    canonical = {
        row["published_row"]: row["coefficients"] for row in table["canonical"]
    }
    rows = []
    for index, (m, r, _, _) in enumerate(MAPPING):
        for dot in (0, 1):
            geometric = not dot and index < 3
            shift = 3 if dot or geometric else 4
            normal = (dotted if dot else unit)[index]
            if not normal:
                raise ValueError("singular canonical master normalization")
            data = {s: boundary_data(canonical[r + dot], s) for s in ("s4", "s0")}
            rows.append((topology(m, dot), r + dot, shift, geometric, normal, data))
    return perm, rows


def scalar_jets(rows):
    results = []
    for w, r, shift, geometric, normal, data in rows:
        bounds = {}
        for s, (z, err) in data.items():
            multipliers = [2**k for k in range(5)] if geometric else [1, 0, 0, 0, 0]
            jets = [
                sum(multipliers[i - j] * z[j] for j in range(i + 1)) / normal
                for i in range(5)
            ]
            errors = [
                sum(multipliers[i - j] * err[j] for j in range(i + 1)) / abs(normal)
                for i in range(5)
            ]
            bounds[s] = (jets, errors)
        if any(
            abs(a - b) > ea + eb + mp.mpf("1e-38") * max(1, abs(a))
            for a, b, ea, eb in zip(
                *[bounds[s][0] for s in ("s4", "s0")],
                *[bounds[s][1] for s in ("s4", "s0")],
                strict=True,
            )
        ):
            raise ValueError(f"two scalar boundary paths disagree for T1[{r}]")
        results.append(
            {
                "word": w,
                "T1_row": r,
                "first_order": -shift,
                "last_order": 4 - shift,
                "s4": [pair(v) for v in bounds["s4"][0]],
                "s0": [pair(v) for v in bounds["s0"][0]],
            }
        )
    return results


def signed(out, rows, direct):
    lookup = {
        tuple(w): (powers, jets)
        for w, powers, *jets in out["five_line_weights_after_95_159_221"]
    }
    results = {}
    # Independently sample the complete rational numerator on a circle and
    # extract the five requested coefficients of the contracted master series.
    radius = mp.mpf("0.00027")
    phases = [mp.expj(2 * mp.pi * (j + mp.mpf("0.37")) / 24) for j in range(24)]
    for fi, (_, flavour) in enumerate(SOURCES):
        record = {}
        for boundary in ("s4", "s0"):
            total = [mp.mpc(0) for _ in ORDERS]
            original = total.copy()
            errors = [mp.mpf(0) for _ in ORDERS]
            at_nodes = [mp.mpc(0) for _ in phases]
            for w, r, shift, geometric, normal, data in rows:
                powers, jets = lookup[w]
                factors = [1]
                for (a, b), k in zip(
                    out["epsilon_factors_constant_then_linear"], powers, strict=True
                ):
                    for _ in range(k):
                        factors = polynomial_product(factors, a, b)
                den = polynomial_product(factors, 1, -2) if geometric else factors
                re, im = [source_series(v, den, shift) for v in jets[fi]]
                first = min(set(re) | set(im), default=0)
                if first - shift < -4:
                    raise ValueError(f"T1[{r}] needs canonical weights above four")
                nat = direct.get((flavour, w), [])
                master, err = data[boundary]
                for j, n in enumerate(ORDERS):
                    for k, (z, sigma) in enumerate(zip(master, err, strict=True)):
                        i = n + shift - k
                        c = mp.mpc(number(re.get(i, 0)), number(im.get(i, 0))) / normal
                        total[j] += c * z
                        errors[j] += abs(c) * sigma
                        d = sum(
                            (
                                mp.mpc(number(p[0]), number(p[1]))
                                * (2 ** (i - t) if geometric else int(t == i))
                                for t, p in enumerate(nat)
                                if t <= i
                            ),
                            mp.mpc(0),
                        )
                        original[j] += d * z / normal
                for j, phase in enumerate(phases):
                    e = radius * phase
                    nre, nim = [value(poly, e) / s for s, poly in jets[fi]]
                    numerator = (nre + mp.j * nim) / prod(
                        (a + b * e) ** n
                        for (a, b), n in zip(
                            out["epsilon_factors_constant_then_linear"],
                            powers,
                            strict=True,
                        )
                    )
                    at_nodes[j] += (
                        numerator
                        * value(master, e)
                        / (normal * e**shift * (1 - 2 * e if geometric else 1))
                    )
            check = [
                sum(z * p ** (-i) for z, p in zip(at_nodes, phases, strict=True))
                / len(phases)
                / radius**i
                for i in ORDERS
            ]
            gap = max(
                abs(a - b) / max(1, abs(a)) for a, b in zip(total, check, strict=True)
            )
            if gap > mp.mpf("2e-50"):
                raise ValueError(
                    f"independent regulator contour failed for {flavour}, {boundary}: {gap}"
                )
            record[boundary] = {
                "recombined": list(map(pair, total)),
                "direct": list(map(pair, original)),
                "induced": list(
                    map(pair, [a - b for a, b in zip(total, original, strict=True)])
                ),
                "propagated_master_error_L1": [mp.nstr(x, 14) for x in errors],
                "regulator_contour_max_scaled_difference": mp.nstr(gap, 12),
            }
            if boundary == "s4":
                first_total, first_errors = total, errors
            else:
                diff = [abs(a - b) for a, b in zip(total, first_total, strict=True)]
                if any(
                    d > e + f + mp.mpf("1e-80") * max(1, abs(x))
                    for d, e, f, x in zip(
                        diff, errors, first_errors, total, strict=True
                    )
                ):
                    raise ValueError(
                        "signed graph sum exceeds combined boundary estimates"
                    )
                record["absolute_boundary_differences"] = [mp.nstr(x, 14) for x in diff]
        results[flavour] = record
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("weights", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--ancillary", type=Path)
    args = p.parse_args()
    mp.mp.dps = 95
    start = perf_counter()
    raw = gzip.decompress(args.weights.read_bytes())
    out = json.loads(raw)
    points = {}
    timings = {}
    direct = base_weights(out, {topology(m, d) for m, *_ in MAPPING for d in (0, 1)})
    for label, name in (
        ("500_GeV", "two-loop-D0937-planar-daughters.json"),
        ("fixed_mass_paper1", "two-loop-D0937-fixed-mass-paper1-T1.json"),
    ):
        raw_table = (ROOT / "benchmarks" / name).read_bytes()
        t = json.loads(raw_table)
        begin = perf_counter()
        perm, rows = kernels(t)
        scalars = scalar_jets(rows)
        rec = {
            "T1_transport_sha256": hashlib.sha256(raw_table).hexdigest(),
            "native_chart": t["native_event"]["coordinates"],
            "two_boundary_scalar_integrals": scalars,
        }
        timings[label + "_scalar_point_seconds"] = perf_counter() - begin
        if label == "500_GeV":
            if t["native_event"]["coordinates"] != out["chart"]:
                raise ValueError("wrong helicity event")
            begin = perf_counter()
            rec["signed_graphs"] = signed(out, rows, direct)
            timings["signed_contraction_and_contour_check_seconds"] = (
                perf_counter() - begin
            )
            literal = verify_ancillary(args.ancillary, perm) if args.ancillary else None
        points[label] = rec
    result = {
        "schema": "ttH-shared-five-line-twelve-T1-integrals-v1",
        "scope": "Bare 500 GeV H11 colour singlets, one massive top. Twelve selected five-line integrals after the specified upper, 223, 95, 159 and 221 substitutions. Both direct and induced weights are included. The second endpoint is scalar only.",
        "signed_epsilon_orders": ORDERS,
        "normalization": t["measure"],
        "source_weights_logical_sha256": hashlib.sha256(raw).hexdigest(),
        "points": points,
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(
        json.dumps(
            {
                "physical_file_sha256": hashlib.sha256(
                    args.output.read_bytes()
                ).hexdigest(),
                "published_ancillary_check": literal,
                **timings,
                "in_process_including_file_output_seconds": perf_counter() - start,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
