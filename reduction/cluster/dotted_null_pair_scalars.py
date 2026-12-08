"""Integrate the scalar words with dots in the four-line daughters 92 and 156."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
from time import perf_counter

import mpmath as mp
from evaluate_massless_five_line import laurent
from evaluate_three_line_sunsets import POINTS, text_pair
from null_pair_four_line import at_parameter, form, gauss, sectors
from reduce_five_line_triangles import write_gzip
from reduce_shared_triangle_chain import convolve
from shared_nonplanar_requests import mask
from sunset_integrals import number
from verify_shared_triangle_chain import value

MASKS = (92, 156)
ORDERS = tuple(range(-4, 2))


def build(rows):
    result = {}
    cases = sectors()
    for m in MASKS:
        _, order, signs = cases[m]
        rules = []
        for w, *_ in rows:
            if mask(w) != m or min(w) < 0:
                continue
            a, b, c, d = (w[j] for j in order)
            if d != 1:
                raise ValueError("the massive singleton has a dot")
            rules.append({"word": w, "a_b_c": [a, b, c]})
        z = [at_parameter(t, order, signs, None)[0] for t in (0, 1)]
        result[m] = {"z_affine_endpoints": z, "rules": rules}
    return result


def scalar(a, b, c, z0, z1, e):
    """Feynman parameter t belongs to the second of the null-separated lines."""
    total = a + b + c
    u, v, h = total - 3 + 2 * e, total - 2 + e, 2 - e
    pref = (-1) ** (total + 1) * mp.gammaprod(
        [mp.mpc(v), h - a - b, h - c, u],
        [h, a, b, c],
    )
    if z0 == z1:
        return pref * mp.beta(a, b) * gauss(u, v, h, z0)
    delta = z1 - z0
    degree = a + b - 2
    # Integer shifts integrate 2F1 repeatedly. Extra digits protect the endpoint
    # differences if the two virtualities nearly coincide.
    lost = max(0, int(mp.ceil(-mp.log10(abs(delta) / max(1, abs(z0), abs(z1))))))
    with mp.extradps(8 + (degree + 1) * lost):
        prim0, prim1 = [], []
        scale = mp.mpf(1)
        for j in range(1, degree + 2):
            scale *= (h - j) / ((u - j) * (v - j) * delta)
            prim0.append(scale * gauss(u - j, v - j, h - j, z0))
            prim1.append(scale * gauss(u - j, v - j, h - j, z1))
        moments = []
        for k in range(degree + 1):
            s = sum(
                (-1) ** j * (factorial(k) // factorial(k - j)) * prim1[j]
                for j in range(k)
            )
            moments.append(s + (-1) ** k * factorial(k) * (prim1[k] - prim0[k]))
        return pref * sum(
            (-1) ** j * comb(a - 1, j) * moments[b - 1 + j] for j in range(a)
        )


def weight_parts(row, factors):
    _, powers, *groups = row
    den = [1]
    for factor, n in zip(factors, powers, strict=True):
        for _ in range(n):
            den = convolve(den, factor)
    return [([Q(x, scale) for x in p], den) for g in groups for scale, p in g]


def sample_sector(section, point, eps):
    z0, z1 = (number(form(q, (Q(1), *point))) for q in section["z_affine_endpoints"])
    return {
        tuple(rule["word"]): [scalar(*rule["a_b_c"], z0, z1, e) for e in eps]
        for rule in section["rules"]
    }


def contour(values, phases, radius, n):
    return mp.fsum(z * ph ** (-n) for z, ph in zip(values, phases, strict=True)) / (
        len(values) * radius**n
    )


def evaluate(table, chart, weights, factors, count, radius):
    r = mp.mpf(radius)
    phases = [mp.expj(2 * mp.pi * (k + mp.mpf(".17")) / count) for k in range(count)]
    eps = [r * ph for ph in phases]
    scalar_rows = {}
    for section in table.values():
        scalar_rows.update(sample_sector(section, chart, eps))
    jets = {
        w: [contour(z, phases, r, n) for n in ORDERS] for w, z in scalar_rows.items()
    }
    for w, z in scalar_rows.items():
        if abs(contour(z, phases, r, -5)) > mp.mpf("1e-35"):
            raise ValueError(f"unexpected fifth-order pole in scalar {w}")
    signed = {}
    if weights is not None:
        for index, flavour in enumerate(("n_l^0", "n_l^1")):
            subtotal = [mp.mpc(0) for _ in range(5)]
            unexpanded = [mp.mpc(0) for _ in eps]
            for w, z in scalar_rows.items():
                pair = weight_parts(weights[w], factors)[2 * index : 2 * index + 2]
                parts = [laurent(p, d, 4) for p, d in pair]
                if any(min(s, default=0) < -1 for s in parts):
                    raise ValueError("daughter weight needs deeper scalar expansion")
                for i, target in enumerate(range(-4, 1)):
                    for j, scalar_order in enumerate(ORDERS):
                        weight = mp.mpc(
                            *(number(s.get(target - scalar_order, 0)) for s in parts)
                        )
                        subtotal[i] += weight * jets[w][j]
                numeric = [
                    (list(map(number, p)), list(map(number, d))) for p, d in pair
                ]
                for i, e in enumerate(eps):
                    v = mp.mpc(*(value(p, e) / value(d, e) for p, d in numeric))
                    unexpanded[i] += z[i] * v
            separate = [contour(unexpanded, phases, r, n) for n in range(-4, 1)]
            if abs(contour(unexpanded, phases, r, -5)) > mp.mpf("1e-32") or any(
                abs(x - y) > mp.mpf("1e-32") * max(1, abs(x))
                for x, y in zip(subtotal, separate, strict=True)
            ):
                raise ValueError(
                    "signed Laurent convolution or its regulator depth failed"
                )
            signed[flavour] = list(map(text_pair, subtotal))
    return {
        "scalars": [
            {"word": w, "laurent": list(map(text_pair, v))}
            for w, v in sorted(jets.items())
        ],
        "signed": signed,
    }


def run(weights, output):
    mp.mp.dps = 82
    start = perf_counter()
    raw = gzip.decompress(weights.read_bytes())
    doc = json.loads(raw)
    digest_in = hashlib.sha256(raw).hexdigest()
    if doc[
        "schema"
    ] != "ttH-shared-four-line-weights-from-five-line-triangles-v1" or doc[
        "flavours"
    ] != ["n_l^0", "n_l^1"]:
        raise ValueError("expected the ordered two-flavour five-to-four weights")
    rows = doc["four_line_induced"]
    loaded = perf_counter()
    table = build(rows)
    if any(len(sec["rules"]) != 7 for sec in table.values()):
        raise ValueError("unexpected scalar input coverage")
    weights_by_word = {tuple(r[0]): r for r in rows if min(r[0]) >= 0}
    parameters = doc["epsilon_factors_constant_then_linear"]
    built = perf_counter()
    times = {
        "read_weights_seconds": loaded - start,
        "symbolic_scalar_parameter_map_seconds": built - loaded,
    }
    points = {}
    for name, path in POINTS:
        chart = tuple(
            map(Q, json.loads(path.read_bytes())["native_event"]["coordinates"])
        )
        tic = perf_counter()
        fitted = name == "500_GeV"
        if fitted and chart != tuple(map(Q, doc["chart"])):
            raise ValueError("different fitted event")
        if name == "fixed_mass_paper1" and chart[0] != Q(1562500, 3003289):
            raise ValueError("incorrect rational mass at paper1")
        point = evaluate(
            table, chart, weights_by_word if fitted else None, parameters, 24, ".0004"
        )
        times[name + "_point_with_output_assembly_seconds"] = perf_counter() - tic
        points[name] = {"chart": list(map(str, chart)), **point}
    out = {
        "schema": "ttH-five-line-daughters-null-pair-14-scalars-v1",
        "scope": "All fourteen numerator-free four-line daughter words in masks 92 and 156, weighted only by the preceding five-to-four substitution. Bare 500 GeV H11 singlets with one massive top. The exact-mass paper1 endpoint contains scalar data only.",
        "sources": doc["sources"],
        "five_to_four_weights_logical_sha256": digest_in,
        "scalar_orders": ORDERS,
        "signed_orders": list(range(-4, 1)),
        "masks": {
            m: {
                "z_affine_endpoints": [
                    list(map(str, q)) for q in sec["z_affine_endpoints"]
                ],
                "rules": sec["rules"],
            }
            for m, sec in table.items()
        },
        "points": points,
    }
    digest = write_gzip(output, out)
    return {
        **times,
        "logical_sha256": digest,
        "in_process_including_output_seconds": perf_counter() - start,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("weights", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.weights, args.output), indent=2))
