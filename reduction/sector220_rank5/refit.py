"""Recover all 520 × 13 scalar coefficients over Q(epsilon) from the fitted prime images."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm
from pathlib import Path
from time import perf_counter

from common import (
    HERE,
    ROWS,
    digest,
    encoded,
    packed_scalar_bytes,
    read,
    require,
    table_at,
)


@lru_cache(maxsize=8192)
def crt_inverse(modulus, p):
    return pow(modulus % p, -1, p)


@lru_cache(maxsize=4096)
def maximal_quotient(value, modulus):
    """The Euclidean remainder before the largest quotient is a signed rational image."""
    if not value:
        return Fraction(0)
    a, b, s, t = modulus, value, 0, 1
    best, num, den = 0, 0, 1
    while b:
        q, rem = divmod(a, b)
        if q > best:
            best, num, den = q, b, t
        a, b, s, t = b, rem, t, s - q * t
    if gcd(num, den) != 1 or gcd(den, modulus) != 1:
        raise ValueError("noninvertible rational reconstruction")
    return Fraction(num, den)


def heval(polynomial, x, p):
    v = 0
    for c in reversed(polynomial):
        v = (v * x + c.numerator * pow(c.denominator % p, -1, p)) % p
    return v


def fit_group(images, checks, pcheck):
    shapes = {
        (len(a), len(b), next(i for i, v in enumerate(b) if v)) for _, a, b in images
    }
    require(len(shapes) == 1, "inconsistent finite-field shapes")
    n, d, _ = shapes.pop()
    residues = [0] * (d + n)
    modulus = 1
    for p, a, b in images:
        inverse = crt_inverse(modulus, p)
        residues = [
            r + modulus * (((v - r) * inverse) % p)
            for r, v in zip(residues, b + a, strict=True)
        ]
        modulus *= p

    def guess(carry):
        common = 1
        values = []
        for r in residues:
            coefficient = maximal_quotient((r * common) % modulus, modulus) / common
            values.append(coefficient)
            if carry:
                common = lcm(common, coefficient.denominator)
        a, b = values[d:], values[:d]
        if all(
            heval(a, x, pcheck) == y * heval(b, x, pcheck) % pcheck
            and heval(b, x, pcheck)
            for x, y in checks
        ):
            return [str(x) for x in a], [str(x) for x in b]
        return None

    for carry in (True, False):
        try:
            fn = guess(carry)
        except ValueError:
            continue
        if fn is not None:
            return fn
    raise ValueError("rational reconstruction disagrees with the unused field values")


def refit():
    data = read(HERE / "field-fit.json.gz")
    survey_prime, survey = data["survey"]
    pcheck, held = data["checks"]
    nt = len(read(HERE / "manifest-500.json.gz")["targets"])
    n_cells = nt * len(ROWS)
    require(all(len(v) == n_cells for _, v in survey + held), "field cell count")
    groups, first, assignment = {}, [], []
    for i, fingerprint in enumerate(zip(*(v for _, v in survey), strict=True)):
        if not any(fingerprint):
            assignment.append(None)
            require(all(not values[i] for _, values in held), "false zero cell")
        else:
            if fingerprint not in groups:
                groups[fingerprint] = len(groups)
                first.append(i)
            assignment.append(groups[fingerprint])
    pool = defaultdict(list)
    primes = []
    for p, active, fits in data["images"]:
        require(
            p not in (survey_prime, pcheck, *primes),
            "repeated training or holdout prime",
        )
        primes.append(p)
        require(len(set(active)) == len(active), "duplicate field image")
        for g, f in zip(active, fits, strict=True):
            if f is not None:
                pool[g].append((p, *f))
    require(
        len(primes) == 64
        and set(pool) == set(range(len(first)))
        and len(first) == 6667,
        "incomplete set of field images",
    )
    functions = [
        fit_group(pool[g], [(x, v[i]) for x, v in held], pcheck)
        for g, i in enumerate(first)
    ]
    targets = []
    for wi, w in enumerate(read(HERE / "manifest-500.json.gz")["targets"]):
        terms = []
        for ri, r in enumerate(ROWS):
            g = assignment[wi * len(ROWS) + ri]
            if g is not None:
                a, b = functions[g]
                terms.append(
                    {"T1_row": r, "function": {"denominator": b, "numerator": a}}
                )
        targets.append({"terms": terms, "word": w})
    return {"T1_rows": list(ROWS), "targets": targets}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        help="write the conventional scalar table, or the compact release packet with a .gz suffix",
    )
    args = parser.parse_args()
    start = perf_counter()
    reconstructed = refit()
    require(reconstructed == table_at("500"), "canonical rational coefficients differ")
    if args.output:
        args.output.write_bytes(
            packed_scalar_bytes(reconstructed)
            if args.output.suffix == ".gz"
            else encoded(reconstructed)
        )
    print(
        json.dumps(
            {
                "targets": 520,
                "cells": 6760,
                "distinct_nonzero": 6667,
                "primes": 64,
                "sha256": digest(reconstructed["targets"]),
                "seconds": perf_counter() - start,
            }
        )
    )
