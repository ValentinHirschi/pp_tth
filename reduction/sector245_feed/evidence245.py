"""Signed upstream word, ordering and corrected proper-remainder checks."""

import hashlib
import json
from collections import Counter

from cut245 import Plan, load, parent, value
from field_checks import Plan as ParentPlan
from field_checks import value as rational
from physical245 import model
from remainder245 import EPS, LABELS, PRIME
from source245 import FLAVOURS
from triangle import mask


def source_certificates(source):
    fixture = parent.load("daughter-checks")
    prime = fixture["cert_prime"]
    eps = fixture["cert_eps"]
    if (prime, eps) != (2**61 - 1, [1234567, 7654321, 2470215]):
        raise ValueError("Wrong public mask-247 certificate points")
    for i, x in enumerate(eps):
        signed = source.daughters(x, prime)
        for f in FLAVOURS:
            for j, kind in enumerate(("total", "induced")):
                label = f.replace("n_l", "n_l^") + ":" + kind
                reference = {
                    tuple(w): cells[i]
                    for w, _, cells in fixture["rows"][label]["terms"]
                    if mask(w) == 245
                }
                got = {w: v[j * 2 : j * 2 + 2] for w, v in signed[f].items()}
                if len(got) != 549 or got != reference:
                    raise ValueError(
                        f"Signed upstream 247→245 source differs at {label}/{x}"
                    )
    return len(eps) * 4 * 549


def parent_ordering(source):
    """Check the upstream 247 ordering independently of the local 245 ordering."""
    x = EPS[0]
    left = source.daughters(x, PRIME)
    right = source.daughters(x, PRIME, ParentPlan(source.packet, "kalt"))
    words = [set(v["n_l1"]) for v in (left, right)]
    if any(set(v["n_l0"]) != w for v, w in zip((left, right), words, strict=True)):
        raise ValueError("Upstream 247 source support differs between flavours")
    if tuple(map(len, words)) != (549, 154) or len(words[1] - words[0]) != 6:
        raise ValueError("Changed support of the alternative 247 normal form")
    # The alternate six-line plan covers all six extra words of the shorter parent form.
    plan = Plan(load("plans.json.gz"), "alternate")
    plan.targets.update(words[1])
    cut = plan.kernels(x, PRIME).physical

    def project(source_rows, j, i):
        return sum(cut[w][j] * v[i] for w, v in source_rows.items()) % PRIME

    out = {}
    for f in FLAVOURS:
        a = [[project(left[f], j, i) for i in range(4)] for j in (0, 1)]
        b = [[project(right[f], j, i) for i in range(4)] for j in (0, 1)]
        if a != b or not all(all(v) for v in a):
            raise ValueError("Upstream 247 ordering changes the 245 physical top")
        out[f] = a
    return {
        "prime": PRIME,
        "epsilon": x,
        "default_247_words": 549,
        "alternate_247_words": 154,
        "only_alternate_247_words": 6,
        "alpha_beta_times_total_induced_Re_Im": out,
    }


def semantic_digest(values):
    """Digest complete signed modular arrays in the declared component and word order."""
    return hashlib.sha256(
        json.dumps(values, separators=(",", ":")).encode()
    ).hexdigest()


def historical_values(old):
    words = sorted({tuple(w) for row in old["remainder"].values() for w, _ in row})
    out = []
    for x in EPS:
        for label in LABELS:
            f, kind, part = label.split("-")
            key = (
                f.replace("n_l", "n_l^")
                + f"|16|{kind}|{('Re', 'Im').index(part)}|eps={x}"
            )
            row = {tuple(w): v for w, v in old["remainder"][key]}
            out.append([row.get(w, 0) for w in words])
    return {"words": semantic_digest(words), "residues": semantic_digest(out)}


def proper_checks(campaign, correction, certs, fits, packet, route, row_sectors):
    """Invert the handoff correction and recover every signed value of each old certificate."""
    native_mu = {tuple(w): v for w, v in packet["mu"]}
    missing = {tuple(w): v for w, v in correction["omitted_terms"]}
    if (len(native_mu), sum(mask(w) != 245 for w in native_mu), len(missing)) != (
        21,
        15,
        9,
    ):
        raise ValueError("Incomplete μ11 definition or correction support")
    if any(native_mu.get(w) != v for w, v in missing.items()) or Counter(
        map(mask, missing)
    ) != {244: 3, 181: 3, 117: 3}:
        raise ValueError(
            "The correction has the wrong lower μ labels or rational weights"
        )
    projected, _ = model(fits["default"])
    edges = route["native_D_to_D0409_and_T1"]
    lower = {}
    for m, record in campaign["lower_sectors"]["masks"].items():
        im = sum(
            1 << (edges[d]["T1_rho"] - 1) for d in range(1, 9) if int(m) >> (d - 1) & 1
        )
        rows = [r for r, s in enumerate(row_sectors, 1) if s == im]
        if im != record["T1_sector"] or len(rows) != record["published_T1_masters"]:
            raise ValueError("A native proper mask has the wrong paper image")
        lower[int(m)] = {"T1_sector": im, "published_rows": rows}
    result = {}
    sets = []
    for name, cert in certs.items():
        if (cert["prime"], cert["epsilon"], cert["components"]) != (
            PRIME,
            list(EPS),
            LABELS,
        ):
            raise ValueError(
                "Wrong proper-certificate field, regulators or component order"
            )
        words = list(map(tuple, cert["words"]))
        n = {"default": 8838, "alternate": 9294}[name]
        if (
            len(words) != n
            or words != sorted(set(words))
            or set(map(mask, words)) != set(lower)
        ):
            raise ValueError("Incomplete proper-remainder support")
        index = {w: i for i, w in enumerate(words)}
        rows = cert["values"]
        if len(rows) != 24 or any(
            len(row) != n or any(v <= 0 or v >= PRIME for v in row) for row in rows
        ):
            raise ValueError("Incomplete signed proper residue arrays")
        old = []
        for i, x in enumerate(EPS):
            for j, label in enumerate(LABELS):
                f, kind, part = label.split("-")
                nums, den = projected[f"{f}-16-{kind}"]
                beta = rational([nums[2 + ("Re", "Im").index(part)], den], x, PRIME)
                row = rows[8 * i + j].copy()
                for w, mu in missing.items():
                    delta = beta * value(mu, PRIME) % PRIME
                    if not delta:
                        raise ValueError("A required proper μ correction vanished")
                    k = index[w]
                    row[k] = (row[k] + delta) % PRIME
                old.append(row)
        expected = campaign["historical_lower_semantic_sha256"][name]
        if {
            "words": semantic_digest(words),
            "residues": semantic_digest(old),
        } != expected:
            raise ValueError(
                f"The complete corrected {name} remainder fails the historical handoff"
            )
        sets.append(set(words))
        result[name] = {
            "words_per_component": n,
            "corrected_cells": 9 * 8 * 3,
            "native_word_counts": dict(sorted(Counter(map(mask, words)).items())),
        }
    if set(result) != {"default", "alternate"} or sets[0] == sets[1]:
        raise ValueError("The two proper remainders must have different supports")
    result["lower_sectors"] = lower
    result["shared_words_between_245_orders"] = len(sets[0] & sets[1])
    return result
