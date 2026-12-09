"""Recompute full observed support and exact support in each distributed numerator block."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import evalobj
from shared import (
    DATA,
    MASKS,
    VARS,
    features,
    object_path,
    read_json,
    structure_path,
    write_json,
)

AXES = ("eps", "h", *VARS)


def classes(counts):
    return [[list(key), count] for key, count in sorted(counts.items(), key=lambda t: (-t[1], t[0]))]


def class_digest(table):
    ordered = sorted((sorted(axes), count) for axes, count in table)
    return hashlib.sha256(json.dumps(ordered, separators=(",", ":")).encode()).hexdigest()


def factor_variables(encoded):
    # In the file each factor is a list of [five exponents, integer coefficient] pairs.
    return {
        name: {v for powers, coefficient in terms for v, k in zip(VARS, powers) if k and coefficient}
        for name, terms in encoded.items()
    }


def dependencies(num, exponents, factor_axes):
    used = set(num)
    for f, power in exponents.items():
        if power:
            used.update(("eps",) if f.startswith("eps:") else factor_axes[f])
    return tuple(v for v in AXES if v in used)


def summarize():
    out = {}
    for mask in MASKS:
        whole = read_json(structure_path(mask))
        factor_axes = factor_variables(whole["kinematic_factors"])
        full_classes = Counter()
        h_words, p_words, words, exceptions = set(), set(), set(), []
        for word, row, factors, d in whole["entries"]:
            w = tuple(word)
            words.add(w)
            num = {v for v in AXES if d[v] > 0}
            full_classes[dependencies(num, factors, factor_axes)] += 1
            poly = bool(num.intersection(whole["poly_vars"]))
            if "h" in num:
                h_words.add(w)
            if poly:
                p_words.add(w)
            if ("h" in num) != poly:
                exceptions.append([word, row])
        fitted_top = {w for w in words if features(w, mask)[1]}
        if h_words != p_words or fitted_top != h_words:
            raise ValueError("word-level polynomial support differs")
        report = {
            "words": len(words),
            "entries": len(whole["entries"]),
            "observed_classes": classes(full_classes),
            "observed_pure_constants": full_classes[()],
            "words_depending_on_h_and_polynomial_invariants": len(h_words),
            "entries_depending_on_polynomial_invariants_without_h": exceptions,
            "exact_objects": {},
        }
        obj = evalobj.load(object_path(mask))
        object_axes = factor_variables(obj.kin)
        for rank in (1, 2):
            selected = [e for e in obj.entries if features(e.key[0], mask)[2] <= rank]
            counts = Counter()
            for e in selected:
                numerator = {v for v, k in zip(AXES, e.powers.max(axis=0)) if k}
                counts[dependencies(numerator, e.factors, object_axes)] += 1
            report["exact_objects"][str(rank)] = {
                "words": len({e.key[0] for e in selected}),
                "entries": len(selected),
                "primitive_representation_classes": classes(counts),
                "pure_constants": counts[()],
            }
        out[str(mask)] = report
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    a = ap.parse_args()
    report = summarize()
    write_json(a.output, report)
    independent = read_json(DATA / "independent-reference.json")
    for mask, record in report.items():
        tables = {"whole": record["observed_classes"]}
        tables.update(
            (rank, data["primitive_representation_classes"]) for rank, data in record["exact_objects"].items()
        )
        if {key: class_digest(table) for key, table in tables.items()} != independent[mask][
            "support_class_sha256"
        ]:
            raise ValueError("full-rational support classes differ from the independent raw parser")
    if report != read_json(DATA / "support.json"):
        raise ValueError("rank or variable support differs from the checked fixture")


if __name__ == "__main__":
    main()
