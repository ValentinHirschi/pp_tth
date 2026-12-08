"""Compare a producer's five-line values with the independent black-box reference.

Sector-213 copy of the black box's check_blackbox.py.  compare() and the
entry test are unchanged; load_reference() reads the pinned mask-213 entries
(sector213_pinned.py, with the SHA-256 of the original reference files and of
the original checker) instead of the black box's own directory, so the
comparison needs no untracked campaign.  The self-test checks the pinned
reference (s4 values against themselves with the default rel, s0 values at
rel 0); mutation receipts are produced by sector213_blackbox.py.

Producer file (JSON), one endpoint per file:

    {"point": "500_GeV" | "fixed_mass_paper1",
     "words": [{"word": [11 ints], "orders": [n0, n0+1, ...],          # or
                "laurent": [[re, im], ...]}],                           # "scalar_orders"
     "scalar_orders": [...]}       # optional global order list (sector-149 layout)

Every reference entry (word, order) present in the producer file is compared.
An entry passes if

    |producer - reference| <= tolerance_entry + rel * max_n |reference_n(word)|,

where tolerance_entry (in the reference) is ten times the sum of the propagated
T1 boundary error, the s4/s0 difference and the two-radius IBP difference, and
rel (default 1e-12) is the producer's own claimed relative precision.

    python -B check_blackbox.py PRODUCER.json [--rel 1e-12] [--require-all]
    python -B check_blackbox.py --self-test      # reference passes, all mutations fail

Exit status 0 = pass, 1 = failure, 2 = nothing comparable.
"""

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

from sector213_pinned import blackbox_reference


def num(pair):
    """Exact-ish complex from a [re, im] string pair (Fraction keeps all digits)."""
    return complex(float(Fraction(pair[0])), float(Fraction(pair[1]))), (Fraction(pair[0]), Fraction(pair[1]))


def absdiff(a, b):
    re, im = a[0] - b[0], a[1] - b[1]
    return float((re * re + im * im)) ** 0.5


def load_reference(point):
    return blackbox_reference(point)


def producer_entries(doc):
    glob = doc.get("scalar_orders")
    out = {}
    for w in doc["words"]:
        orders = w.get("orders", glob)
        if orders is None:
            raise ValueError("producer word without orders")
        for n, v in zip(orders, w["laurent"]):
            out[tuple(w["word"]), n] = num(v)[1]
    return out


def compare(doc, rel=1e-12, require_all=False, quiet=False):
    ref = load_reference(doc["point"])
    prod = producer_entries(doc)
    checked, failed, missing = 0, [], []
    worst = 0.0
    for w in ref["words"]:
        key = tuple(w["word"])
        scale = max(abs(complex(*map(float, e["value"]))) for e in w["entries"])
        for e in w["entries"]:
            k = (key, e["order"])
            if k not in prod:
                missing.append(k)
                continue
            r = (Fraction(e["value"][0]), Fraction(e["value"][1]))
            d = absdiff(prod[k], r)
            allowed = float(e["tolerance"]) + rel * scale
            checked += 1
            worst = max(worst, d / allowed)
            if d > allowed:
                failed.append({"word": list(key), "order": e["order"], "label": w["label"],
                               "abs_difference": d, "allowed": allowed})
    report = {"point": doc["point"], "entries_checked": checked, "entries_failed": len(failed),
              "entries_missing": len(missing), "max_difference_over_allowed": worst,
              "failures": failed[:20]}
    if not quiet:
        print(json.dumps(report, indent=1))
    if checked == 0:
        return 2, report
    if failed or (require_all and missing):
        return 1, report
    return 0, report


def self_test():
    results = {}
    ok = True
    for point in ("500_GeV", "fixed_mass_paper1"):
        ref = load_reference(point)
        doc = {"point": point, "words": [{"word": w["word"], "orders": [e["order"] for e in w["entries"]],
                                          "laurent": [e["value"] for e in w["entries"]]} for w in ref["words"]]}
        code, rep = compare(doc, quiet=True)
        results[f"reference-{point}"] = {"exit": code, "max_over_allowed": rep["max_difference_over_allowed"]}
        ok &= code == 0
        doc0 = {"point": point, "words": [{"word": w["word"], "orders": [e["order"] for e in w["entries"]],
                                           "laurent": [e["s0_value"] for e in w["entries"]]} for w in ref["words"]]}
        code, rep = compare(doc0, rel=0, quiet=True)
        results[f"s0-boundary-{point}"] = {"exit": code, "max_over_allowed": rep["max_difference_over_allowed"]}
        ok &= code == 0
    print(json.dumps(results, indent=1))
    print("SELF-TEST", "PASSED" if ok else "FAILED")
    return 0 if ok else 1


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("producer", nargs="?", type=Path)
    p.add_argument("--rel", type=float, default=1e-12)
    p.add_argument("--require-all", action="store_true")
    p.add_argument("--self-test", action="store_true")
    a = p.parse_args()
    if a.self_test:
        sys.exit(self_test())
    if a.producer is None:
        p.error("producer file required")
    code, _ = compare(json.loads(a.producer.read_text()), a.rel, a.require_all)
    sys.exit(code)


if __name__ == "__main__":
    main()
