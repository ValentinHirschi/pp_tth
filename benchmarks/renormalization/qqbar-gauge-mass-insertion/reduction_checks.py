"""Exact checks of the signed target list, reconstruction rows and scalar depth."""
import copy
import json
from collections import Counter
from fractions import Fraction


def ensure(test, message):
    if not test:
        raise ValueError(message)


def compact_key(family):
    return json.dumps([family["family"], family["coordinates"]], sort_keys=True, separators=(",", ":"))


def normalized(polynomial):
    values = list(map(Fraction, polynomial))
    while values and not values[-1]:
        values.pop()
    return values


def multiply(left, right):
    result = [Fraction(0)] * (len(left) + len(right))
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] += a*b
    return normalized(result)


def rational_equal(term, numerator, denominator):
    actual_num, actual_den = (normalized(term[k]) for k in ("numerator", "denominator"))
    return bool(actual_den and normalized(denominator)) and (
        multiply(actual_num, denominator) == multiply(numerator, actual_den))


def constant(term):
    num, den = (normalized(term[k]) for k in ("numerator", "denominator"))
    order = next(i for i, x in enumerate(den) if x)
    ensure(not any(num[:order]), "selected dotted box has a spurious pole")
    return num[order]/den[order] if len(num) > order else 0


def check_signed_rows(manifest, table):
    """Check all target identities, exact epsilon valuations and held-out prime evidence."""
    def keys(families, row_key):
        result = []
        count = Counter()
        for f in families:
            fk = compact_key(f)
            length = len(f["family"]["propagators"])
            for row in f[row_key]:
                powers = row if row_key == "targets" else row["powers"]
                count[any(p > 1 for p in powers[:length])] += 1
                result.append((fk, tuple(powers)))
        ensure(len(result) == len(set(result)) == 1184 and
               count == {False: 544, True: 640}, "signed target census or duplication")
        return set(result)

    ensure(keys(manifest["families"], "targets") == keys(table["families"], "rows"),
           "manifest and RustRed families, coordinates or powers differ")
    minima = {}
    ncorners = 0
    for f in table["families"]:
        length = len(f["family"]["propagators"])
        ncorners += len(f["masters"])
        lines = []
        for powers in f["masters"]:
            ensure(all(x in (0, 1) for x in powers[:length]) and not any(powers[length:]),
                   "local master is not an undotted unit corner")
            lines.append(sum(powers[:length]))
        evidence = f["evidence"]
        training = set(evidence["training_primes"])
        verify = {r["prime"] for r in evidence["verification"]}
        checks = {r["prime"] for r in evidence["all_entries_checked"]}
        ensure(training and verify and checks and
               not (training & verify or training & checks or verify & checks) and
               all(r["independent_pivots"] for r in evidence["verification"]+evidence["all_entries_checked"]),
               "independent prime and pivot checks")
        for row in f["rows"]:
            for t in row["terms"]:
                n, d = (next(i for i, v in enumerate(t[k]) if Fraction(v))
                        for k in ("numerator", "denominator"))
                l = lines[t["master"]]
                minima[l] = min(minima.get(l, n-d), n-d)
    ensure(ncorners == 129 and minima == {1: -1, 2: -1, 3: 0, 4: 0, 5: 0},
           "exact order demand by topology")
    h, s, t13, t14, t23, t24 = map(Fraction, table["point"]["coordinates"])
    d3, d4 = s+t14+t24-2, s+t13+t23-2

    def row(family, powers):
        return next(r["terms"] for r in table["families"][family]["rows"] if r["powers"] == powers)

    tri = row(6, [1, 1, 1, 0, 0])
    ensure(len(tri) == 1 and rational_equal(tri[0], [1, -2], [0, s]), "massless triangle IBP")
    for family, inv in ((14, d3), (18, d4)):
        terms = {t["master"]: t for t in row(family, [1, 2, 0, 0, 0])}
        ensure(set(terms) == {0, 1} and rational_equal(terms[0], [-1, 2], [inv]) and
               rational_equal(terms[1], [1, -1], [inv]), "dotted massive bubble IBP")
    for family, inv in ((1, t24-1), (11, d3)):
        box = next(t for t in row(family, [1, 1, 1, 2, 0]) if t["master"] == 0)
        ensure(constant(box) == 1/inv, "dotted box IBP at epsilon zero")

    # Perturb an actual exported row. The polynomial identity must reject it.
    wrong = copy.deepcopy(next(t for t in row(14, [1, 2, 0, 0, 0]) if t["master"] == 0))
    wrong["numerator"][0] = str(Fraction(wrong["numerator"][0])+Fraction(1, 10**6))
    ensure(not rational_equal(wrong, [-1, 2], [d3]), "altered bubble coefficient escaped detection")
