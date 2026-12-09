"""Native source and ordinary IBP replay at a regulator value over a finite field."""

import gzip
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FLAVOURS = ("n_l^1", "n_l^0")
CLASSES = ("total", "induced")
ROWS = (
    1,
    2,
    3,
    4,
    5,
    6,
    7,
    8,
    12,
    13,
    14,
    15,
    16,
    18,
    19,
    21,
    37,
    38,
    45,
    46,
    47,
    48,
    49,
    50,
    51,
    52,
    80,
    81,
)
UNIT = (0, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0)
MASTERS = (UNIT, (-1, *UNIT[1:]), (*UNIT[:8], -1, 0, 0), (-2, *UNIT[1:]))
ALTERNATIVE = (UNIT, (*UNIT[:-1], -1), (*UNIT[:-2], -1, 0), (*UNIT[:-1], -2))
ZERO = (0, 0, 0, 0)


def require(ok, explanation):
    if not ok:
        raise ValueError(explanation)


def gz(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def mask(word):
    require(len(word) == 11 and max(word[8:]) <= 0, "invalid native index")
    return sum(1 << i for i, power in enumerate(word[:8]) if power > 0)


def mod(x, prime):
    return x.numerator * pow(x.denominator, -1, prime) % prime if prime else x


def reduced(x, prime):
    return x % prime if prime else x


def reciprocal(x, prime):
    return pow(x, -1, prime) if prime else 1 / Fraction(x)


def native_sources(words):
    """Project the two tracked affine numerator packets before either parent reduction."""
    bench = ROOT / "benchmarks"
    fixtures = ROOT / "reduction/fixtures"
    pair = gz(bench / "two-loop-D0937-D0939-all-helicity-numerator.json.gz")
    single = gz(bench / "two-loop-D0496-all-helicity-numerator.json.gz")
    diff = gz(bench / "two-loop-D0939-minus-D0937-all-helicity-numerator.json.gz")
    require(pair["chart"] == single["chart"] == diff["chart"] == words["chart"], "native charts differ")
    require(pair["point"] == single["point"] == diff["point"], "native events differ")
    require(
        pair["colour_multipliers"] == [-6, -6, 1]
        and single["colour_multipliers_of_reference"] == ["0", "0", "1"],
        "native colour basis differs",
    )
    require(
        pair["regulator_degree"] == single["regulator_degree"] == 1
        and pair["spin_order"] == single["spin_order"],
        "native spin/regulator conventions differ",
    )
    upper = []
    for name in ("d0937", "d0496"):
        packet = gz(fixtures / f"two-loop-gg-{name}-complete-native-physical.json.gz")
        require(packet["chart"] == words["chart"], "eight-line chart differs")
        rows = []
        for row in packet["exact_uncut"]["raw_uncut_ordinary_equations"]:
            terms = {}
            for word, (constant, dimension) in row["terms"]:
                a, b = Fraction(constant), Fraction(dimension)
                terms[tuple(word)] = (a + 4 * b, -2 * b)
            rows.append((tuple(row["target"]), terms))
        require(not upper or rows == upper, "the two graphs have different eight-line equations")
        upper = rows
    seeds = {w for w, _ in upper}
    require(len(seeds) == len(upper) == 81 and all(mask(w) == 255 for w in seeds), "eight-line pivots")
    induced = {w for _, row in upper for w in row if mask(w) == 254}
    parts = [[tuple(map(Fraction, v)) for v in hel] for hel in single["component_projectors_conj_B_G"]]
    require(len(parts) == 16, "projectors must cover every helicity")
    previous = json.loads((fixtures / "two-loop-gg-sector126-rows.json").read_bytes())
    previous_checks = json.loads((fixtures / "two-loop-gg-sector126-allspin-checks.json").read_bytes())[
        "support_and_disjointness"
    ]
    new = set(map(tuple, words["words"]))
    full_map = set(map(tuple, words["map_word_support"]))
    native, report = {}, {}
    for index, (flavour, packet, colours) in enumerate(
        zip(FLAVOURS, (pair, single), ((-6, -6, 1), (0, 0, 1)), strict=True)
    ):
        reference = words["parent_word_sources"][flavour]
        targets = set(map(tuple, reference["labels"]))
        factors = [tuple(sum(row[j][h] * colours[j] for j in range(3)) for h in (0, 1)) for row in parts]
        kept, direct = {}, set()
        for record in packet["words"]:
            w = tuple(record[0])
            if mask(w) == 254:
                direct.add(w)
            if w not in seeds and w not in targets:
                continue
            coeff = [Fraction(0) for _ in range(4)]
            for h, (u, v) in enumerate(factors):
                if index == 0:
                    scale = 1 << record[1]
                    values = record[2][4 * h : 4 * h + 4]
                else:
                    power, *values = record[1][5 * h : 5 * h + 5]
                    scale = 1 << power
                for a in (0, 2):
                    x, y = values[a : a + 2]
                    coeff[a] += (u * x - v * y) / scale
                    coeff[a + 1] += (v * x + u * y) / scale
            kept[w] = tuple(coeff)
        old_record = previous[("d0937", "d0496")[index]]
        old = {
            tuple(w)
            for label in (
                "already_integrated_two_words",
                "new_individually_integrated",
                "open_group_integrated_only_as_a_sum",
            )
            for w in old_record[label]
        }
        require(
            len(old) == old_record["all_sector_words"] == (532, 533)[index]
            and all(mask(w) == 222 for w in old),
            "earlier sector-126 word inventory",
        )
        require(
            len(old & new) == 150 and len(old & full_map) == 159, "native word overlap with prior release"
        )
        mother = previous_checks[flavour]
        require(
            mother["seven_line_parents_of_mask222"] == [223, 254]
            and mother["mask222_labels"] == len(old)
            and mother["mask254"]["labels_with_mask254"]
            == mother["mask254"]["mask254_pivots_in_previous_chain"]
            == 0
            and mother["mask254"]["mask254_words_open_in_native_or_eight_line_rows"] == len(targets),
            "previous native 222 source paths or reserved mask-254 labels",
        )
        require(
            set(map(tuple, reference["direct_words"])) == direct
            and set(map(tuple, reference["induced_words"])) == induced
            and targets == direct | induced,
            "direct/induced parent support",
        )
        require(
            (len(targets), len(direct), len(induced), len(direct & induced))
            == ((390, 115, 325, 50), (394, 119, 325, 50))[index],
            "parent support counts",
        )
        require(
            not old.intersection(targets) and all(mask(w) == 254 for w in targets),
            "parent source shares a previous pivot",
        )
        native[flavour] = kept
        report[flavour] = {
            "parent_words": len(targets),
            "eight_line_seeds": len(seeds),
            "direct_words": len(direct),
            "induced_words": len(induced),
            "direct_induced_overlap": len(direct & induced),
            "previous_222_words": len(old),
            "common_222_word_labels": len(old & new),
        }
    return native, upper, report


def native_inputs(native, upper, targets, prime, eps):
    """The mask-255 pivots feed 254. Native 254 weights pass directly through these rows."""
    seed_set = {w for w, _ in upper}
    target_set = set(targets)
    retained = seed_set | target_set
    values = {}
    for flavour in FLAVOURS:
        initial = {
            w: tuple(reduced(mod(v[h], prime) + eps * mod(v[h + 2], prime), prime) for h in (0, 1))
            for w, v in native[flavour].items()
        }
        induced = {w: initial[w] for w in seed_set if w in initial}
        for lead, row in upper:
            weight = induced.pop(lead, (0, 0))
            if weight == (0, 0):
                continue
            a, b = row[lead]
            inv = reciprocal(reduced(mod(a, prime) + eps * mod(b, prime), prime), prime)
            for w, (a, b) in row.items():
                if w == lead or w not in retained:
                    continue
                scale = reduced(-(mod(a, prime) + eps * mod(b, prime)) * inv, prime)
                old = induced.get(w, (0, 0))
                induced[w] = tuple(reduced(z + scale * t, prime) for z, t in zip(old, weight))
        for cl in CLASSES:
            values[flavour, cl] = []
            for w in targets:
                v = induced.get(w, (0, 0))
                d = initial.get(w, (0, 0)) if cl == "total" else (0, 0)
                values[flavour, cl].append(tuple(reduced(a + b, prime) for a, b in zip(v, d)))
    return [[v[h] for v in values[f, c]] for f in FLAVOURS for c in CLASSES for h in (0, 1)]


def pivots(plan, prime, eps):
    table = [
        reduced(mod(Fraction(a), prime) + eps * mod(Fraction(b), prime), prime)
        for a, b in plan["coefficients"]
    ]
    piv = {}
    for lead, terms in plan["equations"]:
        row = {terms[i]: table[terms[i + 1]] for i in range(0, len(terms), 2) if table[terms[i + 1]]}
        key = max(row)
        while key > lead:
            require(key in piv, "unexpected greater leading term in an ordinary equation")
            value = row.pop(key)
            for j, x in piv[key].items():
                val = reduced(row.get(j, 0) - value * x, prime)
                if val:
                    row[j] = val
                else:
                    row.pop(j, None)
            key = max(row)
        require(key == lead and lead not in piv, "ordinary pivot vanished or repeated")
        inv = reciprocal(row.pop(lead), prime)
        piv[lead] = {k: reduced(x * inv, prime) for k, x in row.items()}
    return piv


def reduce_columns(plan, piv, source, prime):
    words = list(map(tuple, plan["words"]))
    result = []
    for col in source:
        terms = {k: a for k, a in zip(plan["targets"], col, strict=True) if a}
        for lead in sorted(piv, reverse=True):
            val = terms.pop(lead, 0)
            if val:
                for j, x in piv[lead].items():
                    terms[j] = reduced(terms.get(j, 0) - val * x, prime)
        result.append({words[j]: v for j, v in terms.items() if v})
    return result


def project_daughters(g, words, matrix, prime):
    return [reduced(sum(g.get(w, 0) * c for w, c in zip(words, row, strict=True)), prime) for row in matrix]


def ordering_check(plans, cert, words, native, upper):
    expected_columns = [[f, c, h] for f in FLAVOURS for c in CLASSES for h in (0, 1)]
    require(
        cert["columns"] == expected_columns and tuple(cert["canonical_rows"]) == ROWS,
        "order-column or row labels",
    )
    daughters = list(map(tuple, cert["daughter_words"]))
    require(
        daughters == list(map(tuple, words["words"])),
        "order test and exact ledger use different daughter words",
    )
    require(
        tuple(map(tuple, plans["default"]["masters"])) == MASTERS
        and tuple(map(tuple, plans["alternative"]["masters"])) == ALTERNATIVE,
        "ordinary master bases",
    )
    require(plans["chart"] == words["chart"] and len(cert["evaluations"]) == 2, "order chart or point count")
    reports = []
    for pt in cert["evaluations"]:
        prime, eps = pt["prime"], pt["eps"]
        values = {}
        for name in ("default", "alternative"):
            plan = plans[name]
            targets = [tuple(plan["words"][i]) for i in plan["targets"]]
            inputs = native_inputs(native, upper, targets, prime, eps)
            require(inputs == pt["inputs"][name], f"native Born inputs differ at {prime} in {name}")
            require(
                [sum(bool(x or y) for x, y in zip(inputs[q], inputs[q + 1])) for q in (0, 4)] == [327, 331],
                "uncancelled native mask-254 weights",
            )
            piv = pivots(plan, prime, eps)
            src = list(inputs)
            if name == "default":
                src.extend([[int(t == w) for t in targets] for w in ALTERNATIVE])
            values[name] = reduce_columns(plan, piv, src, prime)
        default, alt = values["default"][:8], values["alternative"]
        basis = dict(zip(ALTERNATIVE, values["default"][8:], strict=True))
        mapped = []
        for source in alt:
            result = {}
            for w, v in source.items():
                for target, c in basis.get(w, {w: 1}).items():
                    result[target] = (result.get(target, 0) + v * c) % prime
            mapped.append(result)

        changed_before_mapping = 0
        for i, (a, b) in enumerate(zip(default, mapped, strict=True)):
            require(
                [a.get(w, 0) for w in MASTERS] == [b.get(w, 0) for w in MASTERS] == pt["parent_default"][i],
                "mapped parent coefficients differ",
            )
            ca, cb = [project_daughters(v, daughters, pt["daughter_map"], prime) for v in (a, b)]
            unchanged_basis = project_daughters(alt[i], daughters, pt["daughter_map"], prime)
            changed_before_mapping += int(unchanged_basis[-2:] != ca[-2:])
            require(
                ca == pt["canonical_default"][i] and cb == pt["canonical_alternative"][i],
                "daughter projection differs",
            )
            require(
                [r for r, x, y in zip(ROWS, ca, cb) if x != y] == list(ROWS[:-2]),
                "ordering dependence differs",
            )
        index = next(j for j in range(len(daughters)) if any(pt["daughter_map"][k][j] for k in (-2, -1)))
        require(
            changed_before_mapping > 0, "changing the parent basis without conversion should change a top row"
        )
        broken = mapped[0].copy()
        broken[daughters[index]] = (broken.get(daughters[index], 0) + 1) % prime
        require(
            project_daughters(broken, daughters, pt["daughter_map"], prime)[-2:]
            != pt["canonical_default"][0][-2:],
            "one-word ordering mutation went undetected",
        )
        reports.append(
            {
                "prime": prime,
                "eps": eps,
                "verified_real_columns": 8,
                "basis_coefficients": 4,
                "invariant_rows": [80, 81],
                "changed_rows_per_column": 26,
                "columns_with_changed_top_rows_before_basis_conversion": changed_before_mapping,
            }
        )
    return reports


def verify_generators(plans):
    from family import Family

    family = Family(plans["chart"])
    labels = gz(HERE / "generators.json.gz")
    count = {}
    for name in ("default", "alternative"):
        plan = plans[name]
        ws = list(map(tuple, plan["words"]))
        table = [tuple(map(Fraction, c)) for c in plan["coefficients"]]
        for (_, indices), (seed, gen) in zip(plan["equations"], labels[name], strict=True):
            q = ("k", "l")[gen // 6]
            v = ("k", "l", "p1", "p2", "pt", "pb")[gen % 6]
            generated = family.ibp(tuple(seed), q, v)
            packed = {ws[indices[j]]: table[indices[j + 1]] for j in range(0, len(indices), 2)}
            require(generated == packed, "ordinary generator differs from the recorded pruned equation")
        count[name] = len(labels[name])
    require(count == {"default": 3094, "alternative": 2203}, "ordinary equation counts")
    return count
