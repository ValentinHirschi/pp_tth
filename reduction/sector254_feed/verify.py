"""Verify fixed-event gg mask 254 -> 222 with the Python standard library."""

import argparse
import copy
import gzip
import hashlib
import json
import lzma
import math
import time
from collections import Counter
from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory

import canonical
import field_check
import fit_sensitivity
import poles
import rational_point
import review_evidence
from ordinary import (
    CLASSES,
    FLAVOURS,
    HERE,
    MASTERS,
    ROOT,
    ROWS,
    gz,
    mask,
    native_sources,
    ordering_check,
    require,
    verify_generators,
)
from sector126_physical import bank, cabs, cinv, cmul, dq, principal_root
from sector126_rows import root_radicands

PI = D("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534212")
GAMMA = D("0.57721566490153286060651209008240243104215933593992359880576723488486772677766467093694706329175")
ORDERS = range(-5, 1)


def xz(name):
    with lzma.open(HERE / name, "rt") as stream:
        return json.load(stream)


def rounded_table(result):
    return json.loads(json.dumps(result, default=lambda x: format(x, ".35g") if isinstance(x, D) else str(x)))


def save_stage(workdir, name, data):
    path = workdir / name
    path.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
    return gz(path)


def verify_files(provenance):
    for name, expected in provenance["tracked_inputs"].items():
        with (ROOT / name).open("rb") as fp:
            require(
                hashlib.file_digest(fp, "sha256").hexdigest() == expected, f"source digest changed: {name}"
            )


def sparse(v):
    """Lossless sparse vector: shared denominator table, triples (word, denominator, hex numerator)."""
    ds = [int(n, 16) for n in v[0]]
    terms = v[1]
    require(len(terms) % 3 == 0 and all(d > 0 for d in ds), "invalid rational vector")
    den = math.lcm(*ds)
    nums = {}
    for i in range(0, len(terms), 3):
        index, d, n = terms[i : i + 3]
        require(
            index not in nums and 0 <= index < 693 and 0 <= d < len(ds), "invalid sparse word or denominator"
        )
        nums[index] = int(n, 16) * (den // ds[d])
    return den, nums


def dot(x, y):
    dx, a = x
    dy, b = y
    return Q(sum(v * b.get(i, 0) for i, v in a.items()), dx * dy)


def unpack_exact():
    packed = xz("daughter-kernel.json.xz")
    top = {int(r): [sparse(v) for v in powers] for r, powers in packed["top"].items()}
    leading = {int(r): sparse(v) for r, v in packed["leading_lower"].items()}
    leading.update({r: v[0] for r, v in top.items()})
    require(set(top) == {80, 81} and set(leading) == set(ROWS), "incomplete daughter kernel")
    grouped = {}
    for f in FLAVOURS:
        blocks = xz("weights-nl" + f[-1] + ".json.xz")
        grouped[f] = {cl: [[sparse(x) for x in components] for components in blocks[cl]] for cl in CLASSES}
    return top, leading, grouped


def verify_projection(data, top, leading, grouped, historical):
    out, counts = {}, {}
    for f in FLAVOURS:
        out[f], counts[f] = {}, {}
        for cl in CLASSES:
            g = grouped[f][cl]
            rows = {int(r): [tuple(map(Q, a)) for a in ser] for r, ser in data[f][cl].items()}
            require(
                set(rows) == set(ROWS)
                and all(len(v) == 6 and all(len(pair) == 2 for pair in v) for v in rows.values()),
                "incomplete Laurent projection",
            )
            for r, vec in leading.items():
                require(
                    tuple(dot(g[0][h], vec) for h in (0, 1)) == rows[r][0] == (0, 0),
                    f"nonzero weight-five coefficient in {f}/{cl}/row {r}",
                )
            for r, matrix in top.items():
                for n in ORDERS:
                    result = tuple(
                        sum(
                            (dot(g[a + 1][h], matrix[n - a + 4]) for a in range(-1, 5) if -4 <= n - a <= 1),
                            Q(0),
                        )
                        for h in (0, 1)
                    )
                    require(result == rows[r][n + 5], f"exact signed projection differs at {f}/{cl}/{r}/{n}")
            out[f][cl] = rows
        out[f]["direct"] = {
            r: [tuple(x - y for x, y in zip(t, i)) for t, i in zip(out[f]["total"][r], out[f]["induced"][r])]
            for r in ROWS
        }
        totals = grouped[f]["total"][0]
        nterms = {}
        for r, (d, nums) in leading.items():
            contributing = [j for j in nums if any(j in v[1] for v in totals)]
            if contributing:
                nterms[str(r)] = len(contributing)
        expect = {
            r: v["words"]
            for r, v in historical["nontrivial_poles"][f]["rows_with_individual_weight5_terms"].items()
        }
        require(nterms == expect, "wrong number of nonzero pre-cancellation weight-five terms")
        counts[f] = nterms
        # Recalculate the leading row after changing or omitting an individual nonzero term.
        den, b = leading[80]
        gd, g = totals[0]
        word = next(i for i, v in g.items() if v and b.get(i))
        base = dot(totals[0], leading[80])
        require(
            base + Q(b[word], den * 2**60) != 0 and base - Q(g[word] * b[word], gd * den) != 0,
            "one-weight and dropped-word negative controls",
        )
    return out, counts


def close(x, y, relative=D("2e-29"), absolute=D("2e-72")):
    return abs(x - y) <= absolute + relative * abs(y)


def physical(rows, members, master_bank, roots, last=0, mt=D("173.3")):
    factor = D(2) / ((16 * PI**2) ** 2 * mt)
    result = {}
    for src, error in (("s4", "err"), ("s0", "alt_err")):
        value, err = {}, {}
        for n in range(-5, last + 1):
            total = D(0)
            bound = D(0)
            for r in members:
                inv = cinv(roots[r])
                for a, pair in zip(ORDERS, rows[r], strict=True):
                    k = n - a
                    if not any(pair) or k < 0:
                        continue
                    require(k <= 4, "a canonical weight beyond four is required")
                    coef = cmul(tuple(map(dq, pair)), inv)
                    total += cmul(coef, master_bank[r][src][k])[1]
                    bound += cabs(coef) * master_bank[r][error][k]
            value[n], err[n] = factor * total, factor * bound
        result[src] = {"raw": value, "raw_bound": err}
        if last == 0:
            mult = {n: (2 * GAMMA) ** (-n) / D(math.factorial(-n)) for n in ORDERS}
            result[src].update(
                exp=sum(value[n] * mult[n] for n in ORDERS), exp_bound=sum(err[n] * mult[n] for n in ORDERS)
            )
    return result


def mass_normalizations(words, coefficients, born):
    chart = list(map(Q, words["chart"]))
    _, masters = bank("500_GeV", chart)
    rad = root_radicands(canonical.sector126_pinned.load(), chart)
    roots = {
        int(r): ((D(1), D(0)) if k is None else principal_root(rad[k])) for r, k in words["roots"].items()
    }
    mt = Q(gz(ROOT / "benchmarks/two-loop-D0496-all-helicity-numerator.json.gz")["point"]["top_mass_GeV"])
    require(mt == Q(3048725841497293, 17592186044416), "archived binary64 mass")
    ratio = dq(Q(1733, 10) / mt)
    out = {}
    for f, parts in born.items():
        out[f] = {}
        for k, primary in parts.items():
            part, cl = k.split("/")
            rows = {"row_80": (80,), "row_81": (81,), "whole_word": ROWS, "top_level": (80, 81)}[part]
            other = physical(coefficients[f][cl], rows, masters, roots, mt=dq(mt))
            out[f][k] = {}
            for sheet in ("s4", "s0"):
                values = {}
                for name, data in (("decimal", primary[sheet]), ("binary64", other[sheet])):
                    values[name] = {
                        "raw": data["raw"][0],
                        "exp": data["exp"],
                        "raw_transport_bound": data["raw_bound"][0],
                        "exp_transport_bound": data["exp_bound"],
                    }
                require(
                    all(
                        close(v * ratio, values["binary64"][key], D("1e-75"), D("1e-78"))
                        for key, v in values["decimal"].items()
                    ),
                    "mass rescaling at fixed chart",
                )
                out[f][k][sheet] = values
    return {"mass_GeV": {"decimal": "1733/10", "binary64": str(mt)}, "units": "GeV^-2", "flavours": out}


def source_subsets(words, top, grouped, complete):
    label_file = ROOT / "reduction/fixtures/two-loop-gg-sector126-rows.json"
    old = json.loads(label_file.read_bytes())
    chart = list(map(Q, words["chart"]))
    _, masters = bank("500_GeV", chart)
    rad = root_radicands(canonical.sector126_pinned.load(), chart)
    roots = {r: principal_root(rad[words["roots"][str(r)]]) for r in (80, 81)}
    outcome = {}
    for f, graph in zip(FLAVOURS, ("d0937", "d0496"), strict=True):
        prior = {
            tuple(w)
            for s in (
                "already_integrated_two_words",
                "new_individually_integrated",
                "open_group_integrated_only_as_a_sum",
            )
            for w in old[graph][s]
        }
        shared = {j for j, w in enumerate(words["words"]) if tuple(w) in prior}
        other = set(range(len(words["words"]))) - shared
        require((len(shared), len(other)) == (150, 543), "overlap partition")
        block = {}
        for name, indices in (("shared_labels", shared), ("additional_labels", other)):
            c = {}
            for cl in CLASSES:
                g = grouped[f][cl]
                rows = {}
                for r, matrix in top.items():
                    b = [(den, {j: n for j, n in nums.items() if j in indices}) for den, nums in matrix]
                    rows[r] = [
                        tuple(
                            sum(
                                (dot(g[a + 1][h], b[n - a + 4]) for a in range(-1, 5) if -4 <= n - a <= 1),
                                Q(0),
                            )
                            for h in (0, 1)
                        )
                        for n in ORDERS
                    ]
                c[cl] = rows
            c["direct"] = {
                r: [tuple(x - y for x, y in zip(a, b)) for a, b in zip(c["total"][r], c["induced"][r])]
                for r in (80, 81)
            }
            block[name] = c
        result = {}
        for cl in (*CLASSES, "direct"):
            for r in (80, 81):
                for a in range(6):
                    parts = [c[cl][r][a] for c in block.values()]
                    require(
                        tuple(map(sum, zip(*parts))) == complete[f][cl][r][a],
                        "word-subset coefficient closure",
                    )
            for name, c in block.items():
                spectra = {}
                for part, members in (("row_80", (80,)), ("row_81", (81,)), ("top_level", (80, 81))):
                    missing = {r: list(map(str, c[cl][r][0])) for r in members if any(c[cl][r][0])}
                    require(
                        set(missing) == ({80} if 80 in members else set()),
                        "individual subset weight-five valuation",
                    )
                    spectra[part] = {
                        "weight_5_coefficient_before_root": missing,
                        "last_known_raw_order": -1 if missing else 0,
                        "boundaries": physical(c[cl], members, masters, roots, -1 if missing else 0),
                    }
                result[name + "/" + cl] = spectra
        outcome[f] = result
    return outcome


def compare_fixed_event(results):
    reference = json.loads((HERE / "fixed-event.json").read_bytes())
    require(
        reference["mass_GeV"] == "1733/10"
        and reference["unit"] == "GeV^-2"
        and reference["canonical_weights"] == list(range(5)),
        "fixed-event units and regulator range",
    )

    def compare(s, r):
        if isinstance(s, dict):
            require(set(map(str, s)) == set(r), "missing public coefficient or conditional error")
            for k, v in s.items():
                compare(v, r[str(k)])
        else:
            require(
                close(s, D(r), D("5.1e-35"), D("1e-80")), "public finite, pole or conditional error changed"
            )

    compare(results, reference["flavours"])


def negative_controls(words, provenance, projected, samples, born):
    def rejected(test, expected):
        try:
            test()
        except ValueError as error:
            require(expected in str(error), f"control failed for the wrong reason: {error}")
            return True
        raise ValueError(f"acceptance mutation was missed: {expected}")

    wrong_parent = copy.deepcopy(words)
    wrong_parent["parent_master_coefficients"]["n_l^1"][0]["word"] = list(MASTERS[0])
    # The four unique basis representatives are mandatory even when a duplicate is itself a valid word.
    require(
        words["parent_master_coefficients"]["n_l^1"][0]["word"] != list(MASTERS[0]), "parent mutation fixture"
    )
    alias = rejected(lambda: inventory(wrong_parent, provenance), "default parent basis")
    contaminant = copy.deepcopy(projected)
    row = contaminant["n_l^0"]["induced"]["47"][-1]
    row[1] = str(Q(row[1]) + Q(1, 2**60))
    lower = rejected(lambda: field_check.check(samples, words, contaminant), "canonical Laurent residues")
    wrong_sign = copy.deepcopy(born)
    wrong_sign["n_l^1"]["row_81/total"]["s0"]["raw"][0] *= -1
    sign = rejected(lambda: compare_fixed_event(wrong_sign), "public finite, pole or conditional error")
    misbound = copy.deepcopy(born)
    cell = misbound["n_l^0"]["top_level/total"]
    cell["s0"]["raw_bound"][0] = cell["s4"]["raw_bound"][0]
    boundary = rejected(lambda: compare_fixed_event(misbound), "public finite, pole or conditional error")
    return {
        "duplicate_parent_master": alias,
        "lower_row_contamination": lower,
        "signed_row_81_at_s0": sign,
        "swapped_boundary_error": boundary,
    }


def benchmark(words, coeff, historical):
    chart = list(map(Q, words["chart"]))
    table, master_bank = bank("500_GeV", chart)
    published = canonical.sector126_pinned.load()
    radi = root_radicands(published, chart)
    roots = {
        int(r): ((D(1), D(0)) if lab is None else principal_root(radi[lab]))
        for r, lab in words["roots"].items()
    }
    official = next(d for d in table["matched_native_daughters"] if d["native_mask"] == 222)
    require(
        official["paper_mask"] == 126
        and official["masters_in_top_sector"] == [80, 81]
        and official["complete_literal_subsector_rows"] == list(ROWS),
        "canonical sector aliases",
    )
    require(
        published["rows"]["80"]["insertion"] == "ep^4*sqrtR2"
        and published["rows"]["81"]["insertion"] == "(ep^3*Mu11*sqrtD5)/z5",
        "published master insertions",
    )
    for target in table["six_line_targets"]:
        if target["paper_sector_mask"] == 126:
            r = target["master"]
            require(words["roots"][str(r)] == target["physical_square_root"], "top-row root alias")
            require(
                all(
                    close(a, D(target[k]), D("1e-68"), D("1e-80"))
                    for a, k in zip(roots[r], ("root_re", "root_im"))
                ),
                "principal top-row sheet",
            )
    results = {}
    for f in FLAVOURS:
        values = {}
        ref = historical["flavours"][f]
        for cl in (*CLASSES, "direct"):
            for part, members in (
                ("row_80", (80,)),
                ("row_81", (81,)),
                ("top_level", (80, 81)),
                ("whole_word", ROWS),
            ):
                v = physical(coeff[f][cl], members, master_bank, roots)
                values[part + "/" + cl] = v
                for src in ("s4", "s0"):
                    if part in ("top_level", "whole_word"):
                        golden = ref["born_route_A"][part + "/" + cl][src]
                        require(
                            all(close(v[src]["raw"][n], D(golden["twice_real_raw"][str(n)])) for n in ORDERS),
                            f"raw Born projection differs: {f}/{part}/{cl}/{src}",
                        )
                        require(
                            close(v[src]["exp"], D(golden["finite_with_exp_2gammaE"])),
                            f"converted Born finite differs: {f}/{part}/{cl}/{src}",
                        )
                if part in ("top_level", "whole_word"):
                    given = ref["born_route_A"][part + "/" + cl]
                    require(
                        close(v["s4"]["raw_bound"][0], D(given["propagated_T1_bound_finite"]), D("7e-6")),
                        "conditional canonical errors differ",
                    )
                for n in ORDERS:
                    require(
                        abs(v["s4"]["raw"][n] - v["s0"]["raw"][n])
                        <= v["s4"]["raw_bound"][n] + v["s0"]["raw_bound"][n] + D("1e-67"),
                        f"boundary comparison outside propagated errors: {f}/{part}/{cl}/{n}",
                    )
        for src in ("s4", "s0"):
            for n in ORDERS:
                series = {key: entry[src]["raw"][n] for key, entry in values.items()}
                for part in ("row_80", "row_81", "top_level", "whole_word"):
                    require(
                        close(
                            series[part + "/direct"] + series[part + "/induced"],
                            series[part + "/total"],
                            D("1e-65"),
                            D("1e-67"),
                        ),
                        "source split after interference",
                    )
                require(
                    close(
                        series["row_80/total"] + series["row_81/total"],
                        series["top_level/total"],
                        D("1e-65"),
                        D("1e-67"),
                    ),
                    "top-master interference split",
                )
        for cell in words["parent_master_coefficients"][f]:
            key = str(cell["word"])
            for cl, rows in cell["coefficients"].items():
                golden = ref["sector254_master_coefficients_route_A_raw"][key][cl]
                require(rows[0] == ["0", "0"], "parent coefficient has a pole")
                for n, vec in enumerate(rows, -1):
                    require(
                        all(close(dq(Q(x)), D(y), D("1e-24")) for x, y in zip(vec, golden[str(n)])),
                        "historical parent coefficient",
                    )
        results[f] = values
    return results


def inventory(words, provenance):
    inv = list(map(tuple, words["daughter_inventory"]))
    counts = Counter(map(mask, inv))
    expected = {254: 4, 222: 693, 238: 657, 246: 347, 250: 590, 252: 834, 190: 569, 126: 613}
    require(
        counts == expected and len(inv) == len(set(inv)) == 4307 and all(w[0] <= 0 for w in inv),
        "native output ledger",
    )
    require({w for w in inv if mask(w) == 222} == set(map(tuple, words["words"])), "native 222 inventory")
    require(
        set(map(tuple, words["words"])) <= set(map(tuple, words["map_word_support"]))
        and len(set(map(tuple, words["map_word_support"]))) == 1196,
        "canonical map word inventory",
    )
    for f in FLAVOURS:
        masters = [tuple(v["word"]) for v in words["parent_master_coefficients"][f]]
        require(len(masters) == 4 and set(masters) == set(MASTERS), "default parent basis")
    ranks = {int(k): [r["masters"] for r in v] for k, v in provenance["ordinary_daughter_ranks"].items()}
    require(
        all(
            ranks[r] == [count, count]
            for r, count in {254: 4, 222: 2, 238: 0, 246: 0, 250: 2, 252: 4, 190: 0, 126: 2}.items()
        ),
        "ordinary daughter counts across seed ranks",
    )
    return counts


def quadratic_response(words, top, leading, upper, plan, historical, package, g, recompute, workdir=None):
    rows = {int(r): [tuple(map(Q, v)) for v in series] for r, series in package["canonical"].items()}
    require(set(rows) == set(ROWS), "incomplete quadratic response")
    if recompute:
        daughters = list(map(tuple, words["words"]))
        targets = [tuple(plan["words"][i]) for i in plan["targets"]]
        native = fit_sensitivity.source(upper, targets)
        values = fit_sensitivity.recover(daughters, plan, native, upper)
        encoded = [[[str(v) for v in vec] for vec in pair] for pair in values]
        saved = save_stage(workdir, "quadratic-native-words.json.gz", encoded)
        regenerated = []
        for n, pair in enumerate(saved):
            axes = []
            for h, strings in enumerate(pair):
                vec = list(map(Q, strings))
                den, terms = g[n][h]
                require(
                    all(x * den == terms.get(i, 0) for i, x in enumerate(vec)),
                    "D0496 exact native quadratic word coefficient",
                )
                axes.append((den, {i: int(x * den) for i, x in enumerate(vec) if x}))
            regenerated.append(axes)
        g = regenerated
    for r, vec in leading.items():
        require(
            tuple(dot(g[0][h], vec) for h in (0, 1)) == rows[r][0] == (0, 0),
            "quadratic response weight-five pole",
        )
    for r, matrix in top.items():
        for n in ORDERS:
            require(
                tuple(
                    sum((dot(g[k + 1][h], matrix[n - k + 4]) for k in range(-1, 5) if -4 <= n - k <= 1), Q(0))
                    for h in (0, 1)
                )
                == rows[r][n + 5],
                "quadratic top-row projection",
            )
    chart = list(map(Q, words["chart"]))
    _, masters = bank("500_GeV", chart)
    radi = root_radicands(canonical.sector126_pinned.load(), chart)
    roots = {
        int(r): ((D(1), D(0)) if k is None else principal_root(radi[k])) for r, k in words["roots"].items()
    }
    result = {}
    for name, members in (("top_level", (80, 81)), ("whole_word", ROWS)):
        response = physical(rows, members, masters, roots)
        packed = historical["flavours"]["n_l^0"]["affine_spin_bound_shift_" + name]
        result[name] = {}
        for boundary in ("s4", "s0"):
            c = response[boundary]["raw"]
            lin = {n: D(packed[boundary]["twice_real_raw"][str(n)]) for n in ORDERS}

            s1, s2 = ({n: c.get(n - shift, D(0)) for n in ORDERS} for shift in (1, 2))
            series = {
                "packed_linear": lin,
                "quadratic_part": s2,
                "full_quadratic_minus_affine": {n: lin[n] + s2[n] for n in ORDERS},
                "L67_minus_L68": {n: (c[n] + s1[n]) / 2 for n in ORDERS},
                "L78_minus_L68": {n: -c[n] - s1[n] / 2 for n in ORDERS},
            }
            result[name][boundary] = {
                k: {
                    "finite_raw": v[0],
                    "finite_exp": sum(v[n] * (2 * GAMMA) ** (-n) / D(math.factorial(-n)) for n in ORDERS),
                }
                for k, v in series.items()
            }
            bound = response[boundary]["raw_bound"]
            result[name][boundary]["quadratic_part"]["finite_raw_transport_bound"] = bound[-2]
            result[name][boundary]["quadratic_part"]["finite_exp_transport_bound"] = sum(
                bound.get(n - 2, D(0)) * (2 * GAMMA) ** (-n) / D(math.factorial(-n)) for n in ORDERS
            )
    return result


def verify(args, workdir):
    getcontext().prec = 85
    prov = json.loads((HERE / "provenance.json").read_bytes())
    historical = json.loads((HERE / "historical-values.json").read_bytes())
    independent = json.loads((HERE / "independent-review.json").read_bytes())
    verify_files(prov)
    words = xz("native-words.json.xz")
    projected = xz("projections.json.xz")
    counts = inventory(words, prov)
    across = review_evidence.cross_parent(words, independent)
    previous_map = canonical.check_previous_map(words)
    native, upper, sources = native_sources(words)
    plans = gz(HERE / "order-plans.json.gz")
    equations = verify_generators(plans)
    ordering = gz(HERE / "ordering.json.gz")
    fields = ordering_check(plans, ordering, words, native, upper)
    top, leading, grouped = unpack_exact()
    quad = xz("quadratic-response.json.xz")
    qwords = [[sparse(v) for v in pair] for pair in quad["grouped"]]
    word_test = field_check.check_word_coefficients(words, native, upper, plans["default"], grouped, qwords)
    spin_poles = poles.check(words, upper, plans["default"], leading, grouped)
    coef, terms = verify_projection(projected, top, leading, grouped, historical)
    subsets = source_subsets(words, top, grouped, coef)

    require(
        rounded_table(subsets) == gz(HERE / "source-subsets.json.gz"),
        "per-subset weight-five obstruction or known boundary values",
    )
    born = benchmark(words, coef, historical)
    compare_fixed_event(born)
    mass = mass_normalizations(words, coef, born)
    require(
        rounded_table(mass) == json.loads((HERE / "mass-conventions.json").read_bytes()),
        "mass normalization table",
    )
    quadratic = quadratic_response(
        words,
        top,
        leading,
        upper,
        plans["default"],
        historical,
        quad,
        qwords,
        args.regenerate_quadratic,
        workdir,
    )
    require(
        rounded_table(quadratic) == json.loads((HERE / "fit-variations.json").read_bytes()),
        "Cartesian variation or its propagated error",
    )
    reviewed = review_evidence.audit(independent, prov, born, quadratic, mass, close)
    samples = gz(HERE / "regulator-samples.json.gz")
    regenerated = (
        field_check.regulator_points() if args.regenerate_field else [field_check.regulator_points()[-1]]
    )
    by_point = {v["eps"]: v for v in samples}
    for eps in regenerated:
        got = field_check.sample(words, native, upper, plans["default"], eps)
        require(got == by_point[eps], "fresh ordinary and X/Y regulator sample differs")
        by_point[eps] = got
    samples = save_stage(
        workdir, "regulator-evaluations.json.gz", [by_point[e] for e in field_check.regulator_points()]
    )
    field = field_check.check(samples, words, projected)
    mutations = negative_controls(words, prov, projected, samples, born)
    exact = xz("rational-point.json.xz")
    if args.rational_point:
        fresh = save_stage(
            workdir, "exact-ordering-point.json.gz", rational_point.evaluate(plans, words, native, upper)
        )
        require(fresh == exact, "regenerated exact-Q point differs")
        exact = fresh
    require(exact["eps"] == str(rational_point.EPS), "exact regulator point")
    for x, y in zip(exact["default"], exact["alternative"], strict=True):
        require(
            [r for r, a, b in zip(ROWS, x, y, strict=True) if a != b] == list(ROWS[:-2]),
            "rational ordering witness",
        )
    prime = 4611686018427387847
    residues = rational_point.evaluate(plans, words, native, upper, prime)
    for k in ("parent", "default", "alternative"):
        expected = [[int(x, 16) * pow(int(y, 16), -1, prime) % prime for x, y in row] for row in exact[k]]
        require(
            residues[k] == expected, "exact ordering witness differs from independent finite-field evaluation"
        )
    result = {
        "flavours": born,
        "native_sources": sources,
        "native_inventory": dict(counts),
        "nonzero_weight_five_terms": terms,
        "two_orderings": fields,
        "regulator_reconstruction": field,
        "fresh_XY_points_this_run": len(regenerated),
        "grouped_word_reconstruction": word_test,
        "exact_Q_point_regenerated_this_run": args.rational_point,
        "ordinary_equations_recreated": equations,
        "all_native_column_poles": spin_poles,
        "D0496_fit_response": quadratic,
        "overlapping_and_additional_word_labels": subsets,
        "acceptance_mutations": mutations,
        "both_mass_normalizations": mass,
        "cross_parent_247_254": across,
        "previous_S126_canonical_map": previous_map,
        "independent_review_checks": reviewed,
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regenerate-field", action="store_true", help="recompute all 35 modular samples")
    parser.add_argument(
        "--rational-point",
        action="store_true",
        help="recompute both parent orders and the X/Y map over Q at -11/47",
    )
    parser.add_argument(
        "--regenerate-quadratic",
        action="store_true",
        help="refit the 693 D0496 quadratic word responses from 16 exact regulator points",
    )
    parser.add_argument(
        "--json", type=Path, help="write every row split, boundary, Laurent order and conditional bound"
    )
    parser.add_argument("--workdir", type=Path, help="keep the generated stage files in a new directory")
    args = parser.parse_args()
    start, cpu = time.perf_counter(), time.process_time()
    if args.workdir:
        args.workdir.mkdir(parents=True, exist_ok=False)
        result = verify(args, args.workdir)
    else:
        with TemporaryDirectory() as workdir:
            result = verify(args, Path(workdir))
    result["wall_seconds"], result["process_cpu_seconds"] = (
        time.perf_counter() - start,
        time.process_time() - cpu,
    )
    if args.json:
        args.json.write_text(json.dumps(result, indent=2, default=str) + "\n")
    for f, v in result["flavours"].items():
        print(
            f,
            "top 80+81 finite raw s4",
            v["top_level/total"]["s4"]["raw"][0],
            "GeV^-2, conditional bound",
            v["top_level/total"]["s4"]["raw_bound"][0],
        )
    print("PASS", f"{result['wall_seconds']:.3f} s wall, {result['process_cpu_seconds']:.3f} s process CPU")


if __name__ == "__main__":
    main()
