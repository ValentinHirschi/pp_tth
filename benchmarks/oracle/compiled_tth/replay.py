"""Replay the compiled numerical comparison, native boundary checks, scale changes and signed two-row projection."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from born import born
from comparison import (
    RANKS,
    ROOT_DEGREES,
    ROOTS,
    compare,
    gz,
    mp,
    native_differences,
    paper,
    phasespace_roots,
    points,
    projected,
    real,
    require,
    transport,
    weight_one_logs,
)
from points import ROOT, Q, physical


def all_values(first, second):
    return {
        f"{f}[{j}],w{w}": (z, second[f, j][w])
        for (f, j), values in first.items()
        for w, z in enumerate(values)
    }


def model_ratios(sc, bank, side):
    ratios = []
    zero_deltas = []
    for (f, j), terms in bank.items():
        for w, row in enumerate(terms):
            error = row[side + 2]
            if error:
                ratios.append((abs(sc[f, j][w] - row[side]) / error, f"{f}[{j}],w{w}"))
            else:
                zero_deltas.append(abs(sc[f, j][w] - row[side]))
    ratio, where = max(ratios)
    return {
        "largest_over_one_native_error_estimate": mp.nstr(ratio, 8),
        "at": where,
        "outside_this_native_error_estimate": sum(r > 1 for r, _ in ratios),
        "zero_error_estimates": len(zero_deltas),
        "max_absolute_for_zero_estimates": mp.nstr(max(zero_deltas, default=0), 8),
    }


def check_kinematics(r, k, sc, basis, threshold):
    root = phasespace_roots(k["chart"], basis["root_formulas"])
    scale = real(k["scale"])
    a = compare(
        {
            nm: (mp.mpc(*r["roots"][str(i)]) / scale**deg, root[nm])
            for i, (nm, deg) in enumerate(zip(ROOTS, ROOT_DEGREES, strict=True))
        },
        "fourteen independently substituted published signed roots",
    )
    sun = paper.sunset(k["chart"][3])
    b = compare(
        {str(i): (sc["T2", 1][i], v) for i, v in enumerate(sun)},
        "analytic causal massless sunset through weight four",
    )
    require(
        mp.mpf(a["max_scaled"]["value"]) < threshold
        and mp.mpf(b["max_scaled"]["value"]) < threshold,
        "Root or analytic sunset check failed",
    )
    logs = weight_one_logs(k["input"])
    log_check = compare(
        {
            f"F[1,{i}]": (mp.mpc(*r["functions"][f"1,{i}"]), z)
            for i, z in enumerate(logs, 1)
        },
        "seven analytic physical-sheet logarithms in equation 35",
    )
    require(
        mp.mpf(log_check["max_scaled"]["value"]) < threshold,
        "Analytic weight-one physical logarithms failed",
    )
    return {
        "roots": a,
        "sunset": b,
        "weight_one_logs": log_check,
    }


def check_s4(r, sc, basis, threshold):
    targets = basis["s4_two_loop_raw"]
    a = {
        (f, j, w): (z, mp.mpc(*targets[f][j - 1][w]))
        for (f, j), values in sc.items()
        for w, z in enumerate(values)
    }
    first = compare(
        {f"{f}[{j}],w{w}": v for (f, j, w), v in a.items() if (f, j) != ("ZT2", 19)},
        "2312.08131v2/s4; 740 weights",
    )
    late = compare(
        {f"{f}[{j}],w{w}": v for (f, j, w), v in a.items() if (f, j) == ("ZT2", 19)},
        "row absent from 2024 v2; later 2611.12661v1/numeric",
    )
    functions = compare(
        {
            j: (mp.mpc(*z), paper.expression(basis["s4_functions"][j]))
            for j, z in r["functions"].items()
        },
        "static table from the same authors implementation",
    )
    require(
        mp.mpf(functions["max_scaled"]["value"]) < mp.mpf("1e-11"),
        "Compiled s4 functions disagree with the printed reference",
    )
    require(
        first["compared"] == 740
        and late["compared"] == 5
        and max(
            mp.mpf(first["max_scaled"]["value"]),
            mp.mpf(late["max_scaled"]["value"]),
        )
        < threshold,
        "s4 independent benchmark failed",
    )
    return {
        "earlier": first,
        "later": late,
        "published_functions": functions,
    }


def check_native(sc, bank, threshold):
    out = {}
    for side, boundary in enumerate(("s4", "s0")):
        pairs = native_differences(sc, bank, side)
        cmp = compare(pairs, "local raw transport from " + boundary)
        require(
            mp.mpf(cmp["max_scaled"]["value"]) < threshold,
            "Compiled-to-native comparison failed",
        )
        out[boundary] = {
            **cmp,
            **model_ratios(sc, bank, side),
            "by_weight": {
                str(w): compare(
                    {n: v for n, v in pairs.items() if n.endswith(f",w{w}")},
                    boundary,
                )["max_scaled"]
                for w in range(5)
            },
        }
    out["deduplicated_rows"] = {
        f: [j for ff, j in sorted(bank) if ff == f]
        for f in RANKS
        if any(ff == f for ff, _ in bank)
    }
    return out


def precision_changes(records, scalars):
    out = {}
    for event in ("archived", "paper1", "fresh"):
        for a, b in [("dp.8", "dd.32"), ("dd.32", "qd.32")]:
            aa, bb = event + "." + a, event + "." + b
            if bb not in scalars:
                continue
            pairs = all_values(scalars[aa], scalars[bb])
            funcpairs = {
                j: (mp.mpc(*z), mp.mpc(*records[bb]["functions"][j]))
                for j, z in records[aa]["functions"].items()
            }
            out[aa + "_versus_" + bb] = {
                "masters": compare(pairs, "higher precision implementation"),
                "functions": compare(funcpairs, "higher precision implementation"),
            }
    return out


def crossing_and_scale(records, scalars, banks):
    out = {}
    for a in ("dp.8", "dd.32"):
        base = scalars["archived." + a]
        changed = scalars["archived_Z." + a]
        for f, other in [("T2", "ZT2"), ("ZT2", "T2")]:
            z = compare(
                {
                    f"{f}[{j}],w{w}": (base[f, j][w], changed[other, j][w])
                    for j in range(1, 20)
                    for w in range(5)
                },
                "simultaneous top and beam exchange",
            )
            require(
                mp.mpf(z["max_scaled"]["value"]) < mp.mpf("2e-8"),
                "Crossed penta-bubble identity failed",
            )
            out["Z_" + f + "_" + a] = z
        # The public T2 native transport at the original event also checks ZT2 at the Z-mapped event.
        mapped_native = {
            ("ZT2", j): val for (f, j), val in banks["archived"].items() if f == "T2"
        }
        for side, boundary in enumerate(("s4", "s0")):
            crossed = compare(
                native_differences(changed, mapped_native, side),
                "original native T2 from " + boundary + " under paired Z exchange",
            )
            require(
                crossed["compared"] == 95
                and mp.mpf(crossed["max_scaled"]["value"]) < mp.mpf("2e-8"),
                "Crossed native T2 comparison failed",
            )
            out["Z_native_T2_" + boundary + "_" + a] = crossed
        direct_roots = records["archived." + a]["roots"]
        crossed_roots = records["archived_Z." + a]["roots"]
        parities = compare(
            {
                "signed_nested_root": (
                    mp.mpc(*crossed_roots["13"]),
                    -mp.mpc(*direct_roots["13"]),
                ),
                "principal_sqrt_Delta5": (
                    mp.mpc(*crossed_roots["5"]),
                    mp.mpc(*direct_roots["5"]),
                ),
            },
            "Z parity at fixed physical Gram orientation",
        )
        require(
            mp.mpf(parities["max_scaled"]["value"]) < mp.mpf("1e-10"),
            "Root parity under simultaneous exchanges failed",
        )
        out["Z_root_signs_" + a] = parities
        half = compare(
            all_values(base, scalars["archived_half_scale." + a]),
            "all inputs divided by two, with the analytic two-loop scale transfer",
        )
        require(
            mp.mpf(half["max_scaled"]["value"]) < mp.mpf("2e-8"),
            "Half-scale covariance failed",
        )
        out["half_scale_" + a] = half
    return out


def convention_mutations(scalars, geometry):
    a = scalars["archived.dd.32"]
    wrong_top = scalars["archived_uncrossed.dd.32"]
    neg = {}
    wrong_conj = {}
    omitted_gamma = {}
    wrong_scale = {}
    for key, z in a.items():
        label = f"{key[0]}[{key[1]}]"
        ng = paper.convert_orders(z, 2 * mp.euler)
        ns = paper.convert_orders(z, -2 * mp.log(real(geometry["archived"]["scale"])))
        for w, v in enumerate(z):
            name = f"{label},w{w}"
            wrong_conj[name] = (mp.conj(v), v)
            omitted_gamma[name] = (ng[w], v)
            wrong_scale[name] = (ns[w], v)
    for label, vals in [
        ("wrong_top_labels", all_values(wrong_top, a)),
        ("opposite_Feynman_sheet", wrong_conj),
        ("omitted_exp_minus_two_gamma", omitted_gamma),
        ("omitted_two_loop_scale_transfer", wrong_scale),
    ]:
        error = compare(vals, "correct crossed 500 GeV convention")
        require(mp.mpf(error["max_scaled"]["value"]) > 1, "Mutation failed")
        neg[label] = error
    return neg


def selected_rows(records, scalars, banks):
    tables = {}
    for sp in ("archived", "paper1", "fresh"):
        key = sp + ".qd.32" if sp + ".qd.32" in scalars else sp + ".dd.32"
        out = {}
        for j in (78, 79, 80, 81, 85, 86):
            vals = scalars[key]["T1", j]
            native = banks.get(sp, {}).get(("T1", j))
            out[str(j)] = {
                "complex_raw_weights_0_to_4": [
                    [mp.nstr(z.real, 30), mp.nstr(z.imag, 30)] for z in vals
                ],
                "native_source_max_scaled": None
                if not native
                else {
                    b: mp.nstr(
                        max(
                            abs(z - x[i]) / max(1, abs(x[i]))
                            for x, z in zip(native, vals, strict=True)
                        ),
                        8,
                    )
                    for i, b in enumerate(("s4", "s0"))
                },
            }
        tables[sp] = {"precision": records[key]["precision"], "rows": out}
    return tables


def check_signed_subtotals(signed):
    # Check the physical sign, units and the complete difference from the published target.
    expected = {
        "n_l0": mp.mpf("0.023759741202955254"),
        "n_l1": mp.mpf("0.0012200502808822726"),
    }
    for flavour, finite in expected.items():
        result = signed["archived.qd.32"][flavour]["total"]
        require(
            abs(mp.mpf(result["raw_eps_minus4_to_zero"][-1]) - finite)
            < mp.mpf("1e-18"),
            "Signed physical subtotal changed",
        )
        for b in ("s4", "s0"):
            require(
                all(
                    mp.mpf(v) < mp.mpf("1e-26")
                    for v in result["vs_published"][b].values()
                ),
                "Independent scalar substitution failed the signed comparison",
            )
        require(
            abs(mp.mpf(result["conjugate_only_rootD5_finite_shift"])) > mp.mpf("1e-5"),
            "Born sign control lost sensitivity",
        )


def run(records, basis):
    geometry = points()
    banks = transport(geometry)
    expected_functions = {
        f"{w},{j}"
        for w, c in ((1, 7), (2, 18), (3, 69), (4, 119))
        for j in range(1, c + 1)
        if (w, j) not in ((2, 1), (2, 4))
    }
    require(
        set(basis["s4_functions"]) == expected_functions,
        "Missing published function IDs",
    )
    results = {
        "raw_convention": "(i pi^(D/2))^-1 per loop; two loops; external scale as declared in each chart; Feynman +i0. Scaled differences divide by max(1, abs(reference)).",
        "s4": {},
        "kinematics": {},
        "native": {},
        "precision_changes": {},
        "crossing_and_scale": {},
        "mutations": {},
        "two_row_Born_GeV_minus2": {},
    }
    scalars = {}
    for name, r in sorted(records.items()):
        k = geometry[r["point"]]
        threshold = {
            "dp": mp.mpf("3e-7"),
            "dd": mp.mpf("1e-20"),
            "qd": mp.mpf("1e-23"),
        }[r["precision"]]
        require(
            k["input"] == r["input"] and set(r["functions"]) == expected_functions,
            "Record routing or function IDs differ",
        )
        require(
            set(r["roots"]) == {str(i) for i in range(14)}, "Incomplete root vector"
        )
        for val in [*r["functions"].values(), *r["roots"].values()]:
            require(
                all(mp.isfinite(mp.mpf(x)) for x in val), "Nonfinite compiled value"
            )
        sc = scalars[name] = projected(r, basis, k["scale"])
        require(
            len(sc) == 149 and sum(map(len, sc.values())) == 745,
            "Incomplete two-loop substitution",
        )
        results["kinematics"][name] = check_kinematics(r, k, sc, basis, threshold)
        if r["point"] == "s4":
            results["s4"][name] = check_s4(r, sc, basis, threshold)
        if r["point"] in banks:
            results["native"][name] = check_native(sc, banks[r["point"]], threshold)
        if r["point"] == "archived" and (r["workers"] == 32 or name == "archived.dp.8"):
            results["two_row_Born_GeV_minus2"][name] = born(
                k["native"], sc, r, k["scale"]
            )
    results["precision_changes"] = precision_changes(records, scalars)
    results["crossing_and_scale"] = crossing_and_scale(records, scalars, banks)
    results["mutations"] = convention_mutations(scalars, geometry)
    results["six_selected_T1_rows"] = selected_rows(records, scalars, banks)
    check_signed_subtotals(results["two_row_Born_GeV_minus2"])
    return results


def validate_inputs(records):
    manifest = json.loads((HERE / "manifest.json").read_bytes())
    for directory, members in (
        (ROOT, manifest["repository_data_sha256"]),
        (HERE, manifest["comparison_inputs_sha256"]),
    ):
        for name, expected in members.items():
            require(
                hashlib.sha256((directory / name).read_bytes()).hexdigest() == expected,
                f"Checksum changed for {name}",
            )
    original = manifest["original_individual_compiled_json_sha256"]
    require(
        len(records) == 21 and records.keys() == original.keys(),
        "Incomplete run inventory",
    )
    for name, run_record in records.items():
        require(
            name
            == f"{run_record['point']}.{run_record['precision']}.{run_record['workers']}",
            "Run identity mismatch",
        )
        payload = (
            json.dumps(run_record, indent=2, sort_keys=True, allow_nan=False) + "\n"
        ).encode()
        require(
            hashlib.sha256(payload).hexdigest() == original[name],
            "Frozen JSON differs from original executable-output record",
        )
    geo = points()
    for label, item in manifest["points"].items():
        require(
            geo[label]["input"] == item["all_seven_library_inputs"]
            and geo[label]["physical"] == item["physical_checks"],
            "Frozen rational chart changed",
        )
    # Keep the paper domain and the four-dimensional physical Gram restriction independent.
    for pos, value, why in (
        (6, Q(9, 2), "mass or crossing"),
        (2, Q(-1, 10), "Gram conditions"),
    ):
        bad = geo["archived"]["chart"][:]
        bad[pos] = value
        try:
            physical(bad)
        except ValueError as error:
            require(why in str(error), "Unexpected cause for chart rejection")
        else:
            raise ValueError("Unphysical mutation passed the exact point checks")
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    records = gz(HERE / "compiled-values.json.gz")
    manifest = validate_inputs(records)
    results = run(records, gz(HERE / "public-basis.json.gz"))
    if args.check:
        require(
            hashlib.sha256((HERE / "results.json").read_bytes()).hexdigest()
            == manifest["comparison_result_sha256"],
            "Results file checksum changed",
        )
        require(
            results == json.loads((HERE / "results.json").read_bytes()),
            "Reconstructed comparison differs from frozen results",
        )
        print(
            "Compiled ttH_Nf masters, both native transports, all physical roots, signed Born projectors and controls passed."
        )
    else:
        print(json.dumps(results, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
