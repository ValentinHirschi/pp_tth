"""Portable independent box/pentagon master controls for the finite square at 500 GeV."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import recurrence as rec
import review_checks
import sensitivity
from recurrence import POWERS, as_series, close, require

COLUMNS = {38: 22, 41: 24, 44: 26, 45: 27, 70: 31, 71: 32, 72: None, 74: None, 75: None}
PINS = {
    "review.json.gz": "6c5e5b964751269efe914e0fc068387078855271da1e2132e6296d3cef18891d",
    "independent-boxes.json": "631ad76402ffdc3d1166d0680bcff3ee2b8c6d1a2785e8ddce56bc501751c08e",
    "freeze-1.json": "845049db1e37e18db48da9db8c59603f41da2ad880c4541c546bd47741282736",
    "freeze-2.json": "cd2c319f703c386c6c2590769af8e3247804eead165d044a942dcf979dcb52a8",
    "records.json.gz": "d46c15967b843030d8234b1dbc9585d5e9f7e1101b22ae5f077d51fe702d3ac4",
    "sensitivity-exports.json.gz": "07751882319ee94d8990ab72dcc45c1fc075acfaf3ea4f5fbdf869395d5e865e",
    "../fixtures/squared_transport_500gev.json.gz": "588e6b2d599d818333d32ca27f44a7ed54b3222524bcab711a8cdb51f69d37c4",
    "../fixtures/squared_expected_500gev_positive.json": "3837c5a72a17884ec0e0c387680306bea53b0b32022777aa9e6e94d15906c936",
    "../fixtures/squared_amplitudes_500gev_positive.json": "d99fea86b18f50725318bb3825fe20070fbe80fa3081572fb26f9e4f9245cc40",
    "../fixtures/squared_masters_gg_1tev.json.gz": "0b0b13f832e797393b68cd98a4eb0a24fccdcfb93580b5373c1d906512139b36",
    "../../benchmarks/native-gg-first-pentagon-refinement.json": "2bffdf00ba539e02640bac2d3a4491ab7094f0264e6ee85b16350ba8aa8a3b6f",
    "../../benchmarks/oracle/ordered_scalar_bank.csv": "06edea3e56c749975295645b5c214bdb3ecbb7be6ad3157d3836026ed06831c0",
    "../../benchmarks/oracle/ordered_scalar_errors.csv": "c6ef3d3cd0988d33b0d14be49c89f5b2a9545f33057d377479550fe1711af850",
}


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def read(name):
    raw = (HERE / name).read_bytes()
    require(digest(raw) == PINS[name], f"Input digest differs: {name}")
    if name.endswith(".csv"):
        return list(csv.DictReader(io.StringIO(raw.decode())))
    return json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)


def get_mapping(defs):
    out = {}
    for gg, target in COLUMNS.items():
        master = defs["gg"]["masters"][str(gg)]
        matches = [int(j) for j, q in defs["qqbar"]["masters"].items() if q == master]
        require(
            matches == ([target] if target is not None else []),
            f"Shared master routing differs for gg {gg}",
        )
        out[gg] = [("gg", gg)] + [("qqbar", j) for j in matches]
    return out


def map_inputs(records, transport, external):
    defs = {
        k: json.loads(records[n])
        for k, n in (
            ("archived", "frozen/definitions.json"),
            ("1tev", "frozen/definitions_1tev.json"),
        )
    }
    for key, d in defs.items():
        require(
            digest((ROOT / d["source_fixture"]).read_bytes())
            == d["source_fixture_sha256"],
            "Wrong chart source",
        )
        for ch, channel in d["channels"].items():
            if key == "archived":
                s = transport[ch]
                point, masters = s["point"], s["masters"]
            else:
                point, masters = (
                    {n: external[n] for n in ("h", "coordinates")},
                    [x["key"] for x in external["master_rows"]],
                )
            require(
                point == channel["point"]
                and channel["masters"]
                == {str(i): m for i, m in enumerate(masters) if len(m["masses"]) >= 3},
                "Independent value-free definitions differ from release",
            )
    return {k: d["channels"] for k, d in defs.items()}


def collect(freezes, records, definitions):
    all_rows, recurrence_runs = {}, []
    required = [({38, 41, 44, 70, 71, 72}, {38, 44, 70}), ({45, 74, 75}, set())]
    for f, (archived, tev) in zip(freezes, required, strict=True):
        masters = f["masters"]
        require(
            set(masters)
            == {
                f"gg:{j}:{point}"
                for point, cols in (("archived", archived), ("1tev", tev))
                for j in cols
            },
            "Master selection or freeze boundary differs",
        )
        require(
            not all_rows.keys() & masters.keys(), "Duplicate master at the same event"
        )
        for key, m in masters.items():
            prim, crosses, exclusions = (
                m["primary_method"],
                m["cross_methods"],
                set(m["excluded_diagnostics"]),
            )
            methods = m["methods"]
            cross = set(crosses)
            require(
                cross
                and len(cross) == len(crosses)
                and not (cross & exclusions)
                and prim not in cross | exclusions,
                "Primary, comparison and excluded rules conflict",
            )
            require(
                set(methods) == ({prim} | cross | (set(methods) & exclusions)),
                "Unclassified numerical rule",
            )
            require(
                m["laurent"] == methods[prim]["laurent"],
                "Primary Laurent series differs",
            )
            D = definitions[m["point"]][m["channel"]]
            master = D["masters"][str(m["column"])]
            require(
                m["masses"] == master["masses"] and len(m["masses"]) == m["lines"],
                "Wrong central geometry",
            )
            for mn, data in methods.items():
                text = records["results/raw/" + data["file"]]
                require(
                    digest(text.encode()) == data["sha256"],
                    "Raw record changed after freeze",
                )
                raw = json.loads(text)
                require(
                    raw["utc_end"] <= f["frozen_utc"] and raw["method"] == mn,
                    "Method/timestamp outside freeze",
                )
                require(
                    all(
                        raw[k] == m[k]
                        for k in ("channel", "column", "point", "masses", "lines")
                    ),
                    "Incorrect record identity",
                )
                require(
                    all(raw[k] == data[k] for k in ("laurent", "wall_s", "cpu_s")),
                    "Freeze differs from original bytes",
                )
                require(
                    digest(records["frozen/" + raw["definition_file"]].encode())
                    == raw["definition_sha256"],
                    "Wrong numerical geometry source",
                )
                if mn.startswith("rec"):
                    rec.verify(raw, master, D["point"], records)
                    recurrence_runs.append((key, mn))
            for p, centre in m["laurent"].items():
                spread = max(
                    abs(complex(*methods[mn]["laurent"][p]) - complex(*centre))
                    for mn in crosses
                )
                require(
                    close(spread, m["numerical_uncertainty"][p], atol=1e-24),
                    "Cross-rule spread differs",
                )
            all_rows[key] = m
    return all_rows, recurrence_runs


def norm_series():
    gamma = 0.5772156649015328606065
    z = {2: math.pi**2 / 6, 3: 1.2020569031595942854, 4: math.pi**4 / 90}
    logs = {
        "extra_exp_gamma": [0, gamma, 0, 0, 0],
        "extra_gamma_1plus": [0, -gamma, *((-1) ** n * z[n] / n for n in range(2, 5))],
        "extra_r_gamma": [
            0,
            -gamma,
            *(((-1) ** n + 2 - 2**n) * z[n] / n for n in range(2, 5)),
        ],
    }
    out = {}
    for key, log in logs.items():
        a = [1.0]
        for n in range(1, 5):
            a.append(sum(k * log[k] * a[n - k] for k in range(1, n + 1)) / n)
        out[key] = a
    return out


def wrong_values(L, p):
    vals = {
        "opposite_sheet": L[p].conjugate(),
        "opposite_sign": -L[p],
        "real_part_only": complex(L[p].real),
        "interchanged_positive_orders": L[3 - p],
    }
    for key, f in norm_series().items():
        vals[key] = sum(f[k] * L.get(p - k, 0) for k in range(5))
    return vals


def lower_reference():
    a, b = (
        read("../../benchmarks/oracle/" + n)
        for n in ("ordered_scalar_bank.csv", "ordered_scalar_errors.csv")
    )
    errors = {
        (r["channel"], r["column"], r["key_sha256"]): r
        for r in b
        if r["point"] == "archived"
    }
    result = {}
    for r in a:
        if (
            r["point"] != "archived"
            or r["channel"] != "gg"
            or int(r["column"]) not in COLUMNS
        ):
            continue
        e = errors[r["channel"], r["column"], r["key_sha256"]]
        result[int(r["column"])] = {
            p: (
                complex(float(r[f"raw_{s}_re"]), float(r[f"raw_{s}_im"])),
                float(e["err_" + s]),
            )
            for p, s in ((-2, "m2"), (-1, "m1"), (0, "0"))
        }
    require(set(result) == set(COLUMNS), "Lower-order scalar reference incomplete")
    return result


def rounded(data):
    if isinstance(data, dict):
        return {str(k): rounded(v) for k, v in data.items()}
    if isinstance(data, (list, tuple)):
        return [rounded(x) for x in data]
    if isinstance(data, float):
        return float(format(data, ".13g"))
    return data


def d061_check(doc, master, geometry, original, records, tr):
    ref = doc["accepted_scalar"]
    masses, invariant = rec.pairs(master, geometry)
    require(
        ref["plus_i0"]
        and ref["range"] == [-2, 1]
        and list(map(Q, ref["masses_squared"])) == masses
        and list(map(Q, ref["squared_intervals"])) == invariant,
        "D061 chart, line order or prescription differs",
    )
    pin = "results/postfreeze/gg-72-archived-recp_2_1e-07_2e+07_1.2e+06.json"
    raw = json.loads(records[pin])
    rec.verify(raw, master, geometry, records)
    require(
        "2026-12-09T02:46:53Z" < raw["utc_end"] < "2026-12-09T03:14:13Z",
        "D061 refinement chronology differs",
    )
    frozen, refined = as_series(original["laurent"]), as_series(raw["laurent"])
    output = {}
    for p in POWERS:
        cell = tr["values"][p - tr["first_power"]][72]
        t = complex(float(cell[0]), float(cell[1]))
        row = {
            "frozen_minus_transport_abs": abs(frozen[p] - t),
            "refined": [refined[p].real, refined[p].imag],
            "refined_minus_transport_abs": abs(refined[p] - t),
            "refined_minus_frozen_abs": abs(refined[p] - frozen[p]),
        }
        if p <= 1:
            d = complex(*map(float, ref["coefficients"][p + 2]))
            row.update(
                frozen_minus_D061_abs=abs(frozen[p] - d),
                refined_minus_D061_abs=abs(refined[p] - d),
            )
        output[p] = row
    return {
        "refined_utc": raw["utc_end"],
        "D061_max_order": 1,
        "D061_record_sha256": ref["record_sha256"],
        "orders": output,
    }


def calibration(records, defs):
    check = json.loads(records["results/recurrence_calibration.json"])
    D = defs["archived"]["gg"]
    raw = json.loads(records["results/raw/gg-38-archived-rec_2_1e-08_2e+06.json"])
    A, H = rec.components(raw, D["masters"]["38"], D["point"], records)
    fits = {}
    for method, old in check["fits"].items():
        direct = json.loads(records["results/raw/gg-38-archived-" + method + ".json"])
        fit = rec.fit_two_real(A, H, as_series(direct["laurent"]))
        require(
            all(
                close(x, old[k], atol=1e-12)
                for x, k in zip(fit, ("C1", "C2"), strict=True)
            ),
            "Independent recurrence calibration differs",
        )
        fits[method] = fit
    return {"analytic_C1_C2": [-0.5, 0.5], "two_box38_least_squares_fits": fits}


def measured_costs(records):
    timings = {}
    for key, text in records.items():
        if not key.startswith("results/raw/"):
            continue
        raw = json.loads(text)
        prefix = raw["method"].split(":")[0]
        label = f"{raw['lines']}_lines_{prefix}"
        timings.setdefault(label, []).append(raw)
    summary = {}
    for group, rows in timings.items():
        summary[group] = {"count": len(rows)}
        for field in ("wall_s", "cpu_s"):
            values = [r[field] for r in rows]
            summary[group][field + "_range"] = [min(values), max(values)]
        if group == "5_lines_recp":
            evaluations = [r["info"]["evals"] for r in rows]
            summary[group]["integrand_evaluations_range"] = [
                min(evaluations),
                max(evaluations),
            ]
    log = [
        json.loads(line)
        for name, contents in records.items()
        if name.startswith("logs/sensitivity-shard")
        for line in contents.splitlines()
    ]
    require(
        {x["run"] for x in log} == {"base", *(f"r{r:02d}" for r in range(46))}
        and len(log) == 47
        and all(x["exit"] == 0 for x in log),
        "Incomplete perturbation timing log",
    )
    return {
        "original_raw_by_method_including_excluded_diagnostics": summary,
        "native_perturbation_runs": len(log),
        "native_perturbation_mean_wall_s": math.fsum(r["wall_s"] for r in log)
        / len(log),
        "native_perturbation_largest_reported_peak_RSS_KiB": max(
            r["maxrss_kb"] for r in log
        ),
    }


def checks():
    records = read("records.json.gz")
    exports = read("sensitivity-exports.json.gz")
    amps = read("../fixtures/squared_amplitudes_500gev_positive.json")
    require(
        exports["amplitude_fixture_sha256"]
        == PINS["../fixtures/squared_amplitudes_500gev_positive.json"],
        "Wrong base amplitudes",
    )
    expected = read("../fixtures/squared_expected_500gev_positive.json")
    bank = read("../fixtures/squared_transport_500gev.json.gz")
    transport = {ch: v["solution"] for ch, v in bank["channels"].items()}
    external = read("../fixtures/squared_masters_gg_1tev.json.gz")
    freezes = [read("freeze-1.json"), read("freeze-2.json")]
    defs = map_inputs(records, transport, external)
    mapping = get_mapping(defs["archived"])
    all_rows, rec_runs = collect(freezes, records, defs)
    oneloop = lower_reference()
    frozen = {m["column"]: m for m in all_rows.values() if m["point"] == "archived"}
    refs = {
        k: v
        for n in ("comparison.json", "comparison_independent_2.json")
        for k, v in json.loads(records["results/" + n])["masters"].items()
    }
    for n, i in (
        ("comparison.json", 1),
        ("comparison_independent_2.json", 2),
        ("comparison_1tev.json", 1),
    ):
        require(
            json.loads(records["results/" + n])["frozen_sha256"]
            == PINS[f"freeze-{i}.json"],
            "Comparison bound to wrong freeze",
        )
    source = transport["gg"]
    controls, rows, lower_diffs = {}, {}, {p: [] for p in (-2, -1, 0)}
    for j, m in sorted(frozen.items()):
        key = f"gg:{j}:archived"
        L = as_series(m["laurent"])
        row = {}
        for p in POWERS:
            v = source["values"][p - source["first_power"]][j]
            z, err = complex(float(v[0]), float(v[1])), float(v[2])
            if COLUMNS[j] is not None:
                qq = transport["qqbar"]
                qv = qq["values"][p - qq["first_power"]][COLUMNS[j]]
                require(
                    complex(float(qv[0]), float(qv[1])) == z,
                    "Shared-channel complex master differs in binary64",
                )
            spread = m["numerical_uncertainty"][str(p)]
            old = refs[key]["orders"][str(p)]
            diff, allowance = abs(L[p] - z), spread + err
            require(
                close(diff, old["abs_diff"]), "Frozen-to-transport difference changed"
            )
            if p < 1:
                d = abs(L[p] - oneloop[j][p][0])
                require(close(d, old["abs_diff_oneloop"]), "OneLOop comparison differs")
                lower_diffs[p].append(d)
                continue
            row[p] = {
                "independent_Re_Im": [L[p].real, L[p].imag],
                "transport_Re_Im": [z.real, z.imag],
                "independent_rule_spread": spread,
                "transport_total_model": err,
                "transport_integration_component": float(v[3]),
                "abs_difference": diff,
                "ratio_to_combined": diff / allowance,
            }
            for name, bad in wrong_values(L, p).items():
                ratio = abs(bad - z) / allowance
                controls.setdefault(p, {}).setdefault(name, []).append(ratio)
                require(ratio > 1000, f"Mutation indistinguishable: {j}/{p}/{name}")
        rows[j] = {
            "shared_qqbar_column": COLUMNS[j],
            "lines": m["lines"],
            "orders": row,
        }
    spot = {}
    for m in all_rows.values():
        if m["point"] != "1tev":
            continue
        j = m["column"]
        L = as_series(m["laurent"])
        ext = {a["power"]: a for a in external["master_rows"][j]["coefficients"]}
        row = {}
        for p in POWERS:
            a = ext[p]
            z = complex(float(a["re"]), float(a["im"]))
            d = abs(L[p] - z)
            require(d < 4e-9, "1 TeV held-out discrepancy above observed scale")
            row[p] = {
                "published_boundary_fit_abs_error": float(a["absolute_error"]),
                "abs_difference": d,
                "independent_rule_spread": m["numerical_uncertainty"][str(p)],
            }
        spot[j] = row
    sensitive = sensitivity.evaluate(
        exports,
        amps["channels"],
        transport,
        json.loads(records["results/sensitivity.json"]),
        mapping,
        frozen,
        expected,
    )
    d061 = d061_check(
        read("../../benchmarks/native-gg-first-pentagon-refinement.json"),
        source["masters"][72],
        source["point"],
        frozen[72],
        records,
        source,
    )
    require(
        max(r["orders"][2]["ratio_to_combined"] for r in rows.values()) < 0.04,
        "Physical epsilon-squared comparison failed",
    )
    return rounded(
        {
            "freeze_utc": [f["frozen_utc"] for f in freezes],
            "distinct_masters_500GeV": len(frozen),
            "column_incidences_500GeV": sum(map(len, mapping.values())),
            "reconstructed_dimension_recurrence_runs": len(rec_runs),
            "dimension_recurrence": calibration(records, defs),
            "independent_review": review_checks.validate(
                records,
                read("review.json.gz"),
                read("independent-boxes.json"),
                amps["channels"],
                exports,
                transport,
                all_rows,
                sensitive,
                mapping,
            ),
            "original_measured_costs": measured_costs(records),
            "masters_500GeV": rows,
            "maximum_lower_order_OneLOop_abs_difference": {
                p: max(v) for p, v in lower_diffs.items()
            },
            "minimum_mutated_discrepancy_over_combined_by_order": {
                p: {k: min(x) for k, x in c.items()} for p, c in controls.items()
            },
            "post_freeze_gg72": d061,
            "published_boundary_1TeV": spot,
            "finite_square_sensitivity": sensitive,
        }
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument(
        "--check",
        action="store_true",
        help="Compare the complete object with the released replay.",
    )
    args = arg.parse_args()
    result = checks()
    if args.check:
        require(
            result == json.loads((HERE / "summary.json").read_text()),
            "Difference from archived independent control result",
        )
    print(json.dumps(result, indent=2, sort_keys=True))
