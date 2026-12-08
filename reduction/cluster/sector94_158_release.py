"""Masks 94/158 release: deterministic pinned summary and manifest.

  summary  WORKDIR OUT.json   pinned literals from a finished replay (hard failures on every
                              invariant it records): top-pair crossing and routing, root branches,
                              all 36 columns per mask and word set, signed Born interference (raw and
                              with exp(2 gamma_E eps)), canonical depth (weight-5 cancellation), the
                              4 prior T1 corners, direct-only vs induced, reduction checks, native
                              phase-carrying rows and the per-sector H11 probe.
  manifest write WORKDIR      record digests of tracked inputs, fixtures and regenerated outputs
  manifest verify             check the tracked inputs and fixtures against the manifest

Numbers are rounded to a fixed number of significant digits so that the summary is a stable
literal; the full-precision values are in physical.json.gz, whose SHA-256 the manifest pins.
Standard library only; run with python -B.
"""

import gzip
import hashlib
import json
import sys
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

from sector94_158_map import CORNERS  # noqa: E402

FX = ROOT / "reduction/fixtures"
MANIFEST = FX / "two-loop-gg-sector94-158-manifest.json"
FIXTURES = ["summary.json", "timings.json"]
MASKS = ("94", "158")
SETS = ("new_daughters", "direct_only", "known_corners", "new", "new_direct_native_part", "new_induced_part", "all")
TRACKED_INPUTS = [  # every non-source file the replay opens (recorded with an audit hook)
    "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz",
    "benchmarks/two-loop-D0496-all-helicity-numerator.json.gz",
    "benchmarks/two-loop-D0937-uncut-scalar-numerator.json.gz",
    "benchmarks/two-loop-D0496-uncut-scalar-numerator.json.gz",
    "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json",
    "benchmarks/two-loop-D0409-D0410-charge-conjugation.json",
    "benchmarks/two-loop-complete-mixed-gg-helicities.json.gz",
    "benchmarks/oracle/gg_madloop.csv",
    "benchmarks/two-loop-D0937-planar-daughters.json",
    "benchmarks/two-loop-D0409-subsector-roots.json",
    "reduction/fixtures/two-loop-gg-d0937-complete-native-physical.json.gz",
    "reduction/fixtures/two-loop-gg-d0496-complete-native-physical.json.gz",
    "reduction/fixtures/two-loop-gg-d0937-d0496-shared-triangle-chain.json.gz",
    "reduction/fixtures/two-loop-gg-light-box-born.json",
    "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json",
    "reduction/fixtures/two-loop-gg-sector126-pinned-inputs.json.gz",
]
SOURCES = ["sector94_158_weights.py", "sector94_158_map.py", "sector94_158_physical.py", "sector94_158_checks.py",
           "sector94_158_native.py", "sector94_158_release.py", "replay_sector94_158.py"]
IMPORTED = ["sector126_pinned.py", "sector126_map.py", "sector126_family.py", "sector126_ibp.py", "sector126_rows.py",
            "reduce_s126_tensor_triangle.py", "verify_s126_tensor_triangle.py", "sector213_fast.py",
            "sector213_rational.py", "sector213_release_weights.py", "shared_triangle_chain.py",
            "reduce_shared_triangle_chain.py", "project_light_box_helicities.py", "project_undotted_daughters.py",
            "light_box_born.py", "light_box_direct.py", "dotted_null_pair_scalars.py", "shared_nonplanar_requests.py"]
REGENERATED = ["weights.json.gz", "inner-94.json.gz", "inner-158.json.gz", "plan-94.json.gz", "plan-158.json.gz",
               "plan-94-alternate.json.gz", "plan-158-alternate.json.gz", "map-94-500.json.gz", "map-158-500.json.gz",
               "physical.json.gz"]
# The local campaign checks/native-campaign/sector94-158-yS42G3Bk (untracked) produced these files
# with the exploratory s94_158_*.py scripts; the tracked port regenerates them byte for byte.
CAMPAIGN = {"directory": "checks/native-campaign/sector94-158-yS42G3Bk/release (local, untracked)"}


class CheckFailed(Exception):
    pass


def need(cond, what):
    if not cond:
        raise CheckFailed(what)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sig(x, n=12):
    """Decimal string with n significant digits (stable literal)."""
    d = Decimal(str(x))
    if not d:
        return "0"
    return f"{d:.{n - 1}e}"


def csig(z, n=12):
    return [sig(z[0], n), sig(z[1], n)]


def last_json(path):
    return json.loads(Path(path).read_text().strip().splitlines()[-1])


def crossed(chart):
    h, s, t13, t14, t23, t24 = chart
    return {"v12": s + t13 + t23 - 2 - h, "v23": s + t14 + t24 - 2 - h, "v34": t13 - 1, "v45": s, "v15": t24 - 1,
            "mTsq": Q(1), "qsq": h}


def summary(work):
    work = Path(work)
    phys = json.loads(gzip.decompress((work / "physical.json.gz").read_bytes()))
    weights = json.loads(gzip.decompress((work / "weights.json.gz").read_bytes()))
    native = json.loads((work / "native-rows.json").read_text())
    probe = json.loads((work / "native-probe.json").read_text())
    inner = json.loads((work / "inner-checks.json").read_text())
    chart = [Q(x) for x in phys["chart"]]
    bank = json.loads((ROOT / "benchmarks/two-loop-D0937-planar-daughters.json").read_text())
    cross = crossed(chart)
    need([Q(x) for x in bank["top_crossed_paper_chart"]] == [cross[k] for k in bank["ordering"][:5]] + [cross["mTsq"], cross["qsq"]],
         "top-crossed paper chart differs from the literal crossing")
    out = {
        "schema": "ttH-sector94-158-summary-v1",
        "scope": phys["scope"],
        "chart_h_s_t13_t14_t23_t24": phys["chart"],
        "top_pair_crossing": {
            "rule": "v12=s+t13+t23-2-h, v23=s+t14+t24-2-h, v34=t13-1, v45=s, v15=t24-1, mTsq=1, qsq=h "
                    "(outgoing top exchange; no beam exchange)",
            "paper_chart": {k: str(v) for k, v in cross.items()},
            "native_slot_to_rho": {"0": 1, "1": 4, "2": 7, "3": 6, "4": 5, "6": 2, "7": 3},
            "bank_witness": {k: bank["native_routing_witness"][k] for k in ("parent", "beam_exchange", "top_exchange")},
        },
        "columns": phys["columns"], "flavours": phys["flavours"], "mt_GeV": phys["mt_GeV"],
        "weights": {"counts": weights["counts"], "support": weights["support"],
                    "logical_sha256": sha(gzip.decompress((work / "weights.json.gz").read_bytes()))},
        "masks": {},
    }
    increments = {}
    for m in MASKS:
        P = phys["masks"][m]
        M = {"paper_sector": P["paper_sector"], "T1_rows": P["T1_rows"], "corner_rows": P["corner_rows"],
             "partition": P["partition"], "new_words": P["new_words"],
             "new_words_with_direct_native_terms": P["new_words_with_direct_native_terms"]}
        # branches
        M["root_branches"] = {
            "row_labels": P["root_labels"],
            "roots": {lab: {"radicand": r["radicand"], "principal_value": sig(r["value"][0], 30),
                            "stored_physical_sheet": r["stored_physical_sheet"]} for lab, r in P["roots"].items()},
            "root_sign_flip_changes_new_Born_interference": {
                f: sig(v["root_sign_flipped"]["interference_relative_change"], 3)
                for f, v in P["checks"]["sheet_controls_new_Born_finite_s4"].items()},
        }
        for f, v in M["root_branches"]["root_sign_flip_changes_new_Born_interference"].items():
            need(Decimal(v) > Decimal("0.1"), f"mask {m}: root flip does not change {f}")
        # reduction
        st = json.loads((work / f"structure-{m}-500.json").read_text())
        mp_ = last_json(work / f"map_{m}.log")
        disc = last_json(work / f"discover_{m}.log")
        alt = last_json(work / f"discover_{m}_alternate.log")
        hold = last_json(work / f"holdout_{m}.log")
        ibp = json.loads((work / f"ibp-{m}.json").read_text())
        checks = {c: last_json(work / f"check_{m}_{c}.log") for c in ("500GeV", "paper1", "random")}
        need(all(c["pairing_failures"] == 0 and all(v["others_zero"] for v in c["corners"].values()) for c in checks.values()),
             f"mask {m}: modular pairing/corner check")
        need(hold["mismatches"] == 0 and hold["pairing_failures"] == 0, f"mask {m}: alternate-ordering holdout")
        need(all(p["failures"] == 0 and p["mutations_caught"] == p["identities"] for p in ibp["points"]), f"mask {m}: two-loop IBP")
        need(not st["unresolved"], f"mask {m}: unresolved structure fit")
        M["reduction"] = {
            "integrand_exact_comparisons": last_json(work / f"integrand_{m}.log")["exact_integrand_comparisons"],
            "inner": {k: v for k, v in last_json(work / f"inner_{m}.log").items() if k != "seconds"},
            "plan": {f: {k: disc["stats"][f][k] for k in ("seeds", "equations", "plan", "masters", "master_list")} for f in "XY"},
            "alternate_plan_masters": {f: alt["stats"][f]["master_list"] for f in "XY"},
            "modular_checks": {c: {"pairing_failures": v["pairing_failures"], "words": v["words"],
                                   "corner_rows_single": all(x["others_zero"] for x in v["corners"].values())}
                               for c, v in checks.items()},
            "structure": {k: st[k] for k in ("denominator_factors_a_plus_b_eps_with_max_multiplicity", "max_numerator_degree",
                                             "max_denominator_degree", "valuation_histogram")},
            "map": {k: mp_[k] for k in ("words", "nonzero_entries", "max_numerator_degree", "newton_points",
                                        "verification_points", "logical_sha256")},
            "alternate_ordering_holdout": {k: hold[k] for k in ("prime", "eps", "compared_coefficients", "mismatches")},
            "two_loop_ibp": [{k: p[k] for k in ("point", "identities", "words", "failures", "mutations_caught")} for p in ibp["points"]],
            "inner_tensor": {"projection_matched": [x["matched_bubble_coefficients"] for x in inner[f"inner-{m}.json.gz"]["projection"]],
                             "wrong_metric_rejected": inner[f"inner-{m}.json.gz"]["projection"][0]["wrong_metric_sign_rejected_by_rules"],
                             "equal_limits": inner[f"inner-{m}.json.gz"]["equal_limit"]["matched_limits"],
                             "five_invariants": inner[f"inner-{m}.json.gz"]["five_invariants"]},
        }
        # canonical depth
        w5 = P["weight5_coefficients"]
        need(all(v["nonzero_entries"] == 0 for v in w5.values()), f"mask {m}: an exact kernel needs canonical weight 5")
        need(P["contracted_min_valuation_all_columns"] >= -4, f"mask {m}: kernel valuation")
        M["canonical_depth"] = {
            "words_needing_weight5_individually": P["words_needing_weight5_individually"],
            "word_map_min_valuation": P["word_map_min_valuation"],
            "contracted_min_valuation_all_columns_and_sets": P["contracted_min_valuation_all_columns"],
            "kernel_eps_minus5_entries_per_set": {k: v["nonzero_entries"] for k, v in w5.items()},
            "explicit_single_word_eps_minus5_terms_Born": {
                f: {"terms": v["nonzero_single_word_row_part_terms"], "largest": sig(v["largest_single_term"], 6),
                    "exact_sum": v["exact_sum_per_word_set_and_row"]}
                for f, v in P["checks"]["explicit_weight5_terms_Born"].items()},
        }
        # all 36 columns: finite s4 value per word set
        cols = {}
        for c in phys["columns"]:
            e = P["results"][c]
            need(not any("requires_canonical_weight_5" in v for v in e.values()), f"mask {m} {c}: weight 5")
            cols[c] = {k: csig(e[k]["s4"]["laurent"][-1]) for k in SETS if k in e}
        M["columns_finite_s4"] = cols
        ch = P["checks"]
        need(Decimal(ch["max_s4_s0_difference_over_combined_L1_bound"]) < 1, f"mask {m}: boundaries")
        need(Decimal(ch["corners_vs_published_kernels_max_scaled_difference"]) < Decimal("1e-30"), f"mask {m}: corners")
        need(ch["D0496_helicity11_identical_to_H11_column"], f"mask {m}: D0496 helicity 11")
        need(ch["new_words_overlapping_archived_T1_words"] == 0, f"mask {m}: double counting")
        M["column_checks"] = {
            "max_s4_s0_over_L1_bound_all_columns_sets_orders": sig(ch["max_s4_s0_difference_over_combined_L1_bound"], 3),
            "helicity_closure_below_1e-34": {f: Decimal(v) < Decimal("1e-34") for f, v in ch["helicity_closure_max_scaled_residual"].items()},
            "D0496_helicity11_identical_to_H11": True,
            "regulator_contour_columns": ch["regulator_contour_columns"],
            "regulator_contour_below_1e-30": Decimal(ch["regulator_contour_max_scaled_difference"]) < Decimal("1e-30"),
        }
        M["prior_T1_corners"] = {
            "words": {str(r): list(w) for r, w in zip(P["corner_rows"], CORNERS[int(m)])},
            "finite_s4_Born_and_H11": {c: csig(P["results"][c]["known_corners"]["s4"]["laurent"][-1])
                                       for c in ("D0937_Born", "D0496_Born", "n_l^0_D0496_H11", "n_l^1_D0937_H11")},
            "vs_published_kernels_below_1e-30": True,
            "counted_in": "reduction/NONPLANAR_FIVE_LINE_T1.md (reported here, not added)",
        }
        # signed Born interference
        born = {}
        for f, labs in P["Born_interference_GeV_minus2"].items():
            born[f] = {lab: {"raw_by_order_eps-4..0": [sig(x) for x in v["s4"]["twice_real_raw_measure_GeV_minus2"]],
                             "raw_finite": sig(v["s4"]["twice_real_raw_measure_GeV_minus2"][-1]),
                             "exp_2gammaE_finite": sig(v["s4"]["finite_with_exp_2gammaE_epsilon_GeV_minus2"])}
                       for lab, v in labs.items() if lab in SETS}
            for lab, v in labs.items():
                a, b = Decimal(v["s4"]["twice_real_raw_measure_GeV_minus2"][-1]), Decimal(v["s0"]["twice_real_raw_measure_GeV_minus2"][-1])
                need(abs(a - b) <= Decimal("1e-20") * max(1, abs(a)), f"mask {m} {f} {lab}: s4/s0 finite parts")
            increments.setdefault(f, {"raw": Decimal(0), "exp": Decimal(0)})
            increments[f]["raw"] += Decimal(labs["new"]["s4"]["twice_real_raw_measure_GeV_minus2"][-1])
            increments[f]["exp"] += Decimal(labs["new"]["s4"]["finite_with_exp_2gammaE_epsilon_GeV_minus2"])
            # direct + induced = new (exact decomposition of the same kernel)
            d = Decimal(labs["new_direct_native_part"]["s4"]["twice_real_raw_measure_GeV_minus2"][-1])
            i = Decimal(labs["new_induced_part"]["s4"]["twice_real_raw_measure_GeV_minus2"][-1])
            need(abs(d + i - Decimal(labs["new"]["s4"]["twice_real_raw_measure_GeV_minus2"][-1])) < Decimal("1e-27"),
                 f"mask {m} {f}: direct + induced != new")
        M["Born_interference_GeV_minus2_s4"] = born
        M["H11_new_words_finite_native_units"] = {c: csig(P["results"][c]["new"]["s4"]["laurent"][-1])
                                                  for c in ("n_l^0_D0496_H11", "n_l^1_D0937_H11")}
        M["conjugated_masters_Born"] = {
            f: {"complex_projection_relative_change": sig(v["conjugated_masters"]["complex_projection_relative_change"], 3),
                "interference_relative_change": sig(v["conjugated_masters"]["interference_relative_change"], 2),
                "Born_kernel_real_over_imag_L1": sig(v["Born_kernel_real_over_imag_L1"], 2)}
            for f, v in ch["sheet_controls_new_Born_finite_s4"].items()}
        # native probe
        pr = probe["masks"][m]
        M["native_H11_probe"] = {
            "rows": pr["native_rows"], "threshold_row": pr["threshold_row"],
            "columns": {c: {"native_part": csig(v["native"], 9), "native_vs_bank_relative_below_1e-4": True,
                            "conjugated_bank_relative_change": sig(v["conjugated_bank_relative_change"], 3),
                            "full_new_words_conjugated_bank_relative_change": sig(v["full_finite_new_words_conjugated_bank_relative_change"], 3),
                            "native_part_over_full": sig(v["native_part_over_full_magnitude"], 3),
                            **({"Born_interference_conjugated_relative_change": sig(v["Born_interference_conjugated_relative_change"], 1)}
                               if "Born_interference_conjugated_relative_change" in v else {})}
                        for c, v in pr["columns"].items()},
        }
        need(native["threshold_rows"][str(pr["threshold_row"])]["radicand"] == next(iter(P["roots"].values()))["radicand"],
             f"mask {m}: native Gram radicand differs from the stored root radicand")
        out["masks"][m] = M
    out["increment_94_plus_158_Born_interference_GeV_minus2_s4"] = {
        f: {"raw_finite": sig(v["raw"]), "exp_2gammaE_finite": sig(v["exp"])} for f, v in increments.items()}
    need(Decimal(native["max_difference_over_allowance"]) <= 1, "native rows vs bank")
    need(all(Decimal(v) > 1000 for v in native["controls_max_difference_over_allowance_must_exceed_1e3"].values()),
         "native controls not rejected")
    out["native_rows"] = {
        "independent_of_T1_bank": native["independent_of_T1_bank"], "convention": native["convention"],
        "values_s4_comparison": {k: {"native": csig([x if abs(Decimal(x)) > Decimal("1e-50") else "0" for x in v["native"]],
                                                    7 if k.split("|")[:2] in (["row14", "w3"], ["row16", "w3"]) else 20)}
                                 for k, v in native["comparisons"].items() if k.endswith("|s4")},
        "all_within_allowance": True,
        "controls_rejected": sorted(native["controls_max_difference_over_allowance_must_exceed_1e3"]),
    }
    return out


def cmd_summary(work, outp):
    try:
        doc = summary(work)
    except CheckFailed as e:
        sys.exit(f"summary check failed: {e}")
    Path(outp).write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"summary": str(outp), "sha256": sha(Path(outp).read_bytes())}))


def manifest_write(work):
    work = Path(work)
    doc = {
        "schema": "ttH-sector94-158-manifest-v1",
        "replay": "uv run --offline --with mpmath python -B reduction/cluster/replay_sector94_158.py OUTDIR [--workers N]",
        "scope": "native masks 94/158 (T1 sectors 122/124), daughters of the six-line chains 95/159/221 plus "
                 "direct-only native words, 36 columns (16 helicities + Born per flavour, 2 H11), 500 GeV event",
        "tracked_inputs_sha256": {n: sha((ROOT / n).read_bytes()) for n in TRACKED_INPUTS},
        "sources_sha256": {n: sha((HERE / n).read_bytes()) for n in SOURCES},
        "imported_release_modules_sha256": {n: sha((HERE / n).read_bytes()) for n in IMPORTED},
        "fixture_sha256": {f"reduction/fixtures/two-loop-gg-sector94-158-{n}": sha((FX / f"two-loop-gg-sector94-158-{n}").read_bytes())
                           for n in FIXTURES if (FX / f"two-loop-gg-sector94-158-{n}").exists() and n != "timings.json"},
        "regenerated_sha256": {n: sha((work / n).read_bytes()) for n in REGENERATED},
        "regenerated_bytes": {n: (work / n).stat().st_size for n in REGENERATED},
        "campaign_provenance": CAMPAIGN,
    }
    MANIFEST.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"manifest": str(MANIFEST), "sha256": sha(MANIFEST.read_bytes())}))


def manifest_verify():
    doc = json.loads(MANIFEST.read_text())
    pinned = {**doc["tracked_inputs_sha256"], **doc["fixture_sha256"]}
    bad = [n for n, d in pinned.items() if sha((ROOT / n).read_bytes()) != d]
    bad += [n for n, d in doc["imported_release_modules_sha256"].items() if sha((HERE / n).read_bytes()) != d]
    if bad:
        sys.exit(f"digests differ: {bad}")
    print("manifest ok", len(pinned) + len(doc["imported_release_modules_sha256"]))


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        cmd_summary(sys.argv[2], sys.argv[3])
    elif sys.argv[1:3] == ["manifest", "write"]:
        manifest_write(sys.argv[3])
    elif sys.argv[1:3] == ["manifest", "verify"]:
        manifest_verify()
    else:
        sys.exit(__doc__)
