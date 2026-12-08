"""Collect the checks of the e9-cancelled light-bubble D0409/D0410 class from a replay directory.

Usage: python -B d0409_next_report.py work-dir
"""

import json
import sys
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 60
ROOT = Path(__file__).resolve().parents[2]


def get(path):
    return json.loads(Path(path).read_text())


def dec(pair):
    return [Decimal(x) for x in pair]


def text(pair):
    return [f"{x:.12e}" for x in pair]


def main(work):
    w = Path(work)
    census = get(w / "D0409/source/census.json")
    phys = {g: get(w / f"physical-{g}.json") for g in ("D0409", "D0410")}
    faces = get(ROOT / "reduction/fixtures/two-loop-gg-d0409-e9-e12-physical.json")
    routes = []
    for p in (1400000023, 1600000009):
        r = {s: get(w / f"routes/at-{s}-{p}.json") for s in ("bubble", "direct", "control")}
        b, d, c = (r[s]["weights_real_imaginary"] for s in ("bubble", "direct", "control"))
        if r["bubble"]["names"] != r["direct"]["names"] or b != d:
            raise ValueError("bubble and direct native routes disagree")
        mism = sum(x != y for x, y in zip(b, c, strict=True))
        if mism == 0:
            raise ValueError("unsigned D5 control was not rejected")
        routes.append({"prime": p, "epsilon": r["bubble"]["epsilon"], "raw_components": len(b),
                       "nonzero_components": sum(x != 0 for x in b), "bubble_equals_direct": True,
                       "control_mismatched_components": mism})
    replays = []
    for p in (1400000023, 1600000009):
        r = get(w / f"python-replay-{p}.json")
        if not (r["matched_full_Rust_probe"] and r["prime_absent_from_reconstruction_and_controls"]
                and r["verified_exact_regulator_coefficients"] == 38):
            raise ValueError("independent momentum replay failed")
        replays.append({k: r[k] for k in ("prime", "epsilon", "source_targets", "sectors",
                                          "reverse_source_order", "matched_full_Rust_probe",
                                          "prime_absent_from_reconstruction_and_controls",
                                          "verified_exact_regulator_coefficients")})
    one = get(w / "one-scale.json")
    if one["control_rejections"] != one["control_checks"]:
        raise ValueError("closed-form control not rejected everywhere")
    orientation, laurent = [], []
    for a, b, f in zip(phys["D0409"]["laurent"], phys["D0410"]["laurent"], faces["laurent"], strict=True):
        x, y = dec(a["decimal"]), dec(b["decimal"])
        delta = [8 * v - u for u, v in zip(x, y)]
        orientation.append({"epsilon": a["epsilon"], "eight_D0410_minus_D0409": text(delta)})
        both = [u + Decimal(v) for u, v in zip(x, f["affine_selected_sum"])]
        laurent.append({"epsilon": a["epsilon"], "class_s4": a["decimal"], "class_s0": a["alternate_decimal"],
                        "class_s4_minus_s0": a["signed_source_difference"],
                        "class_transport_error_bound": a["transport_error_bound"],
                        "committed_two_faces_affine": f["affine_selected_sum"],
                        "faces_plus_class": [str(v) for v in both]})
    fits = {}
    for k in ("fit-D0409", "fit-D0410", "fit-mu"):
        f = get(w / f"{k}.json")
        fits[k] = {"primes": len(f["primes"]), "CRT_bits": f["CRT_bits"],
                   "regulator_attempts": f["all_regulator_attempts"],
                   "training_regulators": f["training_regulators"], "outputs": len(f["terms"])}
    archived_mu = None
    import gzip
    with gzip.open(ROOT / "reduction/fixtures/two-loop-gg-d0409-complete-e9-ordinary.json.gz", "rt") as h:
        archived_mu = json.load(h)["mu_fit"]["terms"]
    plans = {}
    for k in ("plan", "plan-routes"):
        p = get(w / f"{k}.json")
        plans[k] = {"sectors": len(p["sectors"]), "sources": p["input_targets"],
                    "selected_rows": sum(len(s["selected_ordinary_seed_and_operator"]) for s in p["sectors"])}
    seconds = {}
    for line in (w / "times.tsv").read_text().splitlines():
        k, v = line.split("\t")
        seconds[k] = float(v)
    for k in ("fit-D0409", "fit-D0410", "fit-mu"):
        seconds[f"{k}-internal"] = get(w / f"{k}.json")["seconds"]
    for k in ("plan", "plan-routes"):
        seconds[f"{k}-internal"] = get(w / f"{k}.json")["seconds"]
    classes = census["classes"]
    accounted = {k: v["words"] for k, v in classes.items()}
    if sum(accounted.values()) != census["native_words"]:
        raise ValueError("word classes are not a partition")
    return {
        "schema": "pp-tth.d0409.next-e9-daughter-checks.v1",
        "native_words": census["native_words"],
        "disjoint_classes": classes,
        "evaluated_after_this_class": accounted["committed_e9_e12_faces"] + accounted["scaleless"]
        + accounted["selected_e9_cancelled_light_bubble_e10_e11"],
        "still_open_words": accounted["open_full_light_triangle_e9_e10_e11"]
        + accounted["open_e10_cancelled_light_bubble_e9_e11"],
        "selected_sectors": census["selected_sectors"],
        "exact_feynman_parameter_checks": census["exact_feynman_parameter_checks"],
        "route_comparison_485_words_without_e8": routes,
        "independent_python_momentum_replays": replays,
        "closed_form_one_scale": {k: v for k, v in one.items() if k not in ("records", "event", "seconds", "plan_seconds")},
        "mu_calibration_identical_to_complete_e9_archive": get(w / "fit-mu.json")["terms"] == archived_mu,
        "orientation_check_own_D0410_numerator": orientation,
        "laurent": laurent,
        "ordinary_plans": plans,
        "fits": fits,
        "seconds": seconds,
    }


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
