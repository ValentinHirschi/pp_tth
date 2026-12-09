"""Check the signed public table, measured uncertainty terms and their pinned physical inputs."""

import hashlib
import math
from pathlib import Path

from census import read
from projection import near, require, shift

HERE = Path(__file__).resolve().parent


def verify_files():
    manifest = read(HERE / "provenance.json")
    for root, block in (
        (HERE.parents[1], "portable_repository_inputs_sha256"),
        (HERE, "release_fixtures_sha256"),
    ):
        for name, want in manifest[block].items():
            raw = (root / name).read_bytes()
            require(hashlib.sha256(raw).hexdigest() == want, f"pinned input {name}")


def check_table(results, table):
    events = table["events"]
    require(
        set(events) == set(results) == {"500", "500mu1", "640", "680", "700", "1000"},
        "complete physical event table",
    )
    for k, point in results.items():
        old = events[k]
        near(point["born_GeV_minus2"], old["born"], "reported Born", atol=1e-19)
        near(point["mu2_GeV2"], old["mu2_GeV2"], "reported scale")
        for col in ("raw_2Re", "raw_2Im", "exp_2Re", "exp_2Im"):
            measured = (
                point[col],
                point["grid_variations"][col]["absolute_variation"],
                point["modelled_errors"][col]["scale_transport_triangle_bound"],
                point["modelled_errors"][col]["modelled_absolute_error"],
            )
            for label, current in zip(
                (
                    "central",
                    "native_grid_signed_variation",
                    "scale_transport_triangle_bound",
                    "modelled_absolute_error",
                ),
                measured,
                strict=True,
            ):
                require(
                    len(current) == len(old[col][label]) == 6,
                    "Laurent depth in signed table",
                )
                for a, b in zip(current, old[col][label], strict=True):
                    if label == "central":
                        near(a, b, f"{k} {col} signed central", atol=1e-22, rtol=2e-11)
                    else:
                        require(a >= 0 and b >= 0, "negative modelled variation")
                        near(a, b, f"{k} {col} {label}", atol=2e-21, rtol=5e-7)
        for pair, ref in zip(
            point["independent_open_and_closed"][
                "independent_2Re_2Im_by_order_minus1_0"
            ],
            old["external_2Re_2Im_minus1_0"],
            strict=True,
        ):
            near(
                complex(*pair),
                complex(*ref),
                "external signed totals",
                atol=3e-20,
                rtol=2e-11,
            )


def rejection_tests(results, table, rejected):
    import copy

    old = copy.deepcopy(table)
    origin = old["events"]["500"]["raw_2Re"]["native_grid_signed_variation"]
    logfactor = 2 * math.log(1 / table["events"]["500"]["mu2_GeV2"])
    wrong = [abs(z) for z in shift(origin, logfactor)]
    old["events"]["500mu1"]["raw_2Re"]["native_grid_signed_variation"] = wrong
    rejected(
        "transport unsigned grid differences as complex amplitudes",
        lambda: check_table(results, old),
    )
    old = copy.deepcopy(table)
    error = old["events"]["1000"]["raw_2Im"]
    error["modelled_absolute_error"][3] = error["native_grid_signed_variation"][3]
    rejected(
        "drop the above-threshold bubble error in the imaginary pole",
        lambda: check_table(results, old),
    )
    old = copy.deepcopy(table)
    old["events"]["680"]["raw_2Re"]["central"][4] *= -1
    rejected("flip the rational holdout sign", lambda: check_table(results, old))
