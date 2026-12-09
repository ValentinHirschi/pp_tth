"""Freeze the upstream inputs from the two immutable releases into fixtures/inputs.json.

Every value is read with `git show <commit>:<path>`, never from the working
tree, because the mixed package is being extended in place. The blob id and
SHA-256 of each upstream file are recorded. `--verify` re-extracts and
compares byte for byte (needs the Git history); the portable replay only
needs the frozen file and checks its own digest.
"""

import argparse
import ast
import csv
import gzip
import hashlib
import io
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "fixtures/inputs.json"
HV_RELEASE = "2182f8bb61ff6820ab17510b7750af131def6161"
MIXED_RELEASE = "1c8c95ecb264b107d24f117284900c5c64a1d01d"
FILES = {
    "hv_fixed_events": (
        HV_RELEASE,
        "double_heavy_double_virtual/fixtures/fixed_events.json.gz",
    ),
    "hv_results": (HV_RELEASE, "double_heavy_double_virtual/fixtures/results.json"),
    "mixed_cdr": (MIXED_RELEASE, "mixed_light_heavy_double_virtual/fixtures/cdr.json"),
    "mixed_results": (
        MIXED_RELEASE,
        "mixed_light_heavy_double_virtual/fixtures/results.json",
    ),
    "mixed_monomials": (
        MIXED_RELEASE,
        "mixed_light_heavy_double_virtual/fixtures/monomials.json",
    ),
    "light_native": (
        MIXED_RELEASE,
        "light_squared_double_virtual/fixtures/native_double_virtual.json.gz",
    ),
    "form_factor_code": (
        MIXED_RELEASE,
        "benchmarks/renormalization/gg-heavy-mass-insertion/independent_currents.py",
    ),
    "agarwal_table": (
        MIXED_RELEASE,
        "benchmarks/oracle/two_loop/agarwal_components.csv",
    ),
    "paper_points": (MIXED_RELEASE, "benchmarks/oracle/published.csv"),
}
FILES.update(
    {
        "mixed_native_gg": (
            MIXED_RELEASE,
            "benchmarks/two-loop-complete-mixed-gg.json",
        ),
        "mixed_native_qq": (MIXED_RELEASE, "benchmarks/two-loop-mixed-fermions.json"),
        "symmetric_gg": (
            MIXED_RELEASE,
            "benchmarks/two-loop-closed-higgs-compton.json",
        ),
        "commutator_gg": (
            MIXED_RELEASE,
            "benchmarks/renormalization/closed-higgs-commutator-cdr.json",
        ),
        "light_archived": (
            MIXED_RELEASE,
            "one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json",
        ),
        "light_authors": (
            MIXED_RELEASE,
            "one_loop_squared/fixtures/squared_amplitudes_1tev.json",
        ),
        "primary_receipt": (
            HV_RELEASE,
            "double_heavy_double_virtual/fixtures/verification.json",
        ),
        "qq_native_overlap": (
            MIXED_RELEASE,
            "benchmarks/renormalization/qqbar-gauge-mass-insertion/native-report.json.gz",
        ),
        "madloop_qq": (MIXED_RELEASE, "benchmarks/oracle/qq_heavy.csv"),
    }
)
CONTROL = HERE / "fixtures/control-inputs.json.gz"
FORMS = HERE / "form_factors.py"
LOCK = HERE / "fixtures/sources.json"
EVENTS = ("archived", "authors")
LIGHT_EVENT = {"archived": "archived_500gev", "authors": "authors_1tev"}


def blob(commit, path):
    return subprocess.run(
        ["git", "-C", str(ROOT), "show", f"{commit}:{path}"],
        check=True,
        capture_output=True,
    ).stdout


def blob_id(commit, path):
    return subprocess.run(
        ["git", "-C", str(ROOT), "rev-parse", f"{commit}:{path}"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()


def decode(path, raw):
    if path.endswith(".gz"):
        raw = gzip.decompress(raw)
    if path.endswith((".json", ".json.gz")):
        return json.loads(raw)
    return raw.decode()


def series_rows(rows):
    return {str(r["power"]): [r["re"], r["im"]] for r in rows}


def form_factor_source(source):
    """Exact functions from the historical contour code with a fixed local summation order."""
    wanted = {
        "gauss_legendre",
        "gamma1_series",
        "exp_neg_eps_logF",
        "deform_quad",
        "eval_open_H_weight",
        "eval_Hgg_triangle_FV",
        "eval_Hgsgs_triangle",
    }
    nod = [
        v
        for v in ast.parse(source).body
        if isinstance(v, ast.FunctionDef) and v.name in wanted
    ]
    if {v.name for v in nod} != wanted:
        raise ValueError("missing historical form-factor function")
    header = (
        '"""Fixed-event contour form factors, extracted by freeze.py from the pinned source."""\n\n'
        "import math\n\nfrom series import ordered_sum\n\nPI = math.pi\nZETA3 = 1.2020569031595942854\n"
        "LOOP = 1 / (16 * PI**2)\nTF = 0.5\n_GL_CACHE = {}\n\n\n"
    )
    return (
        header
        + "\n\n\n".join(
            ast.get_source_segment(source, v).replace("sum(", "ordered_sum(")
            for v in nod
        )
        + "\n"
    )


def controls(doc):
    """Retain event-identified native amplitudes, external-spin projections and source radii."""
    result = {}
    for event in doc["hv_fixed_events"]["events"]:
        name = event["event"]
        q, g = event["qqbar"], event["gg"]
        light = next(
            row
            for row in doc["light_native"]["events"]
            if row["event"] == LIGHT_EVENT[name]
        )
        native = next(
            row for row in doc["mixed_native_gg"]["points"] if row["point"] == name
        )
        comm = next(
            row for row in doc["commutator_gg"]["events"] if row["event"] == name
        )
        native_q = doc["mixed_native_qq"]
        native_s = doc["symmetric_gg"]
        if name == "archived":
            qq = next(row for row in native_q["points"] if row["point"] == name)
            ss = next(row for row in native_s["points"] if row["point"] == name)
            qint = (qq["qq_cdr_bare_per_pair"], qq["qq_cdr_uv_ren_per_pair"])
            open_pair = [
                qq[k][4]
                for k in ("gg_open_H_cdr_bare_per_pair", "gg_open_H_bare_per_pair")
            ]
            sym_pair = [ss[k][4] for k in ("uv_ren_cdr_per_light", "uv_ren_hv_five")]
            divisor = 5
        else:
            qq, ss = (
                native_q["independent_published_scalar_bank"],
                native_s["independent_published_scalar_bank"],
            )
            qint = (qq["qq_bare_cdr"], qq["qq_ren_cdr"])
            open_pair = [qq[k][4] for k in ("gg_cdr_bare", "gg_open_H_bare")]
            sym_pair = [ss[k][4] for k in ("uv_ren_cdr", "uv_ren_hv")]
            divisor = 1
        if (
            native_q["epsilon_powers"] != [-4, -3, -2, -1, 0, 1]
            or native_s["epsilon_powers"].index(0) != 4
        ):
            raise ValueError("unexpected native Laurent grid")
        kin = doc["light_" + name]["kinematics"]
        if (
            kin["mu_squared"] != event["mu_squared_GeV2"]
            or light["top_mass"] != event["top_mass_GeV"]
        ):
            raise ValueError("cross-source heavy event mismatch")
        heft = {}
        amplitudes = {}
        light_tensor = {}
        for ch in ("qqbar", "gg"):
            fields = (
                ("born_amplitude", "M1_bare", "M1_uv", "M2_bare", "M2_uv")
                if ch == "qqbar"
                else ("born_ordered", "M1_ordered", "M2_bare_ordered", "M2_uv_ordered")
            )
            heft[ch] = [
                {k: h[k] for k in ("helicity", *fields)}
                for h in event[ch]["helicities"]
            ]
            l = doc["light_" + name]["channels"][ch]
            amplitudes[ch] = {
                "powers": l["light"]["epsilon_powers"],
                "states": [
                    {
                        k: h[k]
                        for k in (
                            "helicities",
                            "born",
                            "light_bare",
                            "light_renormalized",
                        )
                    }
                    for h in l["helicities"]
                ],
            }
            light_tensor[ch] = {
                k: light[ch][k]
                for k in (
                    "one_loop_light_bare",
                    "one_loop_light_renormalized",
                    "hard_one_loop",
                    "two_loop_bare",
                    "two_loop_renormalized",
                    "hard_two_loop",
                    "ir_z1_nl_over_eps",
                )
            }
        source_cdr = native["CDR_per_light"]
        indep = comm["independent_finite_scalars"]
        independent_qq = doc["qq_native_overlap"][
            {"archived": "archived_500gev", "authors": "authors_1tev"}[name]
        ]
        if independent_qq["mu_squared"] != event["mu_squared_GeV2"]:
            raise ValueError("native Born-heavy reference scale")
        qoverlap = independent_qq["M1_heavy_hv"]
        result[name] = {
            "qq_direct_native_Born_heavy": {
                k: qoverlap[k] for k in ("2<B|.>_hv", "abs_error", "first_power")
            },
            "heavy_states": heft,
            "light_states": amplitudes,
            "light_tensor": light_tensor,
            "qq_mixed_cdr_two_loop": {"bare": qint[0][:5], "uv": qint[1][:5]},
            "qq_massive_scalar_responses": q["scalar_responses"],
            "qq_scalar_errors": q["heavy_scalar_abs_errors"],
            "qq_madloop_at_mu_one": next(
                (
                    r
                    for r in csv.DictReader(io.StringIO(doc["madloop_qq"]))
                    if r["point"] == name and r["helicity"] == "sum"
                ),
                None,
            ),
            "gg_native_scale_squared": native["mu_squared_GeV2"],
            "gg_native_uv_and_bare_cdr": source_cdr["spin_sum"],
            "gg_native_uv_and_bare_hv": native["per_light"],
            "gg_terms": native["one_loop_CDR_minus_HV_external_spin_ingredients"],
            "gg_historical_projections": {
                "open_cdr_hv": open_pair,
                "symmetric_cdr_hv": sym_pair,
                "symmetric_hv_divisor": divisor,
            },
            "gg_commutator": {
                k: comm[k]
                for k in (
                    "cdr_minus_hv_one_loop_epsilon_one_unit_gs",
                    "cdr_minus_hv_one_loop_epsilon_one_unit_gs_numerator_sensitivity",
                    "cdr_minus_hv_one_loop_epsilon_one_unit_gs_scalar_error",
                    "difference_between_mu_mt_and_mu_one_unit_gs",
                )
            },
            "gg_commutator_finite_scalars": {
                k: indep[k]
                for k in (
                    "mu_squared",
                    "epsilon_powers",
                    "signed",
                    "graphs",
                    "scalar_abs_error",
                    "numerator_roundoff_sensitivity",
                    "projection_roundoff_estimate",
                    "numerator_accuracy",
                    "numerator_absolute_holdouts",
                    "highest_master_power",
                )
            },
            "gg_cdr_source_radii": source_cdr["scalar_absolute_errors"],
            "gg_hv_source_radii": native["per_light_scalar_bounds"],
            "gg_pole_sources": [
                {
                    "class": parent["class"],
                    "holdout": parent["holdout"],
                    **{
                        src: parent[src][0]
                        for src in (
                            "bank_scalar",
                            "projection_roundoff",
                            "numerator_one_ulp",
                        )
                    },
                }
                for parent in g["sewing_inputs"]["parents"]
            ],
            "gg_grid_variation": g["resolution_variation"],
            "gg_open_current": g["sewing_inputs"]["open_current"],
            "gg_open_W0": next(
                row for row in g["open_line"]["W_h"] if row["power"] == 0
            ),
        }
    return {
        "schema": "pp_tth.double_heavy_cdr_quadratic.control-inputs/1",
        "events": result,
        "agarwal_primary": doc["primary_receipt"]["reviewed_source_paper"],
    }


def extract():
    raw = {k: blob(*v) for k, v in FILES.items()}
    doc = {k: decode(FILES[k][1], v) for k, v in raw.items()}
    prov = {
        k: {
            "commit": FILES[k][0],
            "path": FILES[k][1],
            "git_blob": blob_id(*FILES[k]),
            "sha256": hashlib.sha256(v).hexdigest(),
        }
        for k, v in raw.items()
    }
    for key, value in raw.items():
        git_sha = hashlib.sha1(
            b"blob " + str(len(value)).encode() + b"\0" + value
        ).hexdigest()
        if git_sha != prov[key]["git_blob"]:
            raise ValueError(f"Git object content checksum mismatch for {key}")
    hv = doc["hv_fixed_events"]
    events = {}
    for e in hv["events"]:
        name = e["event"]
        q, g = e["qqbar"], e["gg"]
        res = doc["hv_results"]["events"][name]
        events[name] = {
            "momenta_GeV": e["momenta_GeV"],
            "top_mass_GeV": e["top_mass_GeV"],
            "higgs_mass_GeV": e["higgs_mass_GeV"],
            "mu_squared_GeV2": e["mu_squared_GeV2"],
            "hv_dhh": {
                ch: {
                    sch: {
                        t: series_rows(rows)
                        for t, rows in x["spin_colour_sum"][sch].items()
                    }
                    for sch in ("bare", "uv_renormalized")
                }
                for ch, x in (("qqbar", q), ("gg", g))
            },
            "hv_dhh_errors": {
                ch: res[ch]["conditional_finite_errors"] for ch in ("qqbar", "gg")
            },
            "hv_born": {
                "qqbar": q["born_spin_colour_sum"],
                "gg": g["born_spin_colour_sum"],
            },
            "qqbar_native_weights_born_metric_momentum": [
                series_rows(w) for w in q["one_loop_weights_born_metric_momentum"]
            ],
            "qqbar_native_polarizations": {
                k: series_rows(v) if isinstance(v, list) else v
                for k, v in q["polarizations"].items()
            },
            "qqbar_library_one_loop_bare_interference": q["spin_colour_sum"][
                "library_one_loop_bare_interference"
            ],
            "per_helicity_uv": {
                "gg": [
                    {
                        "helicity": h["helicity"],
                        "M2_uv_ordered": h["M2_uv_ordered"],
                        "M1_ordered": h["M1_ordered"],
                    }
                    for h in g["helicities"]
                ],
                "qqbar": [
                    {
                        "helicity": h["helicity"],
                        "M2_uv": h["M2_uv"],
                        "M1_uv": h["M1_uv"],
                    }
                    for h in q["helicities"]
                ],
            },
        }
        cdr = doc["mixed_cdr"]
        mres = doc["mixed_results"]["results"]
        light = next(
            x for x in doc["light_native"]["events"] if x["event"] == LIGHT_EVENT[name]
        )
        for ch in ("qqbar", "gg"):
            events[name].setdefault("mixed_dlh_cdr", {})[ch] = cdr[ch][name]["schemes"]
            events[name].setdefault("mixed_dlh_hv", {})[ch] = {
                sch: {
                    "two_loop_2B_M2lh": v["two_loop_2B_M2lh"],
                    "one_loop_cross_2L_H": v["one_loop_cross_2L_H"],
                    "total": v["total"],
                    "cross_error": v["cross_error"]["conditional_absolute_sum"],
                    "total_conditional_abs_error": v["total_conditional_abs_error"],
                }
                for sch, v in mres[f"{name}/{ch}"]["schemes"].items()
            }
            lch = light[ch]
            events[name].setdefault("light_dll", {})[ch] = {
                sch: {
                    "epsilon_powers": lch["epsilon_powers"],
                    **{
                        f"{t}_{ext}": lch[sch][t][ext]
                        for t in ("born_two_loop", "one_loop_squared", "double_virtual")
                        for ext in ("hv", "cdr")
                    },
                    **{
                        f"{t}_{ext}_abs_error": lch[sch + "_errors"][t][ext]
                        for t in ("born_two_loop", "one_loop_squared", "double_virtual")
                        for ext in ("hv", "cdr")
                    },
                }
                for sch in ("bare", "renormalized", "hard")
            }
            if light["mu_squared"] != e["mu_squared_GeV2"]:
                sys.exit("light event scale mismatch")
        g = cdr["gg"][name]
        events[name]["mixed_gg_extra_spin"] = {
            "full_extra_dV1": g["full_extra"],
            "components": g["heavy_extra_born_times_one_loop"],
            "uv_cross_finite_shift": g["uv_cross_finite_shift"],
            "native_cdr_mu_squared_GeV2": g["native_cdr_mu_squared_GeV2"],
        }
        events[name]["mixed_gg_hv_V_2B_M1h_bare"] = mres[f"{name}/gg"][
            "heavy_born_interference_2B_M1h_bare"
        ]
        events[name]["mixed_qqbar_e"] = {
            k: cdr["qqbar"][name][k]
            for k in (
                "e0",
                "e1",
                "e2",
                "e0_from_light_squared",
                "bare_two_loop_fit_crosscheck",
            )
        }
    mono = doc["mixed_monomials"]
    control = controls(doc)
    local_forms = form_factor_source(doc["form_factor_code"])
    return (
        control,
        local_forms,
        {
            "schema": "pp_tth.double_heavy_cdr_quadratic.inputs/2",
            "provenance": prov,
            "events": events,
            "agarwal_table_csv": doc["agarwal_table"],
            "paper_points_csv": doc["paper_points"],
            "hv_monomial_rows": mono["rows"],
            "hv_agarwal_rows": hv["agarwal_qqbar_hh"]["rows"],
            "mixed_unavailable": doc["mixed_cdr"].get("unavailable"),
        },
    )


def dump(obj):
    return json.dumps(obj, indent=1, sort_keys=True) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    control, forms, inputs = extract()
    assets = {
        OUT: dump(inputs).encode(),
        FORMS: forms.encode(),
        CONTROL: gzip.compress(dump(control).encode(), compresslevel=9, mtime=0),
    }
    # The uncompressed JSON digest is independent of zlib and of the gzip OS byte.
    # Round-trip checks also protect the exact published compressed bytes in make check.
    lock = {
        "schema": "pp_tth.double_heavy_cdr_quadratic.sources/1",
        "upstream": inputs["provenance"],
        "portable_sha256": {
            str(p.relative_to(HERE)): hashlib.sha256(
                gzip.decompress(b) if p == CONTROL else b
            ).hexdigest()
            for p, b in assets.items()
        },
    }
    assets[LOCK] = dump(lock).encode()
    for path, data in assets.items():
        if args.verify:
            original = path.read_bytes()
            comparable = (
                (gzip.decompress(original), gzip.decompress(data))
                if path == CONTROL
                else (original, data)
            )
            if comparable[0] != comparable[1]:
                sys.exit(
                    f"release input differs from its immutable Git sources: {path.name}"
                )
        else:
            path.write_bytes(data)
    print(
        f"{len(FILES)} upstream Git blobs and {len(assets)} portable files verified"
        if args.verify
        else f"froze {len(FILES)} source blobs into {len(assets)} portable files"
    )


if __name__ == "__main__":
    main()
