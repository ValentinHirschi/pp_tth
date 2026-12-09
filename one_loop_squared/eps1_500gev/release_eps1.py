"""First positive coefficient S[1] of the one-loop square |M1|^2 at the archived 500 GeV event: replay and checks.

  python -B one_loop_squared/eps1_500gev/release_eps1.py            # table of S[1] (both channels, both schemes)
  python -B one_loop_squared/eps1_500gev/release_eps1.py --check    # full replay + every refusal check, exit 1 on failure
  python -B one_loop_squared/eps1_500gev/release_eps1.py --out F.json   # full report (timings, checks, per-helicity)
  python -B one_loop_squared/eps1_500gev/release_eps1.py --fresh    # also re-integrate two masters from scratch (~5 min)

The replay starts from the tracked fixtures of this directory and the public inputs of the 500gev-positive
release (OneLOop bank, exact elementary table, transport fixture, released amplitudes, replay_squared.py,
physical_box_pentagon/secdec1l.py). It needs Python 3 and NumPy only, no Rust build, Symbolica or permit, and it
writes only into a temporary work directory (EPS1_WORKDIR). Exit codes: 0 ok, 1 a check failed, 2 an input is
refused (hash, missing cell, missing file).

Steps (each a separate `python -B` process, single-threaded BLAS/OpenMP):
  materialize  fixtures -> WORK/results (weights, light subset, 167 integration records; every SHA-256 checked)
  defs         value-free master definitions              -> compared with fixtures/definitions.json
  records      each integration record integrates the integral it is filed under (refusal otherwise)
  elementary   tadpole/bubble eps^-1..eps^5               -> compared with fixtures/elementary.json
  collect      two representations per 3-5-line master   -> compared with fixtures/masters_eps3.json
  controls     assemble_square.py: hybrid, independent, 16 control variants, mu = m_t
  summarize    S[1] tables, pairs, signed helicity values
  helicity     per-helicity errors and sensitivities (new, values unchanged)
  light_reference  the analytic light loop re-evaluated in 60-digit decimal arithmetic (stdlib only)
  light_precision  n_l^2 precision: exact analytic route vs the historical subset route, allowance, controls, and
                   the independent 80-digit study (fixtures/light_precision_digest.json)
then the checks below and a comparison with the tracked signed results results_eps1.json.
"""
import argparse
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIX = HERE / "fixtures"
RELEASE = HERE / "results_eps1.json"
MANIFEST = FIX / "manifest.json"
REVIEW_SHA256 = "0c1c322e5f17c5e13d6ca29aa729eca2afca17620f81d0f43edef46410a98ecb"
REFINEMENT_SHA256 = "0bb4431262736295a28d3d328de0fc39a9ccae8505cbb2500ec30ba234c8f06a"
LIGHT_PRECISION_SHA256 = "5e170dee4b664be163f0ef22ba07f1c1b61b152ed21761e68f10aa5f258cf525"   # the 80-digit study
KEYS = [f"{ch}/{s}" for ch in ("qqbar", "gg") for s in ("bare", "renormalized")]
PIECES = ("total", "nl0", "nl1", "nl2")
N_L = 5
ENV1 = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
        "PYTHONDONTWRITEBYTECODE": "1", "MALLOC_MMAP_THRESHOLD_": "4294967296",
        "MALLOC_TRIM_THRESHOLD_": "4294967296", "MALLOC_TOP_PAD_": "268435456"}
PUBLIC_INPUTS = [  # tracked inputs of the 500gev-positive release read by this package (byte-identical at 806e96a)
    "benchmarks/oracle/ordered_scalar_bank.csv", "benchmarks/oracle/ordered_scalar_errors.csv",
    "benchmarks/oracle/ordered_elementary_positive.csv",
    "one_loop_squared/fixtures/squared_transport_500gev.json.gz",
    "one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json",
    "one_loop_squared/fixtures/squared_expected_500gev_positive.json",
    "one_loop_squared/replay_squared.py", "one_loop_squared/physical_box_pentagon/secdec1l.py",
    "examples/one_loop_squared_eps1_weights.rs", "examples/support/full_comparison.rs",
    "light_squared_double_virtual/fixtures/summary.json"]   # adjacent public n_l^2 reference (gg_light.rs)
PACKAGE_FILES = ["README.md", "paths.py", "defs.py", "elementary.py", "eval3.py", "collect.py", "square.py",
                 "assemble_square.py", "controls.py", "summarize.py", "helicity.py", "records_check.py", "qualify_components.py",
                 "light_reference.py", "light_precision.py", "release_eps1.py",
                 "archive_eps1.py", "digest_review.py", "regen_weights.sh", "launch.sh", "jobs-1.txt", "jobs-2.txt", "jobs-3.txt",
                 "jobs-4.txt", "test_release_eps1.py", "results_eps1.json"]
FRESH_DEFAULT = [  # (record key, eval3 arguments): the stored primaries are tag a
    ("10f52e2912bee784", ["direct", "10f52e2912bee784", "--lam", "2", "--budget", "2e6", "--tol", "1e-11", "--tag", "replay"]),
    ("93a20ab818485de6", ["direct", "93a20ab818485de6", "--lam", "2", "--budget", "2e7", "--tol", "1e-10", "--tag", "replay"]),
]


class Refused(Exception):
    pass


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ------------------------------------------------------------------------------------------ manifest
def manifest_doc(fix=FIX):
    files = {f"fixtures/{p.name}": sha(p) for p in sorted(fix.iterdir()) if p.name != "manifest.json"}
    files.update({p: sha(HERE / p) for p in PACKAGE_FILES if p != "results_eps1.json" and (HERE / p).exists()})
    return {"schema": "one_loop_squared.eps1_500gev.manifest/1",
            "package": files, "public_inputs": {p: sha(ROOT / p) for p in PUBLIC_INPUTS}}


def verify_manifest(fix):
    m = json.loads((fix / "manifest.json").read_text())
    now = manifest_doc(fix)
    bad = [k for sect in ("package", "public_inputs") for k in sorted(set(m[sect]) | set(now[sect]))
           if m[sect].get(k) != now[sect].get(k)]
    if bad:
        raise Refused(f"manifest mismatch (corrupted, missing or unpinned file): {bad}")


# ------------------------------------------------------------------------------------------ materialize
def materialize(fix, work):
    R = work / "results"
    for d in ("weights", "weights-light", "raw"):
        (R / d).mkdir(parents=True, exist_ok=True)
    origin = json.loads((fix / "origin.json").read_text())
    for ch in ("gg", "qqbar"):
        for name, sub in ((f"weights_{ch}_L5.json", "weights"), (f"weights_{ch}_L5_subset.json", "weights-light")):
            b = gzip.decompress((fix / f"{name}.gz").read_bytes())
            if hashlib.sha256(b).hexdigest() != origin["uncompressed_sha256"][name]:
                raise Refused(f"{name}: uncompressed SHA-256 differs from the frozen campaign pin")
            (R / sub / name).write_bytes(b)
    shutil.copy(fix / "light_graphs.json", R / "weights-light/light_graphs.json")
    raw = json.loads(gzip.decompress((fix / "raw_integrations.json.gz").read_bytes()))
    for label, rec in raw["records"].items():
        b = rec["text"].encode()
        if hashlib.sha256(b).hexdigest() != rec["sha256"]:
            raise Refused(f"integration record {label}: SHA-256 differs from its original")
        (R / "raw" / f"{label}.json").write_bytes(b)
    return raw


def step(work, args, log):
    env = dict(os.environ, **ENV1, EPS1_WORKDIR=str(work))
    t0, c0 = time.time(), os.times()
    p = subprocess.run([sys.executable, "-B", *map(str, args)], cwd=HERE, env=env, capture_output=True, text=True)
    c1 = os.times()
    log.append({"step": " ".join(map(str, args[:2] if str(args[0]).endswith("eval3.py") else args[:1])).replace(str(HERE) + "/", ""),
                "rc": p.returncode, "wall_s": round(time.time() - t0, 3),
                "cpu_s": round((c1.children_user - c0.children_user) + (c1.children_system - c0.children_system), 3)})
    if p.returncode != 0:
        tail = (p.stderr or p.stdout).strip().splitlines()[-3:]
        raise Refused(f"{Path(str(args[0])).name} refused (rc {p.returncode}): {' | '.join(tail)}")
    return p.stdout


def strip_records(d):
    d = dict(d)
    d.pop("records_sha256", None)
    return d


# ------------------------------------------------------------------------------------------ release document
TAGS = {
    "quantity": "S[1]: coefficient of eps^1 of the one-loop square sum_{colour, helicity} <M1|M1> (component "
                "one_loop_squared). Not the Born x two-loop interference 2Re<M0|M2>, not a complete double virtual.",
    "event": "archived 500 GeV event of the 500gev-positive release, binary64 chart BankPoint::from_point",
    "units": "GeV^-2 (native), couplings stripped: g_s = 1, y_t/sqrt2 = 1; per loop 1/(16 pi^2) and "
             "S_eps = (4 pi)^eps e^(-eps gamma_E); x (16 pi^2)^2 gives the coefficient of (alpha_s/4pi)^2",
    "colour": "summed with explicit SU(3) colour Grams (replay_squared.gram), no average",
    "helicity": "summed over the 16 HV helicities (4-dimensional external states), no average; divide by 36 (q qbar) "
                "or 256 (gg) for the initial-state average",
    "regularization": "HV (t'Hooft-Veltman); no CDR, FDH or IR-subtracted value",
    "scale": "mu^2 = 1 GeV^2 (mu = m_t only as a scale-law control)",
    "masses": "m_t = 173.3 GeV (on-shell), m_H = 125 GeV",
    "top_scheme": "renormalized: UV counterterms of pp_tth::renormalization at 806e96a (TopCoupling::Decoupled, "
                  "on-shell top mass, top loop decoupled from alpha_s), extended by one order; bare: no counterterms",
    "flavour": "n_l = 5 massless flavours; total = nl0 + 5 nl1 + 25 nl2 with nl0 = |A|^2, nl1 = 2Re<A|L>, nl2 = |L|^2 "
               "per unit n_l (L = one closed light-quark loop per flavour, A = M1 - 5 L)",
    "pairs": "2Re<M_i|M_(1-i)> for i = -2, -1, 0 counts both orderings (i, 1-i) and (1-i, i); the three pairs sum to "
             "S[1]; 2Re<M_-2|M_3> = r Re V_3 with M_-2 = r B, V_3 = 2 sum <B|M_3>",
}
ERROR_SCOPE = {
    "kind": "estimated, not rigorous: linear worst-case sum over every master cell of |dS/dRe| + |dS/dIm| times "
            "the cell error, cells treated as uncorrelated (the published, conservative error)",
    "new_cells": "3-5-line masters at eps^1, eps^2, eps^3: empirical 5 x |primary - secondary| between two "
                 "representations computed with the same evaluator (secdec1l.py, P_HI = 3); common-mode errors of "
                 "the evaluator, of shared pinch integrals and of the shared definitions are not covered by the spread",
    "calibration": "the factor 5 is empirical, chosen after comparing with independent lower-order references "
                   "(OneLOop eps^-2..eps^0, release transport eps^1, eps^2): largest realized/allowed ratio 0.83, a "
                   "factor 2 fails (2.04). At eps^3 the independent review's zero-secdec1l triangles reach 0.973 of "
                   "sigma5 (gg 20 = q qbar 16) and 0.936 (gg 17 = q qbar 14): the margin is < 3 %; 20 of 23 triangles "
                   "exceed the raw spread (common-mode DE-cutoff bias of the shared evaluator). The 0.973 triangle "
                   "result is historical: the later independent refinement resolved the shared boxes gg 49..69 and "
                   "found three genuine eps^3 exceedances, gg 60, 49, 54 at 2.218, 1.777, 1.168 sigma5 (common mode), "
                   "qualified separately in refinement.component_error_qualification",
    "other_cells": "tadpole/bubble eps^4: 1e-10 max(1,|I|) per cell (frozen table; its actual error is <= 8.42e-11, "
                   "see elementary_endpoint); eps^-2..eps^0: OneLOop error column; tadpole/bubble eps^1..eps^3: "
                   "exact-table error",
    "flavour_errors": "separate linear errors of nl0, nl1, nl2 = master_cells_scalar_only (exact derivatives with "
                      "respect to every master cell, same cell errors) + light_analytic_evaluation_and_storage (the "
                      "allowance of the analytic light loop below, propagated linearly); components per piece in "
                      "flavour_error_components. They are not additive: use the total's own error for the total",
    "light_loop": "both channels: the exact analytic one-loop light-quark loop per flavour, q qbar the massless bubble "
                  "ratio times the Born (as released), gg the exact D-dimensional projection C_gg(D) B_0(s; 0, 0) J_h "
                  "[T^a, T^b] (light precision update; it replaces the 11897a9 contraction of the 30-graph binary64 "
                  "light-subset weights, kept as a diagnostic). L has no master-cell dependence, so the scalar-only "
                  "(master_cells) error of nl2 is exactly 0; its numerical error is the explicit "
                  "light_analytic_evaluation_and_storage allowance: 16 ulp (u = 2^-53) of every entry of L_p, "
                  "propagated linearly into nl2, nl1 and nl0 (measured against the independent 80-digit study: "
                  "0.009-0.31 of the allowance, results/<key>/light_precision)",
    "weight_roundoff": "binary64 roundoff of the full-weight IBP contraction (total, nl0, nl1) is not in the budget "
                       "(~1e-12 relative, see not_in_budget); the n_l^2 cells use no IBP weights. The weight roundoff "
                       "of the historical light-subset route (8.3e-20 / 1.0e-19 on gg nl2, 9370x / 3653x its "
                       "master-only error) is a diagnostic in results/gg/*/light_precision/historical_subset_route",
    "chart": "every error is numerical at the fixed binary64 chart BankPoint::from_point; the chart offset to the "
             "exact-decimal on-shell event is a shift of the evaluation point, not budgeted (for nl2 it is "
             "quoted per key: light_precision/nl2_chart_offset_decimal_onshell_minus_binary64)",
    "per_event": "all values and errors refer to one fixed phase-space point (the archived 500 GeV event): they are "
                 "numerical uncertainties of fixed-point values, not phase-space, Monte Carlo or parametric "
                 "(m_t, mu, PDF) uncertainties",
    "correlated_diagnostic": "independent review: propagating errors per raw integration record (shared pinch "
                             "integrals enter several masters with opposite signs, e.g. the gg 44 box pinch in gg 44, "
                             "71, 75) gives 8.9-9.4x (gg) and ~80x (q qbar) smaller errors; diagnostic only, the "
                             "published error stays the conservative uncorrelated sum",
    "not_in_budget": ["binary64 / exact-decimal chart offset (<= 3.55e-16 relative per coordinate, a shift of the "
                      "evaluation point, not a numerical error; not evaluated at eps^3)",
                      "projection and numerator roundoff of the full-weight contraction of the total, nl0 and nl1 "
                      "(~1e-12 relative, as in 500gev-positive); the n_l^2 cells carry the explicit light allowance "
                      "instead (see light_loop)",
                      "correlations between cells (see correlated_diagnostic)",
                      "systematics shared by both representations (same evaluator; see calibration)"],
}


def check_elementary(corr, frozen, review, fails):
    """Corrected tadpole/bubble table vs the frozen campaign table and vs the review's independent values."""
    tol_frozen = {"-1": 1e-13, "0": 1e-13, "1": 1e-12, "2": 1e-12, "3": 2e-11, "4": 2e-10, "5": 2e-9}
    out = {"corrected_minus_frozen_max_scaled": {}, "corrected_vs_review_max_scaled": {},
           "frozen_vs_review_max_scaled": {}}
    for ch, cols in frozen["channels"].items():
        for j, ser in cols.items():
            for q, z0 in ser.items():
                a, b = complex(*corr["channels"][ch][j][q]), complex(*z0)
                d = abs(a - b) / max(1.0, abs(b))
                out["corrected_minus_frozen_max_scaled"][q] = max(out["corrected_minus_frozen_max_scaled"].get(q, 0.0), d)
                rv = review["elementary_independent"]["channels"][ch][j].get(q)
                if rv:
                    z = complex(*rv["value"])
                    for name, v in (("corrected_vs_review_max_scaled", a), ("frozen_vs_review_max_scaled", b)):
                        out[name][q] = max(out[name].get(q, 0.0), abs(v - z) / max(1.0, abs(z)))
    for q, d in out["corrected_minus_frozen_max_scaled"].items():
        if d > tol_frozen[q]:
            fails.append(f"corrected tadpole/bubble eps^{q} differs from the frozen table by {d:.2e}")
    for q, d in out["corrected_vs_review_max_scaled"].items():
        if d > 5e-14:
            fails.append(f"corrected tadpole/bubble eps^{q} differs from the independent review by {d:.2e}")
    return out


def costs_and_provenance(fix):
    raw = json.loads(gzip.decompress((fix / "raw_integrations.json.gz").read_bytes()))
    recs = {k: json.loads(v["text"]) for k, v in raw["records"].items()}
    unused = set(raw["superseded_not_used"])
    cpu = lambda ks: round(sum(recs[k]["cpu_s"] for k in ks), 1)  # noqa: E731
    used = [k for k in recs if k not in unused]
    timing = json.loads((fix / "campaign_timing.json").read_text())["pids_txt"]
    edit = "2026-12-09T10:54:51Z"
    pre = [l.split()[3:5] for l in timing if " start " in l and l.split()[0] < edit]
    pre_keys = {f"{k}-direct-a" for kind, k in pre}
    old = "2975b99d56ad22a0216593e908448abda5af5ee033e1b7ff2cbe662ce4bd42e4"
    starts = sorted(l.split()[0] for l in timing if " start " in l)
    ends = sorted(l.split()[0] for l in timing if " end " in l)
    return {
        "integrations": {"production_runs": len(recs), "cpu_s": cpu(recs), "used_by_result": len(used),
                         "used_cpu_s": cpu(used), "superseded_d6_a_runs": len(unused), "superseded_cpu_s": cpu(unused),
                         "integrand_evaluations": sum(r["evals"] for r in recs.values()),
                         "cpu_scope": "sum of per-process CPU time recorded in each integration record",
                         "end_to_end_wall": {"first_start_utc": starts[0], "last_end_utc": ends[-1], "wall_s": 1861,
                                             "max_concurrent_workers": 46,
                                             "scope": "reconstructed from the job start/end log (1 s resolution)"}},
        "driver_edit": {"edited_utc": "2026-12-09T10:54:51.51Z", "pre_edit_sha256": old,
                        "post_edit_sha256": "d0ffad868cce8d25e1a07c3954fdc62f0cfde502de0256295ee5b7f66287aacc",
                        "pre_edit_source_archived": False, "processes_started_pre_edit": len(pre),
                        "all_pre_edit_are_direct_tag_a_boxes": all(kind == "direct" and recs[f"{k}-direct-a"]["N"] == 4
                                                                     for kind, k in pre),
                        "stamped_pre_edit_hash": sum(recs[k]["driver_sha256"] == old for k in pre_keys),
                        "stamped_post_edit_hash_at_write": sum(recs[k]["driver_sha256"] != old for k in pre_keys),
                        "kernel_and_definitions": "single evaluator hash 02a26f60... (public secdec1l.py) and "
                                                  "definitions hash 835444e0... across all records"},
    }


def derive_release(work, fix, elem_check):
    R = work / "results"
    summ = json.loads((R / "summary.json").read_text())
    hel = json.loads((R / "helicity.json").read_text())
    ctrl = json.loads((R / "controls.json").read_text())
    m3 = json.loads((R / "masters_eps3.json").read_text())
    ind = json.loads((R / "control_runs/independent.json").read_text())
    corr = json.loads((R / "control_runs/independent_corrected_elementary.json").read_text())
    review = json.loads((fix / "review_milestone.json").read_text())
    rtab = json.loads((fix / "review_tables.json").read_text())
    lp = json.loads((R / "light_precision.json").read_text())
    dig = json.loads((fix / "light_precision_digest.json").read_text())
    res = {}
    for k in KEYS:
        ch, sch = k.split("/")
        s = summ["S1"][k]
        ip = s["independent_positive"]
        d = s["decomposition_independent"]
        hw = hel["channels"][k]
        rr = rtab["raw_record_correlation"][ch][sch]
        lk = lp["keys"][k]
        allow = lk["allowance_light_evaluation_and_storage"]
        fm = hel["flavour_errors"][k]
        res[k] = {
            "S1_total_nl5": ip["total"], "nl0": ip["nl0"], "nl1": ip["nl1"], "nl2": ip["nl2"],
            "physical_sum_check": ip["nl0"] + N_L * ip["nl1"] + N_L ** 2 * ip["nl2"],
            "error_linear_estimated": s["independent_positive_error_linear"],
            "error_by_master_power": s["independent_positive_error_by_master_power"],
            "flavour_errors_linear_estimated": {p: fm[p] + allow[p] for p in ("nl0", "nl1", "nl2")},
            "flavour_error_components": {p: {"master_cells_scalar_only": fm[p],
                                             "light_analytic_evaluation_and_storage": allow[p]}
                                         for p in ("nl0", "nl1", "nl2")},
            "error_diagnostics_from_review": {
                "correlated_raw_record_L1": rr["correlated_raw_record_L1_error"],
                "correlated_raw_record_quadrature": rr["correlated_raw_record_quad_error"],
                "uncorrelated_quadrature_L2": rr["uncorrelated_quadrature_L2_error"],
                "exact_complex_modulus_L1": rr["exact_complex_modulus_L1_error"],
                "gg44_shared_pinch_cancellation_by_order": rr["gg44_shared_pinch_cancellation"],
                "top_raw_records_coherent": rr["top_6_raw_records_coherent"],
                "scope": "diagnostic only (independent review, part 3); not the published error"},
            "corrected_elementary_shift": corr["channels"][ch]["results"][sch]["total/1"] - ip["total"],
            "pairs": summ["pairs"][k], "r": d["r"], "V3": d["V_3"], "r_Re_V3": d["r_Re_V3"],
            "decomposition_identity_residual": d["identity_residual"], "imaginary_part": s["imaginary_part"],
            "flavour_closure": s["flavour_closure"],
            "hybrid_variant": {"total": s["hybrid_release_inputs"]["total"],
                               "error_linear_estimated": s["hybrid_release_inputs_error_linear"],
                               "pieces": s["hybrid_release_inputs"],
                               "light_route": "the same exact analytic light loop as the central variant (n_l split "
                                              "at fixed M1); light_precision/hybrid_* gives the change from 11897a9"},
            "light_precision": light_key_block(ch, lk, hel["flavour_errors_subset_historical"][k]),
            "helicity": [{x: h[x] for x in ("helicity", "S1", "error_linear", "error_by_master_power",
                                            "largest_cells", "wrong_sheet_eps3_shift",
                                            "wrong_sheet_shift_over_helicity_error")}
                         for h in hw["helicities"]],
            "helicity_wrong_sheet": {x: hw[x] for x in (
                "nonvanishing_helicities", "wrong_sheet_spin_sum_shift", "wrong_sheet_min_abs_shift_over_helicity_error",
                "wrong_sheet_max_abs_shift_over_helicity_error", "wrong_sheet_min_abs_shift_over_helicity_eps3_error",
                "wrong_sheet_max_abs_shift_over_helicity_eps3_error")},
        }
    ev = review["independent_zero_secdec1l_eps4_and_eps3_evidence"]
    cov = ev["coverage_and_residual_sensitivity"]
    gg77 = next(v for v in m3["channels"]["gg"].values() if v["key"] == "51f4e68ea285a065")
    raw = json.loads(gzip.decompress((fix / "raw_integrations.json.gz").read_bytes()))["records"]
    g77c, g77d = (json.loads(raw[f"51f4e68ea285a065-d6-{t}"]["text"]) for t in "cd")
    cells3 = [c for c in ind["channels"]["gg"]["results"]["renormalized"]["all_cells"] if c["power"] == 3]
    e77 = sum(c["contribution"] for c in cells3 if c["column"] == 77) / sum(c["contribution"] for c in cells3)
    return {
        "schema": "one_loop_squared.eps1_500gev.results/3",
        "status": "released after independent physics review: numerical values VERIFIED; modelled errors "
                  "PASS_WITH_QUALIFICATIONS; reproducibility PASS_WITH_PROVENANCE_QUALIFICATIONS. Light precision "
                  "update: the n_l^2 cells use the exact analytic light loop with an explicit numerical allowance "
                  "(targeted precision improvement after an independent 80-digit study; totals, pairs, helicity "
                  "values and their errors unchanged)",
        "tags": TAGS, "error_scope": ERROR_SCOPE,
        "central_variant": "independent_positive: OneLOop eps^-2..0 (as released) + this campaign's direct "
                           "physical-sheet eps^1, eps^2, eps^3 for all 69 distinct 3-5-line masters + exact "
                           "tadpole/bubble eps^1..eps^3 and this campaign's eps^4 (frozen table); native depth-5 IBP weights",
        "cross_variant": "hybrid: released transported eps^1, eps^2 + the same eps^3 (error dominated by the "
                         "conditional transport error at eps^2)",
        "results": res,
        "calibration_max_ratio_by_power": {q: c["max_ratio"] for q, c in m3["calibration"].items()},
        "elementary_endpoint": dict(elem_check, published_inputs="frozen campaign table (legacy endpoint, "
                                    "reproduced byte for byte); the corrected table changes S[1] by "
                                    "corrected_elementary_shift (<= 4.4e-16)"),
        "gg77_pentagon_d6": {"key": "51f4e68ea285a065", "d6_c_err_sum": g77c["err_sum"], "d6_d_err_sum": g77d["err_sum"],
                             "eps3_sigma5": gg77["sigma"]["3"],
                             "share_of_gg_eps3_master_error_renormalized": e77,
                             "note": "the primary D6 integral (tag c, lambda 2) is not converged internally; its "
                                     "spread to tag d sets the gg 77 error, which the review's coarse D=8 check "
                                     "(< 3e-3) does not tighten"},
        "review": {
            "milestone": "fixtures/review_milestone.json", "sha256": REVIEW_SHA256,
            "verdicts": {k: v["verdict"] for k, v in review["verdicts"].items()},
            "coverage_eps3": {
                ch: {"columns_checked": f"{sum(v for t, v in c['counts_by_tier'].items() if t != 'unchecked')}/"
                                        f"{sum(c['counts_by_tier'].values())}",
                     "by_tier": c["counts_by_tier"],
                     "value_fraction_checked": c["frac_all_value_checked_any_tier"],
                     "eps3_error_fraction_checked": c["frac_35_error_checked_any_tier"],
                     "value_fraction_tight_or_medium": c["frac_35_value_tight_plus_medium"],
                     "error_fraction_tight_or_medium": c["frac_35_error_tight_plus_medium"],
                     "unchecked_residual_eps3_error": c["residual_unchecked_35_error"],
                     "unchecked_columns": [x["col"] for x in c["unchecked_masters_sorted_by_err"]]}
                for ch, c in cov.items()},
            "tiers": "elem_1_2 = exact 1-2-line values; tight = independent precision resolves sigma5 (includes all "
                     "23 triangles and the 12 Cheng-Wu boxes gg 36-47); medium/macro = coarser finite-eps quadrature "
                     "(self-convergence 2e-6..5e-3 on 9 near-threshold boxes and the 6 checked pentagons) that confirms "
                     "value, sign and sheet and rules out O(1e-3) bias but does not tighten sigma5",
            "lower_orders": "eps^-2..eps^2 of every 3-5-line master is compared with OneLOop and the released "
                            "transport (calibration, all 69); eps^4: 13/13 gg and 11/11 q qbar 1-2-line columns exact",
            "simultaneous_replacement_shift": ev["simultaneous_S1_shifts_from_tight_independent_replacements"],
            "sandboxed_replay_wall_s": review["driver_provenance_and_reproducibility"]["sandboxed_replay"]["total_replay_wall_s"],
            "sandboxed_replay_scope": "defs, elementary, collect --safety 5, controls, summarize from the frozen campaign "
                                      "(no integration, no native code); 0 ULP S[1] difference",
            "pre_edit_boxes_independently_verified_eps3": review["driver_provenance_and_reproducibility"][
                "pre_edit_27_boxes_independent_verification"],
        },
        "refinement": refinement_block(work, fix, res),
        "light_precision": light_block(lp, dig),
        "costs_and_provenance": costs_and_provenance(fix),
        "controls": {"mu_law_bare_S1": ctrl["mu_law_bare_S1"], "hybrid_minus_independent": ctrl["hybrid_minus_independent"],
                     "shift_over_error": {n: {k: v["shift_over_error"] for k, v in row.items()}
                                          for n, row in ctrl["controls"].items() if n.endswith("/independent")}},
    }


def light_key_block(ch, lk, hist_err):
    keep = ("nl2_80_digit_binary64_chart", "nl2_80_digit_exact_decimal_onshell_chart",
            "nl2_decimal_reference_same_binary64_inputs", "nl2_after_minus_80_digit",
            "nl2_after_minus_80_digit_over_allowance", "nl2_after_minus_decimal_reference",
            "nl2_decimal_reference_minus_80_digit", "nl2_chart_offset_decimal_onshell_minus_binary64",
            "nl2_light_squared_double_virtual_public", "nl2_after_minus_light_squared_public",
            "nl2_500gev_positive_archived", "nl2_after_minus_500gev_positive",
            "before_11897a9", "change", "hybrid_before_11897a9", "hybrid_change", "flavour_closure_after",
            "mode_B_fixed_A", "historical_subset_route", "per_helicity_nl2")
    out = {"route": ("analytic massless bubble ratio times the Born (unchanged since the release)" if ch == "qqbar" else
                     "exact D-dimensional projection C_gg(D) B_0(s; 0, 0) J_h [T^a, T^b] (new; 11897a9 contracted the "
                     "30-graph binary64 light-subset weights)"),
           "before_11897a9_flavour_errors_master_only": hist_err}
    out.update({x: lk[x] for x in keep if x in lk})
    return out


def light_block(lp, dig):
    """The light precision update (global part of results_eps1.json)."""
    g = {s: lp["keys"][f"gg/{s}"]["historical_subset_route"] for s in ("bare", "renormalized")}
    return {
        "scope": "targeted precision improvement of the light-only n_l^2 cells (and, at the 1e-16 level, the n_l^0 / "
                 "n_l^1 residues) of S[1]. It is not an invalidation of the 500 GeV result: the measured error of the "
                 "11897a9 gg nl2 cells (2.3e-13 / 1.4e-13 relative) was inside the projection-roundoff exclusion "
                 "(~1e-12 relative) of error_scope.not_in_budget, but it was 9370x / 3653x the master-only error "
                 "printed next to those cells. Totals, pairs, helicity values and all total errors are unchanged; "
                 "500gev-positive and S[n <= 0] are unchanged (no erratum)",
        "convention": "mode A: M1 from the full native weights held fixed, L exact, A = M1 - 5 L, so total = nl0 + "
                      "5 nl1 + 25 nl2 identically. Mode B (A of the 11897a9 route held fixed) is a control: its total "
                      "shift is binary64-negligible (results/gg/*/light_precision/mode_B_fixed_A)",
        "independent_study": {
            "digest": "fixtures/light_precision_digest.json", "milestone_sha256": LIGHT_PRECISION_SHA256,
            "pinned_commit": dig["pinned_commit"], "working_precision_digits": dig["working_precision_digits"],
            "verdict": dig["verdict"], "objections": dig["objections"], "evidence_sha256": dig["evidence_sha256"],
            "scope": "independent 80-digit first-principles derivation (exact D-dimensional Feynman-parameter "
                     "projection, two bubble routes, covariant traces and explicit helicity spinors) at the pinned "
                     "binary64 and exact-decimal charts; shares only the public inputs pinned at 11897a9"},
        "review_decisions": [
            {"objection": "O1 gg nl2 printed with master-only errors 8.9e-24 / 2.8e-23 next to values off by "
                          "8.3e-20 / 1.0e-19",
             "decision": "corrected at the source: assemble_square.light_series evaluates the exact analytic gg loop "
                         "(the study's option 2); the published nl2 error is the explicit allowance; the old cells "
                         "and errors are kept as before_11897a9 and historical_subset_route"},
            {"objection": "O2 post-projection cancellation in weights_gg_L5_subset (spurious p = -1, 0 rows, p = 1..5 "
                          "roundoff)",
             "decision": "the subset weights no longer enter any published value; the decomposition is recomputed by "
                         "light_precision.py and checked against the study (4 ulp); the fixture is kept unchanged"},
            {"objection": "O3 q qbar nl2 printed as +/- 0",
             "decision": "master_cells_scalar_only stays exactly 0 (analytic) and the explicit allowance is added "
                         "(1.9e-19 / 1.4e-19; measured 1.6e-21 / 3.6e-21 against 80 digits)"},
            {"objection": "option 1 (qualification only)",
             "decision": "not taken alone: the values themselves are corrected, and the qualification is kept in "
                         "error_scope and the README"}],
        "allowance": "16 ulp (u = 2^-53) of every entry of the light loop L_p (bare; renormalized including the "
                     "counterterm times the Born), propagated linearly: nl2 2|L|^T|G| dL, nl1 2|A|^T|G| dL + "
                     "10|L|^T|G| dL, nl0 10|A|^T|G| dL. It covers binary64 evaluation of the Laurent profile and "
                     "storage of the binary64 inputs (J_h, B_h); it is an estimate, not a certified bound",
        "reference": {"module": "light_reference.py", "precision_digits": 60,
                      "scope": "standard-library decimal re-evaluation of the same analytic formula from the same "
                               "binary64 inputs (own pi, zeta_k, series algebra and Grams): after - reference is the "
                               "binary64 evaluation error, reference - 80-digit the input storage (J_h, B_h)"},
        "conditioning_gg_historical_actual_over_master_only": {s: g[s]["actual_over_master_only"] for s in g},
        "origin_of_spurious_coefficients": "the exporter projects the 30 closed-light-quark graphs (triangles and "
            "the vacuum-polarization bubble) onto the s-channel bubble master after IBP in binary64. Analytically "
            "the vertex part V0 cancels the bubble for all D and only C_gg(D) = O(eps) times the commutator current "
            "survives, so the weights at p = -1 and 0 vanish; numerically terms of size abs_term_sum ~ 1.9e4 / 6.2e4 "
            "cancel to 3.4e-15 / 7.5e-14 (factors 5.6e18 / 8.2e17), and these spurious weights multiply the bubble's "
            "1/eps pole and finite part. The same cancellation leaves Furry-theorem violation |w0 + w1| <= 1.7e-14, "
            "colour-singlet leakage |w2| <= 2.6e-15 and nonzero entries for the opposite-gluon-helicity states, all "
            "identically zero in the analytic route (subset_row_audit)",
        "subset_row_audit": lp["subset_row_audit"],
        "sheet_and_helicity": {
            "statement": "bare nl2 is sheet blind both spin-summed and per helicity (L = g(eps) J (1,-1,0) factorizes, "
                         "|g|^2 does not see the sign of i0); renormalized gg nl2 is sheet blind only in the spin sum "
                         "(Im of the summed Born-light overlap vanishes) but resolves the +-i0 sheet per helicity "
                         "(shifts up to 3.46e-8, swapping h <-> -h); nl1 = 2Re<A|L> resolves the sheet even in the "
                         "spin sum (gg 1.42e-5, q qbar 4.61e-4, >= 1e4 x its error). Helicity sensitivity is not "
                         "spin-sum sensitivity",
            "controls": lp["controls"]},
        "checks": lp["checks"],
    }


def refinement_block(work, fix, res):
    """Independent post-review refinement of the seven gg pentagons and the 21 shared boxes (non-blocking)."""
    rm = json.loads((fix / "refinement_milestone.json").read_text())
    qc = json.loads((work / "results/qualified_components.json").read_text())
    cov = rm["updated_uncertainty_budgets_and_coverage"]
    sc = rm["simultaneous_S1_gg_replacements_and_digit_stability"]["scenarios"]
    s4 = sc["S4_grand_coherent_all_69_except_5top_d6_eps1_to_3"]
    b2 = cov["budgets"]["B2_7pents_d6_and_21boxes"]
    pents = rm["seven_pentagons_results"]
    pre = json.loads((fix / "refinement_boxes.json").read_text())["gg"]
    sig_p = [p["full_I5_eps3"]["sigma_indep"] for p in pents.values() if "full_I5_eps3" in p]
    sig_b = [b["eps3_sigma_independent"] for b in pre.values()]
    coherent = {}
    for s in ("renormalized", "bare"):
        k = f"gg/{s}"
        x = s4[s]
        coherent[k] = {"published": res[k]["S1_total_nl5"], "substituted": x["new_total"], "shift": x["shift_total"],
                       "shift_over_published_error": x["shift_total"] / res[k]["error_linear_estimated"],
                       "shift_nl0": x["shift_nl0"], "shift_nl1": x["shift_nl1"], "shift_nl2": x["shift_nl2"]}
    return {
        "milestone": "fixtures/refinement_milestone.json", "sha256": REFINEMENT_SHA256,
        "completed_utc": rm["completed_utc"],
        "scope": "independent follow-up after the review (zero secdec1l, high-dimension shift, exact recurrences, "
                 "Gauss-Legendre); non-blocking supplement. No production integration was rerun and no new review "
                 "was commissioned. The published values and errors are unchanged: the native campaign result with "
                 "its original (conservative, uncorrelated) error remains the public standard",
        "coverage_eps3": {
            "gg": {"columns_checked": "82/82", "by_tier": cov["updated_gg_eps3_coverage"]["counts_by_tier"],
                   "value_fraction_tight_or_medium": cov["updated_gg_eps3_coverage"]["frac_35_value_tight_plus_medium"],
                   "error_fraction_tight_or_medium": cov["updated_gg_eps3_coverage"]["frac_35_error_tight_plus_medium"]},
            "qqbar": {"columns_checked": "33/33 (from the review)"},
            "three_to_five_line_masters_tight": "64/69; the D6 parts of the five top pentagons gg 70, 71, 72, 74, "
                                                "75 stay macro (checked at macro level by the review)"},
        "component_error_qualification": {
            "statement": "the archived five-spread scalar model undercovers three shared gg boxes at eps^3 (common-mode "
                         "evaluator bias, confirmed by an ultrafine post-unblinding re-verification). For these cells the "
                         "qualified error is the independent residual plus its radius; re-propagating S[1] with them "
                         "adds `added` to the published errors, and substituting the three ultrafine values shifts S[1] "
                         "by S1_shift. Both are far below the published error, which is kept",
            "radius_definition": "|ultrafine - prefrozen| + triangle-pinch self difference + |C - B| of the D6 part",
            "sigma5_exceedances": qc["sigma5_exceedances"],
            "boxes": {c: qc["boxes_eps3"][c] for c in qc["sigma5_exceedances"]},
            "max_residual_over_sigma5_other_18_boxes": max(b["residual_over_sigma5"] for c, b in qc["boxes_eps3"].items()
                                                           if c not in qc["sigma5_exceedances"]),
            "errors": qc["errors"],
            "S1_shift": qc["S1_shift_from_substituting_the_exceeding_cells"],
            "check": "qualify_components.py (run by --check): recomputes every residual from fixtures/masters_eps3.json "
                     "and fixtures/refinement_boxes.json, requires the exceedance set to equal the ultrafine set, and "
                     "re-propagates the errors"},
        "coherent_replacement_gg": {
            "scenario": "S4: exact eps^4 + 23 triangles + all 34 boxes propagated into all 12 pentagons + the D6 parts "
                        "of the 7 target pentagons replaced by the independent values (eps^1..eps^3)",
            "results": coherent,
            "dominant": "gg 77 D6 (about 97 % of the shift); the six minor pentagons together shift gg/renormalized "
                        "by -6.4e-12 and gg/bare by -9.5e-13",
            "digits": "the native and the substituted central gg values agree through eight significant digits "
                      "(-0.29024083, -0.45015044). This is an observed agreement of two central values, not an "
                      "eight-digit guarantee: the published conservative error supports 6-7 digits"},
        "conditional_coherent_radius_gg": {
            "renormalized": b2["renormalized"]["correlated_raw_L1_error"],
            "bare": b2["bare"]["correlated_raw_L1_error"],
            "scope": "B2: correlated raw-record L1 radius after substituting the independent D6 parts of the 7 "
                     "pentagons and the 21 boxes. It applies to those independently substituted gg inputs, not to the "
                     "published native values, and it does not replace the published error"},
        "disclosures": {
            "shared_inputs": "native IBP weights and numerators, OneLOop eps^-2..eps^0 (pp_tth 806e96a), the archived "
                             "binary64 chart and the master definitions; triangle pinches from the review's part 4B",
            "precision_variation": {"pentagon_eps3_sigma_independent_range": [min(sig_p), max(sig_p)],
                                    "box_eps3_sigma_independent_prefrozen_range": [min(sig_b), max(sig_b)],
                                    "ultrafine_radius_three_boxes_max": max(qc["boxes_eps3"][c]["radius_ultrafine"]
                                                                            for c in qc["sigma5_exceedances"])},
            "pre_exposure": rm["prefreezing_protocol_and_disclosed_seen_targets"]["disclosed_already_seen_targets"],
            "blind_protocol": rm["prefreezing_protocol_and_disclosed_seen_targets"]["blind_prefreezing_execution"],
            "ultrafine_after_unblinding": "the ultrafine re-verification of gg 49, 54, 60 was run after the comparison"},
        "limitations": rm["honest_limitations"],
        "timing": {"wall_s": rm["timings_and_environment"]["total_refinement_wall_s"],
                   "cpu_s": rm["timings_and_environment"]["total_refinement_cpu_s"]},
        "reproducible": {"public": "python -B one_loop_squared/eps1_500gev/release_eps1.py --check (component "
                                   "qualification from the tracked fixtures)",
                         "private_evidence": rm["reproducible_commands"]},
    }


def check_refinement(doc, rm, fails):
    """The refinement block agrees with the pinned refinement milestone and with this package's own recomputation."""
    r = doc["refinement"]
    q = r["component_error_qualification"]
    if q["sigma5_exceedances"] != ["49", "54", "60"]:
        fails.append(f"refinement: sigma5 exceedances {q['sigma5_exceedances']} (expected gg 49, 54, 60)")
    uf = rm["shared_21_boxes_refinement_and_new_safety5_exceedances"]["newly_exposed_eps3_safety5_exceedances"][
        "ultrafine_verification"]
    for c, b in q["boxes"].items():
        if not close(b["residual_ultrafine_over_sigma5"], uf[c]["ratio_over_sigma5"], 1e-6):
            fails.append(f"refinement gg {c}: residual/sigma5 {b['residual_ultrafine_over_sigma5']} vs {uf[c]['ratio_over_sigma5']}")
        if not b["qualified_error"] > b["sigma5"]:
            fails.append(f"refinement gg {c}: qualified error does not exceed sigma5")
    if q["max_residual_over_sigma5_other_18_boxes"] >= 1:
        fails.append("refinement: another box exceeds sigma5")
    for k, e in q["errors"].items():
        for p, v in e.items():
            if not 0 <= v["added"] <= 1e-12:
                fails.append(f"refinement {k} {p}: qualification adds {v['added']:.2e}")
        if not close(e["total"]["published"], doc["results"][k]["error_linear_estimated"], 1e-12):
            fails.append(f"refinement {k}: baseline error differs from the published error")
    for k, v in q["S1_shift"].items():
        if abs(v) > 1e-12:
            fails.append(f"refinement {k}: three-cell substitution shifts S[1] by {v:.2e}")
    base = rm["simultaneous_S1_gg_replacements_and_digit_stability"]["baseline_values"]
    for k, c in r["coherent_replacement_gg"]["results"].items():
        if abs(base[k]["total"] - doc["results"][k]["S1_total_nl5"]) > 4e-15:
            fails.append(f"refinement {k}: baseline differs from the published value")
        if abs(c["substituted"] - c["published"] - c["shift"]) > 4e-15 or abs(c["shift_over_published_error"]) > 0.01:
            fails.append(f"refinement {k}: coherent replacement inconsistent")
        if f"{c['published']:.7e}" != f"{c['substituted']:.7e}":
            fails.append(f"refinement {k}: eight significant digits differ")


def check_against_review(doc, review, fails):
    """The release agrees with the review's independently reconstructed values and error bars."""
    vv = review["verified_values_and_errors"]
    ws = review["error_model_correlations_and_wrong_sheet"]["per_helicity_wrong_sheet_vs_per_helicity_sigma"]
    for k in KEYS:
        r, v = doc["results"][k], vv[k]
        for p in PIECES:
            mine = r["S1_total_nl5"] if p == "total" else r[p]
            if abs(mine - v["independent_positive"][p]) > 4e-15 * max(1.0, abs(mine)):
                fails.append(f"review {k} {p}: {mine!r} vs independently reconstructed {v['independent_positive'][p]!r}")
        for pk, x in v["pairs_S1"].items():
            if pk.startswith("2Re") and abs(r["pairs"][pk] - x) > 4e-15:
                fails.append(f"review {k} {pk}")
        if not close(r["error_linear_estimated"], v["candidate_linear_error"], 1e-12):
            fails.append(f"review {k}: error differs")
        for p, e in v["flavour_piece_linear_errors"].items():
            # the review reconstructed the 11897a9 (light-subset route, master cells only) flavour errors
            mine = r["light_precision"]["before_11897a9_flavour_errors_master_only"][p]
            if not close(mine, e, 1e-8, 1e-30):
                fails.append(f"review {k}: historical flavour error {p} {mine!r} vs {e!r}")
        hw = r["helicity_wrong_sheet"]
        for mine, theirs in (("wrong_sheet_min_abs_shift_over_helicity_error", "min_shift_over_sigma_h_all"),
                             ("wrong_sheet_max_abs_shift_over_helicity_error", "max_shift_over_sigma_h_all"),
                             ("wrong_sheet_min_abs_shift_over_helicity_eps3_error", "min_shift_over_sigma_h_eps3"),
                             ("wrong_sheet_max_abs_shift_over_helicity_eps3_error", "max_shift_over_sigma_h_eps3")):
            if not close(hw[mine], ws[k][theirs], 1e-6):
                fails.append(f"review {k}: {mine} {hw[mine]!r} vs {ws[k][theirs]!r}")
        if abs(r["corrected_elementary_shift"]) > 1e-14:
            fails.append(f"{k}: corrected tadpole/bubble table moves S[1] by {r['corrected_elementary_shift']:.2e}")


def check_light_release(doc, dig, fails):
    """n_l^2 cells of a results document against the pinned independent 80-digit study (fixtures digest, not the
    document's own copy), and the structure of the flavour errors."""
    from decimal import Decimal, getcontext
    getcontext().prec = 90
    for k in KEYS:
        r = doc["results"][k]
        c = r["flavour_error_components"]
        for p in ("nl0", "nl1", "nl2"):
            a, m = c[p]["light_analytic_evaluation_and_storage"], c[p]["master_cells_scalar_only"]
            if not (math.isfinite(a) and a > 0 and math.isfinite(m) and m >= 0):
                fails.append(f"light {k} {p}: missing, zero or non-finite error component")
            elif not close(r["flavour_errors_linear_estimated"][p], a + m, 1e-14):
                fails.append(f"light {k} {p}: flavour error is not the sum of its components")
        a2 = c["nl2"]["light_analytic_evaluation_and_storage"]
        if c["nl2"]["master_cells_scalar_only"] != 0.0:
            fails.append(f"light {k}: the analytic light loop has a master-cell error")
        if not a2 <= 1e-13 * abs(r["nl2"]):
            fails.append(f"light {k}: nl2 allowance {a2!r} is not a binary64-level allowance")
        x80 = Decimal(dig["eps1_order_summary"][k]["independent_binary64_hel"])
        d = float(Decimal(float(r["nl2"])) - x80)
        if not abs(d) <= a2:
            fails.append(f"light {k}: nl2 {r['nl2']!r} differs from the independent 80-digit value by {d:.3e} "
                         f"(allowance {a2:.3e})")


# ------------------------------------------------------------------------------------------ checks
def close(a, b, rel, absol=0.0):
    return abs(a - b) <= max(absol, rel * max(abs(a), abs(b)))


def check_amplitudes(rep, fails, tag="independent", orders=("-2", "-1", "0", "1", "2")):
    """The hybrid variant uses the released masters through eps^2 and must reproduce M1 eps^-2..eps^2; the
    independent variant replaces the 3-5-line eps^1, eps^2 masters and is held to eps^-2..eps^0 here."""
    for ch, r in rep["channels"].items():
        c = r["checks"]
        for s in ("bare", "renormalized"):
            got = c.get(f"{s}_amp_vs_release_max_abs_over_amp")
            if not got or any(o not in got for o in orders) or max(got[o] for o in orders) > 1e-12:
                fails.append(f"{tag} {ch}/{s}: M1 eps^-2..eps^2 does not reproduce the released amplitudes ({got})")
        if c["spurious_eps^-3_max_abs_over_amp"] > 1e-14:
            fails.append(f"{tag} {ch}: spurious eps^-3 {c['spurious_eps^-3_max_abs_over_amp']}")
        for s in ("light_bare", "light_renormalized"):
            got = c.get(f"{s}_vs_release_max_abs_over_light")
            if not got or max(got.values()) > 1e-11:
                fails.append(f"{tag} {ch}/{s}: light amplitude does not reproduce the release ({got})")


def check_orders_le0(rep, fails, tag="independent", tight=False):
    """Every S[n<=0] piece and the complete nl2 eps^1 (eps^2) of the 500gev-positive release are reproduced:
    tight (hybrid, same inputs as the release) to 1e-12 of the piece scale; otherwise within the released error."""
    exp = json.loads((ROOT / "one_loop_squared/fixtures/squared_expected_500gev_positive.json").read_text())
    scale = {}
    for k, (v, e) in exp.items():
        if v != "incomplete":
            scale[k.rsplit("/", 1)[0]] = max(scale.get(k.rsplit("/", 1)[0], 0.0), abs(v))
    n = 0
    for k, (v, e) in exp.items():
        _, ch, s, piece, order = k.split("/")
        if v == "incomplete":
            continue
        # tolerance: the released error, or 1e-12 of the largest order of the same piece (the gg light loop is
        # re-derived from the native closed-light-quark weights; it equals the released RustFlow loop to ~1e-13)
        got = rep["channels"][ch]["results"][s].get(f"{piece}/{order}")
        tol = 1e-12 * scale[k.rsplit("/", 1)[0]]
        if got is None or abs(got - v) > (tol if tight else max(float(e), tol)):
            fails.append(f"{tag} {k}: {got} vs released {v} +- {e}")
        n += 1
    return n


def check_results(rep, fails, tag="independent"):
    for ch, r in rep["channels"].items():
        for s, o in r["results"].items():
            t = o["total/1"]
            if not (math.isfinite(o["error_linear_worst_case"]) and o["error_linear_worst_case"] > 0):
                fails.append(f"{tag} {ch}/{s}: S[1] error is not a positive finite number")
            if abs(o["flavour_closure/1"]) > 1e-14 * max(1.0, abs(t)):
                fails.append(f"{tag} {ch}/{s}: nl0 + 5 nl1 + 25 nl2 != total ({o['flavour_closure/1']})")
            if abs(o["decomposition"]["identity_residual"]) > 1e-14 * max(1.0, abs(t)):
                fails.append(f"{tag} {ch}/{s}: S[1] != known + r Re V3")
            if abs(o["total_imag/1"]) > 1e-15:
                fails.append(f"{tag} {ch}/{s}: Im S[1] = {o['total_imag/1']}")
            if o["decomposition"]["M_-2_minus_rB_max_abs"] > 1e-15:
                fails.append(f"{tag} {ch}/{s}: M_-2 != r B")


def check_against_frozen(summary, frozen, fails):
    for k in KEYS:
        for v, ev in (("independent_positive", "independent_positive_error_linear"),
                      ("hybrid_release_inputs", "hybrid_release_inputs_error_linear")):
            for p in PIECES:
                a, b = summary["S1"][k][v][p], frozen["S1"][k][v][p]
                if abs(a - b) > 1e-13 * max(1.0, abs(b)):
                    fails.append(f"{k} {v} {p}: {a!r} != frozen {b!r}")
            if not close(summary["S1"][k][ev], frozen["S1"][k][ev], 1e-9):
                fails.append(f"{k} {ev}: {summary['S1'][k][ev]!r} != frozen {frozen['S1'][k][ev]!r}")
        for pk, b in frozen["pairs"][k].items():
            if abs(summary["pairs"][k][pk] - b) > 1e-13 * max(1.0, abs(b)):
                fails.append(f"{k} {pk}: {summary['pairs'][k][pk]!r} != frozen {b!r}")
        for h, b in frozen["helicity"][k].items():
            if abs(summary["helicity"][k][h] - b) > 1e-13 * max(1.0, abs(b)):
                fails.append(f"{k} helicity {h}: {summary['helicity'][k][h]!r} != frozen {b!r}")


def check_release_doc(doc, fails):
    """Internal consistency of a signed results document (also applied to the tracked results_eps1.json)."""
    for k in KEYS:
        r = doc["results"][k]
        t = r["S1_total_nl5"]
        if not close(r["nl0"] + N_L * r["nl1"] + N_L ** 2 * r["nl2"], t, 1e-13, 1e-16):
            fails.append(f"release {k}: total != nl0 + 5 nl1 + 25 nl2")
        if not close(sum(r["pairs"].values()), t, 1e-13, 1e-16):
            fails.append(f"release {k}: pairs do not sum to S[1]")
        if not close(r["pairs"]["2Re<M_-2|M_3>"], r["r_Re_V3"], 1e-12, 1e-16):
            fails.append(f"release {k}: 2Re<M_-2|M_3> != r Re V3")
        if not close(sum(h["S1"] for h in r["helicity"]), t, 1e-12, 1e-16):
            fails.append(f"release {k}: helicities do not sum to S[1]")
        e = r["error_linear_estimated"]
        # helicities with a vanishing amplitude (equal q qbar helicities) are exactly 0 with exactly 0 error
        if not (math.isfinite(e) and e > 0) or any(not (h["error_linear"] > 0) for h in r["helicity"] if h["S1"] != 0):
            fails.append(f"release {k}: missing or zero error")
        if not close(sum(r["error_by_master_power"].values()), e, 1e-10):
            fails.append(f"release {k}: error does not equal the sum of its parts")
        if r["helicity_wrong_sheet"]["wrong_sheet_min_abs_shift_over_helicity_error"] < 3:
            fails.append(f"release {k}: the eps^3 sheet is not resolved by every nonvanishing helicity")
    for ch in ("qqbar", "gg"):
        b, rn = doc["results"][f"{ch}/bare"], doc["results"][f"{ch}/renormalized"]
        # cheap guard against swapped scheme labels (a recorded property at this event, not a theorem); the decisive
        # scheme tests are the per-scheme reproductions of the released amplitudes and S[n<=0] in check_* above
        if not abs(b["S1_total_nl5"]) > abs(rn["S1_total_nl5"]):
            fails.append(f"release {ch}: bare/renormalized labels look swapped")
        if b["nl2"] == rn["nl2"]:
            fails.append(f"release {ch}: bare and renormalized nl2 coincide")
    if doc["tags"]["scale"] != TAGS["scale"] or doc["tags"]["top_scheme"] != TAGS["top_scheme"]:
        fails.append("release: scale or top-scheme tag differs from the computation")


def compare_docs(a, b, path="", fails=None, rel=1e-12):
    """Numbers to rel (platform roundoff), strings and keys exactly."""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            fails.append(f"{path}: keys differ {sorted(set(a) ^ set(b))[:4]}")
        for k in set(a) & set(b):
            compare_docs(a[k], b[k], f"{path}/{k}", fails, rel)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            fails.append(f"{path}: lengths differ")
        for i, (x, y) in enumerate(zip(a, b)):
            compare_docs(x, y, f"{path}[{i}]", fails, rel)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if not close(float(a), float(b), rel, 1e-20):
            fails.append(f"{path}: {a!r} != {b!r}")
    elif a != b:
        fails.append(f"{path}: {str(a)[:60]!r} != {str(b)[:60]!r}")
    return fails


def check_controls(ctrl, fails):
    c = ctrl["controls"]
    for k in KEYS:
        if abs(c["wrong_sheet_conjugate_eps3/independent"][k]["shift_over_error"]) > 1e-3:
            fails.append(f"{k}: spin sum is not blind to the eps^3 sheet")
        if abs(c["secondary_representation_eps3/independent"][k]["shift_over_error"]) > 0.1:
            fails.append(f"{k}: secondary eps^3 representation moves S[1] by > 0.1 sigma")
        if abs(c["drop_tadpole_bubble_eps4/independent"][k]["shift_over_error"]) < 10:
            fails.append(f"{k}: dropping eps^4 is not detected")
        ch = k.split("/")[0]
        for name, own in (("swap_eps3_gg70_gg71", "gg"), ("swap_eps3_gg44_gg41", "gg"), ("swap_eps3_qq31_qq32", "qqbar"),
                          ("perturb_gg70_eps3_by_1e-3", "gg"), ("perturb_qq31_eps3_by_1e-3", "qqbar")):
            x = abs(c[f"{name}/independent"][k]["shift_over_error"])
            if (ch == own and x < 10) or (ch != own and x != 0):
                fails.append(f"{k}: control {name} shift/error {x}")
    for ch, v in ctrl["mu_law_bare_S1"].items():
        if abs(v["rel_diff"]) > 1e-10:
            fails.append(f"{ch}: mu law of the bare S[1] violated ({v['rel_diff']})")


# ------------------------------------------------------------------------------------------ main
def run(fix=FIX, work=None, controls=True, fresh=None, manifest=True, release_path=RELEASE):
    log, fails = [], []
    t_all = time.time()
    fix = Path(fix)
    if manifest:
        verify_manifest(fix)
    if sha(fix / "refinement_milestone.json") != REFINEMENT_SHA256:
        raise Refused("refinement_milestone.json is not the refinement this release was checked against")
    if json.loads((fix / "refinement_boxes.json").read_text()).get("refinement_milestone_sha256") != REFINEMENT_SHA256:
        raise Refused("refinement_boxes.json was not digested from the pinned refinement")
    if sha(fix / "review_milestone.json") != REVIEW_SHA256:   # the review is pinned independently of the manifest
        raise Refused("review_milestone.json is not the review this release was checked against")
    rt = json.loads((fix / "review_tables.json").read_text())
    if rt.get("review_milestone_sha256") != REVIEW_SHA256:
        raise Refused("review_tables.json was not digested from the pinned review")
    dig = json.loads((fix / "light_precision_digest.json").read_text())
    if dig.get("independent_milestone_sha256") != LIGHT_PRECISION_SHA256:
        raise Refused("light_precision_digest.json was not digested from the pinned independent light study")
    tmp = None
    if work is None:
        tmp = tempfile.mkdtemp(prefix="eps1-500gev-")
        work = Path(tmp)
    work = Path(work)
    t0 = time.time()
    raw = materialize(fix, work)
    log.append({"step": "materialize", "rc": 0, "wall_s": round(time.time() - t0, 3)})
    R = work / "results"
    step(work, [HERE / "defs.py"], log)
    if json.loads((R / "definitions.json").read_text()) != json.loads((fix / "definitions.json").read_text()):
        fails.append("definitions.json differs from the frozen definitions")
    step(work, [HERE / "records_check.py"], log)   # every record integrates the integral it is filed under
    step(work, [HERE / "elementary.py", "--legacy-endpoint"], log)
    el, el0 = json.loads((R / "elementary.json").read_text()), json.loads((fix / "elementary.json").read_text())
    if compare_docs(el, el0, "elementary", [], rel=1e-13):
        fails.append("elementary.json (legacy endpoint) differs from the frozen tadpole/bubble table")
    step(work, [HERE / "elementary.py"], log)     # corrected endpoint -> elementary_corrected.json
    elem_check = check_elementary(json.loads((R / "elementary_corrected.json").read_text()), el0,
                                  json.loads((fix / "review_tables.json").read_text()), fails)
    for ch, cols in el0["channels"].items():   # the eps^4 cells are demanded by the weights (refusal if absent)
        for j, s in cols.items():
            if "4" not in s:
                raise Refused(f"elementary {ch} column {j}: eps^4 cell missing (demanded by the depth-5 weights)")
    # the pipeline uses the frozen elementary table (as the campaign did); it is equal to the recomputed one above
    shutil.copy(fix / "elementary.json", R / "elementary.json")
    step(work, [HERE / "collect.py", "--safety", "5"], log)
    m3 = json.loads((R / "masters_eps3.json").read_text())
    m30 = json.loads((fix / "masters_eps3.json").read_text())
    if m3["missing"]:
        raise Refused(f"masters without both representations: {[x['key'] for x in m3['missing']]}")
    if m3 != m30:
        fails.append("masters_eps3.json differs from the frozen masters (values, errors or record hashes)")
        shutil.copy(fix / "masters_eps3.json", R / "masters_eps3.json")   # continue on the frozen file, failure kept
    if controls:
        step(work, [HERE / "controls.py"], log)
    else:
        (R / "control_runs").mkdir(exist_ok=True)
        for v, extra in (("hybrid", []), ("independent", ["--independent-positive"])):
            step(work, [HERE / "assemble_square.py", "--light-dir", R / "weights-light",
                        "--out", R / f"control_runs/{v}.json", *extra], log)
        shutil.copy(fix / "controls.json", R / "controls.json")
    step(work, [HERE / "summarize.py"], log)
    step(work, [HERE / "helicity.py"], log)
    step(work, [HERE / "light_reference.py"], log)
    step(work, [HERE / "light_precision.py"], log)
    fails.extend(f"light precision: {x}" for x in json.loads((R / "light_precision.json").read_text())["failures"])
    step(work, [HERE / "qualify_components.py", fix / "refinement_boxes.json"], log)
    # observable effect of the corrected tadpole/bubble table (the published S[1] keeps the frozen inputs)
    shutil.copy(R / "elementary_corrected.json", R / "elementary.json")
    step(work, [HERE / "assemble_square.py", "--light-dir", R / "weights-light", "--independent-positive",
                "--out", R / "control_runs/independent_corrected_elementary.json"], log)
    shutil.copy(fix / "elementary.json", R / "elementary.json")
    t_replay = time.time() - t_all
    ind = json.loads((R / "control_runs/independent.json").read_text())
    hyb = json.loads((R / "control_runs/hybrid.json").read_text())
    check_amplitudes(hyb, fails, "hybrid")
    check_amplitudes(ind, fails, "independent", orders=("-2", "-1", "0"))
    n_pins = check_orders_le0(hyb, fails, "hybrid", tight=True)
    check_orders_le0(ind, fails, "independent")
    for tag, rep in (("independent", ind), ("hybrid", hyb)):
        check_results(rep, fails, tag)
    summary = json.loads((R / "summary.json").read_text())
    frozen = json.loads((fix / "campaign_summary.json").read_text())
    check_against_frozen(summary, frozen, fails)
    ctrl = json.loads((R / "controls.json").read_text())
    if controls:
        compare_docs(ctrl, json.loads((fix / "controls.json").read_text()), "controls", fails, rel=1e-9)
    check_controls(ctrl, fails)
    doc = derive_release(work, fix, elem_check)
    check_release_doc(doc, fails)
    check_against_review(doc, json.loads((fix / "review_milestone.json").read_text()), fails)
    check_refinement(doc, json.loads((fix / "refinement_milestone.json").read_text()), fails)
    check_light_release(doc, dig, fails)
    tracked = None
    if release_path is not None and Path(release_path).exists():
        tracked = json.loads(Path(release_path).read_text())
        try:
            check_release_doc(tracked, fails)
            check_light_release(tracked, dig, fails)
        except (KeyError, TypeError) as e:
            fails.append(f"{release_path}: missing or malformed field {e}")
        compare_docs(doc, tracked, "results_eps1", fails)
    elif release_path is not None:
        fails.append(f"{release_path} is missing")
    fresh_out = run_fresh(work, fresh, fails, log) if fresh else None
    report = {"schema": "one_loop_squared.eps1_500gev.report/1", "ok": not fails, "failures": fails,
              "release": doc, "released_lower_order_pins_reproduced": n_pins,
              "integration_records": {"count": raw["count"], "used_by_collect": raw["used_by_collect"],
                                      "superseded_not_used": len(raw["superseded_not_used"])},
              "timing": {"scope": "this replay on this host: cached contraction from stored integrations and weights "
                                  "(no integration, no native code)", "steps": log,
                         "replay_wall_s": round(t_replay, 3), "total_wall_s": round(time.time() - t_all, 3)},
              "fresh": fresh_out, "workdir": str(work)}
    if tmp and not fresh:
        report["workdir"] = None
        shutil.rmtree(tmp, ignore_errors=True)
    return report


def run_fresh(work, jobs, fails, log):
    """Re-integrate selected masters from scratch (new tag) and compare with the stored primary records."""
    R = work / "results"
    env = dict(os.environ, **ENV1, EPS1_WORKDIR=str(work))
    procs = []
    for key, args in jobs[:4]:     # at most four single-threaded workers
        t0 = time.time()
        p = subprocess.Popen(["nice", "-n", "10", sys.executable, "-B", str(HERE / "eval3.py"), *args], cwd=HERE, env=env,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        procs.append((key, args, p, t0))
    out = {"scope": "same-event fresh spot check: these masters re-integrated from scratch with the campaign "
                    "settings; the published values are not changed", "masters": []}
    for key, args, p, t0 in procs:
        so, se = p.communicate()
        a = json.loads((R / f"raw/{key}-direct-a.json").read_text())
        b = json.loads((R / f"raw/{key}-direct-replay.json").read_text()) if p.returncode == 0 else None
        m3 = json.loads((R / "masters_eps3.json").read_text())
        sig = next(v["sigma"] for ch in m3["channels"].values() for v in ch.values() if v["key"] == key)
        row = {"key": key, "args": args, "rc": p.returncode, "wall_s": round(time.time() - t0, 1)}
        if b:
            row.update({"record_wall_s": round(b["wall_s"], 1), "record_cpu_s": round(b["cpu_s"], 1), "evals": b["evals"],
                        "stored_wall_s": round(a["wall_s"], 1),
                        "abs_diff_by_power": {q: abs(complex(*map(float, a["laurent"][q])) - complex(*map(float, b["laurent"][q])))
                                              for q in a["laurent"]}})
            row["diff_over_sigma"] = {q: d / sig[q] for q, d in row["abs_diff_by_power"].items()}
            if max(row["diff_over_sigma"].values()) > 1:
                fails.append(f"fresh {key}: differs from the stored primary by more than its sigma")
        else:
            fails.append(f"fresh {key}: integration failed ({se.strip().splitlines()[-1:] if se else ''})")
        out["masters"].append(row)
        log.append({"step": f"fresh eval3 {key}", "rc": p.returncode, "wall_s": row["wall_s"]})
    return out


def print_table(doc):
    print("S[1] (eps^1 of |M1|^2), archived 500 GeV, HV, mu^2 = 1 GeV^2, colour+helicity summed, unaveraged, GeV^-2")
    print(f"{'channel/scheme':<20}{'total (n_l=5)':>20}{'+- (est.)':>10}{'nl0':>20}{'nl1':>20}{'nl2':>20}")
    for k in KEYS:
        r = doc["results"][k]
        print(f"{k:<20}{r['S1_total_nl5']:>20.10e}{r['error_linear_estimated']:>10.1e}{r['nl0']:>20.10e}"
              f"{r['nl1']:>20.10e}{r['nl2']:>20.10e}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true", help="exit 1 on any failed check")
    ap.add_argument("--out", help="write the full report")
    ap.add_argument("--fresh", action="store_true", help="also re-integrate two masters from scratch (~5 min)")
    ap.add_argument("--fast", action="store_true", help="skip the 16 control variants (uses the frozen controls.json)")
    ap.add_argument("--fixtures", default=str(FIX), help="alternative fixtures directory (tests)")
    ap.add_argument("--no-manifest", action="store_true", help="skip the SHA-256 manifest (tests of semantic refusals)")
    ap.add_argument("--release", default=str(RELEASE), help="signed results document to compare with")
    ap.add_argument("--workdir", help="keep the work directory here (default: temporary, removed)")
    ap.add_argument("--write-release", action="store_true", help="maintainer: write results_eps1.json and manifest")
    a = ap.parse_args(argv)
    if a.write_release:
        rep = run(Path(a.fixtures), a.workdir, controls=not a.fast, manifest=False, release_path=None)
        if rep["failures"]:
            print("\n".join(rep["failures"]))
            return 1
        RELEASE.write_text(json.dumps(rep["release"], indent=1) + "\n")
        MANIFEST.write_text(json.dumps(manifest_doc(), indent=1, sort_keys=True) + "\n")
        print("wrote", RELEASE, MANIFEST)
        return 0
    try:
        rep = run(Path(a.fixtures), a.workdir, controls=not a.fast, fresh=FRESH_DEFAULT if a.fresh else None,
                  manifest=not a.no_manifest, release_path=Path(a.release) if a.release else None)
    except Refused as e:
        print(f"REFUSED: {e}")
        return 2
    print_table(rep["release"])
    print(f"lower-order pins of 500gev-positive reproduced: {rep['released_lower_order_pins_reproduced']} per variant; "
          f"replay {rep['timing']['replay_wall_s']:.1f} s wall")
    if rep["fresh"]:
        for m in rep["fresh"]["masters"]:
            print("fresh", m["key"], f"{m.get('record_wall_s')} s", "max diff/sigma",
                  max(m.get("diff_over_sigma", {"-": float('nan')}).values()))
    if a.out:
        Path(a.out).write_text(json.dumps(rep, indent=1, default=float) + "\n")
    if rep["failures"]:
        print("FAILED:\n  " + "\n  ".join(rep["failures"][:40]))
    else:
        print("all checks passed")
    return 1 if (a.check and rep["failures"]) else 0


if __name__ == "__main__":
    sys.exit(main())
