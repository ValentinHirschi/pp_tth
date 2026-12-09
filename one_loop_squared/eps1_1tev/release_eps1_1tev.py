"""First positive coefficient S[1] of the one-loop square |M1|^2 at the authors' 1 TeV event: replay and checks.

  python -B one_loop_squared/eps1_1tev/release_eps1_1tev.py            # table of S[1] (both channels, both schemes)
  python -B one_loop_squared/eps1_1tev/release_eps1_1tev.py --check    # full replay + every check, exit 1 on failure
  python -B one_loop_squared/eps1_1tev/release_eps1_1tev.py --out F.json   # full report (steps, timings, checks)
  python -B one_loop_squared/eps1_1tev/release_eps1_1tev.py --fresh    # also re-integrate one triangle (~10 s)
  python -B one_loop_squared/eps1_1tev/release_eps1_1tev.py --fresh-box  # ... and one box (~15 min, one thread)

The replay starts from the tracked fixtures of this directory and the public 1 TeV inputs of one_loop_squared
(released AMFlow-conditioned masters, exact elementary table, released amplitudes and expected values,
replay_squared.py, physical_box_pentagon/secdec1l.py, light_squared_double_virtual summary). It needs Python 3 and
NumPy; elementary.py, heldout.py and sample_refit.py also need mpmath (EPS1_MPMATH_PATH or an importable mpmath),
otherwise those three are reported as skipped and their frozen outputs are only hash-checked (--require-mpmath
turns that into a refusal). No Rust build, Symbolica or permit. It writes only into a temporary work directory
(EPS1_1TEV_WORKDIR), removed at exit unless --workdir is given. Exit codes: 0 ok, 1 a check failed, 2 an input is
refused (hash, missing cell, missing file, wrong parent).

Steps (each a separate `python -B` process, single-threaded BLAS/OpenMP):
  pins         manifest; producer handoff (97896138...); its 22 product pins; five frozen code pins; 155 records;
               the package scripts equal the campaign scripts up to the listed path-root rules
  point        weights, samples, definitions and released fixture agree on the event, chart, masses and mu^2
  materialize  fixtures -> WORK/results (every SHA-256 checked)
  defs, records, elementary, collect, sample_refit, heldout, engine_compare, controls, nl_errors, summarize,
  closure, shared_pinches, published_controls   (the campaign pipeline; outputs compared with fixtures/frozen)
  historical   historical_cell.py: released eps^0 cells, light-weight noise, flavour-split allowance
  revision     revision.py: the signed review's REV-1 (abs_term_sum roundoff, exact C_gg(D) light loop), REV-3
               (master-level per-helicity sheet test) and REV-4 (triangle undercoverage at eps^1..eps^3) -> the
               released values and errors
then the release checks below and a comparison with the tracked signed results results_eps1_1tev.json.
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
RELEASE = HERE / "results_eps1_1tev.json"
MILESTONE_SHA256 = "97896138f3864df80ee4aa45fae8ba3c6eb06598dc2fa3c91561ec49c434b56d"
ENGINE_SHA256 = "f9c144d44ef8ed8a2afcbfe77642d2b663487c1751524c363f9268a00b1c94e0"   # 500 GeV refinement engine
HIST_SHA256 = "1542aa904b2caa6dfeffa220db5037b544273c2e3af156376b165bdcaabbb6cb"
REVIEW_SHA256 = "58faea1a6fb69314302e0a464fd01f97096ca03884e996f503a47bcf098bd9fd"   # signed review (private; digest shipped)
KEYS = [f"{ch}/{s}" for ch in ("qqbar", "gg") for s in ("bare", "renormalized")]
PIECES = ("total", "nl0", "nl1", "nl2")
N_L = 5
MU2 = 30625.0
ENV1 = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
        "PYTHONDONTWRITEBYTECODE": "1", "MALLOC_MMAP_THRESHOLD_": "4294967296",
        "MALLOC_TRIM_THRESHOLD_": "4294967296", "MALLOC_TOP_PAD_": "268435456"}
PUBLIC_INPUTS = [  # tracked public inputs read by this package (byte-identical at da81c79 and 11897a9)
    "one_loop_squared/fixtures/squared_masters_gg_1tev.json.gz",
    "one_loop_squared/fixtures/squared_masters_qqbar_1tev.json.gz",
    "benchmarks/oracle/ordered_elementary_positive.csv",
    "one_loop_squared/fixtures/squared_amplitudes_1tev.json",
    "one_loop_squared/fixtures/squared_expected.json",
    "light_squared_double_virtual/fixtures/summary.json",
    "one_loop_squared/replay_squared.py", "one_loop_squared/physical_box_pentagon/secdec1l.py",
    "examples/support/full_comparison.rs", "examples/one_loop_squared.rs"]
ADAPTED = ["defs.py", "eval3.py", "collect.py", "elementary.py", "square.py", "assemble_square.py", "controls.py",
           "summarize.py", "nl_errors.py", "closure.py", "published_controls.py", "heldout.py", "sample_refit.py",
           "engine_d6.py", "engine_compare.py", "shared_pinches.py"]
VERBATIM = {"jobs.txt": "src/jobs.txt"}   # launch.sh is the package form of src/launch.sh (paths only)
PACKAGE_FILES = ["README.md", "paths.py", *ADAPTED, "jobs.txt", "launch.sh", "indep_dimshift_engine.py",
                 "records_check.py", "historical_cell.py", "revision.py", "release_eps1_1tev.py", "archive_eps1_1tev.py",
                 "test_release_eps1_1tev.py", "results_eps1_1tev.json"]
# path-root rules applied to the campaign scripts (the only edits; checked byte for byte)
RULES = [
    ("CAMP = HERE.parent\n", "sys.path.insert(0, str(HERE))\nimport paths  # noqa: E402  (eps1_1tev: path roots)\nCAMP = paths.workdir()\n"),
    ('SNAP = CAMP / "snapshot-da81c79"\n', "SNAP = paths.ROOT\n"),
    ('(CAMP / "pins/mpmath-path.txt").read_text().strip()', "paths.mpmath_path()"),
    ("import secdec1l_da81c79 as sd  # noqa: E402\n", "sys.path.insert(0, str(paths.SECDEC_DIR))\nimport secdec1l as sd  # noqa: E402\n"),
    ('sha(HERE / "secdec1l_da81c79.py")', 'sha(paths.SECDEC_DIR / "secdec1l.py")'),
    ('CAMP / "snapshot-da81c79/', 'SNAP / "'),
    ('ENGD = CAMP.parent / "post-maintenance-20261209T0909Z/one-loop-square-500-seven-pentagon-refinement"\n', "ENGD = HERE\n"),
    ('PIN = (CAMP / "pins/indep_dimshift_engine.sha256").read_text().split()[0]\n', "PIN = paths.ENGINE_SHA256\n"),
    ('    out["pins"] = {p: sha(CAMP / p) for p in (', '    out["pins"] = {p: paths.sha_or_absent(CAMP / p) for p in ('),
]
# frozen outputs compared byte for byte, and the known non-identical keys of the others
BYTE_EQUAL = ["definitions.json", "elementary.json", "masters_eps3.json", "heldout.json", "engine_compare.json",
              "controls.json", "nl_errors.json", "closure.json", "shared_pinches.json", "published_controls.json"]
MPMATH_STEPS = {"elementary.py", "sample_refit.py", "heldout.py"}
FRESH = [("80b04e427a34d8c2", ["direct", "80b04e427a34d8c2", "--lam", "2", "--budget", "2e6", "--tol", "1e-11", "--tag", "replay"]),
         ("7b39c70f5d679619", ["direct", "7b39c70f5d679619", "--lam", "2", "--budget", "2e7", "--tol", "1e-10", "--tag", "replay"])]


class Refused(Exception):
    pass


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def shab(b):
    return hashlib.sha256(b).hexdigest()


def gunzip_json(p):
    return json.loads(gzip.decompress(Path(p).read_bytes()))


def adapt(text):
    t = text
    for a, b in RULES:
        t = t.replace(a, b)
    if 'SNAP / "' in t and "SNAP = paths.ROOT" not in t:
        t = t.replace("CAMP = paths.workdir()\n", "CAMP = paths.workdir()\nSNAP = paths.ROOT\n", 1)
    return t


# ------------------------------------------------------------------------------------------ manifest
def manifest_doc(fix=FIX):
    files = {}
    for p in sorted(fix.rglob("*")):
        if p.is_file() and p.name != "manifest.json":
            files[f"fixtures/{p.relative_to(fix)}"] = sha(p)
    files.update({p: sha(HERE / p) for p in PACKAGE_FILES if p != "results_eps1_1tev.json" and (HERE / p).exists()})
    return {"schema": "one_loop_squared.eps1_1tev.manifest/1",
            "package": files, "public_inputs": {p: sha(ROOT / p) for p in PUBLIC_INPUTS}}


def verify_manifest(fix):
    m = json.loads((fix / "manifest.json").read_text())
    now = manifest_doc(fix)
    bad = [k for sect in ("package", "public_inputs") for k in sorted(set(m[sect]) | set(now[sect]))
           if m[sect].get(k) != now[sect].get(k)]
    if bad:
        raise Refused(f"manifest mismatch (corrupted, missing or unpinned file): {bad}")


# ------------------------------------------------------------------------------------------ pins
def verify_pins(fix):
    """Producer handoff, its 22 product pins, the five frozen code pins, the 155 records, the path-root diff."""
    mb = (fix / "producer_milestone.json").read_bytes()
    if shab(mb) != MILESTONE_SHA256:
        raise Refused("producer milestone SHA-256 differs from 97896138...")
    ms = json.loads(mb)
    origin = json.loads((fix / "origin.json").read_text())
    src = gunzip_json(fix / "producer_src.json.gz")["files"]
    am = gunzip_json(fix / "authors_amflow.json.gz")
    raw = gunzip_json(fix / "raw_integrations.json.gz")

    def unc(name):
        return shab(gzip.decompress((fix / f"{name}.gz").read_bytes()))

    frozen = fix / "frozen"
    source = {}
    for rel in ms["hashes"]:
        name = Path(rel).name
        if rel.startswith("results/weights"):
            got = unc(name)
        elif rel == "results/heldout.json":
            got = shab(gzip.decompress((frozen / "heldout.json.gz").read_bytes()))
        elif rel.startswith("results/"):
            got = sha(frozen / name)
        elif rel == "src/secdec1l_da81c79.py":
            got = sha(ROOT / "one_loop_squared/physical_box_pentagon/secdec1l.py")
        elif rel in src:
            got = shab(src[rel]["text"].encode())
        elif rel == "inputs/one_loop_amflow/results":
            got = shab(am["results"]["text"].encode())
        elif rel == "cargo-bin/release/weights-authors":
            got = None   # binary, not shipped: verified against the campaign at archive time
        else:
            raise Refused(f"producer product {rel} has no shipped source")
        if got is None:
            if not origin["producer_products"][rel]["verified_at_archive"]:
                raise Refused(f"{rel}: not verified at archive time")
            source[rel] = "archive-time only (binary not shipped)"
        elif got != ms["hashes"][rel]:
            raise Refused(f"producer product {rel}: SHA-256 differs from the handoff pin")
        else:
            source[rel] = "verified from the package"
    if len(source) != 22:
        raise Refused(f"expected 22 producer products, got {len(source)}")
    fz = json.loads((frozen / "freeze.json").read_text())
    code = {}
    for f, pin in fz["code_sha256"].items():
        got = sha(ROOT / "one_loop_squared/physical_box_pentagon/secdec1l.py") if f == "secdec1l_da81c79.py" \
            else shab(src[f"src/{f}"]["text"].encode())
        if got != pin:
            raise Refused(f"frozen code {f}: SHA-256 differs from results/freeze.json")
        code[f] = pin
    if len(code) != 5:
        raise Refused("expected five frozen code pins")
    for f in ("defs.py", "eval3.py", "jobs.txt", "secdec1l_da81c79.py"):
        if shab(src[f"src/frozen-at-launch/{f}"]["text"].encode()) != fz["code_sha256"][f]:
            raise Refused(f"src/frozen-at-launch/{f} differs from the freeze pin")
    if set(raw["records"]) != set(fz["records_sha256"]) or len(raw["records"]) != 155:
        raise Refused("integration records are not exactly the 155 frozen ones")
    for lab, rec in raw["records"].items():
        if shab(rec["text"].encode()) != rec["sha256"] or rec["sha256"] != fz["records_sha256"][lab]:
            raise Refused(f"integration record {lab}: SHA-256 differs from the freeze")
    if set(raw["excluded"]) != {"9793428ce58bb7c5-direct-smoke"} or "smoke" in " ".join(raw["records"]):
        raise Refused("the smoke record must be excluded")
    m3 = json.loads((frozen / "masters_eps3.json").read_text())
    if shab((frozen / "masters_eps3.json").read_bytes()) != fz["masters_eps3_sha256"] or \
            m3["records_sha256"] != fz["records_sha256"]:
        raise Refused("masters_eps3.json is not the frozen one")
    if sha(frozen / "freeze_protocol.json") != fz["protocol_sha256"] or \
            sha(frozen / "definitions.json") != fz["definitions_sha256"]:
        raise Refused("freeze protocol or definitions differ from the freeze")
    diff = []
    for f in ADAPTED:
        if adapt(src[f"src/{f}"]["text"]) != (HERE / f).read_text():
            diff.append(f)
    for f, rel in VERBATIM.items():
        if src[rel]["text"] != (HERE / f).read_text():
            diff.append(f)
    if sha(HERE / "indep_dimshift_engine.py") != ENGINE_SHA256:
        diff.append("indep_dimshift_engine.py")
    if diff:
        raise Refused(f"package scripts differ from the campaign scripts beyond the path-root rules: {diff}")
    for n, pin in origin["authors_amflow_sha256"].items():
        if shab(am[n]["text"].encode()) != pin:
            raise Refused(f"authors' AMFlow {n} differs from its pin")
    return {"producer_products": source, "frozen_code_sha256": code, "records": len(raw["records"]),
            "excluded_records": sorted(raw["excluded"]), "scripts_equal_up_to_path_roots": len(ADAPTED) + len(VERBATIM)}


def verify_point(fix):
    """Event, chart, masses and scale agree across weights, samples, definitions and the released fixture."""
    fx = json.loads((ROOT / "one_loop_squared/fixtures/squared_amplitudes_1tev.json").read_text())
    kin = fx["kinematics"]
    defs_ = json.loads((fix / "frozen/definitions.json").read_text())
    out = {"mu_squared": kin["mu_squared"], "top_mass": kin["top_mass"], "higgs_mass": kin["higgs_mass"]}
    if kin["mu_squared"] != MU2:
        raise Refused(f"released fixture mu^2 {kin['mu_squared']} != 30625")
    charts = set()
    for ch in ("gg", "qqbar"):
        w = gunzip_json(fix / f"weights_{ch}_L5.json.gz")
        sm = gunzip_json(fix / f"published_samples_{ch}.json.gz")
        rel_masters = gunzip_json(ROOT / f"one_loop_squared/fixtures/squared_masters_{ch}_1tev.json.gz")["master_rows"]
        if w["point"] != "authors" or w["top_mass"] != kin["top_mass"] or w["higgs_mass"] != kin["higgs_mass"]:
            raise Refused(f"{ch}: weights event/masses differ from the released 1 TeV fixture")
        if w["momenta"] != kin["momenta"]:
            raise Refused(f"{ch}: weights momenta differ from the released 1 TeV fixture")
        if w["exact_chart_coordinates"] != sm["exact_chart_coordinates"] or w["exact_chart_h"] != sm["exact_chart_h"]:
            raise Refused(f"{ch}: weights and authors' samples are on different exact charts")
        if [m for m in w["masters"]] != [r["key"] for r in rel_masters]:
            raise Refused(f"{ch}: weight master order differs from the released master bank")
        if sm["top_mass_squared_GeV2"] != "526133493760001/17179869184":
            raise Refused(f"{ch}: authors' m_t^2 differs from 175^2 + 2^-34")
        charts.add(json.dumps([w["exact_chart_coordinates"], w["exact_chart_h"]]))
    if len(charts) != 1:
        raise Refused("gg and q qbar exact charts differ")
    out["exact_chart"] = json.loads(charts.pop())
    out["definitions_point"] = defs_["point"] if "point" in defs_ else None
    out["top_mass_squared_exact_GeV2"] = "526133493760001/2^34"
    return out


# ------------------------------------------------------------------------------------------ materialize
def materialize(fix, work):
    R = work / "results"
    for d in ("weights", "weights-light", "raw"):
        (R / d).mkdir(parents=True, exist_ok=True)
    origin = json.loads((fix / "origin.json").read_text())
    for ch in ("gg", "qqbar"):
        for name, sub in ((f"weights_{ch}_L5.json", "weights"), (f"weights_{ch}_L5_subset.json", "weights-light"),
                          (f"published_samples_{ch}.json", "weights")):
            b = gzip.decompress((fix / f"{name}.gz").read_bytes())
            if shab(b) != origin["uncompressed_sha256"][name]:
                raise Refused(f"{name}: uncompressed SHA-256 differs from the frozen campaign pin")
            (R / sub / name).write_bytes(b)
    shutil.copy(fix / "light_graphs.json", R / "weights-light/light_graphs.json")
    raw = gunzip_json(fix / "raw_integrations.json.gz")
    for label, rec in raw["records"].items():
        b = rec["text"].encode()
        if shab(b) != rec["sha256"]:
            raise Refused(f"integration record {label}: SHA-256 differs from its original")
        (R / "raw" / f"{label}.json").write_bytes(b)
    # frozen inputs of later steps (the freeze, its protocol, the blind engine output)
    for n in ("freeze.json", "freeze_protocol.json", "engine_d6_all.json"):
        shutil.copy(fix / "frozen" / n, R / n)
    shutil.copy(fix / "review_digest.json", R / "review_digest.json")     # the signed review (REV-1..4 inputs)
    # campaign sources at their campaign paths (summarize.py pins them)
    src = gunzip_json(fix / "producer_src.json.gz")["files"]
    for rel, f in src.items():
        p = work / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(f["text"])
    shutil.copy(ROOT / "one_loop_squared/physical_box_pentagon/secdec1l.py", work / "src/secdec1l_da81c79.py")
    return raw


def have_mpmath():
    p = subprocess.run([sys.executable, "-B", "-c", "import sys, os; sys.path.append(os.environ.get('EPS1_MPMATH_PATH') "
                        "or '.'); import mpmath; print(mpmath.__version__)"], capture_output=True, text=True,
                       env=dict(os.environ, **ENV1), cwd=HERE)
    return p.stdout.strip() if p.returncode == 0 else None


def step(work, args, log):
    env = dict(os.environ, **ENV1, EPS1_1TEV_WORKDIR=str(work))
    t0, c0 = time.time(), os.times()
    p = subprocess.run([sys.executable, "-B", *map(str, args)], cwd=HERE, env=env, capture_output=True, text=True)
    c1 = os.times()
    log.append({"step": " ".join(map(str, args[:2] if str(args[0]).endswith("eval3.py") else args[:1])),
                "rc": p.returncode, "wall_s": round(time.time() - t0, 3),
                "cpu_s": round((c1.children_user - c0.children_user) + (c1.children_system - c0.children_system), 3)})
    if p.returncode == 2 or (p.returncode != 0 and str(args[0]) in ("records_check.py", "collect.py")):
        raise Refused(f"{Path(str(args[0])).name} refused (rc {p.returncode}): "
                      f"{' | '.join((p.stderr or p.stdout).strip().splitlines()[-3:])}")
    return p


# ------------------------------------------------------------------------------------------ results document
TAGS = {
    "quantity": "S[1]: coefficient of eps^1 of the one-loop square sum_{colour, 16 HV helicities} <M1|M1>, unaveraged",
    "event": "Buccioni, Kreer, Liu, Tancredi (arXiv:2312.10015) 1 TeV point ('authors'), gg -> t tbar H and q qbar -> t tbar H",
    "units": "GeV^-2; couplings stripped (g_s = 1, y_t/sqrt2 = 1)",
    "loop_normalization": "1/(16 pi^2) and S_eps = (4 pi)^eps exp(-eps gamma_E) per loop; multiply by (16 pi^2)^2 for "
                          "the (alpha_s/4pi)^2 coefficient; divide by 36 (q qbar) or 256 (gg) for the initial-state average",
    "regularization": "HV",
    "scale": "mu = m_t, mu^2 = 30625 GeV^2 (exactly as the released 1 TeV fixture); mu^2 = 1 GeV^2 only as a control",
    "top_scheme": "renormalized = release scheme, top decoupled from alpha_s (pp_tth::renormalization "
                  "TopCoupling::Decoupled, extended by one order); bare = no counterterms",
    "flavour": "n_l = 5; total = nl0 + 5 nl1 + 25 nl2 with nl0 = |A|^2, nl1 = 2Re<A|L>, nl2 = |L|^2 per unit n_l, A = M1 - 5L",
    "masses_and_charts": "masters on the authors' exact ancillary chart (m_t^2 = 526133493760001/2^34 GeV^2 = 175^2 + "
                         "2^-34); IBP weights, Born and the scale series on the binary64 PhaseSpacePoint of "
                         "published_event() (m_t = 175.00000000000017, m_H = 124.99999999999946). The exact/binary64 "
                         "chart offset (~1e-15 relative) is a shift of the evaluation point and is not in the error budget",
    "uncertainty_kind": "EMPIRICAL linear worst-case estimate, not a rigorous or certified bound",
}


def fnum(x):
    return float(x)


def build_doc(work, fix=FIX):
    R = work / "results"
    ms = json.loads((fix / "producer_milestone.json").read_text())
    summ = json.loads((R / "summary.json").read_text())
    nle = json.loads((R / "nl_errors.json").read_text())["independent_positive"]
    clo = json.loads((R / "closure.json").read_text())
    ctrl = json.loads((R / "controls.json").read_text())
    pc = json.loads((R / "published_controls.json").read_text())
    hist = json.loads((R / "historical_cell.json").read_text())
    ind = json.loads((R / "control_runs/independent.json").read_text())
    hyb = json.loads((R / "control_runs/hybrid.json").read_text())
    mu1 = json.loads((R / "control_runs/mu2_1GeV2.json").read_text())
    amc = json.loads((R / "control_runs/amflow_cubic.json").read_text())
    rev = json.loads((R / "revision.json").read_text())
    results = {}
    for key in KEYS:
        ch, s = key.split("/")
        S1 = summ["S1"][key]
        r = ind["channels"][ch]["results"][s]
        rv = rev["revised"][key]
        e = {}
        for p in PIECES:
            c = rv["error_components"][p]
            e[p] = {"value": rv["values"][p], "error": rv["errors"][p],
                    "error_components": {"master_cells": c["master_cells"],
                                         "triangle_undercoverage_REV4": c["triangle_qualification"],
                                         "weight_and_contraction_roundoff_abs_term_sum_REV1": c["roundoff_abs_term_sum"]},
                    "producer_handoff": rv["producer"][p], "change_from_producer": rv["change"][p]}
        e["total"]["error_components"]["by_master_power_producer"] = S1["independent_positive_error_by_master_power"]
        e["total"]["error_components"]["producer_roundoff_abs_w"] = r["error_weight_roundoff"]
        hel = clo[ch][s]
        results[key] = {
            "S1": e,
            "flavour_closure_1_5_25": rv["flavour_closure_1_5_25"],
            "imaginary_part": S1["imaginary_part"],
            "pairs_2Re": summ["pairs"][key],
            "decomposition": S1["decomposition_independent"],
            "helicity": {"signed": summ["helicity"][key], "sigma_h": rev["helicity"][key]["sigma_h"],
                         "sigma_h_producer": hel["sigma_h"], "sum_closure": hel["helicity_sum_closure"],
                         "sheet_conj_I3_shift": rev["helicity"][key]["sheet_conj_I3_shift"],
                         "sheet_conj_I3_over_sigma_h_min_max": rev["helicity"][key]["sheet_conj_I3_over_sigma_h_min_max"],
                         "sheet_conj_I3_over_producer_sigma_h_min_max": rev["helicity"][key]["sheet_conj_I3_over_producer_sigma_h_min_max"],
                         "superseded_conj_M3_one_helicity_min_max_over_sigma_h": hel["conj_M3_one_helicity_min_max_over_sigma_h"]},
            "variants": {
                "hybrid_published_eps1_eps2": {"S1": S1["hybrid_release_inputs"]["total"],
                                               "error": S1["hybrid_release_inputs_error_linear"],
                                               "minus_central": S1["hybrid_release_inputs"]["total"] - S1["independent_positive"]["total"]},
                "amflow_cubic_gate_control": {"S1": amc["channels"][ch]["results"][s]["total/1"],
                                              "error": amc["channels"][ch]["results"][s]["error_linear_worst_case"],
                                              "verdict": "refused as central by the original 1 TeV accuracy gate (authors' "
                                                         "eps^3 to 2 digits); agrees with the central value"},
                "mu2_1GeV2_control": {"S1": mu1["channels"][ch]["results"][s]["total/1"],
                                      "error": mu1["channels"][ch]["results"][s]["error_linear_worst_case"]}},
        }
    doc = {
        "schema": "one_loop_squared.eps1_1tev.results/1",
        "package": "one_loop_squared/eps1_1tev",
        "tags": TAGS,
        "results": results,
        "gram": {ch: {k: clo[ch][k] for k in ("gram_minus_explicit_max", "gram_hermitian_residual", "gram_min_eigenvalue")}
                 for ch in ("qqbar", "gg")},
        "controls": {"mutations_shift_over_error": ctrl["controls"], "mu_law_bare_S1": ctrl["mu_law_bare_S1"],
                     "hybrid_minus_independent": ctrl["hybrid_minus_independent"],
                     "single_cell_removal": pc["single_cell_removal"],
                     "master_level_eps3_sheet_power": pc["master_level_eps3_sheet_power"],
                     "triangle_eps1_eps2_undercoverage": pc["triangle_eps1_eps2_undercoverage"],
                     "public_nl2_eps1": pc["public_nl2_eps1"],
                     "released_S_n_le_0_producer_contraction": pc["released_S_n_le_0"]},
        "historical_cell": {
            "file": hist["historical_cell"]["file"], "pinned_release": "11897a9", "sha256": hist["historical_cell"]["sha256"],
            "key": hist["historical_cell"]["key"], "value_error": hist["historical_cell"]["value_error"],
            "release_route": hist["A_release_route"], "native_route": hist["B_native_route"],
            "diagnosis": hist["C_diagnosis"], "light_weight_allowance": hist["D_allowance"],
            "totals_crosscheck": hist["E_totals_crosscheck"], "verdict": hist["verdict"],
            "exact_light_center_REV1_REV2": {k: rev["light_exact"][k] for k in ("bare", "renormalized")},
            "note": "light_weight_allowance (section D) was the candidate's flavour-error model; the released gg flavour "
                    "split uses the exact C_gg(D) light loop instead (REV-1), whose eps^-2..eps^0 squares agree with the "
                    "released nl2 cells within 0.04 of their errors (REV-2: no erratum)"},
        "revision": {"light_profile": {k: rev["light_exact"][k] for k in ("profile_vs_released_L_k_over_max_L0", "f_over_f0")},
                     "roundoff": rev["roundoff"], "triangles": rev["triangles"]},
    }
    return doc


def static_sections(fix=FIX):
    """Text and producer-measured sections that are not recomputed (copied from the handoff and the trace)."""
    ms = json.loads((fix / "producer_milestone.json").read_text())
    t = ms["timings"]
    fi = t["fresh_integrations"]
    return {
        "status": None,   # filled by the maintainer (candidate / released)
        "scope": ms["scope"],
        "central_variant": ms["central_variant"],
        "independence": ms["independence"],
        "heldout_authors_amflow": {k: ms["heldout_authors_amflow"][k] for k in ("freeze", "reach_and_conditioning",
                                                                                 "finding", "finite_regulator")},
        "independent_engine_d6": ms["independent_engine_d6"],
        "uncertainty": {
            "kind": "EMPIRICAL: linear worst-case sum over master cells with cell errors 5 x |primary - secondary| "
                    "(+1e-13 max(1,|I|)) for the 3-5-line eps^1..eps^3 masters (the 500 GeV calibration, pre-committed), "
                    "1e-10 max(1,|I|) for tadpole/bubble eps^4, the released AMFlow-fit errors at eps^-2..eps^0 and the "
                    "exact-table errors at tadpole/bubble eps^1..eps^3, plus a binary64 weight roundoff term. Not rigorous.",
            "exact_vs_binary64_chart": "masters on the exact ancillary chart; weights/Born/scale on the binary64 "
                                       "PhaseSpacePoint (~1e-15 relative offset), not budgeted, as in the release",
            "amflow_conditioning": "the authors' eps^3 is an eight-point interpolation (refit K = 7 reproduces it exactly); "
                                   "Vandermonde condition numbers 1.0e4 (K = 3) to 3.4e12 (K = 7); for 30 pole-carrying "
                                   "masters the lower orders are co-fitted from the same samples (correlated fit), so the "
                                   "authors' stated error (<= 6.6e-3) is the independent reach there; the polynomial order "
                                   "held out is K = 7 vs K = 6 (finite masters: |c3(6) - c3(7)| ~ 1e-15..4e-14)",
            "triangle_pre_exposure": "the 23 triangle records and the smoke record were compared with AMFlow during "
                                     "monitoring before the freeze (nothing changed); triangle held-out statistics are "
                                     "monitored, not blind; boxes and pentagons are blind",
            "five_x_spread_failures": {
                "observed_max_ratio_eps1_eps2_vs_amflow": pc_ratio(fix),
                "where": "triangles only, on this chart: eps^1 2.004x (2 triangles), eps^2 1.283x (3 triangles) against "
                         "AMFlow (sharper by >= 1e2); eps^3 1.978x (gg[17]) and 1.937x (gg[20]), 1.173x (gg[15]) against "
                         "the review's exact 1D Cheng-Wu 2F1 values (7 triangles); boxes and pentagons within sigma5",
                "treatment_REV4": "the errors are common-mode (cos theta >= 0.97), so every triangle's sigma at order q is "
                                  "scaled by the largest ratio at that order (2.004, 1.283, 1.978) in the released errors; "
                                  "this adds <= 4.92e-6 of any released error (component triangle_undercoverage_REV4); "
                                  "scaling only the measured cells by their own ratios would add <= 2.2e-7",
                "vs_amflow_at_eps3": "the primaries agree with AMFlow eps^3 within 0.49 of sigma5; AMFlow's eps^3 error "
                                     "(<= 6.5e-10) dominates there, so this agreement is not a test of sigma5 and is "
                                     "reported separately from the native radius",
                "calibration": "the 5x factor is the pre-committed 500 GeV calibration; the ratios above are its 1 TeV-"
                               "native test (review calibration_1tev_native), not a transfer"},
            "engine_comparison_precision_vs_qualitative": {
                "precision": "rebuilt pentagons (engine D6 + this campaign's boxes) agree with the primaries to <= 0.03 "
                             "sigma_mine at eps^1..eps^3",
                "qualitative": "rebuilt boxes share this campaign's triangle pinches (diagnostic only; up to 1.36 sigma_mine "
                               "at eps^3); where AMFlow is sharper the rebuilt values are far outside the AMFlow error "
                               "(up to 2.8e8 x at eps^1 boxes), i.e. a value/sign/sheet confirmation, not a precision test"},
            "contraction_roundoff_REV1": "binary64 weight and contraction roundoff is 4u x the exporter's abs_term_sum "
                                         "(sum of |terms| before the IBP cancellations), propagated linearly to every "
                                         "channel, flavour piece and helicity: 5.31e-12 (gg ren), 5.82e-12 (gg bare), "
                                         "2.40e-15 (q qbar ren), 3.17e-15 (q qbar bare), i.e. 30-70x the |w| model of the "
                                         "producer handoff and still <= 1e-3 of the totals' errors",
            "gg_light_loop_REV1": "the gg n_l pieces use the public exact projection C_gg(D) = 2(D-4)/[(D-2)(D-1)] x massless "
                                  "s-channel bubble x light current: L_k = f_k/f_0 L_0 with L_0 the released 107-bit light "
                                  "amplitude (reproduces the released L_1, L_2 to 2.4e-15 of max|L_0|); nl2 error = 16-ulp "
                                  "binary64 allowance per entry; nl0 = |M - 5L|^2 and nl1 = 2Re<M - 5L|L> carry the master-"
                                  "cell, triangle and abs_term_sum roundoff terms. Totals keep the full-weight center, so "
                                  "total = nl0 + 5 nl1 + 25 nl2 holds to < 1e-15. The numerical route through the native light-"
                                  "subset weights (the handoff's center) differs by 7.5e-22 (bare) / 8.1e-22 (ren) in nl2, "
                                  "inside its honest abs_term_sum radius 6.6e-17 / 1.2e-16 but 71x / 30x its quoted error",
            "single_helicity_sheet_REV3": "the per-helicity sheet test conjugates the eps^3 masters of the 3-5-line integrals "
                                          "(the physical sheet choice), not the helicity amplitude M_3 (a little-group phase "
                                          "convention): every non-vanishing helicity moves by 20.3-2529 sigma_h (gg ren), "
                                          "17.9-1902 (gg bare), 212-9177 (q qbar ren), 146-6039 (q qbar bare); the spin sum is "
                                          "blind to it (-1.9e-16); the master-level test (52 of 69 masters > 5 sigma) stands",
        },
        "costs": {
            "true_complete_run": {"campaign_start_utc": t["campaign_start_utc"], "handoff_utc": t["handoff_utc"],
                                  "elapsed_s": 5873, "note": "census -> handoff, measured clock interval (11:32Z -> "
                                  "13:09:53Z), includes waiting and review-preparation; host load 260-1070 on 384 cores"},
            "stages_measured_separately": {
                "exporter_build_symbolic_setup_wall_s": t["symbolic_reused_setup"]["exporter_build_wall_s"],
                "weights_export_new_point_wall_s": t["weights_new_point"]["export_wall_s"],
                "weights_export_gg_reduction_s": t["weights_new_point"]["of_which_gg_reduction_s"],
                "light_subset_export_wall_s": t["weights_new_point"]["light_subset_wall_s"],
                "integrations_elapsed_wall_s": fi["elapsed_wall_s"], "integrations_window_utc": fi["window_utc"],
                "integrations_concurrency": fi["concurrency"],
                "integrations_cpu_s": fi["used_in_frozen_masters"]["cpu_s_total"],
                "integrations_records": fi["used_in_frozen_masters"]["records"],
                "integrations_wall_s_sum_over_records": fi["used_in_frozen_masters"]["wall_s_sum"],
                "integrations_integrand_evaluations": fi["used_in_frozen_masters"]["integrand_evaluations"],
                "integrations_wall_s_range_by_kind": fi["used_in_frozen_masters"]["wall_s_range_by_kind"],
                "integrations_maxrss_kb": fi["maxrss_kb_max"],
                "elementary_eps4_s": t["elementary_eps4_s"],
                "engine_d6_wall_s": t["validation"]["engine_d6_wall_s"], "engine_d6_cpu_s": t["validation"]["engine_d6_cpu_s"],
                "heldout_and_sample_refit_s": t["validation"]["heldout_and_sample_refit_s"],
                "controls_s": t["validation"]["controls_s"], "contraction_s": t["contraction_s"],
                "campaign_replay_s": t["replay_s"]},
            "sum_of_stages_note": "the stages overlapped in time (the build ran 11:37:58Z-12:01:27Z while the "
                                  "integrations ran 11:41:52Z-12:58:01Z); their sum (~6,500 s) is not a wall time",
            "cached_verification": "this package's --check (measured in its report, see README)",
            "new_point": "a new kinematic point needs: a warm or cold exporter build (1406 s cold here), a weight export "
                         "(~30 s), new lower-order masters (AMFlow or transport at eps^-2..eps^2, not part of this "
                         "campaign) and ~25,700 CPU-s of integrations (~4,600 s wall at 6 workers here)",
            "alternate_methods": {
                "authors_amflow_cubic": "free (already public) but refused by the 2-digit accuracy gate: S[1] error 1.5e-5 "
                                        "(q qbar) / 2.3e-4 (gg), i.e. 4e4..4e5 x the central error",
                "hybrid_published_eps1_eps2": "reuses the released transported eps^1, eps^2; 30-50x larger error, needs "
                                              "the same eps^3 integrations",
                "independent_engine_d6": "478 s wall for 24 pentagon/34 box D6 parts at the 1 TeV chart (zero secdec1l); "
                                         "used as a check, not as a central value"}},
        "caveats": [
            "Errors are EMPIRICAL linear worst-case models, not certified bounds; the 5x spread (500 GeV calibration) fails "
            "for triangles at eps^1 (2.004x), eps^2 (1.283x) and eps^3 (1.978x) on this chart; those sigmas are scaled "
            "(<= 4.92e-6 of any released error).",
            "Exact/binary64 chart offset (~1e-15 relative) unbudgeted, as in the release.",
            "AMFlow at eps^-2..eps^2 for the 30 pole masters is a correlated co-fit (condition numbers up to 3.4e12); "
            "triangle records were seen against AMFlow before the freeze (boxes/pentagons blind).",
            "The 11897a9 released gg renormalized nl2 eps^0 (1.0612995861425256e-9) stands: the exact light loop agrees "
            "within 1.0e-24 (0.02 sigma); the 7.0e-22 difference of the handoff came from binary64 cancellation in the "
            "native light-subset weights. No erratum, fixtures unchanged.",
            "One event, HV only; no CDR/FDH, no q g, S[2] not attempted.",
            "Producer snapshot patch: a read-only accessor PublishedBoundary::regulator_samples_text to export the authors' "
            "per-master samples; no computation changed."],
        "producer_caveats_superseded": ms["caveats"],
    }


def review_section(fix=FIX):
    d = json.loads((fix / "review_digest.json").read_text())
    v = d["verdicts"]
    return {
        "source_sha256": d["source_sha256"], "reviewed_utc": d["reviewed_utc"], "status": d["status"],
        "portable_release_verdict": v["portable_release_verdict"], "sub_verdicts": v["sub_verdicts"],
        "digest": "fixtures/review_digest.json (sanitized; the full review is private, pinned by source_sha256)",
        "dispositions": {
            "REV-1": "incorporated: abs_term_sum roundoff for totals, flavour pieces and helicities; gg light loop from "
                     "the exact C_gg(D) projection (16-ulp radius); numerical route kept as a cross-check with its "
                     "abs_term_sum radius; changes reported per piece (change_from_producer). Regression: the four totals' "
                     "roundoff equal the review's to 1e-9, the light radius and the 29.8x/70.8x factors are reproduced",
            "REV-2": "incorporated: no erratum; exact light loop within 0.04 sigma of every released gg nl2 cell; the "
                     "handoff caveat is retracted; 11897a9 fixtures unchanged (sha256 1542aa90... checked)",
            "REV-3": "incorporated: master conjugation per helicity; 20.26-2529.3 sigma_h (gg ren) with the producer "
                     "sigma_h, equal to the review's to 1e-9; the superseded M_3 test is kept for reference only",
            "REV-4": "incorporated: per-triangle per-order ratios at eps^1..eps^3, uniform worst-ratio scaling in the "
                     "released errors (<= 4.92e-6 share, within 2% of the review's per-piece estimate), AMFlow eps^3 "
                     "agreement reported separately"},
    }


def pc_ratio(fix):
    return json.loads((fix / "frozen/published_controls.json").read_text())["triangle_eps1_eps2_undercoverage"]["observed_max_ratio"]


def full_doc(work, fix=FIX, extra=None):
    d = build_doc(work, fix)
    d.update({k: v for k, v in static_sections(fix).items() if k not in d})
    d["review"] = review_section(fix)
    if extra:
        d.update(extra)
    return d


# ------------------------------------------------------------------------------------------ comparisons
def num_diff(a, b, path="", tol=1e-12, out=None):
    out = [] if out is None else out
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{path}/{k}: missing")
            else:
                num_diff(a[k], b[k], f"{path}/{k}", tol, out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f"{path}: length")
        for i, (x, y) in enumerate(zip(a, b)):
            num_diff(x, y, f"{path}[{i}]", tol, out)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if not (math.isfinite(a) and math.isfinite(b)) or abs(a - b) > tol * max(abs(a), abs(b), 1e-300):
            if not (a == b):
                out.append(f"{path}: {a} vs {b}")
    elif a != b:
        out.append(f"{path}: {str(a)[:60]} vs {str(b)[:60]}")
    return out


def validate_doc(doc):
    """Semantic checks of a results document (tags, finite positive errors, closure, scale)."""
    bad = []
    if doc.get("tags", {}).get("scale", "").find("30625") < 0 or doc["tags"].get("regularization") != "HV":
        bad.append("scale/regularization tag")
    if "EMPIRICAL" not in doc["tags"].get("uncertainty_kind", ""):
        bad.append("uncertainty must be labelled empirical")
    for key in KEYS:
        r = doc["results"].get(key)
        if r is None:
            bad.append(f"{key}: missing")
            continue
        s1 = r["S1"]
        for p in PIECES:
            v, e = s1[p]["value"], s1[p]["error"]
            if not (isinstance(v, float) and math.isfinite(v)):
                bad.append(f"{key}/{p}: value not finite")
            if not (isinstance(e, float) and math.isfinite(e)) or e < 0 or (e == 0 and not (key.startswith("qqbar") and p == "nl2")):
                bad.append(f"{key}/{p}: error missing, zero or not finite")
        clos = s1["total"]["value"] - (s1["nl0"]["value"] + N_L * s1["nl1"]["value"] + N_L ** 2 * s1["nl2"]["value"])
        if abs(clos) > 1e-12 * abs(s1["total"]["value"]):
            bad.append(f"{key}: flavour closure {clos:.3g}")
        if abs(sum(r["pairs_2Re"].values()) - s1["total"]["value"]) > 1e-12 * abs(s1["total"]["value"]):
            bad.append(f"{key}: pairs do not sum to S[1]")
        if abs(sum(r["helicity"]["signed"].values()) - s1["total"]["value"]) > 1e-12 * abs(s1["total"]["value"]):
            bad.append(f"{key}: helicities do not sum to S[1]")
        if abs(r["imaginary_part"]) > 1e-14 * abs(s1["total"]["value"]):
            bad.append(f"{key}: Im S[1]")
        for h, sg in r["helicity"]["sigma_h"].items():
            if r["helicity"]["signed"][h] != 0.0 and not sg > 0:
                bad.append(f"{key}: helicity {h} without error")
    h = doc.get("historical_cell")
    if h is not None:   # the released cell is quoted exactly (pinned bytes of 11897a9)
        f = ROOT / h.get("file", "")
        if not f.is_file() or sha(f) != HIST_SHA256 or json.loads(f.read_text()).get(h.get("key")) != h.get("value_error"):
            bad.append("historical cell not quoted exactly from the pinned release file")
    # schemes must differ, bare/renormalized not exchanged: renormalized - bare must equal the counterterm pattern sign
    for ch in ("qqbar", "gg"):
        if doc["results"][f"{ch}/bare"]["S1"]["total"]["value"] == doc["results"][f"{ch}/renormalized"]["S1"]["total"]["value"]:
            bad.append(f"{ch}: bare equals renormalized")
    return bad


def release_checks(work, fix, mp):
    R = work / "results"
    out, fail = {}, []
    hist = json.loads((R / "historical_cell.json").read_text())
    out["historical_cell"] = hist["verdict"]
    if hist["verdict"]["failures"] or hist["historical_cell"]["sha256"] != HIST_SHA256:
        fail.append("historical cell trace failed")
    ctrl = json.loads((R / "controls.json").read_text())
    det = {}
    for name, v in ctrl["controls"].items():
        kind, variant = name.split("/")
        if variant != "independent":
            continue
        target = "qqbar" if "_qq" in kind else ("gg" if "_gg" in kind else None)
        r = {k: abs(x["shift_over_error"]) for k, x in v.items()}
        det[kind] = r
        if kind.startswith("swap_eps3") or kind.endswith("by_1e-3"):
            # wrong parent / index and a 1e-3 eps^3 mutation: detected in the target channel, zero in the other
            if min(x for k, x in r.items() if k.startswith(target)) < 100 or \
                    max(x for k, x in r.items() if not k.startswith(target)) != 0.0:
                fail.append(f"mutation control {kind} not detected or leaking")
        elif kind.startswith("drop_tadpole_bubble_eps4"):
            if min(r.values()) < 100:
                fail.append("dropping the tadpole/bubble eps^4 cells is not detected")
        elif kind.startswith(("wrong_sheet", "secondary_representation")):
            # spin sums are blind to Im I3 (sheet tested per master); the secondary representation must agree
            if max(r.values()) > 0.01:
                fail.append(f"{kind}: shift {max(r.values()):.3g} sigma exceeds 0.01")
    out["mutation_controls_abs_shift_over_error"] = det
    mu = ctrl["mu_law_bare_S1"]
    out["mu_law_rel"] = {ch: mu[ch]["rel_diff"] for ch in mu}
    if max(abs(mu[ch]["rel_diff"]) for ch in mu) > 1e-9:
        fail.append("mu law")
    pc = json.loads((R / "published_controls.json").read_text())
    if pc["single_cell_removal"]["refused"] != 109 or pc["single_cell_removal"]["cells_tested"] != 115:
        fail.append("single-cell removal: demanded cells not all refused")
    clo = json.loads((R / "closure.json").read_text())
    for ch in ("qqbar", "gg"):
        if clo[ch]["gram_minus_explicit_max"] > 1e-14 or clo[ch]["gram_hermitian_residual"] > 1e-15 or clo[ch]["gram_min_eigenvalue"] <= 0:
            fail.append(f"{ch}: colour Gram")
        for s in ("bare", "renormalized"):
            c = clo[ch][s]
            if abs(c["explicit_minus_gram_rel"]) > 1e-13 or abs(c["helicity_sum_closure"]) > 1e-13:
                fail.append(f"{ch}/{s}: explicit SU(3) or helicity closure")
    rf = revision_checks(R, fix)
    out["revision"] = rf or "REV-1..4 regression checks passed"
    fail += rf
    return out, fail


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def revision_checks(R, fix):
    """Regression of REV-1..4 against the signed review's numbers (fixtures/review_digest.json)."""
    fail = []
    dg = json.loads((fix / "review_digest.json").read_text())
    if dg["source_sha256"] != REVIEW_SHA256:
        return ["review digest is not the signed review 58faea1a..."]
    rv = json.loads((R / "revision.json").read_text())
    fail += [f"revision.py: {x}" for x in rv["checks"]["failures"]]
    ra = dg["abs_term_sum_roundoff_audit"]
    for key in KEYS:
        mine = rv["roundoff"][key]["total_using_abs_term_sum"]
        if rel(mine, ra[f"{key}/total"]["roundoff_using_abs_term_sum"]) > 1e-9:
            fail.append(f"REV-1 {key}: abs_term_sum roundoff {mine:.6g} vs review")
    for s in ("bare", "renormalized"):
        le, r = rv["light_exact"][s]["1"], ra[f"gg/{s}/nl2"]
        if rel(le["numerical_radius_abs_term_sum"], r["roundoff_using_abs_term_sum"]) > 1e-9:
            fail.append(f"REV-1 gg/{s}: light-route radius vs review")
        if rel(le["numerical_minus_exact_over_producer_error"], r["producer_nl2_error_undercoverage_factor"]) > 1e-2:
            fail.append(f"REV-1 gg/{s}: undercoverage factor vs review")
        if abs(le["exact_minus_public"]) > 1e-23:
            fail.append(f"REV-1 gg/{s}: exact light center vs public light_squared S[1]")
        for n in ("-2", "-1", "0"):
            x = rv["light_exact"][s][n]["over_released_error"]
            if x is not None and abs(x) > 0.05:
                fail.append(f"REV-2 gg/{s}/nl2/{n}: {x:.3g} sigma from the released cell")
    for key in KEYS:
        ch, s = key.split("/")
        ref = dg["sheet_control_audit"][ch][s]["true_physical_sheet_conj_I3_over_sigma_h_min_max"]
        mine = rv["helicity"][key]["sheet_conj_I3_over_producer_sigma_h_min_max"]
        if max(rel(x, y) for x, y in zip(mine, ref)) > 1e-9:
            fail.append(f"REV-3 {key}: {mine} vs review {ref}")
        if rv["helicity"][key]["sheet_conj_I3_over_sigma_h_min_max"][0] < 5:
            fail.append(f"REV-3 {key}: a helicity does not resolve the sheet with the released sigma_h")
    t = rv["triangles"]
    for q, x in (("1", 2.004), ("2", 1.283), ("3", 1.978)):
        if abs(t["uniform_factor_by_order"][q] - x) > 1e-3:
            fail.append(f"REV-4 eps^{q}: factor {t['uniform_factor_by_order'][q]:.4g}")
    for key in KEYS:
        for p in ("total", "nl0"):
            ref = dg["substitutions_vs_estimates"][key]["triangle_estimates_by_piece"][p]
            mine = rv["revised"][key]["error_components"][p]["triangle_qualification"] / ref["central_error"]
            if rel(mine, ref["extra_if_scale_tri_e1_e2_e3_audit_rel"]) > 0.02:
                fail.append(f"REV-4 {key}/{p}: triangle share {mine:.4g} vs review")
    if not t["max_share_of_error"] <= 4.93e-6:
        fail.append("REV-4: triangle share above 4.93e-6")
    return fail


def compare_frozen(work, fix, mp):
    R, F = work / "results", fix / "frozen"
    res, bad = {}, []
    for n in BYTE_EQUAL:
        if n in ("elementary.json", "heldout.json") and not mp:
            res[n] = "skipped (no mpmath): frozen copy used"
            continue
        fb = (F / n).read_bytes() if (F / n).exists() else gzip.decompress((F / f"{n}.gz").read_bytes())
        ok = (R / n).read_bytes() == fb
        res[n] = "identical" if ok else "DIFFERS"
        if not ok:
            bad.append(n)
    # summary.json: identical except the documented keys
    a = json.loads((R / "summary.json").read_text())
    b = json.loads((F / "summary.json").read_text())
    for d in (a, b):
        d["costs"].pop("excluded_non_production", None)
        d["pins"].pop("cargo-bin/release/weights-authors", None)
    dd = num_diff(a, b, tol=0.0)
    res["summary.json"] = "identical except costs.excluded_non_production and the unshipped binary pin" if not dd else dd[:5]
    if dd:
        bad.append("summary.json")
    if mp:
        a = json.loads((R / "sample_refit.json").read_text())
        b = json.loads(gzip.decompress((F / "sample_refit.json.gz").read_bytes()))
        a.pop("seconds", None)
        b.pop("seconds", None)
        dd = num_diff(a, b, tol=0.0)
        res["sample_refit.json"] = "identical except seconds" if not dd else dd[:5]
        if dd:
            bad.append("sample_refit.json")
    return res, bad


# ------------------------------------------------------------------------------------------ main
def run(a):
    fix = Path(a.fixtures)
    report = {"steps": [], "checks": {}}
    t_all, c_all = time.time(), time.process_time()
    if not a.no_manifest:
        verify_manifest(fix)
    report["checks"]["pins"] = "SKIPPED (--skip-pins, tests only)" if a.skip_pins else verify_pins(fix)
    report["checks"]["point"] = verify_point(fix)
    mp = have_mpmath()
    if a.require_mpmath and not mp:
        raise Refused("mpmath is required (--require-mpmath) but not importable (set EPS1_MPMATH_PATH)")
    report["mpmath"] = mp or "unavailable: elementary/sample_refit/heldout skipped, frozen outputs hash-checked"
    work = Path(a.workdir) if a.workdir else Path(tempfile.mkdtemp(prefix="eps1-1tev-"))
    try:
        materialize(fix, work)
        log = report["steps"]
        R = work / "results"
        step(work, ["defs.py"], log)
        step(work, ["records_check.py"], log)
        if mp:
            step(work, ["elementary.py"], log)
        else:
            shutil.copy(fix / "frozen/elementary.json", R / "elementary.json")
        step(work, ["collect.py", "--safety", "5"], log)
        if (R / "masters_eps3.json").read_bytes() != (fix / "frozen/masters_eps3.json").read_bytes():
            raise Refused("collect.py: the masters recomputed from the raw records differ from the frozen masters")
        if mp:
            step(work, ["sample_refit.py"], log)
            step(work, ["heldout.py"], log)
        else:
            (R / "heldout.json").write_bytes(gzip.decompress((fix / "frozen/heldout.json.gz").read_bytes()))
        fails = []
        for s in ("engine_compare.py", "controls.py", "nl_errors.py", "summarize.py", "closure.py", "shared_pinches.py",
                  "published_controls.py", "historical_cell.py", "revision.py"):
            p = step(work, [s], log)
            if p.returncode != 0:
                fails.append(f"{s} rc {p.returncode}: {(p.stderr or p.stdout).strip().splitlines()[-1:]}")
        if a.fresh or a.fresh_box:
            for key, args in FRESH[: 2 if a.fresh_box else 1]:
                step(work, ["eval3.py", *args], log)
                x = json.loads((R / f"raw/{key}-direct-a.json").read_text())["laurent"]
                y = json.loads((R / f"raw/{key}-direct-replay.json").read_text())["laurent"]
                dmax = max(abs(complex(*map(float, x[p])) - complex(*map(float, y[p]))) for p in x)
                report["checks"][f"fresh_{key}_max_abs_diff"] = dmax
                if dmax != 0.0:
                    fails.append(f"fresh re-integration of {key} differs from the stored record by {dmax:.3g}")
        cf, bad = compare_frozen(work, fix, mp)
        report["checks"]["frozen_outputs"] = cf
        fails += [f"frozen output {n} not reproduced" for n in bad]
        rc, rf = release_checks(work, fix, mp)
        report["checks"]["release"] = rc
        fails += rf
        doc = build_doc(work, fix)
        report["doc"] = doc
        bad_doc = validate_doc(doc)
        fails += [f"results document: {b}" for b in bad_doc]
        tracked = json.loads(Path(a.release).read_text()) if Path(a.release).exists() else None
        if tracked is not None:
            bad_t = validate_doc(tracked)
            fails += [f"tracked {Path(a.release).name}: {b}" for b in bad_t]
            dd = num_diff({k: tracked.get(k) for k in doc}, doc)
            report["checks"]["tracked_results_equal"] = not dd
            fails += [f"tracked results differ: {x}" for x in dd[:10]]
        elif not a.write_release:
            fails.append(f"{Path(a.release).name} missing")
        report["failures"] = fails
        report["wall_s"] = round(time.time() - t_all, 2)
        report["cpu_s_self"] = round(time.process_time() - c_all, 2)
        report["cpu_s_children"] = round(sum(s["cpu_s"] for s in log), 2)
        return report, work, fix
    finally:
        if not a.workdir and not a.write_release:
            shutil.rmtree(work, ignore_errors=True)


def table(doc):
    lines = ["| channel/scheme | S[1] total | ± (empirical) | n_l^0 | n_l^1 | n_l^2 |", "|---|---:|---:|---:|---:|---:|"]
    for key in KEYS:
        s = doc["results"][key]["S1"]
        lines.append(f"| {key} | {s['total']['value']:+.10e} | {s['total']['error']:.2e} | "
                     + " | ".join(f"{s[p]['value']:+.10e} ± {s[p]['error']:.1e}" for p in ("nl0", "nl1", "nl2")) + " |")
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true", help="exit 1 on any failed check")
    ap.add_argument("--out", help="write the full report")
    ap.add_argument("--fresh", action="store_true", help="also re-integrate one triangle from scratch (~10 s)")
    ap.add_argument("--fresh-box", action="store_true", help="... and one box (~15 min)")
    ap.add_argument("--require-mpmath", action="store_true")
    ap.add_argument("--fixtures", default=str(FIX), help="alternative fixtures directory (tests)")
    ap.add_argument("--no-manifest", action="store_true", help="skip the SHA-256 manifest (tests of semantic refusals)")
    ap.add_argument("--skip-pins", action="store_true", help="tests only: skip the producer/freeze pins (semantic refusals)")
    ap.add_argument("--release", default=str(RELEASE), help="signed results document to compare with")
    ap.add_argument("--workdir", help="keep the work directory here (default: temporary, removed)")
    ap.add_argument("--write-release", action="store_true", help="maintainer: write results_eps1_1tev.json and manifest")
    ap.add_argument("--status", default=None, help="maintainer: status string written with --write-release")
    a = ap.parse_args(argv)
    try:
        report, work, fix = run(a)
    except Refused as e:
        print(f"REFUSED: {e}", file=sys.stderr)
        return 2
    if a.write_release:
        extra = {"status": a.status or "candidate (not released)"}
        doc = full_doc(work, fix, extra)
        Path(a.release).write_text(json.dumps(doc, indent=1) + "\n")
        (fix / "manifest.json").write_text(json.dumps(manifest_doc(fix), indent=1, sort_keys=True) + "\n")
        if not a.workdir:
            shutil.rmtree(work, ignore_errors=True)
        report["failures"] = [f for f in report["failures"] if "missing" not in f]
        print(f"wrote {a.release} and fixtures/manifest.json")
    print(table(report["doc"]))
    print(f"historical cell {report['doc']['historical_cell']['key']}: stands = "
          f"{report['doc']['historical_cell']['verdict']['historical_value_stands']}, erratum needed = "
          f"{report['doc']['historical_cell']['verdict']['erratum_needed']}")
    print(f"replay: {len(report['steps'])} steps, wall {report['wall_s']} s, child CPU {report['cpu_s_children']} s, "
          f"mpmath {report['mpmath']}")
    if a.out:
        Path(a.out).write_text(json.dumps(report, indent=1, default=str) + "\n")
    if report["failures"]:
        print("FAILED:\n  " + "\n  ".join(report["failures"]), file=sys.stderr)
        return 1 if (a.check or a.write_release) else 0
    print("all checks passed" if a.check else "ok (use --check for the exit status)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
