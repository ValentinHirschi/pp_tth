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
    "examples/one_loop_squared_eps1_weights.rs", "examples/support/full_comparison.rs"]
PACKAGE_FILES = ["README.md", "paths.py", "defs.py", "elementary.py", "eval3.py", "collect.py", "square.py",
                 "assemble_square.py", "controls.py", "summarize.py", "helicity.py", "records_check.py", "release_eps1.py",
                 "archive_eps1.py", "regen_weights.sh", "launch.sh", "jobs-1.txt", "jobs-2.txt", "jobs-3.txt",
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
            "the cell error; no correlations",
    "new_cells": "3-5-line masters at eps^1, eps^2, eps^3: empirical 5 x |primary - secondary| between two "
                 "representations computed with the same evaluator (secdec1l.py, P_HI = 3); common-mode errors of "
                 "the evaluator, of shared pinch integrals and of the shared definitions are not covered by the spread",
    "calibration": "the factor 5 was chosen after comparing with independent lower-order references (OneLOop "
                   "eps^-2..eps^0, release transport eps^1, eps^2): largest realized/allowed ratio 0.83; a factor 2 "
                   "fails (2.04). There is no independent reference at eps^3.",
    "other_cells": "tadpole/bubble eps^4: 1e-10 max(1,|I|) (own quadrature, agrees with the exact table to 1e-11 "
                   "at eps^3); eps^-2..eps^0: OneLOop error column; tadpole/bubble eps^1..eps^3: exact-table error",
    "not_in_budget": ["binary64 / exact-decimal chart offset (<= 3.55e-16 relative per coordinate, a chart shift, "
                      "not a numerical error; at lower orders it produced <= 4.1e-15 scaled master differences)",
                      "correlations between cells", "systematics shared by both representations (same evaluator)"],
}


def derive_release(work):
    R = work / "results"
    summ = json.loads((R / "summary.json").read_text())
    hel = json.loads((R / "helicity.json").read_text())
    ctrl = json.loads((R / "controls.json").read_text())
    m3 = json.loads((R / "masters_eps3.json").read_text())
    res = {}
    for k in KEYS:
        s = summ["S1"][k]
        ip = s["independent_positive"]
        d = s["decomposition_independent"]
        res[k] = {
            "S1_total_nl5": ip["total"], "nl0": ip["nl0"], "nl1": ip["nl1"], "nl2": ip["nl2"],
            "physical_sum_check": ip["nl0"] + N_L * ip["nl1"] + N_L ** 2 * ip["nl2"],
            "error_linear_estimated": s["independent_positive_error_linear"],
            "error_by_master_power": s["independent_positive_error_by_master_power"],
            "pairs": summ["pairs"][k], "r": d["r"], "V3": d["V_3"], "r_Re_V3": d["r_Re_V3"],
            "decomposition_identity_residual": d["identity_residual"], "imaginary_part": s["imaginary_part"],
            "flavour_closure": s["flavour_closure"],
            "hybrid_variant": {"total": s["hybrid_release_inputs"]["total"],
                               "error_linear_estimated": s["hybrid_release_inputs_error_linear"],
                               "pieces": s["hybrid_release_inputs"]},
            "helicity": [{x: h[x] for x in ("helicity", "S1", "error_linear", "error_by_master_power",
                                            "largest_cells", "wrong_sheet_eps3_shift",
                                            "wrong_sheet_shift_over_helicity_error")}
                         for h in hel["channels"][k]["helicities"]],
            "helicity_wrong_sheet": {x: hel["channels"][k][x] for x in (
                "nonvanishing_helicities", "wrong_sheet_spin_sum_shift", "wrong_sheet_min_abs_shift_over_helicity_error",
                "wrong_sheet_max_abs_shift_over_helicity_error")},
        }
    return {
        "schema": "one_loop_squared.eps1_500gev.results/1",
        "status": "candidate: values replayed from the frozen private campaign; public numerical release is "
                  "conditional on the independent physics review (see README)",
        "tags": TAGS, "error_scope": ERROR_SCOPE,
        "central_variant": "independent_positive: OneLOop eps^-2..0 (as released) + this campaign's direct "
                           "physical-sheet eps^1, eps^2, eps^3 for all 69 distinct 3-5-line masters + exact "
                           "tadpole/bubble eps^1..eps^4; native depth-5 IBP weights",
        "cross_variant": "hybrid: released transported eps^1, eps^2 + the same eps^3 (error dominated by the "
                         "conditional transport error at eps^2)",
        "results": res,
        "calibration_max_ratio_by_power": {q: c["max_ratio"] for q, c in m3["calibration"].items()},
        "controls": {"mu_law_bare_S1": ctrl["mu_law_bare_S1"], "hybrid_minus_independent": ctrl["hybrid_minus_independent"],
                     "shift_over_error": {n: {k: v["shift_over_error"] for k, v in row.items()}
                                          for n, row in ctrl["controls"].items() if n.endswith("/independent")}},
    }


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
    step(work, [HERE / "elementary.py"], log)
    el, el0 = json.loads((R / "elementary.json").read_text()), json.loads((fix / "elementary.json").read_text())
    if compare_docs(el, el0, "elementary", [], rel=1e-13):
        fails.append("elementary.json differs from the frozen tadpole/bubble table")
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
    doc = derive_release(work)
    check_release_doc(doc, fails)
    tracked = None
    if release_path is not None and Path(release_path).exists():
        tracked = json.loads(Path(release_path).read_text())
        try:
            check_release_doc(tracked, fails)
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
