"""Build the portable fixtures of benchmarks/gg-closed-higgs-open-top-self-energy from the corrected runs (results/*.json),
the frozen producer campaign and the independent review evidence.  Provenance only: verify.py never runs this.
Usage: python -B build_fixture.py PACKAGE_DIR"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
ROOT = HERE.parents[3]
PROD = ROOT / "checks/native-campaign/gg-closed-higgs-92-open-top-20261209-ciLKga4D"
W = ROOT / "checks/native-campaign/post-maintenance-20261209T0909Z"
REV = W / "gg-closed-higgs-open-top-eight-independent-R9vK4mTz"
PKG = Path(sys.argv[1]).resolve()


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def gz_write(path, obj):
    raw = json.dumps(obj, indent=0, sort_keys=True).encode()
    path.write_bytes(gzip.compress(raw, mtime=0, compresslevel=9))
    return hashlib.sha256(raw).hexdigest()


FULL = {"archived-mt-exact-closure-n72", "authors1TeV-mt-exact-closure-n72", "sqrt750-mt-exact-closure-n72"}
# n40 baselines kept only where they document the original (lstsq) and the colour-only shift; all else at n = 72
KEEP = FULL | {f"{E}-{v}" for E in ("archived", "authors1TeV", "sqrt750") for v in (
    "mt-lstsq-json", "mt-exact-json", "mt-exact-closure-n56", "mt-exact-closure-n72-dps40", "mt-exact-json-n72",
    "mt-exact-json-dec-n72", "mt-exact-jsonfull-dec-n72", "mu1-exact-closure-n72", "mt-exact-closure-n72-reftop", "mt-exact-closure-n88")}
GRAM_B64 = json.loads((CAMP / "results/gram_b64.json").read_text())
runs, run_src = {}, {}
for p in sorted((CAMP / "results").glob("*.json")):
    d = json.loads(p.read_text())
    if not isinstance(d, dict) or d.get("schema") != "class-A-exact-colour-run-v1":
        continue
    lab = p.stem
    if lab not in KEEP:
        continue
    run_src[lab] = {"file": str(p.relative_to(ROOT)), "sha256": sha(p)}
    keep = {k: d[k] for k in ("point", "mom", "p5", "colour", "mu2", "mu2_arg", "mt", "n", "dps", "ref_top", "invariants",
                              "p5_residual", "p3sq_minus_mt2", "p4sq_minus_mt2", "p5sq", "gram_exact", "helicities",
                              "born", "se", "checks", "born_sum", "timing_seconds")}
    keep["gram_b64"] = GRAM_B64
    keep["graphs"] = {}
    for nm, g in d["graphs"].items():
        gg = {k: g[k] for k in ("id", "closed_top_externals", "dressed_flow", "dressed_p2", "colour_full_exact",
                                "colour_parent_exact", "colour_full_lstsq", "colour_parent_lstsq", "raw_helicity",
                                "exp_helicity", "parent_raw")}
        if lab in FULL:
            gg["kappa"] = {k: v for k, v in g["kappa"].items() if k.endswith("|raw")}
            gg["bc_full"] = g["bc_full"]
        keep["graphs"][nm] = gg
    runs[lab] = keep
fx = PKG / "fixtures"
fx.mkdir(exist_ok=True)
pins = {"runs_json_sha256": gz_write(fx / "runs.json.gz", {"schema": "classA-runs-v1", "runs": runs}), "run_sources": run_src}
# frozen producer (before): per-helicity binary64 values, subset 20-digit values and the quoted uncertainty model
orig = {"production": {}, "summary_points": {}, "variations": {}}
for f in sorted((PROD / "results/production").glob("*.json")) + sorted((PROD / "results/variations").glob("*.json")):
    d = json.loads(f.read_text())
    key = "production" if f.parent.name == "production" else "variations"
    orig[key][f.stem] = {"graphs": {nm: {"helicity_raw": [h["complex"] for h in g["helicity_raw"]],
                                         "helicity_exp": [h["complex"] for h in g["helicity_exp"]],
                                         "raw": g["raw"], "exp": g["exp"]} for nm, g in d["graphs"].items()},
                         "subsets": d["subsets"], "sha256": sha(f)}
s = json.loads((PROD / "results/summary.json").read_text())
orig["summary_points"] = {k: {"subsets": v["subsets"]} for k, v in s["points"].items()}
orig["summary_uncertainty_model"] = s["uncertainty_model"]
orig["summary_sha256"] = sha(PROD / "results/summary.json")
pins["original_json_sha256"] = gz_write(fx / "original-producer.json.gz", orig)
# review evidence (verbatim bytes, gzip)
rev = fx / "review"
rev.mkdir(exist_ok=True)
pins["review"] = {}
for name, src in (("independent-review.json", W / "milestones/gg-closed-higgs-open-top-eight-independent.json"),
                  ("audit_02_symbolic_derivation.json", REV / "audit_02_symbolic_derivation.json"),
                  ("audit_03_blinded_predictions.json", REV / "audit_03_blinded_predictions.json"),
                  ("audit_05_sign_ward_and_replay.json", REV / "audit_05_sign_ward_and_replay.json"),
                  ("audit_06_newpoint_sqrt750.json", REV / "audit_06_newpoint_sqrt750.json")):
    raw = src.read_bytes()
    (rev / (name + ".gz")).write_bytes(gzip.compress(raw, mtime=0, compresslevel=9))
    pins["review"][name] = {"source": str(src.relative_to(ROOT)), "sha256": hashlib.sha256(raw).hexdigest()}
pins["producer"] = {"handoff": "checks/native-campaign/post-maintenance-20261209T0909Z/milestones/gg-closed-higgs-92-open-top-current.json",
                    "handoff_sha256": sha(W / "milestones/gg-closed-higgs-92-open-top-current.json"),
                    "manifest_sha256": sha(PROD / "MANIFEST.sha256"),
                    "run_se_sha256": sha(PROD / "scripts/run_se.py")}
pins["derived_driver_sha256"] = {p.name: sha(p) for p in sorted(HERE.glob("*.py")) + sorted(HERE.glob("*.sh"))}
(fx / "pins.json").write_text(json.dumps(pins, indent=1, sort_keys=True) + "\n")
print(json.dumps({k: v for k, v in pins.items() if k != "run_sources"}, indent=1)[:2000])
