"""provenance.json of the package (hashes of every package file, private sources, commands)."""
import hashlib, json, sys, subprocess
from pathlib import Path
HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
ROOT = HERE.parents[3]
PKG = Path(sys.argv[1]).resolve()
W = ROOT / "checks/native-campaign/post-maintenance-20261209T0909Z"
PROD = ROOT / "checks/native-campaign/gg-closed-higgs-92-open-top-20261209-ciLKga4D"
REV = W / "gg-closed-higgs-open-top-eight-independent-R9vK4mTz"
h = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
rel = lambda p: str(Path(p).resolve().relative_to(ROOT))
files = {str(p.relative_to(PKG)): h(p) for p in sorted(PKG.rglob("*")) if p.is_file() and p.name != "provenance.json" and "__pycache__" not in p.parts}
cmds = []
for l in (CAMP / "logs/timings.jsonl").read_text().splitlines():
    d = json.loads(l)
    cmds.append({"label": d["label"], "argv": ["python", *d["cmd"][1:]], "exit": d["exit"], "utc": d["utc"]})
sys.path.insert(0, str(PKG))
import verify as V
prov = {
    "package": "benchmarks/gg-closed-higgs-open-top-self-energy",
    "files_sha256": files,
    "runtime_inputs_public": {"commit_bytes_verified": "2268296", "raw_sha256": V.PUBLIC},
    "producer": {"milestone": rel(W / "milestones/gg-closed-higgs-92-open-top-current.json"), "sha256": h(W / "milestones/gg-closed-higgs-92-open-top-current.json"),
                 "campaign": rel(PROD), "run_se.py_sha256": h(PROD / "scripts/run_se.py"), "status": "private freeze, immutable, not republished; measured in before_after/shift_from_original"},
    "review": {"milestone": rel(W / "milestones/gg-closed-higgs-open-top-eight-independent.json"), "sha256": V.REVIEW_SHA256,
               "blind_predictions_sha256": V.BLIND_SHA256, "evidence_dir": rel(REV)},
    "corrected_campaign": {"dir": rel(CAMP), "python": (CAMP / "PYTHON.txt").read_text().strip(), "mpmath": "1.4.1", "numpy": "2.5.1",
                           "driver": {"path": rel(CAMP / "scripts/run_se_exact.py"), "sha256": h(CAMP / "scripts/run_se_exact.py"),
                                      "derived_from": rel(PROD / "scripts/run_se.py") + " (imported read-only)"},
                           "scripts_sha256": {p.name: h(p) for p in sorted((CAMP / "scripts").glob("*.py")) if p.name != "make_provenance.py"} | {p.name: h(p) for p in sorted((CAMP / "scripts").glob("*.sh"))},
                           "commands": cmds,
                           "results_sha256": {p.name: h(p) for p in sorted((CAMP / "results").glob("*.json"))}},
    "fixture_pins": json.loads((PKG / "fixtures/pins.json").read_text()),
    "note": "provenance/ holds copies of the scripts above for audit; they need the private producer tree and mpmath/numpy and are not runtime inputs of verify.py",
}
(PKG / "provenance.json").write_text(json.dumps(prov, indent=1, sort_keys=True) + "\n")
print(len(files), "package files;", len(cmds), "commands")
