"""Clean-archive verification of the direct T1[45,46] control.

Run on a `git archive` extraction of the release commit (or a checkout). Uses only repository-relative inputs,
runs release.py (optionally with --refreeze) and test_release.py, and writes a digest and timing receipt:

    rev=HEAD; work=$(mktemp -d); mkdir "$work/source"
    git archive "$rev" | tar -x -C "$work/source"
    python -B -I "$work/source/reduction/t1_45_46_direct/verify_archive.py" --output-dir "$work/results" --revision "$rev"
"""
import argparse
import hashlib
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def stage(cmd):
    t0 = time.perf_counter()
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    return round(time.perf_counter() - t0, 2), p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--revision", default="", help="the archived revision, recorded in the receipt")
    ap.add_argument("--refreeze", action="store_true")
    a = ap.parse_args()
    out = a.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    py = [sys.executable, "-B", "-I"]
    receipt = {"schema": "ttH-t1-45-46-direct-clean-replay-v1", "revision": a.revision,
               "source_root_is_git_checkout": (ROOT / ".git").exists(),
               "python": platform.python_version(), "stage_seconds": {}}
    for mod in ("mpmath", "numpy"):
        try:
            receipt[mod] = __import__(mod).__version__
        except ImportError:
            receipt[mod] = None
    t_all = time.perf_counter()
    cmd = py + [str(HERE / "release.py"), "--work", str(out / "work")] + (["--refreeze"] if a.refreeze else [])
    dt, p = stage(cmd)
    receipt["stage_seconds"]["release_replay"] = dt
    rep = json.loads(p.stdout) if p.stdout.strip().startswith("{") else {"result": "FAIL", "stderr": p.stderr[-2000:]}
    receipt["release"] = {k: rep.get(k) for k in ("result", "total_seconds", "stages", "stderr") if k in rep}
    dt, p = stage(py + [str(HERE / "test_release.py")])
    receipt["stage_seconds"]["tests"] = dt
    tests = json.loads(p.stdout) if p.stdout.strip().startswith("{") else {"failed": -1, "stderr": p.stderr[-2000:]}
    receipt["tests"] = {"count": tests.get("tests"), "failed": tests.get("failed"),
                        "names": sorted(tests.get("results", {}))}
    receipt["result"] = "PASS" if rep.get("result") == "PASS" and p.returncode == 0 and tests.get("failed") == 0 else "FAIL"
    receipt["stage_seconds"]["total"] = round(time.perf_counter() - t_all, 2)
    receipt["tracked_sha256"] = {
        str(f.relative_to(HERE)): sha(f) for f in sorted(HERE.rglob("*"))
        if f.is_file() and f.suffix in (".py", ".json", ".md", ".sha256") and f.name != "clean-replay.json"
    }
    (out / "clean-replay.json").write_text(json.dumps(receipt, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: receipt[k] for k in ("result", "stage_seconds")}, indent=1))
    sys.exit(0 if receipt["result"] == "PASS" else 1)


if __name__ == "__main__":
    main()
