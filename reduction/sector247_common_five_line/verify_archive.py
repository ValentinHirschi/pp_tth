"""Clean-archive verification of the common-247 five-line release.

Run on a `git archive` extraction of the release commit (or a checkout).  It uses only repository-relative inputs,
regenerates projections.json into --output-dir, compares it byte for byte with the tracked file, runs the corruption
tests, and writes a timing and digest receipt:

    rev=HEAD; work=$(mktemp -d); mkdir "$work/source"
    git archive "$rev" | tar -x -C "$work/source"
    python -B -I "$work/source/reduction/sector247_common_five_line/verify_archive.py" --output-dir "$work/results"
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


def stage(cmd, cwd):
    t0 = time.perf_counter()
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    return time.perf_counter() - t0, p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--revision", default="", help="the archived revision, recorded in the receipt")
    a = ap.parse_args()
    out = a.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    py = [sys.executable, "-B", "-I"]
    receipt = {"schema": "ttH-common247-five-line-clean-replay-v1", "revision": a.revision,
               "source_root_is_git_checkout": (ROOT / ".git").exists(),
               "python": platform.python_version(), "stage_seconds": {}}
    try:
        import mpmath
        receipt["mpmath"] = mpmath.__version__
    except ImportError:
        receipt["mpmath"] = None
    t_all = time.perf_counter()
    dt, p = stage(py + [str(HERE / "release.py"), "--output", str(out / "projections.json")], out)
    receipt["stage_seconds"]["release_replay"] = round(dt, 2)
    if p.returncode:
        receipt["result"] = "FAIL: release.py"
        receipt["stderr"] = p.stderr[-2000:]
    else:
        rep = json.loads(p.stdout)
        receipt["release_internal_stage_seconds"] = rep["stage_seconds"]
        receipt["comparisons"] = rep["comparisons"]
        same = (out / "projections.json").read_bytes() == (HERE / "projections.json").read_bytes()
        receipt["projections_byte_identical"] = same
        dt, p = stage(py + [str(HERE / "test_release.py")], out)
        receipt["stage_seconds"]["corruption_tests"] = round(dt, 2)
        tests = json.loads(p.stdout) if p.stdout.strip().startswith("{") else {"failed": -1, "stderr": p.stderr[-2000:]}
        receipt["tests"] = {"count": tests.get("tests"), "failed": tests.get("failed"),
                            "names": sorted(tests.get("results", {}))}
        receipt["result"] = "PASS" if same and p.returncode == 0 and tests.get("failed") == 0 else "FAIL"
    receipt["stage_seconds"]["total"] = round(time.perf_counter() - t_all, 2)
    receipt["output_sha256"] = {"projections.json": sha(out / "projections.json")} if (out / "projections.json").exists() else {}
    receipt["tracked_sha256"] = {n: sha(HERE / n) for n in sorted(x.name for x in HERE.iterdir() if x.is_file()
                                                                   and x.suffix in (".py", ".json", ".gz", ".md"))}
    (out / "clean-replay.json").write_text(json.dumps(receipt, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: receipt[k] for k in ("result", "stage_seconds") if k in receipt}, indent=1))
    sys.exit(0 if receipt["result"] == "PASS" else 1)


if __name__ == "__main__":
    main()
