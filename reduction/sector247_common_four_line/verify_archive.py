"""Clean-archive verification of the common-247 four-line release.

Run on a `git archive` extraction of the release commit (or a checkout).  It uses only repository-relative inputs,
regenerates projections.json into --output-dir, compares it byte for byte with the tracked file, runs the corrected
final check of the producer's clean replay on the tracked evidence (with its mutations) and the corruption tests, and
writes a receipt with per-stage elapsed time, CPU time and peak memory (kept separate):

    rev=HEAD; work=$(mktemp -d); mkdir "$work/source"
    git archive "$rev" | tar -x -C "$work/source"
    python -B -I "$work/source/reduction/sector247_common_four_line/verify_archive.py" --output-dir "$work/results"
"""
import argparse
import hashlib
import json
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


COST = {}


def stage(cmd, cwd, name):
    """Run one stage; record elapsed, child CPU (user + system) and the peak RSS of the largest child so far."""
    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.perf_counter()
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    dt = time.perf_counter() - t0
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    COST[name] = {"elapsed_s": round(dt, 2), "cpu_s": round(r1.ru_utime + r1.ru_stime - r0.ru_utime - r0.ru_stime, 2),
                  "max_child_rss_kB_so_far": r1.ru_maxrss}
    return dt, p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--revision", default="", help="the archived revision, recorded in the receipt")
    a = ap.parse_args()
    out = a.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    py = [sys.executable, "-B", "-I"]
    receipt = {"schema": "ttH-common247-four-line-clean-replay-v1", "revision": a.revision,
               "source_root_is_git_checkout": (ROOT / ".git").exists(),
               "python": platform.python_version(), "stage_seconds": {}}
    try:
        import mpmath
        receipt["mpmath"] = mpmath.__version__
    except ImportError:
        receipt["mpmath"] = None
    t_all = time.perf_counter()
    dt, p = stage(py + [str(HERE / "release.py"), "--output", str(out / "projections.json")], out, "release_replay")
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
        dt, p = stage(py + [str(HERE / "replay_check.py"), "--evidence", str(HERE / "replay-evidence.json.gz")], out,
                      "replay_final_check")
        receipt["stage_seconds"]["replay_final_check"] = round(dt, 2)
        receipt["replay_final_check"] = json.loads(p.stdout) if p.returncode == 0 else {"exit": p.returncode,
                                                                                      "stderr": p.stderr[-2000:]}
        rc_ok = p.returncode == 0
        dt, p = stage(py + [str(HERE / "test_release.py")], out, "corruption_tests")
        receipt["stage_seconds"]["corruption_tests"] = round(dt, 2)
        tests = json.loads(p.stdout) if p.stdout.strip().startswith("{") else {"failed": -1, "stderr": p.stderr[-2000:]}
        receipt["tests"] = {"count": tests.get("tests"), "failed": tests.get("failed"),
                            "names": sorted(tests.get("results", {}))}
        receipt["result"] = "PASS" if same and rc_ok and p.returncode == 0 and tests.get("failed") == 0 else "FAIL"
    receipt["stage_seconds"]["total"] = round(time.perf_counter() - t_all, 2)
    receipt["stage_costs"] = COST
    receipt["cost_note"] = ("elapsed, child CPU and peak RSS are separate measurements; no freeze guard applies to these "
                            "local single-process stages")
    receipt["output_sha256"] = {"projections.json": sha(out / "projections.json")} if (out / "projections.json").exists() else {}
    receipt["tracked_sha256"] = {n: sha(HERE / n) for n in sorted(x.name for x in HERE.iterdir() if x.is_file()
                                                                   and x.suffix in (".py", ".json", ".gz", ".md"))}
    (out / "clean-replay.json").write_text(json.dumps(receipt, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: receipt[k] for k in ("result", "stage_seconds") if k in receipt}, indent=1))
    sys.exit(0 if receipt["result"] == "PASS" else 1)


if __name__ == "__main__":
    main()
