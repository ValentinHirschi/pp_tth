"""Clean-archive verification of the native-23/86 (T1[20], T1[21]) release.

Run on a `git archive` extraction of the release commit (or a checkout).  It uses only repository-relative inputs,
regenerates projections.json into --output-dir, compares it byte for byte with the tracked file, runs the corruption
tests and (optionally) recomputes this package's transport-free scalar anchor, and writes a timing and digest receipt:

    rev=HEAD; work=$(mktemp -d); mkdir "$work/source"
    git archive "$rev" | tar -x -C "$work/source"
    python -B -I "$work/source/reduction/sector247_common_native23_86/verify_archive.py" --output-dir "$work/results" \
        [--with-scalar-anchor [archived fresh paper1]]
"""
import argparse
import gzip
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


def anchor_compare(out_json):
    """Recomputed scalar anchor against the tracked anchor.json (all weights 0..6, rows 20 and 21, every event run)."""
    import mpmath as mp
    mp.mp.dps = 50
    rec = json.loads((HERE / "anchor.json").read_text())
    new = json.loads(Path(out_json).read_text())
    worst, n = mp.mpf(0), 0
    for e, by in new["events"].items():
        for row in ("T1[20]", "T1[21]"):
            for w, v in by[row].items():
                a, b = mp.mpc(*v), mp.mpc(*rec["events"][e][row][w])
                worst = max(worst, abs(a - b) / max(1, abs(b)))
                n += 1
    return {"values_compared": n, "max_scaled_difference_vs_tracked": mp.nstr(worst, 3),
            "events": sorted(new["events"]), "seconds_per_event": {e: v["seconds"] for e, v in new["events"].items()},
            "agrees": bool(worst < mp.mpf("1e-30"))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--revision", default="", help="the archived revision, recorded in the receipt")
    ap.add_argument("--with-scalar-anchor", nargs="*", choices=("archived", "fresh", "paper1"),
                    help="also rerun scalar_anchor.py (several minutes per event)")
    a = ap.parse_args()
    out = a.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    py = [sys.executable, "-B", "-I"]
    receipt = {"schema": "ttH-common247-native23-86-clean-replay-v1", "revision": a.revision,
               "source_root_is_git_checkout": (ROOT / ".git").exists(),
               "checks_tree_present": (ROOT / "checks").exists(),
               "python": platform.python_version(), "stage_seconds": {}}
    try:
        import mpmath
        receipt["mpmath"] = mpmath.__version__
    except ImportError:
        receipt["mpmath"] = None
    t_all = time.perf_counter()
    dt, p = stage(py + [str(HERE / "release.py"), "--output", str(out / "projections.json")], out)
    receipt["stage_seconds"]["release_replay"] = round(dt, 2)
    ok = False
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
        ok = same and p.returncode == 0 and tests.get("failed") == 0
        if a.with_scalar_anchor is not None:
            evs = a.with_scalar_anchor or ["archived", "fresh", "paper1"]
            dt, p = stage(py + [str(HERE / "scalar_anchor.py"), "--output", str(out / "scalar-anchor.json"),
                                "--events", ",".join(evs)], out)
            receipt["stage_seconds"]["scalar_anchor"] = round(dt, 2)
            if p.returncode:
                receipt["scalar_anchor"] = {"result": "FAIL", "stderr": p.stderr[-2000:]}
                ok = False
            else:
                receipt["scalar_anchor"] = anchor_compare(out / "scalar-anchor.json")
                ok = ok and receipt["scalar_anchor"]["agrees"]
        receipt["result"] = "PASS" if ok else "FAIL"
    receipt["stage_seconds"]["total"] = round(time.perf_counter() - t_all, 2)
    receipt["output_sha256"] = {n: sha(out / n) for n in ("projections.json", "scalar-anchor.json") if (out / n).exists()}
    receipt["tracked_sha256"] = {n: sha(HERE / n) for n in sorted(x.name for x in HERE.iterdir() if x.is_file()
                                                                   and x.suffix in (".py", ".json", ".gz", ".md"))}
    (out / "clean-replay.json").write_text(json.dumps(receipt, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: receipt[k] for k in ("result", "stage_seconds") if k in receipt}, indent=1))
    sys.exit(0 if receipt["result"] == "PASS" else 1)


if __name__ == "__main__":
    main()
