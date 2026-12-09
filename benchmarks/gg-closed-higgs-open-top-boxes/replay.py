"""Fresh regeneration of every shipped run into a NEW output directory, and comparison with the shipped runs.

  python -B replay.py --list
  python -B replay.py --out-dir OUT --run all --jobs 2                     table scalars (no external library)
  python -B replay.py --out-dir OUT --run all --jobs 2 --scalars live --ext EXT --collier
  python -B replay.py --out-dir OUT --compare                              compare OUT/<job> with fixtures/runs

OUT must not exist (or be empty) and must lie outside the package; nothing in the package is ever written.  Jobs run
single-threaded, --jobs at a time (at most 2 recommended).  --scalars table answers every OneLOop call from the
shipped ledgers (fixtures/scalars-*.json.gz); --scalars live|record calls OneLOop built by
external/build_externals.py (--ext).  COLLIER jobs (--collier) always need --ext.  The comparison is bitwise on every
value-carrying number; timings, resources and the job block are reported, never compared.  Maintainers: --record
copies OUT/<job>/*.json and OUT/scalars into fixtures (only when fixtures/runs does not yet exist).
"""
import argparse
import gzip
import json
import math
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"
POINTS = ("archived", "authors1TeV")
PROD = [  # (tag, args, purpose)
    ("mt", ["--mu2", "mt2", "--closed-checks"], "central, mu = m_t (raw and exp), closed-current Ward/q checks"),
    ("mu1", ["--mu2", "1"], "fresh mu^2 = 1 GeV^2 (checks the exact transport)"),
    ("mt-reftop", ["--mu2", "mt2", "--ref-top"], "explicit top-momentum polarisation reference"),
    ("mu1-reftop", ["--mu2", "1", "--ref-top"], "explicit top-momentum reference, fresh mu^2 = 1"),
    ("mt-shiftp3", ["--mu2", "mt2", "--shift", "p3"], "loop rerouting k -> k + p3 (and PV reference propagator)"),
    ("mt-n56", ["--mu2", "mt2", "--n", "56"], "closed-top Feynman-parameter quadrature 56 vs 40 nodes"),
    ("mt-step2mt", ["--mu2", "mt2", "--step", "2mt"], "numerator probe radius 2 m_t"),
    ("mt-skew", ["--mu2", "mt2", "--basis", "skew"], "numerator probe directions: fixed skew basis"),
    ("mt-reftop-shiftp3", ["--mu2", "mt2", "--ref-top", "--shift", "p3"], "top-momentum reference, rerouted"),
    ("mt-reftop-step2mt", ["--mu2", "mt2", "--ref-top", "--step", "2mt"], "top-momentum reference, probe radius 2 m_t"),
    ("mu1-shiftp3", ["--mu2", "1", "--shift", "p3"], "fresh mu^2 = 1, rerouted (allowance of the fresh check run)"),
    ("mt-step1", ["--mu2", "mt2", "--step", "1"], "legacy: original 1 GeV probe (reproduces the producer)"),
    ("mu1-step1", ["--mu2", "1", "--step", "1"], "legacy: original 1 GeV probe at mu^2 = 1"),
    ("mt-shiftp3-step1", ["--mu2", "mt2", "--shift", "p3", "--step", "1"], "legacy rerouting"),
    ("mt-n56-step1", ["--mu2", "mt2", "--n", "56", "--step", "1"], "legacy n56"),
]
COLLIER = [("mt-coli", ["--mu2", "mt2", "--tensor-lib", "coli"], "COLLIER COLI box tensors replace PV + OneLOop"),
           ("mt-dd", ["--mu2", "mt2", "--tensor-lib", "dd"], "COLLIER DD box tensors replace PV + OneLOop"),
           ("mu1-coli", ["--mu2", "1", "--tensor-lib", "coli"], "COLLIER COLI at fresh mu^2 = 1 (allowance of the check run)"),
           ("mu1-dd", ["--mu2", "1", "--tensor-lib", "dd"], "COLLIER DD at fresh mu^2 = 1 (allowance of the check run)")]
COLLIER_TAGS = {t for t, _, _ in COLLIER}
CHECKS = [("ndeg", "mt", [], "n = 8 degree check, calibrated probe"),
          ("ndeg", "step1", ["--step", "1"], "legacy n = 8 degree check (1 GeV probe)"),
          ("poles", "mt", [], "eikonal soft/collinear pole limits, calibrated probe"),
          ("poles", "step1", ["--step", "1"], "legacy pole limits (1 GeV probe)"),
          ("direct", "mt", ["--nq", "40"], "direct Feynman-parameter integration, 8 no-cut 2t2g graphs")]
IGNORE = ("timing_seconds", "resources", "job", "seconds", "box_info", "scalars")   # "scalars": execution-mode label


def jobs(collier=False):
    J = {}
    for pt in POINTS:
        for tag, args, why in PROD + (COLLIER if collier else []):
            J[f"production-{pt}-{tag}"] = (["production", "--point", pt, "--tag", tag] + args, why, tag in COLLIER_TAGS)
        for kind, tag, args, why in CHECKS:
            J[f"{kind}-{pt}-{tag}"] = ([kind, "--point", pt, "--tag", tag] + args, why, False)
    return J


def run_one(name, argv, a):
    cmd = [a.python, "-B", str(HERE / "calc/cli.py")] + argv + ["--out-dir", str(a.out_dir)]
    scal = a.scalars
    if argv[argv.index("--tag") + 1] in COLLIER_TAGS:
        scal = "live"
    cmd += ["--scalars", scal]
    if a.ext:
        cmd += ["--ext", str(a.ext)]
    log = a.out_dir / "logs" / f"{name}.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    t0 = time.time()
    with open(log, "w") as fh:
        r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env)
    return name, r.returncode, time.time() - t0


def numbers(x, path=""):
    if isinstance(x, dict):
        for k, v in x.items():
            if k in IGNORE:
                continue
            yield from numbers(v, f"{path}/{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from numbers(v, f"{path}[{i}]")
    elif isinstance(x, bool) or x is None or isinstance(x, str):
        yield path, x
    elif isinstance(x, (int, float)):
        yield path, x


def compare(out_dir, names):
    rep = {}
    for name in names:
        kind, rest = name.split("-", 1)
        f = out_dir / kind / f"{rest}.json"
        s = FIX / "runs" / f"{name}.json.gz"
        if not f.exists():
            rep[name] = {"status": "not regenerated"}
            continue
        A = dict(numbers(json.loads(f.read_text())))
        B = dict(numbers(json.loads(gzip.decompress(s.read_bytes()))))
        keys = set(A) | set(B)
        diff = [k for k in keys if A.get(k, "missing") != B.get(k, "missing")
                and not (isinstance(A.get(k), float) and isinstance(B.get(k), float) and math.isnan(A[k]) and math.isnan(B[k]))]
        num = [k for k in diff if isinstance(A.get(k), (int, float)) and isinstance(B.get(k), (int, float))]
        mx = max((abs(A[k] - B[k]) for k in num), default=0.0)
        rel = max((abs(A[k] - B[k]) / max(abs(B[k]), 1e-300) for k in num), default=0.0)
        rep[name] = {"compared": len(keys), "bitwise_identical": not diff, "differing": len(diff),
                     "non_numeric_differences": sorted(set(diff) - set(num))[:5], "max_abs_diff": mx, "max_rel_diff": rel,
                     "wall_seconds_this_run": json.loads(f.read_text())["job"]["wall_seconds"]}
    return rep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--out-dir")
    ap.add_argument("--run", default=None, help="all | production | checks | comma-separated job names")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--scalars", default="table", choices=["table", "live", "record"])
    ap.add_argument("--ext", default=None)
    ap.add_argument("--collier", action="store_true")
    ap.add_argument("--compare", action="store_true")
    ap.add_argument("--record", action="store_true")
    a = ap.parse_args()
    J = jobs(a.collier)
    if a.list:
        for n, (argv, why, _) in J.items():
            print(f"{n:34s} {' '.join(argv):70s} {why}")
        return
    a.out_dir = Path(a.out_dir).resolve()
    if a.out_dir == HERE or HERE in a.out_dir.parents:
        raise SystemExit("--out-dir must lie outside the package")
    if a.ext:
        a.ext = Path(a.ext).resolve()
    if a.run:
        if a.out_dir.exists() and any(a.out_dir.iterdir()):
            raise SystemExit("--out-dir must be new or empty (immutable outputs are never overwritten)")
        names = list(J) if a.run == "all" else [n for n in J if n.startswith(a.run + "-")] if a.run in ("production", "ndeg", "poles", "direct") \
            else [n for n in J if not n.startswith("production-")] if a.run == "checks" else a.run.split(",")
        t0 = time.time()
        with ThreadPoolExecutor(max_workers=max(1, a.jobs)) as ex:
            res = list(ex.map(lambda n: run_one(n, J[n][0], a), names))
        summary = {"jobs": {n: {"rc": rc, "wall_seconds": round(w, 2)} for n, rc, w in res},
                   "wall_seconds": round(time.time() - t0, 2), "workers": a.jobs, "scalars": a.scalars}
        (a.out_dir / "replay-summary.json").write_text(json.dumps(summary, indent=1))
        bad = [n for n, rc, _ in res if rc]
        print(json.dumps({"failed": bad, "wall_seconds": summary["wall_seconds"]}))
        if bad:
            raise SystemExit(1)
    if a.compare:
        names = sorted(n for n in J if (FIX / "runs" / f"{n}.json.gz").exists())
        rep = compare(a.out_dir, names)
        (a.out_dir / "replay-compare.json").write_text(json.dumps(rep, indent=1))
        done = {k: v for k, v in rep.items() if v.get("status") != "not regenerated"}
        print(json.dumps({"regenerated": len(done), "bitwise_identical": sum(v["bitwise_identical"] for v in done.values()),
                          "max_abs_diff": max((v["max_abs_diff"] for v in done.values()), default=0.0),
                          "max_rel_diff": max((v["max_rel_diff"] for v in done.values()), default=0.0)}, indent=1))
    if a.record:
        if (FIX / "runs").exists():
            raise SystemExit("fixtures/runs exists; shipped runs are immutable")
        (FIX / "runs").mkdir(parents=True)
        for n in J:
            kind, rest = n.split("-", 1)
            f = a.out_dir / kind / f"{rest}.json"
            if f.exists():
                d = json.loads(f.read_text())
                d["job"]["argv"] = [x.replace(str(a.out_dir), "<OUT>").replace(str(a.ext), "<EXT>") if a.ext
                                    else x.replace(str(a.out_dir), "<OUT>") for x in d["job"]["argv"]]
                b = json.dumps(d, indent=1).encode()
                if "/shared/" in b.decode() or "/home/" in b.decode() or "/nix/" in b.decode():
                    raise SystemExit(f"host path left in {n}")
                (FIX / "runs" / f"{n}.json.gz").write_bytes(gzip.compress(b, mtime=0))
        for pt in POINTS:
            led = {}
            for g in sorted((a.out_dir / "scalars").glob(f"*{pt}-*.json.gz")):
                for k, v in json.loads(gzip.decompress(g.read_bytes())).items():
                    if led.setdefault(k, v) != v:
                        raise SystemExit(f"scalar ledgers disagree on {k}")
            (FIX / f"scalars-{pt}.json.gz").write_bytes(gzip.compress(json.dumps(led, sort_keys=True).encode(), mtime=0))


if __name__ == "__main__":
    main()
