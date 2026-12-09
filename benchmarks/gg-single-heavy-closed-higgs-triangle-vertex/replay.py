"""Clean regeneration of every producer run, the +i0 control of this release, and the independent audits.

The verifier never needs this script. It needs a Python with numpy, mpmath and sympy (the campaign and review used
nix python 3.14.7). It lays out a fresh tree in a new temporary directory, from this package and other public
repository files only, runs the producer scripts with the arguments recorded in each shipped run, and compares:
  math      every value-carrying field (per-graph and per-helicity series, subsets, sewing, checks), bitwise;
            a difference where both values are below 1e-22 GeV^-2 (round-off on an analytic zero) is counted as dust
  metadata  timings, build_seconds, timestamps: reported separately, never required to match
Nothing in the repository or in any private directory is written.

  python -B replay.py --list                                   the jobs and their exact command lines
  python -B replay.py --python PY --run tri18-archived-mt      one job
  python -B replay.py --python PY --run all --jobs 2           every job (about 1.2 process-hours; 2 workers)
  python -B replay.py --python PY --run review --jobs 1        the reviewer's audits 02, 03, 04, 04b, 05 only
  add --record to write replay-measured.json (maintainer)

Inputs of the layout (all pinned):
  producer scripts, selection, README, logs        fixtures/producer-record.json.gz (queue.sh and make_milestone.py are
                                                    redacted copies; neither is run)
  52-campaign engine_g, atoms_g, run_point,         ../gg-single-heavy-closed-higgs-vp/fixtures (public 52 release);
  graphs_g, selection; k7q2 kin, evaluate;          sha256 must equal the hashes this campaign imported
  authors' 1 TeV point
  census, archived event, MadLoop classes,          repository files (provenance.json -> repository_inputs_sha256)
  membership fixture
  reviewer scripts and audit_01 output              fixtures/review-scripts.json.gz, fixtures/review-audit-01-census.json.gz
                                                    (only the REPO line is adapted, to the temporary root)
"""
import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIX = HERE / "fixtures"
VP52 = ROOT / "benchmarks/gg-single-heavy-closed-higgs-vp/fixtures"
CAMP = "checks/native-campaign/gg-closed-higgs-vertex-triangles-20261209-1l6iaxQI"
BRIDGE = "checks/native-campaign/gg-single-heavy-closed-higgs-gauge-bridge-20261209"
K7 = "checks/gg-ghost-light-schannel-born-20261208-k7q2"
SH33 = "checks/native-campaign/single-heavy-factorised-top-current-20261209/results/point-authors-1TeV.json"
WDIR = "checks/native-campaign/post-maintenance-20261209T0909Z"
EVD = WDIR + "/gg-closed-higgs-18-triangle-vertices-independent-K7mN3pQx"
DUST = 1e-22   # GeV^-2: round-off on analytic zeros is below 1e-24 in every shipped run, every other value above 1e-18
IMPORTED = {  # the hashes the triangle campaign imported (review OBJ-6 receipt), checked before every replay
    BRIDGE + "/scripts/engine_g.py": "6564e6261898473bdbb392779168cb887e9c73166ee558f1f25c8068e7bcc6a2",
    BRIDGE + "/scripts/atoms_g.py": "bb8a9e897bf761b71fb540859aed13c587707b2c9a716089bcce5405e6d8063d",
    BRIDGE + "/scripts/run_point.py": "ed7cdf933f7ca36765b5343d9823e0f3d38f8934a7a23769ded565956ab76742",
    BRIDGE + "/scripts/graphs_g.py": "567ea411105761d9f49a693e7a27e0e0498eec66c83d0c9bb98db054a80693e4",
    K7 + "/kin.py": "bae34bd7b6ba2becaee0f7fafa32ad8e0df30088458ac50d00f7a77e6aa7b74d",
    K7 + "/evaluate.py": "8fc5f1b9eb79b05285e4d07370eafd900a46f10f24684a979c932fd90446eb37",
    SH33: "06dd1bc112469adf78f1d8fbb0826606a2b94d29213524f826a35579d99346aa",
    BRIDGE + "/results/selection.json": None,   # pinned by the 52 release record
}
REPO_FILES = {
    "checks/two-loop-gg-full-labelled.json": ("benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz",
                                              "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994"),
    "benchmarks/two-loop-complete-mixed-gg.json": ("benchmarks/two-loop-complete-mixed-gg.json", None),
    "benchmarks/oracle/two_loop_gg/closed_higgs_classes.csv": ("benchmarks/oracle/two_loop_gg/closed_higgs_classes.csv", None),
    "benchmarks/gg-single-heavy-open-current/fixtures/membership.json.gz":
        ("benchmarks/gg-single-heavy-open-current/fixtures/membership.json.gz", None),
}
IGNORE = ("second", "timing", "elapsed", "utc", "wall", "cpu", "build_s")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def gunzip_json(path):
    return json.loads(gzip.decompress(Path(path).read_bytes()))


def pins():
    return json.loads((FIX / "pins.json").read_text())


def prov():
    return json.loads((HERE / "provenance.json").read_text())


def shipped(fixture):
    """Decompressed bytes of a shipped producer/release run, checked against its pin."""
    p = pins()
    raw = gzip.decompress((FIX / fixture).read_bytes())
    want = (p["producer"]["shipped"].get(fixture) or p.get("release_runs", {}).get(fixture))["sha256"]
    if sha(raw) != want:
        raise SystemExit(f"fixture bytes changed: {fixture}")
    return raw


# ----------------------------------------------------------------------------------------------------- jobs
def production_jobs():
    J = []
    for e, pt in (("archived", "archived"), ("1TeV", "authors1TeV")):
        for m, mu in (("mt", "mt2"), ("mu1", "1")):
            argv = ["run_tri.py", "--point", pt, "--mu2", mu] + (["--sew"] if m == "mt" else [])
            J.append((f"tri18-{e}-{m}", argv, f"producer-production-tri18-{e}-{m}.json.gz"))
        J.append((f"parents-{e}", ["run_tri.py", "--point", pt, "--mu2", "mt2", "--vertex", "tree"],
                  f"producer-parents-tree-{e}-mt.json.gz"))
        J.append((f"vertex_checks-{e}", ["vertex_checks.py", "--point", pt], f"producer-checks-vertex_checks-{e}.json.gz"))
        J.append((f"atom_check-{e}", ["atom_check.py", "--point", pt], f"producer-checks-atom_check-{e}.json.gz"))
        J.append((f"quad_n56_m64_lam4-{e}-mt", ["run_tri.py", "--point", pt, "--mu2", "mt2", "--n", "56", "--m", "64",
                                                 "--lam-c", "4"], f"producer-controls-quad_n56_m64_lam4-{e}-mt.json.gz"))
        J.append((f"ref_top-{e}-mt", ["run_tri.py", "--point", pt, "--mu2", "mt2", "--control", "ref_top"],
                  f"producer-controls-ref_top-{e}-mt.json.gz"))
        for route in ("flip", "conj_atoms"):
            J.append((f"plus_i0-{route}-{e}-mt", ["plus_i0.py", "--route", route, "--point", pt, "--mu2", "mt2"],
                      f"release-plus_i0-{route}-{e}-mt.json.gz"))
    for c in ("conj_bubble", "conj_massive", "eps1_to_p1", "ghost_sign", "mass1.01"):
        J.append((f"{c}-archived-mt", ["run_tri.py", "--point", "archived", "--mu2", "mt2", "--control", c],
                  f"producer-controls-{c}-archived-mt.json.gz"))
    return J


REVIEW_JOBS = ["audit_02_vertex_qft", "audit_03_blind_predictions", "audit_04_highprec_anchor_and_residuals",
               "audit_04b_exact20dps_ref_and_uncertainty", "audit_05_controls_gauge_st_conditioning"]
REVIEW_OUTPUT = {"audit_03_blind_predictions": "blind_predictions"}


def all_jobs():
    return {n: (argv, fx) for n, argv, fx in production_jobs()}


# ----------------------------------------------------------------------------------------------------- layout
def lay_out(work):
    """The producer tree and the reviewer tree, rooted at WORK (same relative layout as the private checkout)."""
    p = pins()
    rec = gunzip_json(FIX / "producer-record.json.gz")
    camp = work / CAMP
    for name, text in rec.items():
        pin = p["producer"]["record_files"][name]
        b = text.encode()
        if sha(b) != pin.get("shipped_sha256", pin["sha256"]):
            raise SystemExit(f"record file differs from its pin: {name}")
        (camp / name).parent.mkdir(parents=True, exist_ok=True)
        (camp / name).write_bytes(b)
    (camp / "results/production").mkdir(parents=True, exist_ok=True)
    (camp / "scripts/plus_i0.py").write_bytes((HERE / "plus_i0.py").read_bytes())
    # 52 release: imported scripts and the bridge selection
    rec52 = gunzip_json(VP52 / "producer-record.json.gz")
    pins52 = json.loads((VP52 / "producer-pins.json").read_text())
    inputs52 = gunzip_json(VP52 / "replay-inputs.json.gz")
    for name, want in IMPORTED.items():
        if name.startswith(BRIDGE):
            key = name.removeprefix(BRIDGE + "/")
            b = rec52[key].encode()
            if sha(b) != pins52["record_files"][key]:
                raise SystemExit(f"52 record changed: {key}")
        else:
            b = inputs52[name].encode()
        if want is not None and sha(b) != want:
            raise SystemExit(f"imported file differs from the hash the campaign used: {name}")
        (work / name).parent.mkdir(parents=True, exist_ok=True)
        (work / name).write_bytes(b)
    pv = prov()["repository_inputs_sha256"]
    for dest, (src, want) in REPO_FILES.items():
        b = (ROOT / src).read_bytes()
        if sha(b) != pv[src]:
            raise SystemExit(f"repository input changed: {src}")
        if src.endswith(".gz") and not dest.endswith(".gz"):
            b = gzip.decompress(b)
            if sha(b) != want:
                raise SystemExit("census bytes")
        (work / dest).parent.mkdir(parents=True, exist_ok=True)
        (work / dest).write_bytes(b)
    # reviewer tree: scripts (REPO line adapted), its audit_01 output, the producer handoff and the producer files
    # exactly as the reviewer read them (the shipped, pinned fixtures, not this replay's regenerated files)
    rv = work / "review"
    evd = rv / EVD
    evd.mkdir(parents=True)
    scripts = gunzip_json(FIX / "review-scripts.json.gz")
    for name, text in scripts.items():
        pin = p["review"]["scripts"][name]
        if sha(text.encode()) != pin.get("shipped_sha256", pin["sha256"]):
            raise SystemExit(f"review script differs from its pin: {name}")
        (evd / name).write_text(text.replace('Path("<PP_TTH_ROOT>")', f'Path({str(rv)!r})'))
    a01 = gzip.decompress((FIX / "review-audit-01-census.json.gz").read_bytes())
    (evd / "audit_01_census.json").write_bytes(a01)
    (rv / WDIR / "milestones").mkdir(parents=True)
    (rv / WDIR / "milestones/gg-closed-higgs-18-triangle-vertices.json").write_bytes(
        gzip.decompress((FIX / "producer-handoff.json.gz").read_bytes()))
    for fx, info in p["producer"]["shipped"].items():
        dest = rv / CAMP / info["producer_path"]
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(shipped(fx))
    for dest in ("benchmarks/two-loop-complete-mixed-gg.json", "benchmarks/oracle/two_loop_gg/closed_higgs_classes.csv",
                 SH33, "checks/two-loop-gg-full-labelled.json"):
        (rv / dest).parent.mkdir(parents=True, exist_ok=True)
        (rv / dest).write_bytes((work / dest).read_bytes())
    return camp / "scripts"


# ----------------------------------------------------------------------------------------------------- compare
def ignored(key):
    k = key.lower()
    return any(t in k for t in IGNORE)


def diff(a, b, path="", out=None):
    """Value differences between two JSON trees (metadata keys excluded) and the largest numeric deviation."""
    out = out if out is not None else {"paths": [], "dust": [], "metadata": set(), "max_abs": 0.0}
    if isinstance(a, dict) and isinstance(b, dict):
        for k in set(a) | set(b):
            if ignored(str(k)):
                if a.get(k) != b.get(k):
                    out["metadata"].add(str(k))
                continue
            if k not in a or k not in b:
                out["paths"].append(f"{path}/{k} missing")
                continue
            diff(a[k], b[k], f"{path}/{k}", out)
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            diff(x, y, f"{path}[{i}]", out)
    elif a != b:
        if isinstance(a, str) and isinstance(b, str):   # 20-digit decimal copies of numeric fields
            try:
                a, b = float(a), float(b)
            except ValueError:
                pass
        if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
            out["max_abs"] = max(out["max_abs"], abs(a - b))
            if max(abs(a), abs(b)) < DUST:   # both sides are round-off on an analytic zero
                out["dust"].append(path)
                return out
        out["paths"].append(path)
    return out


def summarise(d):
    return {"math_bitwise_equal": not d["paths"] and not d["dust"], "math_equal_except_dust": not d["paths"],
            "math_differences": len(d["paths"]), "first_differences": d["paths"][:8],
            "dust_differences": len(d["dust"]), "first_dust_differences": d["dust"][:4],
            "max_abs_numeric_difference": d["max_abs"],
            "metadata_differences": sorted(d["metadata"])}


# ----------------------------------------------------------------------------------------------------- run
class Done:
    def __init__(self, returncode, stdout, stderr, wall, cpu):
        self.returncode, self.stdout, self.stderr, self.wall, self.cpu = returncode, stdout, stderr, wall, cpu


def measured(cmd, cwd, env):
    """Run one child; its own CPU seconds come from wait4 (exact per child, also with two workers)."""
    with tempfile.TemporaryFile("w+") as fo, tempfile.TemporaryFile("w+") as fe:
        t0 = time.time()
        p = subprocess.Popen(cmd, cwd=cwd, env=env, stdout=fo, stderr=fe, text=True)
        _, status, ru = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
        wall = time.time() - t0
        fo.seek(0)
        fe.seek(0)
        return Done(p.returncode, fo.read(), fe.read(), wall, ru.ru_utime + ru.ru_stime)


def run_job(py, scripts, name, argv, fixture, outdir, env):
    out = outdir / f"{name}.json"
    proc = measured([py, "-B", *argv, "--out", str(out)], scripts, env)
    res = {"job": name, "command": "python -B " + " ".join(argv) + " --out OUT", "returncode": proc.returncode,
           "wall_s": round(proc.wall, 1), "cpu_s": round(proc.cpu, 1),
           "stderr_tail": proc.stderr[-600:] if proc.returncode else proc.stderr[-300:]}
    if proc.returncode:
        return res
    new = json.loads(out.read_text())
    res["output_sha256"] = sha(out.read_bytes())
    if (FIX / fixture).exists():
        old = json.loads(shipped(fixture))
        res["compared_with"] = fixture
        res.update(summarise(diff(new, old)))
    else:
        res["compared_with"] = None
        res["note"] = "first generation (no shipped fixture yet)"
    if "timing" in new and isinstance(new["timing"], dict):
        res["producer_reported_total_s"] = new["timing"].get("total")
    return res


def run_static(py, scripts, outdir, env):
    """select_tri.py and make_graphs_t.py: regenerate and compare with the record (byte for byte)."""
    rec = gunzip_json(FIX / "producer-record.json.gz")
    res = []
    proc = measured([py, "-B", "select_tri.py"], scripts, env)
    sel_new = json.loads(proc.stdout) if proc.returncode == 0 else None
    sel_old = json.loads(rec["results/selection_tri.json"])
    res.append({"job": "select_tri", "command": "python -B select_tri.py > results/selection_tri.json",
                "returncode": proc.returncode, "wall_s": round(proc.wall, 2), "cpu_s": round(proc.cpu, 2),
                **(summarise(diff(sel_new, sel_old)) if sel_new is not None else {"stderr_tail": proc.stderr[-600:]})})
    gt = scripts / "graphs_t.py"
    before = gt.read_bytes()
    proc = measured([py, "-B", "make_graphs_t.py"], scripts, env)
    after = gt.read_bytes()
    res.append({"job": "make_graphs_t", "command": "python -B make_graphs_t.py", "returncode": proc.returncode,
                "wall_s": round(proc.wall, 2), "cpu_s": round(proc.cpu, 2), "math_bitwise_equal": before == after,
                "generated_sha256": sha(after)})
    return res


def run_summary(py, scripts, env):
    rec = gunzip_json(FIX / "producer-record.json.gz")
    proc = measured([py, "-B", "make_summary.py"], scripts, env)
    res = {"job": "make_summary", "command": "python -B make_summary.py", "returncode": proc.returncode,
           "wall_s": round(proc.wall, 1), "cpu_s": round(proc.cpu, 1)}
    if proc.returncode == 0:
        new = json.loads((scripts.parent / "results/summary.json").read_text())
        res.update(summarise(diff(new, json.loads(rec["results/summary.json"]))))
    else:
        res["stderr_tail"] = proc.stderr[-600:]
    return res


def run_review(py, work, env):
    evd = work / "review" / EVD
    out = []
    for name in REVIEW_JOBS:
        proc = measured([py, "-B", f"{name}.py"], evd, env)
        res = {"job": "review:" + name, "command": f"python -B {name}.py (REPO adapted)", "returncode": proc.returncode,
               "wall_s": round(proc.wall, 1), "cpu_s": round(proc.cpu, 1)}
        stem = REVIEW_OUTPUT.get(name, name)
        if proc.returncode == 0:
            new = json.loads((evd / f"{stem}.json").read_text())
            fx = "review-" + stem.replace("_", "-") + ".json.gz"
            old = gunzip_json(FIX / fx)
            res["compared_with"] = fx
            res.update(summarise(diff(new, old)))
        else:
            res["stderr_tail"] = proc.stderr[-800:]
        out.append(res)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--python")
    ap.add_argument("--run")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--workdir", help="parent of the fresh replay directory (default: system temporary directory)")
    ap.add_argument("--record", action="store_true", help="maintainer: write replay-measured.json")
    a = ap.parse_args()
    jobs = all_jobs()
    if a.list or not a.run:
        for n, (argv, fx) in jobs.items():
            print(f"{n:34s} python -B {' '.join(argv)} --out OUT    (vs {fx})")
        print("select_tri, make_graphs_t, make_summary; review:", ", ".join(REVIEW_JOBS))
        return
    if not a.python:
        raise SystemExit("--python: interpreter with numpy, mpmath and sympy")
    if a.jobs > 2:
        raise SystemExit("at most two single-threaded workers on the shared host")
    work = Path(tempfile.mkdtemp(prefix="tri18-replay-", dir=a.workdir))
    scripts = lay_out(work)
    outdir = work / "out"
    outdir.mkdir()
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    t_start = time.time()
    results = []
    todo = {}
    if a.run in ("all", "producer"):
        results += run_static(a.python, scripts, outdir, env)
        todo = jobs
    elif a.run != "review":
        todo = {n: jobs[n] for n in a.run.split(",")}
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = [ex.submit(run_job, a.python, scripts, n, argv, fx, outdir, env) for n, (argv, fx) in todo.items()]
        if a.run in ("all", "review"):
            futs.append(ex.submit(run_review, a.python, work, env))
        for f in futs:
            r = f.result()
            results += r if isinstance(r, list) else [r]
            for x in (r if isinstance(r, list) else [r]):
                print(json.dumps({k: x.get(k) for k in ("job", "returncode", "wall_s", "math_bitwise_equal",
                                                        "math_equal_except_dust", "max_abs_numeric_difference")}), file=sys.stderr, flush=True)
    if a.run in ("all", "producer"):
        # make_summary reads results/{production,parents,checks,controls}: place this replay's outputs there
        camp = scripts.parent
        for n, (argv, fx) in todo.items():
            if n.startswith("plus_i0"):
                continue
            src = outdir / f"{n}.json"
            info = pins()["producer"]["shipped"][fx]
            dest = camp / info["producer_path"]
            dest.parent.mkdir(parents=True, exist_ok=True)
            if src.exists():
                dest.write_bytes(src.read_bytes())
        results.append(run_summary(a.python, scripts, env))
    report = {"workdir_name": work.name, "run": a.run, "workers": a.jobs, "python": "interpreter given by --python",
              "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t_start)),
              "total_wall_s": round(time.time() - t_start, 1),
              "all_math_equal_except_dust": all(r.get("math_equal_except_dust", r.get("math_bitwise_equal",
                                                r.get("compared_with") is None)) and not r.get("returncode")
                                                for r in results),
              "jobs_bitwise_equal": sum(1 for r in results if r.get("math_bitwise_equal")),
              "jobs_equal_except_dust_only": sum(1 for r in results if r.get("math_equal_except_dust") and
                                                 not r.get("math_bitwise_equal")),
              "jobs_first_generation": [r["job"] for r in results if "note" in r],
              "results": results}
    print(json.dumps(report, indent=1))
    if a.record:
        # machine-independent record: no stderr (it can carry interpreter paths), no temporary paths
        rec = json.loads(json.dumps(report))
        for r in rec["results"]:
            r.pop("stderr_tail", None)
        (HERE / "replay-measured.json").write_text(json.dumps(rec, indent=1) + "\n")
    if not report["all_math_equal_except_dust"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
