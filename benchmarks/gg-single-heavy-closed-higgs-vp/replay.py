"""Clean regeneration of the producer runs behind the shipped fixtures, from this package alone.

The verifier never needs this script. Running it needs the producer's Python (numpy, mpmath, sympy; the campaign
used nix python 3.14). The run itself starts from a fresh directory, writes nothing in the repository, and checks the
output against the shipped fixture:
  math      graphs[*].{raw, exp, helicity_raw, helicity_exp} and the structural fields, compared for bitwise equality
  metadata  timings, per-graph build_seconds, the quadrature record and complex_family_quadrature, reported separately

  python -B replay.py --list                                          commands reconstructed for every shipped run
  python -B replay.py --python PY --run methodA-tri8-archived-mt --graphs D0712,D0322    partial (19 s measured)
  python -B replay.py --python PY --run methodA-tri8-archived-mt                         one full file (92 s measured)
  python -B replay.py --python PY --run all                           all 30 shipped runs (producer: 5.24 process-h)
  add --post-edit-default to omit an explicit --lam-c (shows the 11:30Z default change; not bitwise for tri8 files)

The command of each run is rebuilt from the run's own stored arguments (point, mu2, set, control, routes, n, lam, m,
m4, lam_c, sym_colour). It always passes --m and --lam-c explicitly: the tri8 files were written at 11:23Z with
--m 48 --lam-c 4.0 before run_point.py/atoms_g.py were changed (11:30Z) to default lam_c to 'auto'.
"""
import argparse
import gzip
import hashlib
import json
import os
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIX = HERE / "fixtures"
CAMPAIGN = "checks/native-campaign/gg-single-heavy-closed-higgs-gauge-bridge-20261209"
CENSUS_SHA256 = "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994"
ARCHIVED_SHA256 = "7cdb1c72437e8450e39c38fb271a792c32f1c9ee9c77b22cec5de4bc81425318"
MATH_KEYS = ("raw", "exp", "helicity_raw", "helicity_exp", "id", "class", "bubble", "parent", "ordering", "scaleless",
             "tree_gluon_q2", "symmetry_factor", "loop_sign")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def shipped():
    return json.loads((FIX / "producer-pins.json").read_text())["shipped"]


def load(fixture):
    return json.loads(gzip.decompress((FIX / fixture).read_bytes()))


def command(fixture, d=None, graphs=None, post_edit_default=False):
    """run_point.py arguments reconstructed from the run's stored arguments."""
    d = d if d is not None else load(fixture)
    q = d["quadrature"]
    scale = "1" if d["mu2"] == "1.0" else "mt2"
    argv = ["--point", d["point"], "--mu2", scale, "--set", graphs or d["set"], "--control", d["control"],
            "--routes", d["routes"], "--n", str(q["n"])]
    if q.get("lam") is not None:
        argv += ["--lam", str(q["lam"])]
    if "m_composite" in q:
        argv += ["--m", str(q["m_composite"])]
    if "m_composite_box" in q:
        argv += ["--m4", str(q["m_composite_box"])]
    if "lam_c_complex_over_Smax" in q and not post_edit_default:
        argv += ["--lam-c", str(q["lam_c_complex_over_Smax"])]
    if d["sym_colour"]:
        argv += ["--sym-colour"]
    return argv


def runs():
    return {f.removeprefix("producer-").removesuffix(".json.gz"): f for f in sorted(shipped())}


def clean_root(work):
    """Lay out the producer tree (scripts, selection, the census and the three inputs outside git) in WORK."""
    pins = json.loads((FIX / "producer-pins.json").read_text())
    rec = json.loads(gzip.decompress((FIX / "producer-record.json.gz").read_bytes()))
    camp = work / CAMPAIGN
    for name, text in rec.items():
        if name.startswith("scripts/") or name == "results/selection.json":
            b = text.encode()
            if sha(b) != pins["record_files"][name]:
                raise SystemExit(f"record file does not match its pin: {name}")
            (camp / name).parent.mkdir(parents=True, exist_ok=True)
            (camp / name).write_bytes(b)
    prov = json.loads((HERE / "provenance.json").read_text())
    for name, text in json.loads(gzip.decompress((FIX / "replay-inputs.json.gz").read_bytes())).items():
        b = text.encode()
        if sha(b) != prov["producer"]["inputs_outside_git_sha256"][name]:
            raise SystemExit(f"input outside git does not match its pin: {name}")
        (work / name).parent.mkdir(parents=True, exist_ok=True)
        (work / name).write_bytes(b)
    census = gzip.decompress((ROOT / "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz").read_bytes())
    arch = (ROOT / "benchmarks/two-loop-complete-mixed-gg.json").read_bytes()
    if sha(census) != CENSUS_SHA256 or sha(arch) != ARCHIVED_SHA256:
        raise SystemExit("census or archived event changed")
    (work / "checks/two-loop-gg-full-labelled.json").write_bytes(census)
    (work / "benchmarks").mkdir(exist_ok=True)
    (work / "benchmarks/two-loop-complete-mixed-gg.json").write_bytes(arch)
    return camp / "scripts/run_point.py"


def compare(new, old, names):
    math_diff, meta = [], []
    for n in names:
        a, b = new["graphs"].get(n), old["graphs"][n]
        if a is None:
            math_diff.append(f"{n}: missing")
            continue
        math_diff += [f"{n}.{k}" for k in MATH_KEYS if a.get(k) != b.get(k)]
        meta += [f"{n}.{k}" for k in set(a) | set(b) if k not in MATH_KEYS and a.get(k) != b.get(k)]
    full = set(names) == set(old["graphs"])
    if full:
        math_diff += [f"subsets.{k}" for k in old["subsets"] if new["subsets"].get(k) != old["subsets"][k]]
    set_level = ("route_B_raw",) if full else ()  # a partial run sums a different set
    for k in sorted(set(new) | set(old)):
        if k not in ("graphs", "subsets", "set", "shared_inputs") + ("route_B_raw",) * (not full) \
                and new.get(k) != old.get(k):
            (math_diff if k in ("invariants", "mt_used", "born_sum_GeV_minus2") + set_level else meta).append(k)
    worst = 0.0
    for n in names:
        if n in new["graphs"]:
            for k in ("raw", "exp"):
                for o, v in old["graphs"][n][k]["complex"].items():
                    w = new["graphs"][n][k]["complex"][o]
                    worst = max(worst, abs(complex(*w) - complex(*v)))
    return {"math_bitwise_equal": not math_diff, "math_differences": math_diff[:20],
            "max_abs_graph_difference": worst, "metadata_differences": sorted(set(m.split(".")[-1] for m in meta))}


def replay(py, name, fixture, graphs, work, post_edit_default):
    old = load(fixture)
    names = graphs.split(",") if graphs else list(old["graphs"])
    argv = command(fixture, old, graphs, post_edit_default)
    out = work / f"{name}.json"
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    t0, r0 = time.time(), resource.getrusage(resource.RUSAGE_CHILDREN)
    subprocess.run([py, "-B", str(work / CAMPAIGN / "scripts/run_point.py"), *argv, "--out", str(out)],
                   check=True, cwd=work, env=env, stdout=sys.stderr)
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    res = compare(json.loads(out.read_text()), old, names)
    res.update(run=name, argv=argv, graphs=len(names), wall_s=round(time.time() - t0, 1),
               cpu_s=round(r1.ru_utime + r1.ru_stime - r0.ru_utime - r0.ru_stime, 1),
               producer_total_s_full_file=round(old["timing"]["total"], 1))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--python")
    ap.add_argument("--run")
    ap.add_argument("--graphs")
    ap.add_argument("--workdir", help="parent of the fresh replay directory (default: system temporary directory)")
    ap.add_argument("--post-edit-default", action="store_true")
    a = ap.parse_args()
    table = runs()
    if a.list or not a.run:
        for name, f in table.items():
            print(name, " ".join(command(f)))
        return
    if not a.python:
        raise SystemExit("--python: interpreter with numpy, mpmath and sympy")
    todo = table if a.run == "all" else {a.run: table[a.run]}
    work = Path(tempfile.mkdtemp(prefix="vp52-replay-", dir=a.workdir))
    clean_root(work)
    results = [replay(a.python, n, f, a.graphs, work, a.post_edit_default) for n, f in todo.items()]
    print(json.dumps({"workdir": str(work), "results": results}, indent=1))
    if not a.post_edit_default and not all(r["math_bitwise_equal"] for r in results):
        sys.exit(1)


if __name__ == "__main__":
    main()
