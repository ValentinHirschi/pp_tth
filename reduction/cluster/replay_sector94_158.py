"""Timed end-to-end replay of the mask-94/158 release (T1 sectors 122/124) from tracked inputs.

Both all-spin flavour projections (n_l^1 = D0937+D0939, n_l^0 = D0496) are produced in one run.
Every stage runs in its own `python -B` process and is timed; no Cargo build, no cluster, no
Symbolica/RustRed, no file deletion.

  inputs      tracked inputs and fixtures against the manifest
  weights     36-column ordinary chain from the native all-helicity packets
  inner/integrand/discover/check/structure/map/discover_alternate/holdout   per mask
  physical    signed contraction onto the transported T1 rows, all columns and word sets
  ibp_94, ibp_158, native_rows     (concurrent) independent two-loop IBP; bank-independent rows
  inner_tensor, native_probe, summary
Deterministic outputs are compared with the manifest digests and the tracked summary fixture.

usage (from the repository root):
  uv run --offline --with mpmath python -B reduction/cluster/replay_sector94_158.py OUTDIR [--workers 12]
      [--campaign DIR]      also compare byte for byte with the local campaign release directory
      [--write-fixtures]    (maintainers) record summary/timings fixtures and the manifest from this run
"""

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FX = ROOT / "reduction/fixtures"
MASKS = (94, 158)
RANDOM_CHART = "3/7,41,-23,-6,-5,-14"
TIMED = ["ibp-94.json", "ibp-158.json"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--campaign", type=Path)
    ap.add_argument("--write-fixtures", action="store_true")
    a = ap.parse_args()
    w = a.workdir.resolve()
    w.mkdir(parents=True, exist_ok=True)
    py = [sys.executable, "-B"]
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    env.pop("S126_XY_ORDER", None)
    times = {}

    def cmd(name, script, args, extra_env=None):
        return name, [*py, str(HERE / script), *map(str, args)], dict(env, **(extra_env or {}))

    def run(*jobs):
        """Run jobs concurrently (one job = sequential); each is timed separately."""
        procs = []
        for name, argv, e in jobs:
            f = (w / f"{name}.log").open("w")
            procs.append((name, subprocess.Popen(argv, stdout=f, stderr=subprocess.STDOUT, cwd=HERE, env=e), f,
                          time.perf_counter()))
        failed = []
        for name, p, f, t in procs:
            rc = p.wait()
            times[name] = round(time.perf_counter() - t, 3)
            f.close()
            if rc:
                failed.append(name)
        if failed:
            sys.exit(f"stage(s) failed: {failed}; see {w}/<stage>.log")

    M, R = "sector94_158_map.py", "sector94_158_release.py"
    t0 = time.perf_counter()
    if not a.write_fixtures:
        run(cmd("inputs", R, ["manifest", "verify"]))
    run(cmd("weights", "sector94_158_weights.py", [w / "weights.json.gz", "--timing", w / "weights-timing.json"]))
    alt = {"S126_XY_ORDER": "alternate"}
    for m in MASKS:
        inner, plan, mp_ = w / f"inner-{m}.json.gz", w / f"plan-{m}.json.gz", w / f"map-{m}-500.json.gz"
        run(cmd(f"inner_{m}", M, ["inner", m, w / "weights.json.gz", inner]))
        run(cmd(f"integrand_{m}", M, ["integrand", m, inner]))
        run(cmd(f"discover_{m}", M, ["discover", m, inner, plan]))
        run(cmd(f"check_{m}_500GeV", M, ["check", m, inner, plan, "500_GeV", "-17/53", 1201000061]))
        run(cmd(f"check_{m}_paper1", M, ["check", m, inner, plan, "fixed_mass_paper1", "13/41", 2305843009213693951]))
        run(cmd(f"check_{m}_random", M, ["check", m, inner, plan, RANDOM_CHART, "7/19", 1000000007]))
        run(cmd(f"structure_{m}", M, ["structure", m, inner, plan, "500_GeV", w / f"structure-{m}-500.json",
                                      "--points", 44, "--workers", a.workers]))
        run(cmd(f"map_{m}", M, ["map", m, inner, plan, "500_GeV", mp_, "--den", w / f"structure-{m}-500.json",
                                "--workers", a.workers, "--timing", w / f"map-{m}-500-timing.json"]))
        run(cmd(f"discover_{m}_alternate", M, ["discover", m, inner, w / f"plan-{m}-alternate.json.gz",
                                               "--chart", *RANDOM_CHART.split(","), "--eps", "5/23", "--prime", 1000000007], alt))
        run(cmd(f"holdout_{m}", M, ["holdout", m, inner, w / f"plan-{m}-alternate.json.gz", mp_, "37/211",
                                    1152921504606846869], alt))
    run(cmd("physical", "sector94_158_physical.py", [w / "weights.json.gz", f"94:{w / 'map-94-500.json.gz'}",
                                                     f"158:{w / 'map-158-500.json.gz'}", w / "physical.json.gz",
                                                     "--timing", w / "physical-timing.json", "--workers", a.workers]))
    run(cmd("ibp_94", "sector94_158_checks.py", ["ibp", 94, w / "ibp-94.json"]),
        cmd("ibp_158", "sector94_158_checks.py", ["ibp", 158, w / "ibp-158.json"]),
        cmd("native_rows", "sector94_158_native.py", ["rows", w / "native-rows.json"]))
    run(cmd("inner_tensor", "sector94_158_checks.py", ["inner", w / "inner-94.json.gz", w / "inner-158.json.gz",
                                                       w / "inner-checks.json"]))
    run(cmd("native_probe", "sector94_158_native.py", ["probe", w / "weights.json.gz", w / "map-94-500.json.gz",
                                                       w / "map-158-500.json.gz", w / "native-rows.json",
                                                       w / "native-probe.json"]))
    run(cmd("summary", R, ["summary", w, w / "summary.json"]))
    wall = round(time.perf_counter() - t0, 3)

    sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()  # noqa: E731
    compare = {}
    fixture = FX / "two-loop-gg-sector94-158-summary.json"
    if not a.write_fixtures:
        man = json.loads((FX / "two-loop-gg-sector94-158-manifest.json").read_text())
        for n, d in man["regenerated_sha256"].items():
            compare[n] = sha(w / n) == d
        compare["summary.json == tracked fixture"] = (w / "summary.json").read_bytes() == fixture.read_bytes()
    if a.campaign:
        for n in ["weights.json.gz", "inner-94.json.gz", "inner-158.json.gz", "plan-94.json.gz", "plan-158.json.gz",
                  "plan-94-alternate.json.gz", "plan-158-alternate.json.gz", "map-94-500.json.gz",
                  "map-158-500.json.gz", "physical.json.gz"]:
            compare[f"campaign {n}"] = (a.campaign / n).read_bytes() == (w / n).read_bytes()
        for n in TIMED:
            docs = [json.loads((d / n).read_text()) for d in (a.campaign, w)]
            for d in docs:
                for p in d["points"]:
                    p.pop("seconds", None)
            compare[f"campaign {n} (without timings)"] = docs[0] == docs[1]
    maps = {m: json.loads((w / f"map-{m}-500-timing.json").read_text()) for m in MASKS}
    timing = {
        "end_to_end_wall_seconds": wall,
        "stage_wall_seconds": times,
        "map_split_seconds": {str(m): {"probe": round(v["probe_seconds"], 3), "reconstruction": round(v["reconstruction_seconds"], 3),
                                       "probe_points": v["probe_points"], "workers": v["workers"]} for m, v in maps.items()},
        "physical_split_seconds": {k: round(v, 3) for k, v in json.loads((w / "physical-timing.json").read_text()).items()},
        "weights_split_seconds": {k: round(v, 3) for k, v in json.loads((w / "weights-timing.json").read_text()).items()},
        "native_rows_threshold_weight3_seconds": {r: v["w3_seconds"] for r, v in
                                                  json.loads((w / "native-rows.json").read_text())["threshold_rows"].items()},
        "workers": a.workers, "python": platform.python_version(), "host_cpus": os.cpu_count(),
        "loadavg_at_end": [round(x, 1) for x in os.getloadavg()],
    }
    (w / "stage-seconds.json").write_text(json.dumps(timing, indent=1) + "\n")
    receipt = {"timing": timing, "comparisons": compare,
               "outputs_sha256": {p.name: sha(p) for p in sorted(w.iterdir()) if p.suffix in (".gz", ".json")
                                  and p.name not in ("replay-receipt.json",)}}
    (w / "replay-receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")
    if a.write_fixtures:
        fixture.write_bytes((w / "summary.json").read_bytes())
        (FX / "two-loop-gg-sector94-158-timings.json").write_text(json.dumps(timing, indent=1) + "\n")
        subprocess.run([*py, str(HERE / R), "manifest", "write", str(w)], check=True, env=env)
    print(json.dumps({"end_to_end_wall_seconds": wall, "comparisons": compare}, indent=1))
    if compare and not all(compare.values()):
        sys.exit("replay differs from the pinned release")
    print(f"sector94/158 replay ok: {w}")


if __name__ == "__main__":
    main()
