"""Replay a native mask-220 class from the archived native numerators.

Stages (each timed):
  1. 36-column weights (sector220_weights36.py; D0937+D0939 and D0496 helicities,
     Born projections, H11 singlets) and the separate-graph H11 weights
     (sector220_weights.py; D0496, D0937, D0939)
  2. class manifest (dots <= --max-dots, rank <= --max-rank) with the literal T1
     sector-118 basis, the maximal-cut identity words and the derivative words
  3. licensed RustRed: --slices cooperating processes share one checkpoint
     directory (rerun to resume), table + same-session identity dump, then the
     derivative session
  4. exact signed contraction (both boundary transports, contour, corner control)
  5. independent Python IBP identities + canonical form; black-box words

usage (from pp_tth):
  uv run --offline --with mpmath python -B reduction/cluster/replay_sector220.py WORKDIR \\
      [--max-rank 3] [--slices 2] [--binary reduction/target/release/examples/sector220_table]
Needs the Symbolica licence environment (~/.config/pp-tth/symbolica.env).
"""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BLACKBOX = ROOT / "checks/native-campaign/five-line-blackbox-di7dcU"
LICENCE = Path.home() / ".config/pp-tth/symbolica.env"


def run(cmd, log, env=None):
    t = time.perf_counter()
    with log.open("w") as f:
        subprocess.run([str(c) for c in cmd], check=True, stdout=f, stderr=subprocess.STDOUT, cwd=ROOT, env=env)
    return time.perf_counter() - t


def licensed_env(w, extra):
    out = subprocess.run(["bash", "-c", f'source "{LICENCE}" && env -0'], check=True, capture_output=True).stdout
    env = dict(kv.split("=", 1) for kv in out.decode().split("\0") if "=" in kv)
    env.update(SYMBOLICA_HIDE_BANNER="1", RAYON_NUM_THREADS="2", **extra)
    return env


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("workdir", type=Path)
    ap.add_argument("--binary", type=Path, default=ROOT / "reduction/target/release/examples/sector220_table")
    ap.add_argument("--max-dots", type=int, default=2)
    ap.add_argument("--max-rank", type=int, default=3)
    ap.add_argument("--slices", type=int, default=2)
    ap.add_argument("--max-primes", type=int, default=200)
    ap.add_argument("--truncate", default="0,-1", help="Kira-3 subsector truncation list")
    ap.add_argument("--solver-outputs", type=Path,
                    help="reuse TABLE.json CUT-DUMP.json DE-DUMP.json from this directory instead of running RustRed "
                         "(names: table.json, cut-dump.json, de-dump.json)")
    a = ap.parse_args()
    w = a.workdir.resolve()
    w.mkdir(parents=True, exist_ok=True)
    py = [sys.executable, "-B"]
    c = HERE
    T = {}
    t0 = time.perf_counter()
    T["weights36"] = run([*py, c / "sector220_weights36.py", w / "weights36.json.gz"], w / "weights36.log")
    T["weights_h11"] = run([*py, c / "sector220_weights.py", w / "weights.json.gz"], w / "weights.log")
    T["manifest"] = run([*py, c / "sector220_basis.py", w / "weights36.json.gz", w / "manifest.json",
                         "--max-dots", a.max_dots, "--max-rank", a.max_rank], w / "manifest.log")
    T["identity_words"] = run([*py, c / "sector220_independent.py", "words", w / "manifest.json",
                               w / "cut-manifest.json", w / "de-manifest.json"], w / "identity-words.log")
    m = json.loads((w / "manifest.json").read_text())
    cut = json.loads((w / "cut-manifest.json").read_text())
    m["dump_words"], m["dump"] = cut["targets"], cut["dump"]
    (w / "solver-manifest.json").write_text(json.dumps(m) + "\n")
    if a.solver_outputs:
        import shutil

        for name in ("table.json", "cut-dump.json", "de-dump.json"):
            shutil.copyfile(a.solver_outputs / name, w / name)
        T["solver"] = "reused from " + str(a.solver_outputs)
    else:
        solve(a, w, T)
    finish(a, w, T, py, c, t0)


def solve(a, w, T):
    env = licensed_env(w, {"PP_TTH_CHECKPOINT": str(w / "checkpoint"), "PP_TTH_TRUNCATE": a.truncate,
                           "PP_TTH_WORKERS": "2"})
    t = time.perf_counter()
    procs = []
    for i in range(a.slices):
        e = dict(env, PP_TTH_SLICE=f"{i}/{a.slices}")
        log = (w / f"table-slice{i}.progress").open("w")
        procs.append(subprocess.Popen([str(a.binary), "table", str(w / "solver-manifest.json"),
                                       str(w / f"table-slice{i}.json"), str(a.max_primes)],
                                      stderr=log, env=e, cwd=ROOT))
    if any(p.wait() for p in procs):
        raise SystemExit("solver slice failed; rerun to resume from the checkpoint directory")
    T["solver_table_and_identity_dump"] = time.perf_counter() - t
    table = json.loads((w / "table-slice0.json").read_text())
    other = [json.loads((w / f"table-slice{i}.json").read_text()) for i in range(1, a.slices)]
    if any(o["targets"] != table["targets"] for o in other):
        raise SystemExit("slices reconstructed different tables")
    (w / "cut-dump.json").write_text(json.dumps(table.pop("same_session_dump")) + "\n")
    (w / "table.json").write_text(json.dumps(table) + "\n")
    T["solver_derivative_session"] = run([a.binary, "dump", w / "de-manifest.json", w / "de-dump.json"],
                                         w / "de-dump.log", env)


def finish(a, w, T, py, c, t0):
    T["physical_36"] = run([*py, c / "sector220_physical.py", w / "weights36.json.gz", w / "manifest.json",
                            w / "table.json", w / "signed.json"], w / "physical.log")
    T["physical_h11_graphs"] = run([*py, c / "sector220_physical.py", w / "weights.json.gz", w / "manifest.json",
                                    w / "table.json", w / "signed-h11.json"], w / "physical-h11.log")
    T["independent"] = run([*py, c / "sector220_independent.py", "verify", w / "manifest.json", w / "table.json",
                            w / "cut-dump.json", w / "de-dump.json", w / "independent.json"], w / "independent.log")
    words = [e["word"] for e in json.loads((BLACKBOX / "reference-500_GeV.json").read_text())["words"]
             if e["word"][2] > 0 and e["word"][3] > 0 and e["word"][4] > 0 and e["word"][0] <= 0]
    (w / "blackbox-words.json").write_text(json.dumps(words))
    T["word_values"] = run([*py, c / "sector220_words.py", w / "manifest.json", w / "table.json",
                            w / "blackbox-500_GeV.json", "--words", w / "blackbox-words.json"], w / "words.log")
    T["blackbox"] = run([*py, BLACKBOX / "check_blackbox.py", w / "blackbox-500_GeV.json"], w / "blackbox.log")
    T["driver_total"] = time.perf_counter() - t0
    digests = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(w.glob("*.json*"))}
    (w / "replay-summary.json").write_text(json.dumps({"seconds": T, "sha256": digests}, indent=1) + "\n")
    print(json.dumps(T, indent=1))


if __name__ == "__main__":
    main()
