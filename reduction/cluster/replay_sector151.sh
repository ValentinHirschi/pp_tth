#!/usr/bin/env bash
# Sector-151 release replay (both flavours, D0496 fit sensitivity) from tracked inputs only.
# Usage: reduction/cluster/replay_sector151.sh OUTDIR [WORKERS]
#   WRITE_FIXTURES=1  (maintainer bootstrap) copies the deterministic outputs into
#                     reduction/fixtures and writes the manifest instead of comparing.
#   CAMPAIGN=DIR      optionally re-verifies the first-run pin against the campaign
#                     signed-500.json (byte equality); not needed for a normal replay.
#
# The sector-87 release modules are executed unchanged with sector-151 bindings
# (sector151_rebind, SHA-256 pinned); sector-151 code exists only where the
# physics differs.  Pure Python (Fractions + mpmath; numpy for the D0496 colour
# re-derivation and Gauss-Legendre nodes) via uv; no Cargo build, no cluster
# jobs, no untracked campaign files.  Every python call runs with -B.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
out=$(mkdir -p "$1" && cd "$1" && pwd)
workers=${2:-12}
export PYTHONDONTWRITEBYTECODE=1
run() { uv run --no-project --offline --with mpmath --with numpy python -B "$@"; }
stamp() { local name=$1; shift; local t0 t1; t0=$(date +%s.%N); "$@"; t1=$(date +%s.%N);
          python3 -B -c "print('$name', round($t1 - $t0, 3))" >> "$out/command-seconds.txt"; }
fx="$root/reduction/fixtures"
cd "$here"
: > "$out/command-seconds.txt"
python3 -B -c "import os; print('loadavg_start', *os.getloadavg())" >> "$out/command-seconds.txt"
T0=$(date +%s.%N)
stamp pins        run -c "import sector151_rebind as r, json; print(json.dumps(r.check_pins()))" > "$out/pins.json"
stamp basis       run sector151_masters.py "$out/basis-checks.json" > "$out/basis-checks.log"
stamp tables500   run sector151_tables.py "$out/tables-500.json.gz" --workers "$workers" --timing "$out/tables-500.timing.json" > "$out/tables-500.log"
stamp tablesP1    run sector151_tables.py "$out/tables-paper1.json.gz" --point fixed_mass_paper1 --workers "$workers" --timing "$out/tables-paper1.timing.json" > "$out/tables-paper1.log"
stamp scalars500  run sector151_scalars.py "$out/tables-500.json.gz" "$out/scalars-500.json.gz" --timing "$out/scalars-500.timing.json" > "$out/scalars-500.log"
stamp scalarsP1   run sector151_scalars.py "$out/tables-paper1.json.gz" "$out/scalars-paper1.json.gz" --point fixed_mass_paper1 --timing "$out/scalars-paper1.timing.json" > "$out/scalars-paper1.log"
stamp boundaries  run sector151_check_boundaries.py "$out/scalars-500.json.gz" "$out/scalars-paper1.json.gz" --output "$out/boundary-checks.json" > "$out/boundary-checks.log"
stamp ledger      run sector151_support.py "$out/sector151-ledger.json" > "$out/sector151-ledger.log"
stamp release     run sector151_release.py "$out/sector151-release.json.gz" --tables "$out/tables-500.json.gz" --scalars "$out/scalars-500.json.gz" --words "$out/sector151-signed-input.json.gz" --workers "$workers" --timing "$out/sector151-release.timing.json" > "$out/sector151-release.log"
stamp cumulative  run sector151_release_cumulative.py "$out/sector151-release.json.gz" "$out/sector151-cumulative.json" > "$out/sector151-cumulative.log"
stamp mutations   run sector151_mutations.py "$out/sector151-release.json.gz" "$out/sector151-signed-input.json.gz" "$out/scalars-500.json.gz" "$out/mutations.json" > "$out/mutations.log"
stamp ibp         run sector151_verify_ibp.py "$out/tables-500.json.gz" "$out/ibp-checks.json" > "$out/ibp-checks.log"
stamp subsectors  run sector151_verify_subsectors.py "$out/subsector-checks.json" --workers "$workers" > "$out/subsector-checks.log"
stamp physical    run sector151_verify_physical.py "$out/tables-500.json.gz" "$out/physical-checks.json" --tables-paper1 "$out/tables-paper1.json.gz" --workers "$workers" > "$out/physical-checks.log"
stamp costs       run sector151_costs.py "$out/costs.json" --workers "$workers" > "$out/costs.log"
# Optional, read-only: the independent direct T1-row campaign (rows 39-44, untracked,
# maintained elsewhere).  Its checker is run into OUTDIR; nothing under it is written.
if [ -f "$root/reduction/t1_box_direct/check.py" ] && [ -f "$root/reduction/t1_box_direct/receipts/direct.json" ]; then
  stamp t1direct  python3 -B "$root/reduction/t1_box_direct/check.py" --direct "$root/reduction/t1_box_direct/receipts/direct.json" --out "$out/t1-box-direct-compare.json" > "$out/t1-box-direct.log" 2>&1 \
    && echo present > "$out/t1-box-direct.status" || echo failed > "$out/t1-box-direct.status"
else
  echo absent > "$out/t1-box-direct.status"
fi
if [ -n "${CAMPAIGN:-}" ]; then
  stamp firstrun  python3 -B sector151_pinned.py verify "$CAMPAIGN/signed-500.json" > "$out/first-run-verify.log"
fi
stamp compare python3 -B - "$out" "$fx" "${WRITE_FIXTURES:-0}" <<'EOF'
import gzip, hashlib, json, pathlib, shutil, sys
out, fx, write = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), sys.argv[3] == "1"
root = fx.parents[1]
sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()

def stable(x):
    """Drop wall-clock and worker-count fields; everything else is deterministic."""
    if isinstance(x, dict):
        return {k: stable(v) for k, v in x.items() if not any(s in k for s in ("seconds", "wall", "workers", "seconds_per_job"))}
    if isinstance(x, list):
        return [stable(v) for v in x]
    return x

bundle = {"schema": "ttH-sector151-release-checks-v1"}
for name in ("basis-checks", "boundary-checks", "ibp-checks", "subsector-checks", "mutations"):
    bundle[name] = stable(json.loads((out / f"{name}.json").read_text()))
(out / "sector151-checks.json").write_text(json.dumps(bundle, indent=1) + "\n")
phys = stable(json.loads((out / "physical-checks.json").read_text()))
(out / "sector151-physical-checks.json").write_text(json.dumps(phys, indent=1) + "\n")
if json.loads((out / "basis-checks.json").read_text()) != json.loads(gzip.decompress((out / "sector151-release.json.gz").read_bytes()))["checks"]["verify_basis"]:
    sys.exit("verify_basis receipts of the stage and of the release differ")
if not json.loads((out / "mutations.json").read_text())["all_mutations_rejected"]:
    sys.exit("a mutation was not rejected")
# ledger labels == signed-input labels
led = json.loads((out / "sector151-ledger.json").read_text())
raw = json.loads(gzip.decompress((out / "sector151-signed-input.json.gz").read_bytes()))
lab = {k: [",".join(map(str, w)) for w in sorted(map(tuple, v))] for k, v in raw["partition"].items()}
if (lab["new_daughters"] != led["sector151_labels"]["new_daughters"] or lab["direct_only"] != led["sector151_labels"]["direct_only"]
        or lab["known_two_T1_rows"] != led["sector151_labels"]["known_T1_corners_not_added"] or len(raw["labels_571"]) != 571):
    sys.exit("ledger labels and signed-input labels differ")

pairs = {
    "sector151-release.json.gz": "two-loop-gg-sector151-release.json.gz",
    "sector151-cumulative.json": "two-loop-gg-sector151-cumulative.json",
    "sector151-ledger.json": "two-loop-gg-sector151-ledger.json",
    "sector151-checks.json": "two-loop-gg-sector151-checks.json",
}
intermediates = ("tables-500.json.gz", "tables-paper1.json.gz", "scalars-500.json.gz", "scalars-paper1.json.gz", "sector151-signed-input.json.gz")
tracked_inputs = [
    "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz",
    "benchmarks/two-loop-D0496-all-helicity-numerator.json.gz",
    "benchmarks/two-loop-D0937-planar-daughters.json",
    "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json",
    "reduction/fixtures/two-loop-gg-d0937-d0496-shared-triangle-chain.json.gz",
    "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json",
    "reduction/fixtures/two-loop-gg-sector149-dotted-born.json",
    "reduction/fixtures/two-loop-gg-d0496-all-helicity-born.json",
    "reduction/fixtures/two-loop-gg-sector149-scalar-points.json.gz",
    "reduction/fixtures/two-loop-gg-sector87-pinned-basis.json",
    "reduction/fixtures/two-loop-gg-sector87-cumulative.json",
    "reduction/fixtures/two-loop-gg-sector87-scalars-500.json.gz",
    "reduction/fixtures/two-loop-gg-sector87-ledger.json",
    "reduction/fixtures/two-loop-gg-sector213-cumulative.json",
    "reduction/fixtures/two-loop-gg-sector213-scalars-500.json.gz",
    "reduction/fixtures/two-loop-gg-sector213-ledger.json",
    "reduction/fixtures/two-loop-gg-sector94-158-summary.json",
    "reduction/fixtures/two-loop-gg-sector151-first-run.json",
]
here = root / "reduction/cluster"
sources = sorted(p.name for p in here.glob("sector151_*.py")) + ["replay_sector151.sh"]
reused = json.loads((out / "pins.json").read_text())
reused_more = ["sector213_fast.py", "sector213_rational.py", "sector213_release.py", "sector213_support.py", "shared_triangle_chain.py",
               "reduce_shared_triangle_chain.py", "project_d0496_helicities.py", "project_light_box_helicities.py",
               "project_light_box_pair.py", "project_undotted_daughters.py", "dotted_null_pair_scalars.py", "light_box_born.py", "light_box_direct.py"]
t1d = root / "reduction/t1_box_direct"
external = {"path": "reduction/t1_box_direct (untracked, maintained by the direct-master release; read only here)",
            "pinned_sha256": {"receipts/direct.json": "633c38cd0e84e4bbb05f35d36e464a577f1120d5ba820be9617b05ae3c3d27a7",
                              "receipts/compare.json": "aa9bdbac9fe24bdf46485f1d8f7bd62104cba06f3fcf9552ce03a53e7e93ed10",
                              "check.py": "d0d2941925f611bba0709fdfaa78f011f44332ec17551df63ac9f8c1b21e79c6"}}
status = (out / "t1-box-direct.status").read_text().strip()
if status == "present":
    external["this_replay"] = {k: ("equal" if (t1d / k).exists() and sha(t1d / k) == v else "differs") for k, v in external["pinned_sha256"].items()}
    external["this_replay"]["check_py_exit"] = "pass"
else:
    external["this_replay"] = status
(out / "t1-box-direct-reference.json").write_text(json.dumps(external, indent=1) + "\n")
if status == "failed":
    sys.exit("reduction/t1_box_direct/check.py is present but failed")

def close(a, b, path=""):
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k], f"{path}/{k}") for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(close(x, y, path) for x, y in zip(a, b))
    if a == b:
        return True
    try:
        x, y = float(a), float(b)
    except (TypeError, ValueError):
        print("physical receipt differs at", path, a, b)
        return False
    short = len(str(b).replace("-", "").replace(".", "").split("e")[0]) <= 7
    ok = abs(x - y) <= (2e-3 if short else 1e-9) * abs(y) + 1e-14
    if not ok:
        print("physical receipt differs at", path, a, b)
    return ok

if write:
    for a, b in pairs.items():
        shutil.copy(out / a, fx / b)
    shutil.copy(out / "sector151-physical-checks.json", fx / "two-loop-gg-sector151-physical-checks.json")
    manifest = {
        "schema": "ttH-sector151-manifest-v1",
        "replay": "reduction/cluster/replay_sector151.sh OUTDIR [WORKERS]",
        "scope": ("native sector 151 (paper T1 sector 93): 551 new daughters of the six-line chains 95/159/221 + 18 direct-only "
                  "native words (+2 T1 corners, rows 43/44, not added), 39 columns (16 helicities + Born per flavour, route C, "
                  "2 H11, 2 D0496 fit columns), 500 GeV event; cumulative prior + 87 + 213 + 151 for both flavours"),
        "tracked_inputs_sha256": {n: sha(root / n) for n in tracked_inputs},
        "sources_sha256": {n: sha(here / n) for n in sources},
        "reused_release_modules_sha256": {**reused, **{n: sha(here / n) for n in reused_more}},
        "fixture_sha256": {b: sha(fx / b) for b in [*pairs.values(), "two-loop-gg-sector151-physical-checks.json"]},
        "intermediate_sha256": {n: sha(out / n) for n in intermediates},
        "intermediate_bytes": {n: (out / n).stat().st_size for n in intermediates},
        "external_evidence_not_replayed_from_clean_archive": external,
    }
    (fx / "two-loop-gg-sector151-manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    print("fixtures and manifest written")
    sys.exit(0)

if not close(phys, json.loads((fx / "two-loop-gg-sector151-physical-checks.json").read_text())):
    sys.exit("physical checks differ from the tracked receipt beyond quadrature noise")
manifest = json.loads((fx / "two-loop-gg-sector151-manifest.json").read_text())
bad = [a for a, b in pairs.items() if (out / a).read_bytes() != (fx / b).read_bytes()]
bad += [n for n, d in manifest["intermediate_sha256"].items() if sha(out / n) != d]
bad += [n for n, d in manifest["fixture_sha256"].items() if sha(fx / n) != d]
bad += [n for n, d in manifest["tracked_inputs_sha256"].items() if sha(root / n) != d]
bad += [n for n, d in manifest["sources_sha256"].items() if sha(here / n) != d]
bad += [n for n, d in manifest["reused_release_modules_sha256"].items() if sha(here / n) != d]
if bad:
    sys.exit(f"replay differs from the tracked release: {bad}")
print("replay outputs are byte-identical to the tracked fixtures:", len(pairs),
      "| physical receipt within quadrature tolerance | intermediates:", len(manifest["intermediate_sha256"]),
      "| tracked inputs:", len(manifest["tracked_inputs_sha256"]), "| sources:", len(manifest["sources_sha256"]),
      "| reused modules:", len(manifest["reused_release_modules_sha256"]), "| t1_box_direct:", status)
EOF
python3 -B -c "import os; print('loadavg_end', *os.getloadavg())" >> "$out/command-seconds.txt"
python3 -B -c "print('total', round($(date +%s.%N) - $T0, 3))" >> "$out/command-seconds.txt"
cat "$out/compare.log" 2>/dev/null || true
cat "$out/command-seconds.txt"
