#!/usr/bin/env bash
# Sector-87 release replay (both flavours) from tracked inputs only.
# Usage: reduction/cluster/replay_sector87.sh OUTDIR [WORKERS]
#
# One raw reduction route: exact one-loop Laporta at rational eps samples of each
# fixed chart + Thiele reconstruction (sector87_tables.py), once per endpoint.
# Everything else reads those tables.  Generic operations reuse the sector-213
# release modules (sector213_rational, sector213_fast, sector213_support,
# sector213_release, sector213_release_cumulative).  Pure Python (Fractions +
# mpmath; numpy only for the D0496 colour re-derivation) via uv; no Cargo build,
# no cluster jobs, no untracked campaign files.  Deterministic outputs are
# compared byte for byte with the tracked fixtures and the manifest.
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
T0=$(date +%s.%N)
stamp basis       run sector87_masters.py "$out/basis-checks.json" > "$out/basis-checks.log"   # verify_basis: literal T1 rows
stamp tables500   run sector87_tables.py "$out/tables-500.json.gz" --workers "$workers" --timing "$out/tables-500.timing.json" > "$out/tables-500.log"
stamp tablesP1    run sector87_tables.py "$out/tables-paper1.json.gz" --point fixed_mass_paper1 --workers "$workers" --timing "$out/tables-paper1.timing.json" > "$out/tables-paper1.log"
stamp scalars500  run sector87_scalars.py "$out/tables-500.json.gz" "$out/scalars-500.json.gz" --timing "$out/scalars-500.timing.json" > "$out/scalars-500.log"
stamp scalarsP1   run sector87_scalars.py "$out/tables-paper1.json.gz" "$out/scalars-paper1.json.gz" --point fixed_mass_paper1 --timing "$out/scalars-paper1.timing.json" > "$out/scalars-paper1.log"
stamp boundaries  run sector87_check_boundaries.py "$out/scalars-500.json.gz" "$out/scalars-paper1.json.gz" --output "$out/boundary-checks.json" > "$out/boundary-checks.log"
stamp ledger      run sector87_support.py "$out/sector87-ledger.json" > "$out/sector87-ledger.log"
stamp release     run sector87_release.py "$out/sector87-release.json.gz" --tables "$out/tables-500.json.gz" --scalars "$out/scalars-500.json.gz" --words "$out/sector87-signed-input.json.gz" --workers "$workers" --timing "$out/sector87-release.timing.json" > "$out/sector87-release.log"
stamp cumulative  run sector87_release_cumulative.py "$out/sector87-release.json.gz" "$out/sector87-cumulative.json" > "$out/sector87-cumulative.log"
stamp ibp         run sector87_verify_ibp.py "$out/tables-500.json.gz" "$out/ibp-checks.json" > "$out/ibp-checks.log"
stamp subsectors  run sector87_verify_subsectors.py "$out/subsector-checks.json" --workers "$workers" > "$out/subsector-checks.log"
stamp physical    run sector87_verify_physical.py "$out/tables-500.json.gz" "$out/physical-checks.json" --workers "$workers" > "$out/physical-checks.log"
stamp compare python3 -B - "$out" "$fx" <<'EOF'
import gzip, hashlib, json, pathlib, sys
out, fx = map(pathlib.Path, sys.argv[1:3])
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

def stable(x):
    """Drop wall-clock and worker-count fields; everything else is deterministic."""
    if isinstance(x, dict):
        return {k: stable(v) for k, v in x.items()
                if not any(s in k for s in ("seconds", "wall", "workers"))}
    if isinstance(x, list):
        return [stable(v) for v in x]
    return x

bundle = {"schema": "ttH-sector87-release-checks-v2"}
for name in ("basis-checks", "boundary-checks", "ibp-checks", "subsector-checks"):
    bundle[name] = stable(json.loads((out / f"{name}.json").read_text()))
(out / "sector87-checks.json").write_text(json.dumps(bundle, indent=1) + "\n")
# Direct-parameter quadratures reproduce to ~1e-16, not bit for bit: tolerance comparison.
phys = stable(json.loads((out / "physical-checks.json").read_text()))
(out / "sector87-physical-checks.json").write_text(json.dumps(phys, indent=1) + "\n")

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
        return False
    short = len(str(b).replace("-", "").replace(".", "").split("e")[0]) <= 7  # formatted summary
    tol = 2e-3 * abs(y) if short else 1e-12 * abs(y)
    ok = abs(x - y) <= tol + 1e-14
    if not ok:
        print("physical receipt differs at", path, a, b)
    return ok

if not close(phys, json.loads((fx / "two-loop-gg-sector87-physical-checks.json").read_text())):
    sys.exit("physical checks differ from the tracked receipt beyond quadrature noise")
# Box f=0 (row 41 alone; canonical leading weight 2): in canonical row-41 units the
# direct - T1 difference must be pure weight-5 truncation.  Fit
# D/eps^4 = dw4 + w5 eps + w6 eps^2 over eps = 1/50, 1/100, 1/200 (binary64 suffices).
bank = json.loads((fx.parents[1] / "benchmarks/two-loop-D0937-planar-daughters.json").read_text())
w41 = [complex(float(x["re"]), float(x["im"])) for r in bank["canonical"] if r["published_row"] == 41 for x in r["coefficients"]]
box_fit = {}
for bd in ("s4", "s0"):
    rows = []
    for e in (50, 100, 200):
        v = phys["regulators"][f"1/{e}"][bd]["[1, 1, 1, 0, 0]"]
        d, t = (complex(float(a), float(b)) for a, b in (v["direct"], v["T1_route"]))
        T = sum(c * (1 / e) ** k for k, c in enumerate(w41))
        rows.append((1 / e, (d - t) / t * T * e**4))
    (e1, y1), (e2, y2), (e3, y3) = rows
    # Newton divided differences for y = a + b e + c e^2
    f12, f23 = (y2 - y1) / (e2 - e1), (y3 - y2) / (e3 - e2)
    cc = (f23 - f12) / (e3 - e1); bb = f12 - cc * (e1 + e2); aa = y1 - bb * e1 - cc * e1**2
    box_fit[bd] = {"weight4_mismatch_over_w4": abs(aa) / abs(w41[4]), "w5_fit": [round(bb.real, 3), round(bb.imag, 3)]}
    if abs(aa) / abs(w41[4]) > 1e-3 or abs(w41[1]) > 1e-40:
        sys.exit(f"box f=0 / row 41: not pure weight-5 truncation ({bd}: {box_fit[bd]})")
print("box f=0 (row 41) weight-4 mismatch / |w4|:", {b: f"{v['weight4_mismatch_over_w4']:.2e}" for b, v in box_fit.items()})
if json.loads((out / "basis-checks.json").read_text()) != json.loads(gzip.decompress((out / "sector87-release.json.gz").read_bytes()))["checks"]["verify_basis"]:
    sys.exit("verify_basis receipts differ")
# The 571 labels of the ledger and of the raw signed input coincide.
led = json.loads((out / "sector87-ledger.json").read_text())
raw = json.loads(gzip.decompress((out / "sector87-signed-input.json.gz").read_bytes()))
lab = {k: [",".join(map(str, w)) for w in sorted(map(tuple, v))] for k, v in raw["partition"].items()}
if (lab["new_daughters"] != led["sector87_labels"]["new_daughters"]
        or lab["direct_only"] != led["sector87_labels"]["direct_only"]
        or lab["known_two_T1_rows"] != led["sector87_labels"]["known_T1_corners_not_added"]
        or len(raw["labels_571"]) != 571):
    sys.exit("ledger labels and signed-input labels differ")
pairs = {
    "sector87-release.json.gz": "two-loop-gg-sector87-release.json.gz",
    "sector87-signed-input.json.gz": "two-loop-gg-sector87-signed-input.json.gz",
    "scalars-500.json.gz": "two-loop-gg-sector87-scalars-500.json.gz",
    "sector87-cumulative.json": "two-loop-gg-sector87-cumulative.json",
    "sector87-checks.json": "two-loop-gg-sector87-checks.json",
    "sector87-ledger.json": "two-loop-gg-sector87-ledger.json",
}
manifest = json.loads((fx / "two-loop-gg-sector87-manifest.json").read_text())
bad = [a for a, b in pairs.items() if (out / a).read_bytes() != (fx / b).read_bytes()]
bad += [n for n, d in manifest["intermediate_sha256"].items() if sha(out / n) != d]
bad += [n for n, d in manifest["fixture_sha256"].items() if sha(fx / n) != d]
bad += [n for n, d in manifest["tracked_inputs_sha256"].items() if sha(fx.parents[1] / n) != d]
if bad:
    sys.exit(f"replay differs from the tracked release: {bad}")
print("replay outputs are byte-identical to the tracked fixtures:", len(pairs),
      "| intermediates match the manifest:", len(manifest["intermediate_sha256"]),
      "| tracked inputs match:", len(manifest["tracked_inputs_sha256"]))
EOF
python3 -B -c "print('total', round($(date +%s.%N) - $T0, 3))" >> "$out/command-seconds.txt"
cat "$out/command-seconds.txt"
