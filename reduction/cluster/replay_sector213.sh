#!/usr/bin/env bash
# Sector-213 release replay (both flavours) from tracked inputs only.
# Usage: reduction/cluster/replay_sector213.sh OUTDIR [WORKERS]
#
# One raw reduction route: exact one-loop Laporta at rational eps samples of each
# fixed chart + Thiele reconstruction (sector213_tables.py), once per endpoint.
# Everything else reads those tables.  Pure Python (Fractions + mpmath via uv);
# no Cargo build, no cluster jobs, no untracked campaign files.  Deterministic
# outputs are compared byte for byte with the tracked fixtures and the manifest.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
out=$(mkdir -p "$1" && cd "$1" && pwd)
workers=${2:-12}
export PYTHONDONTWRITEBYTECODE=1
run() { uv run --no-project --offline --with mpmath python -B "$@"; }
stamp() { local name=$1; shift; local t0 t1; t0=$(date +%s.%N); "$@"; t1=$(date +%s.%N);
          python3 -B -c "print('$name', round($t1 - $t0, 3))" >> "$out/command-seconds.txt"; }
fx="$root/reduction/fixtures"
cd "$here"
: > "$out/command-seconds.txt"
stamp tables500     run sector213_tables.py "$out/tables-500.json.gz" --workers "$workers" --timing "$out/tables-500.timing.json" > "$out/tables-500.log"
stamp tablesP1      run sector213_tables.py "$out/tables-paper1.json.gz" --point fixed_mass_paper1 --workers "$workers" --timing "$out/tables-paper1.timing.json" > "$out/tables-paper1.log"
stamp scalars500    run sector213_scalars.py "$out/tables-500.json.gz" "$out/scalars-500.json.gz" --timing "$out/scalars-500.timing.json" > "$out/scalars-500.log"
stamp scalarsP1     run sector213_scalars.py "$out/tables-paper1.json.gz" "$out/scalars-paper1.json.gz" --point fixed_mass_paper1 --timing "$out/scalars-paper1.timing.json" > "$out/scalars-paper1.log"
stamp boundaries    run sector213_check_boundaries.py "$out/scalars-500.json.gz" "$out/scalars-paper1.json.gz" --output "$out/boundary-checks.json" > "$out/boundary-checks.log"
stamp ledger        run sector213_support.py "$out/sector213-ledger.json" > "$out/sector213-ledger.log"
stamp release       run sector213_release.py "$out/sector213-release.json.gz" --tables "$out/tables-500.json.gz" --scalars "$out/scalars-500.json.gz" --workers "$workers" --timing "$out/sector213-release.timing.json" > "$out/sector213-release.log"
stamp blackbox      run sector213_blackbox.py "$out" "$out" --timing "$out/sector213-blackbox.timing.json" > "$out/sector213-blackbox.log"
stamp cumulative    run sector213_release_cumulative.py "$out/sector213-release.json.gz" "$out/sector213-cumulative.json" > "$out/sector213-cumulative.log"
# The black box's own comparison, strict (--rel 0), on each producer file (exit 0 required).
for f in "$out"/sector213-blackbox-producer-*.json; do
  python3 -B sector213_blackbox_reference.py "$f" --rel 0 > "${f%.json}.check.log"
done
python3 -B sector213_blackbox_reference.py --self-test > "$out/sector213-blackbox-reference-selftest.log"
stamp compare python3 -B - "$out" "$fx" <<'EOF'
import gzip, hashlib, json, pathlib, sys
out, fx = map(pathlib.Path, sys.argv[1:3])
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
points = ("500_GeV", "fixed_mass_paper1")
bundle = {
    "schema": "ttH-sector213-release-checks-v1",
    "boundaries": json.loads((out / "boundary-checks.json").read_text()),
    "blackbox": json.loads((out / "sector213-blackbox-checks.json").read_text()),
    "blackbox_producers": {f"{p}-{b}": json.loads((out / f"sector213-blackbox-producer-{p}-{b}.json").read_text())
                           for p in points for b in ("s4", "s0")},
}
(out / "sector213-checks.json").write_text(json.dumps(bundle, indent=1) + "\n")
pairs = {
    "sector213-release.json.gz": "two-loop-gg-sector213-release.json.gz",
    "sector213-cumulative.json": "two-loop-gg-sector213-cumulative.json",
    "sector213-checks.json": "two-loop-gg-sector213-checks.json",
    "sector213-ledger.json": "two-loop-gg-sector213-ledger.json",
}
manifest = json.loads((fx / "two-loop-gg-sector213-manifest.json").read_text())
bad = [a for a, b in pairs.items() if (out / a).read_bytes() != (fx / b).read_bytes()]
bad += [n for n, d in manifest["intermediate_sha256"].items() if sha(out / n) != d]
bad += [n for n, d in manifest["fixture_sha256"].items() if sha(fx / n) != d]
bad += [n for n, d in manifest["tracked_inputs_sha256"].items() if sha(fx.parents[1] / n) != d]
if bad:
    sys.exit(f"replay differs from the tracked release: {bad}")
print("replay outputs are byte-identical to the tracked fixtures:", len(pairs),
      "| intermediates match the manifest:", len(manifest["intermediate_sha256"]))
EOF
cat "$out/command-seconds.txt"
