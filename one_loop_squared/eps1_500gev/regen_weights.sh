#!/usr/bin/env bash
# Regenerate the native depth-5 IBP weights of the archived 500 GeV event and compare them with the fixtures.
#
#   one_loop_squared/eps1_500gev/regen_weights.sh OUT_DIR [--no-build]
#
#   1. build   cargo build --release --locked --offline --example one_loop_squared_eps1_weights
#              (Cargo's exported build-dir is used unchanged; set CARGO_TARGET_DIR to keep binaries elsewhere)
#   2. export  full weights (both channels) and the closed-light-quark subset, one thread each, through the
#              project launcher benchmarks/with-symbolica (no licence is printed or needed by this script)
#   3. compare with fixtures/weights_*_L5{,_subset}.json.gz: every key except the measured `seconds`
#              must be equal (exit 3 on a difference)
# The replay (release_eps1.py) needs none of these steps. OUT_DIR may be anywhere outside target/.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
OUT=${1:?usage: regen_weights.sh OUT_DIR [--no-build]}
mkdir -p "$OUT/weights" "$OUT/weights-light" "$OUT/logs"
OUT=$(cd "$OUT" && pwd)
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
TGT=${CARGO_TARGET_DIR:-$ROOT/target}
if [[ "${2:-}" != "--no-build" ]]; then
  s=$(date +%s.%N)
  (cd "$ROOT" && cargo build --release --locked --offline --example one_loop_squared_eps1_weights) \
    > "$OUT/logs/build.log" 2>&1
  echo "build wall $(python3 -B -c "print(round($(date +%s.%N)-$s,1))") s" | tee -a "$OUT/logs/build.log"
fi
BIN="$TGT/release/examples/one_loop_squared_eps1_weights"
sha256sum "$BIN" | tee "$OUT/logs/binary.sha256"
cp "$HERE/fixtures/light_graphs.json" "$OUT/weights-light/light_graphs.json"
s=$(date +%s.%N)
"$ROOT/benchmarks/with-symbolica" "$BIN" "$OUT/weights" 5 2> "$OUT/logs/export-full.err"
echo "export full wall $(python3 -B -c "print(round($(date +%s.%N)-$s,1))") s" | tee -a "$OUT/logs/export-full.err"
s=$(date +%s.%N)
"$ROOT/benchmarks/with-symbolica" "$BIN" "$OUT/weights-light" 5 "$OUT/weights-light/light_graphs.json" \
  2> "$OUT/logs/export-light.err"
echo "export light wall $(python3 -B -c "print(round($(date +%s.%N)-$s,1))") s" | tee -a "$OUT/logs/export-light.err"
python3 -B - "$HERE/fixtures" "$OUT" <<'PY'
import gzip, json, sys
from pathlib import Path
fix, out = Path(sys.argv[1]), Path(sys.argv[2])
bad = []
for ch in ("gg", "qqbar"):
    for name, sub in ((f"weights_{ch}_L5.json", "weights"), (f"weights_{ch}_L5_subset.json", "weights-light")):
        a = json.loads(gzip.decompress((fix / f"{name}.gz").read_bytes()))
        b = json.loads((out / sub / name).read_text())
        sa, sb = a.pop("seconds"), b.pop("seconds")
        keys = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
        print(f"{name}: {'equal' if not keys else 'DIFFERENT ' + str(keys)} (seconds: fixture {sa}, now {sb})")
        bad += keys
# the light subset list must be the light_loop_graphs of the full export
full = {ch: json.loads((out / f"weights/weights_{ch}_L5.json").read_text())["light_loop_graphs"] for ch in ("gg", "qqbar")}
sub = json.loads((fix / "light_graphs.json").read_text())
print("light subset = light_loop_graphs of the full export:", full == sub)
sys.exit(3 if bad or full != sub else 0)
PY
