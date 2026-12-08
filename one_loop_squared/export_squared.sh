#!/usr/bin/env bash
# Regenerate the one-loop squared amplitude fixtures natively and compare them with the
# archived ones. Paths are relative to the repository; OUT_DIR may be anywhere outside target/.
#
#   one_loop_squared/export_squared.sh OUT_DIR [--no-build | --archive-only]
#
# --archive-only skips steps 1-2 and archives/compares an export already in OUT_DIR.
#
# Boundaries:
#   1. build   cargo build --release --locked --offline --example one_loop_squared
#              (no Symbolica permit; uses the exported Cargo build-dir unchanged)
#   2. export  the example, inside the per-user Symbolica permit, one thread. A fresh
#              light-quark boundary is solved unless OUT_DIR/light-boundary-cache exists.
#   3. archive python -B one_loop_squared/archive_squared.py OUT_DIR OUT_DIR/masters OUT_DIR/fixtures
#   4. compare byte-for-byte with one_loop_squared/fixtures (exit 3 on a difference)
# The replay (python -B one_loop_squared/replay_squared.py) needs none of these steps.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
OUT=${1:?usage: export_squared.sh OUT_DIR [--no-build | --archive-only]}
BUILD=${2:-}
mkdir -p "$OUT/masters" "$OUT/logs"
OUT=$(cd "$OUT" && pwd)
stamp() { date -u +%FT%T.%NZ; }
LOG="$OUT/logs/export_squared.log"
: > "$LOG"

# Unpack the archived 1 TeV masters and check them against the manifest.
for ch in qqbar gg; do
  gzip -dc "$ROOT/one_loop_squared/fixtures/squared_masters_${ch}_1tev.json.gz" \
    > "$OUT/masters/master-bank-${ch}-conditioned-values.json"
done
python3 -B "$ROOT/one_loop_squared/replay_squared.py" --verify-masters "$OUT/masters" | tee -a "$LOG"

if [[ "$BUILD" == "--archive-only" ]]; then
  echo "archive-only: using the export already in OUT_DIR" | tee -a "$LOG"
else
if [[ "$BUILD" != "--no-build" ]]; then
  s=$(date +%s.%N)
  (cd "$ROOT" && cargo build --release --locked --offline --example one_loop_squared) 2> "$OUT/logs/build.err"
  echo "build wall $(python3 -B -c "print(round($(date +%s.%N)-$s,1))") s" | tee -a "$LOG"
fi
BIN="${CARGO_TARGET_DIR:-$ROOT/target}/release/examples/one_loop_squared"
sha256sum "$BIN" | sed "s#  .*#  one_loop_squared (example binary)#" | tee -a "$LOG"

echo "queued $(stamp)" | tee -a "$LOG"
flock "/tmp/pp-tth-symbolica-$UID.lock" bash -c '
  echo "acquired $(date -u +%FT%T.%NZ)" >> "$3"
  s=$(date +%s.%N)
  set +e
  env SYMBOLICA_HIDE_BANNER=1 RAYON_NUM_THREADS=1 "$1" "$2" 2> "$2/logs/exporter.err"
  code=$?
  echo "released exit=$code export wall $(python3 -B -c "print(round($(date +%s.%N)-$s,1))") s" >> "$3"
  exit $code' _ "$BIN" "$OUT" "$LOG"
echo "done $(stamp)" | tee -a "$LOG"
fi

python3 -B "$ROOT/one_loop_squared/archive_squared.py" "$OUT" "$OUT/masters" "$OUT/fixtures" | tee -a "$LOG"
status=0
for f in squared_amplitudes_500gev.json squared_amplitudes_1tev.json; do
  if cmp -s "$OUT/fixtures/$f" "$ROOT/one_loop_squared/fixtures/$f"; then
    echo "identical $f" | tee -a "$LOG"
  else
    echo "DIFFERS $f" | tee -a "$LOG"; status=3
  fi
done
exit $status
