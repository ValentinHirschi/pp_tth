#!/usr/bin/env bash
# Run the analytic solve: tools/run.sh OUT.json AUDIT.json [FIXTURE.json]
# FIXTURE defaults to the bundled fixtures/kinematics.json. Existing OUT or AUDIT files are never overwritten.
# Exits 3 silently without SYMBOLICA_LICENSE.
set -euo pipefail
[[ -n "${SYMBOLICA_LICENSE:-}" ]] || exit 3
: "${CARGO_TARGET_DIR:?set CARGO_TARGET_DIR (same as for build.sh)}"
[[ $# -eq 2 || $# -eq 3 ]] || { echo "usage: tools/run.sh OUT.json AUDIT.json [FIXTURE.json]" >&2; exit 2; }
here="$(cd "$(dirname "$0")/.." && pwd)"
[[ ! -e "$1" && ! -e "$2" ]] || { echo "refusing to overwrite an existing output file" >&2; exit 2; }
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1
exec "$CARGO_TARGET_DIR/debug/sr15a" solve "${3:-$here/fixtures/kinematics.json}" "$1" "$2"
