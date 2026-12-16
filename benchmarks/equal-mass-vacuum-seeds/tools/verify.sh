#!/usr/bin/env bash
# verify.sh VACUUM.json : strict parse (exact keys, no duplicates, pinned metadata), independent
# recomputation, exact containment and byte regeneration. Exit 0 pass, 1 refused, 2 usage, 3 no licence.
set -euo pipefail
set +x
[[ -n "${SYMBOLICA_LICENSE:-}" ]] || exit 3
[[ $# -eq 1 ]] || { echo "usage: verify.sh VACUUM.json" >&2; exit 2; }
bin="${EMVS_BIN:-${CARGO_TARGET_DIR:-/nonexistent}/debug/emvs}"
[[ -x "$bin" ]] || { echo "emvs binary not found: run tools/build.sh or set EMVS_BIN" >&2; exit 2; }
exec "$bin" verify "$1"
