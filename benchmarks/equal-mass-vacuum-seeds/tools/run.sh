#!/usr/bin/env bash
# run.sh VACUUM.json AUDIT.json : compute, write both files (never overwrites), read back, print digests.
# Binary: $EMVS_BIN or $CARGO_TARGET_DIR/debug/emvs. Exit: 0 pass, 1 check failed, 2 usage or
# existing output, 3 no licence (silent), 5 error.
set -euo pipefail
set +x
[[ -n "${SYMBOLICA_LICENSE:-}" ]] || exit 3
[[ $# -eq 2 ]] || { echo "usage: run.sh VACUUM.json AUDIT.json" >&2; exit 2; }
pkg="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
bin="${EMVS_BIN:-${CARGO_TARGET_DIR:-/nonexistent}/debug/emvs}"
[[ -x "$bin" ]] || { echo "emvs binary not found: run tools/build.sh or set EMVS_BIN" >&2; exit 2; }
for o in "$1" "$2"; do
  if [[ -e "$o" || -L "$o" ]]; then echo "output exists, nothing written" >&2; exit 2; fi
  d="$(cd -- "$(dirname -- "$o")" 2>/dev/null && pwd -P)" || { echo "output directory missing" >&2; exit 2; }
  case "$d/" in "$pkg"/*) echo "outputs must be outside the package" >&2; exit 2 ;; esac
done
rc=0
"$bin" solve "$1" "$2" || rc=$?
if (( rc == 0 )); then
  echo "vacuum_sha256=$(sha256sum < "$1" | cut -d' ' -f1) audit_sha256=$(sha256sum < "$2" | cut -d' ' -f1)"
fi
exit "$rc"
