#!/usr/bin/env bash
# Build sr15a: offline, locked, at most 3 jobs, dev profile (debug info off in Cargo.toml).
# Requires CARGO_TARGET_DIR outside this package. Exits 3 silently without SYMBOLICA_LICENSE.
set -euo pipefail
[[ -n "${SYMBOLICA_LICENSE:-}" ]] || exit 3
: "${CARGO_TARGET_DIR:?set CARGO_TARGET_DIR to a directory outside this package}"
here="$(cd "$(dirname "$0")/.." && pwd)"
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$here/crate"
exec cargo build --offline --locked -j3 --bin sr15a
