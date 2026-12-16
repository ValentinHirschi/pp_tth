#!/usr/bin/env bash
# Build the emvs binary: cargo build --offline --locked -j3 (dev profile, binary at $CARGO_TARGET_DIR/debug/emvs).
# Needs SYMBOLICA_LICENSE (fails closed, silent exit 3) and an absolute CARGO_TARGET_DIR outside the package.
# Does not set or change any other Cargo configuration.
set -euo pipefail
set +x
[[ -n "${SYMBOLICA_LICENSE:-}" ]] || exit 3
pkg="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
td="${CARGO_TARGET_DIR:-}"
[[ -n "$td" && "$td" == /* ]] || { echo "set CARGO_TARGET_DIR to an absolute directory outside the package" >&2; exit 2; }
mkdir -p -- "$td"
tdr="$(cd -- "$td" && pwd -P)"
case "$tdr/" in "$pkg"/*) echo "CARGO_TARGET_DIR must be outside the package" >&2; exit 2 ;; esac
exec cargo build --offline --locked -j3 --manifest-path "$pkg/crate/Cargo.toml" --bin emvs
