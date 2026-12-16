#!/usr/bin/env bash
# Offline, locked release build. Final binary under $CARGO_TARGET_DIR/release/ (default: target/ inside this directory).
# Cargo intermediates follow your Cargo build-dir configuration (not changed here).
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
exec cargo build --offline --locked --release -j3 --manifest-path "$here/Cargo.toml"
