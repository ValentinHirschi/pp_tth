#!/usr/bin/env bash
# Rebuild the native n_l^2 double-virtual export and compare it with the fixture.
#   light_squared_double_virtual/regenerate.sh OUT_DIR [--no-build]
# Leaves CARGO_BUILD_BUILD_DIR as exported; honours CARGO_TARGET_DIR. Exit 3 if bytes differ.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"; root="$(dirname "$here")"
out="${1:?usage: regenerate.sh OUT_DIR [--no-build]}"; mkdir -p "$out"
case "$(realpath "$out")" in */target/*|*/target) echo "keep OUT_DIR outside target/" >&2; exit 2;; esac
cd "$root"
if [[ "${2:-}" != "--no-build" ]]; then
  cargo build --release --locked --offline --example light_squared_double_virtual
fi
bin="${CARGO_TARGET_DIR:-$root/target}/release/examples/light_squared_double_virtual"
RAYON_NUM_THREADS=1 "$bin" "$out/native_double_virtual.json" "$out/timings.json"
gzip -n -9 -c "$out/native_double_virtual.json" > "$out/native_double_virtual.json.gz"
python -B "$here/check_double_virtual.py" --native "$out/native_double_virtual.json.gz" --out "$out/report.json" | tail -1
if cmp -s "$out/native_double_virtual.json.gz" "$here/fixtures/native_double_virtual.json.gz"; then
  echo "byte-identical to fixture"
else
  echo "differs from fixture" >&2; exit 3
fi
