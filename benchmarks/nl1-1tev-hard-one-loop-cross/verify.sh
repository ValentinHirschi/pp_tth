#!/usr/bin/env bash
# Release gate. Run from the repository root through the licensed wrapper:
#   benchmarks/with-symbolica benchmarks/nl1-1tev-hard-one-loop-cross/verify.sh
# Checks input and package pins, builds offline/locked, recomputes both events, enforces every gate,
# compares regenerated tables byte-for-byte and frozen targets, and runs the in-memory negative tests.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
[[ -f one_loop_squared/fixtures/squared_amplitudes_1tev.json ]] || { echo "run from the repository root" >&2; exit 4; }
sha256sum --quiet --strict -c "$here/INPUTS.sha256" || { echo "input pin mismatch" >&2; exit 4; }
(cd "$here" && sha256sum --quiet --strict -c MANIFEST.sha256) || { echo "package pin mismatch" >&2; exit 4; }
"$here/build.sh"
bin="${CARGO_TARGET_DIR:-$here/target}/release/nl1-hard-one-loop-cross"
OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 "$bin" verify --inputs "$here/inputs.json" --targets "$here/targets.json" --tables "$here/results"
