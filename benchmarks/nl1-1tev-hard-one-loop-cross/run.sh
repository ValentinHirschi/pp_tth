#!/usr/bin/env bash
# Table generation only (NOT a gate; use verify.sh). Run from the repository root after build.sh:
#   benchmarks/with-symbolica benchmarks/nl1-1tev-hard-one-loop-cross/run.sh OUTDIR
# Writes OUTDIR/authors_1tev.json and OUTDIR/archived500.json; refuses to overwrite existing files.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
(( $# == 1 )) || { echo "usage: run.sh OUTDIR" >&2; exit 2; }
[[ -d $1 ]] || { echo "OUTDIR must exist" >&2; exit 2; }
bin="${CARGO_TARGET_DIR:-$here/target}/release/nl1-hard-one-loop-cross"
rc=0
for ev in authors_1tev archived500; do
  OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 "$bin" results --inputs "$here/inputs.json" --event "$ev" --out "$1/$ev.json" || rc=1
done
exit $rc
