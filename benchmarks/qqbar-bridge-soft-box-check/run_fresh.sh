#!/usr/bin/env bash
# Fresh numerical rerun of the independent soft-box epsilon^-1..epsilon^1 evaluation.
#   benchmarks/qqbar-bridge-soft-box-check/run_fresh.sh PYTHON OUTDIR
# PYTHON needs numpy, sympy and mpmath.  OUTDIR must not exist.  Every job is single-threaded;
# the twelve jobs run concurrently (about 4 min wall, about 12-14 CPU-min in total, on a shared host).
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
PY="${1:?python with numpy/sympy/mpmath}"; OUT="${2:?new output directory}"
[ -e "$OUT" ] && { echo "refusing to overwrite $OUT" >&2; exit 2; }
mkdir -p "$OUT/runs" "$OUT/logs"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
A="$HERE/inputs/authors1tev-point.json"; V="$HERE/inputs/archived-point.json"
run(){ name=$1; shift; { TIMEFORMAT="wall_s=%R user_s=%U sys_s=%S"; time "$PY" -B "$HERE/soft_box_eps1.py" "$@" "$OUT/runs/$name.json" ${WARM:-}; echo "exit=$?"; } > "$OUT/logs/$name.log" 2>&1; }
date -u +%Y-%m-%dT%H:%M:%SZ > "$OUT/logs/start-utc.txt"
WARM=warm run 1tev-mt-N128-l4 $A mt2 128 4.0 1 &
run 1tev-mt-N96-l3   $A mt2 96 3.0 1 &
run 1tev-mt-N96-l4   $A mt2 96 4.0 1 &
run 1tev-mt-N128-l3  $A mt2 128 3.0 1 &
run 1tev-mt-N160-l4  $A mt2 160 4.0 1 &
run 1tev-mt-N160-l5  $A mt2 160 5.0 1 &
SOFTBOX_SMOOTH=quintic run 1tev-mt-N128-l4-quintic $A mt2 128 4.0 1 &
run 1tev-mu2authors-N128-l4 $A 30625.0 128 4.0 1 &
run 1tev-mu2one-N128-l4 $A 1.0 128 4.0 1 &
run 1tev-mt-N96-l4-wrongsheet $A mt2 96 4.0 -1 &
run 500-mt-N128-l4 $V mt2 128 4.0 1 &
run 500-mt-N96-l3  $V mt2 96 3.0 1 &
wait
date -u +%Y-%m-%dT%H:%M:%SZ > "$OUT/logs/end-utc.txt"
