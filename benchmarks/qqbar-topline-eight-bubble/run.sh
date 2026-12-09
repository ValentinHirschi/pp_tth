#!/usr/bin/env bash
# Full numerical replay: python3 (numpy + mpmath), at most two single-threaded workers, no scheduler.
#   PY=python3 bash run.sh OUTDIR        -> OUTDIR/<event>--<job>.json  (then: python3 -B assemble.py OUTDIR)
set -euo pipefail
cd "$(dirname "$0")"
OUT=${1:?usage: run.sh OUTDIR}
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$OUT"
EVENTS="archived500 archived750 authors1tev"
jobs1=(); jobs2=()
for e in $EVENTS; do
  jobs1+=("$e box:BOX_A:g5" "$e box:BOX_A:g4:K32" "$e box:BOX_A:g4:deform" "$e box:BOX_A:g4" "$e box:BOX_A:g3" "$e box:BOX_A:g2" "$e box:BOX_A:g1" "$e checks")
  jobs2+=("$e box:BOX_B:g5" "$e box:BOX_B:g4:K32" "$e box:BOX_B:g4:deform" "$e box:BOX_B:g4" "$e box:BOX_B:g3" "$e box:BOX_B:g2" "$e box:BOX_B:g1" "$e base")
done
worker() {
  for j in "$@"; do
    set -- $j
    if [ -s "$OUT/$1--${2//:/-}.json" ]; then continue; fi
    /usr/bin/env time -f "$1 $2 wall=%e user=%U sys=%S maxrss_kB=%M" "$PY" -B compute.py "$1" "$2" "$OUT" >> "$OUT/worker.log" 2>&1
  done
}
worker "${jobs1[@]}" &
worker "${jobs2[@]}" &
wait
echo ALLDONE >> "$OUT/worker.log"
