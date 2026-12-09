#!/usr/bin/env bash
# Practical replay (minutes, numpy, NPROC worker processes, one BLAS/OpenMP thread each).
# Run from the pp_tth repository root:  benchmarks/renormalization/gg-heavy-six-boxes-check/replay.sh OUTDIR [NPROC]
# It reruns, with the bundled byte-identical producer and reviewer code, every cheap production step that has an
# archived counterpart and compares the results bit for bit; it then reruns the release-added producer controls
# and a cheap-rule small-step stencil.  The costly convergence and stencil runs are in optional.sh.
set -euo pipefail
K=benchmarks/renormalization/gg-heavy-six-boxes-check
OUT=${1:?usage: replay.sh OUTDIR [NPROC]}
NP=${2:-2}
mkdir -p "$OUT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
FX=$K/producer/fixture_events.json
TIMES="$OUT/times.tsv"
: > "$TIMES"
step() {
  local name=$1; shift
  local t0=$(date +%s.%N)
  "$@" > "$OUT/$name.log" 2>&1 || { echo "FAILED $name"; tail -5 "$OUT/$name.log"; exit 1; }
  local t1=$(date +%s.%N)
  local dt=$(awk -v a="$t0" -v b="$t1" 'BEGIN { printf "%.2f", b - a }')
  printf '%s\t%s\n' "$name" "$dt" >> "$TIMES"
  printf '%-40s %8s s\n' "$name" "$dt"
}
step fixture python3 -B $K/producer/src/extract_events.py benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json "$OUT/fixture_events.json"
step producer_sanity python3 -B $K/producer/src/sanity.py "$FX"
# selftest.py asks rev.integrate for 8 workers; pre-create the module pool with NPROC workers (same numbers)
step reviewer_selftest sh -c "python3 -B -c \"import multiprocessing as mp, runpy, sys; sys.path.insert(0, '$K/reviewer/src'); import rev; rev._POOL = mp.get_context('fork').Pool($NP); sys.argv = ['selftest.py', '$FX']; runpy.run_path('$K/reviewer/src/selftest.py', run_name='__main__')\" > '$OUT/reviewer_selftest.json'"
for ev in archived_500gev authors_1tev; do
  step producer_scan_$ev python3 -B $K/producer/src/scan1.py "$FX" $ev 32 0.5 "$OUT/producer_scan_${ev}_n32_l0.5.json"
  for spec in "base:" "dropE2:--drop E2" "dropdnum:--drop dnum" "wrongsheet:--sheet -1" "mu1:--mu2 1.0" \
              "furry:--colour uniform_f" "hel:--pol helicity --perpol" "gaugeshift:--pol gaugeshift"; do
    tag=${spec%%:*}; extra=${spec#*:}
    step reviewer_${ev}_c416_$tag python3 -B $K/reviewer/src/run.py "$FX" $ev "$OUT/${ev}_c416_$tag.json" $NP 4 16 1.0 $extra
  done
done
step release_controls python3 -B $K/release_controls.py "$OUT/release-controls.json" $NP
step producer_fd_extra_500_cheap python3 -B $K/producer/src/fd_extra.py "$FX" archived_500gev "$OUT/fdx_cheap_archived_500gev.json" $NP 2.5e-4 5e-4 4 16 1.0
step compare python3 -B $K/verify.py --fresh-replay "$OUT" --record "$OUT/practical-replay.json"
step verify python3 -B $K/verify.py
echo "replay complete: $OUT"
