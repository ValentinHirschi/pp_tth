#!/usr/bin/env bash
# Clean out-of-tree cold replay of the independent V2/V3 check (about 4 minutes, two single-threaded workers).
#   benchmarks/gg-closed-higgs-open-top-nonabelian-vertex-v2v3-check/replay.sh OUTDIR [PYTHON]
# PYTHON needs mpmath (the evidence was produced with Python 3.13.11, mpmath 1.3.0); default: python3.
# The bundled reviewer sources are copied to OUTDIR/reviewer and run there (they write next to themselves);
# public inputs are read from this checkout (PP_TTH_ROOT), the original review modules from its git history
# (commit 66a4f6b).  Nothing inside the checkout is written.  The fresh outputs are then compared with the
# bundled evidence (compare_replay.py) and verify.py runs every gate.
set -euo pipefail
K="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$K/../.." && pwd)"
OUT=${1:?usage: replay.sh OUTDIR [PYTHON]}
PY=${2:-python3}
mkdir -p "$OUT/reviewer" "$OUT/check"
OUT="$(cd "$OUT" && pwd)"
export PP_TTH_ROOT="$ROOT" C32_REVIEWER_SRC="$OUT/reviewer" PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cp "$K"/reviewer/src/*.py "$OUT/reviewer/"
T="$OUT/times.tsv"; : > "$T"
STEP="$PY -B $K/check/run_step.py $T"
# worker 1: the frozen review chain (blind freeze of both events, unblind audit, V3 isolation)
( cd "$OUT/reviewer" \
  && $STEP freeze_both "$OUT/reviewer/freeze.log" -- "$PY" -B indep_freeze_blind.py --event both \
  && $STEP unblind_audit "$OUT/reviewer/unblind.log" -- "$PY" -B indep_unblind_audit.py \
  && $STEP v3_isolation "$OUT/reviewer/isolation.log" -- "$PY" -B indep_v3_isolation.py ) &
W1=$!
# worker 2: the release-added checks (input charts over all 2048 cells, Class A anchor)
( $STEP chart_audit "$OUT/check/chart.log" -- "$PY" -B "$K/check/chart_audit.py" --out "$OUT/check/chart_audit.json.gz" \
  && $STEP class_a_anchor "$OUT/check/classa.log" -- "$PY" -B "$K/check/class_a_anchor.py" --out "$OUT/check/class_a_anchor.json.gz" ) &
W2=$!
wait $W1; wait $W2
$STEP compare "$OUT/compare.log" -- "$PY" -B "$K/check/compare_replay.py" "$OUT" --record "$OUT/cold-replay.json"
$STEP verify "$OUT/verify.log" -- "$PY" -B "$K/verify.py"
cat "$OUT/compare.log"; tail -n 3 "$OUT/verify.log"
echo "replay complete: $OUT"
