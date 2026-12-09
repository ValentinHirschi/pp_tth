#!/usr/bin/env bash
# Focused box-atom refinement at the archived event, mu = m_t: two single-threaded workers.
# Usage: bash refine_chain.sh M4 [M4 ...]   (one background worker per M4; at most two at a time by the caller)
set -euo pipefail
cd "$(dirname "$0")"
WD=$(cd .. && pwd)
D=$WD/../gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG
PY=$(cat $D/PYTHON.txt)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for m in "$@"; do
  $PY -B refine_box_atoms.py --cache-in $D/results/atoms_cache/archived-mt.json --m4 $m \
      --out $WD/runs/atoms-archived-mt-box-m4_$m.json > $WD/logs/refine-m4_$m.log 2>&1 &
done
wait
echo refine-done "$@"
