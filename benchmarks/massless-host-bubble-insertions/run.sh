#!/bin/sh
# Full derivation of the package from the pinned inputs.
#   sh run.sh            route 1 (standard-library Python 3): forms.json, results.json; then the quick verification
#   sh run.sh --route2   also reruns route 2 (needs numpy; 6 single-thread processes, about 33 minutes wall, 118 CPU minutes)
# Bytecode is not written (-B); nothing outside this directory is modified.
set -eu
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
$PY -B derive.py
$PY -B analyse.py
if [ "${1:-}" = "--route2" ]; then
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  ( cd route2 && for i in 0 1 2 3 4 5; do $PY -B compare.py --shard $i/6 & done; wait; $PY -B merge.py )
fi
$PY -B verify.py
