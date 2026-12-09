#!/usr/bin/env bash
# Sequential warm factorised replays (one single-threaded worker). Usage: bash replay_chain.sh JOB [JOB ...]
#   JOB = EVENT:TAG:CACHE[:EXTRA]   (CACHE relative to the working dir; EXTRA e.g. --vertex-numerator-d4)
set -uo pipefail
cd "$(dirname "$0")/.."
D=../gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG
PY=$(cat $D/PYTHON.txt)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for job in "$@"; do
  IFS=: read -r ev tag cache extra <<< "$job"
  $PY -B scripts/replay_factorised.py $extra --point $ev --mu2 mt2 --ints $D/results/integrals/$ev.json \
      --atom-cache-in $cache --out runs/replay-$ev-mt-$tag.json > logs/replay-$ev-mt-$tag.log 2>&1
  echo "$job exit $?"
done
echo replay-chain-done
