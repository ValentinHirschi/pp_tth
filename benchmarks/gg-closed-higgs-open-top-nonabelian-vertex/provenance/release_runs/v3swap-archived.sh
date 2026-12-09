#!/usr/bin/env bash
cd "$(dirname "$0")/.."
PY=$(cat ../gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG/PYTHON.txt)
OMP_NUM_THREADS=1 $PY -B scripts/replay_factorised.py --point archived --mu2 mt2 --ints runs/ints-archived-v3third.json --atom-cache-in ../gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG/results/atoms_cache/archived-mt.json --out runs/replay-archived-mt-v3third.json > logs/replay-archived-mt-v3third.log 2>&1
echo "v3swap exit $?" >> logs/v3swap-archived.log
