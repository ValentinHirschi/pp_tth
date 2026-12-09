#!/usr/bin/env bash
# Central quadrature order n = 72 (n40 is not converged at 30 digits at 1 TeV); sequential, single-threaded.
set -u
cd "$(dirname "$0")/.."
PY=$(cat PYTHON.txt)
run() { local tag=$1; shift; [ -s results/$tag.json ] && return; $PY -B scripts/timed.py $tag $PY -B scripts/run_se_exact.py "$@" --out results/$tag.json >> logs/$tag.log 2>&1; tail -1 logs/$tag.log; }
for E in archived authors1TeV sqrt750; do
  run $E-mt-exact-closure-n72 --point $E --p5 closure --n 72
  run $E-mt-exact-closure-n56 --point $E --p5 closure --n 56
  run $E-mt-exact-closure-n72-dps40 --point $E --p5 closure --n 72 --dps 40
  run $E-mt-exact-json-n72 --point $E --p5 json --n 72
  run $E-mt-exact-json-dec-n72 --point $E --p5 json --mom dec --n 72
  run $E-mu1-exact-closure-n72 --point $E --p5 closure --mu2 1 --n 72
  run $E-mt-exact-closure-n72-reftop --point $E --p5 closure --n 72 --ref-top
done
echo MATRIX72_DONE
