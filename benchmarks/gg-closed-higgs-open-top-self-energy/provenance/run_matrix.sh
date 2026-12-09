#!/usr/bin/env bash
# Sequential, single-threaded variant matrix (one python process at a time).
set -u
cd "$(dirname "$0")/.."
PY=$(cat PYTHON.txt)
run() { local tag=$1; shift; [ -s results/$tag.json ] && return; $PY -B scripts/timed.py $tag $PY -B scripts/run_se_exact.py "$@" --out results/$tag.json >> logs/$tag.log 2>&1; tail -1 logs/$tag.log; }
for E in archived authors1TeV; do
  run $E-mt-lstsq-json --point $E --colour lstsq --p5 json
  run $E-mt-exact-json --point $E --p5 json
  run $E-mt-exact-closure --point $E --p5 closure
  run $E-mt-exact-closure-n56 --point $E --p5 closure --n 56
  run $E-mt-exact-closure-dps40 --point $E --p5 closure --dps 40
  run $E-mt-exact-json-dec --point $E --p5 json --mom dec
  run $E-mu1-exact-closure --point $E --p5 closure --mu2 1
  run $E-mt-exact-closure-reftop --point $E --p5 closure --ref-top
done
run sqrt750-mt-exact-closure --point sqrt750 --p5 closure
run sqrt750-mt-exact-json-dec --point sqrt750 --p5 json --mom dec
echo MATRIX_DONE
