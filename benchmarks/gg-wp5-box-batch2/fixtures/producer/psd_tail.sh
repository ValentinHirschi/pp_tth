#!/usr/bin/env bash
# v5 glue: replaces the pySecDec part of prod.sh after batch 1 (same packages and order for metric; long_direct with the
# hosts route A can integrate first, then the others; budget check before each long package as pre-registered)
# usage (repository root): psd_tail.sh WAITPID
set -u
V=benchmarks/gg-wp5-box-v5; J=$V/runs/jobs
while kill -0 $1 2>/dev/null; do sleep 10; done
for h in D0499 D0459 D0468 D0487 D0496 D0156 D0158 D0162 D0164 D0155 D0157 D0161 D0163; do bash $V/psd_chain.sh 364-367 $h metric; done
for h in D0464 D0471 D0492 D0499 D0466 D0477 D0494 D0505 D0462 D0474 D0490 D0502 D0459 D0468 D0487 D0496; do
  python3 -B $V/budget.py 35.6 2000 $J/prod.txt > $V/runs/logs/budget-psdlong-$h.json || { echo "budget stop before long $h"; break; }
  bash $V/psd_chain.sh 364-367 $h long_direct
done
echo psd tail finished
