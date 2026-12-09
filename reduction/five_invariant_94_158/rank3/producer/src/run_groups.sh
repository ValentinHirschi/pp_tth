#!/usr/bin/env bash
# usage: src/run_groups.sh WORKERS "PRIMES" GROUP...  (resumable: finished (group, prime) skipped)
cd "$(dirname "$0")/.."
source src/env.sh
w=$1; primes=$2; shift 2
for P in $primes; do
  for g in "$@"; do
    [ -f out/res-grp/group-$g-$P.json ] && continue
    $PY src/group3.py recon out/plan-all.json $g $P out/res-grp --workers $w --chunk 1500 > logs/grp-$g-$P.out 2> logs/grp-$g-$P.log
    echo "$(date -u +%H:%M:%S) $g $P rc=$?"
  done
done
echo DONE
