#!/usr/bin/env bash
# mask 94: usage: src/run_groups94.sh WORKERS "PRIMES" GROUP...  (resumable)
cd "$(dirname "$0")/.."
source src/env.sh
export RANK3_MASK=94
w=$1; primes=$2; shift 2
for P in $primes; do
  for g in "$@"; do
    [ -f out94/res-grp/group-$g-$P.json ] && continue
    $PY src/group3.py recon out94/plan-all-v2.json $g $P out94/res-grp --degdir out94/deg-all --workers $w --chunk 1500 > logs/grp94-$g-$P.out 2> logs/grp94-$g-$P.log
    echo "$(date -u +%H:%M:%S) $g $P rc=$?"
  done
done
echo DONE
