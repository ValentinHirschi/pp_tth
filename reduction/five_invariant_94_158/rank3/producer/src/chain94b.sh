#!/usr/bin/env bash
# mask 94: wait for the parallel prime drivers, then lift; add primes sequentially only if still needed
cd "$(dirname "$0")/.."
source src/env.sh
export RANK3_MASK=94
for f in logs/driver-groups94c.pid logs/driver-groups94d.pid logs/driver-groups94e.pid; do
  while kill -0 $(cat $f) 2>/dev/null; do sleep 20; done
done
for P in "" 2147482859 2147482811; do
  if [ -n "$P" ]; then src/run_groups94.sh 10 "$P" g02 g01 g00 >> logs/driver-groups94.log 2>&1; fi
  if $PY src/lift_many.py out94/res-grp out94/obj-all --workers 6 $(cat out94/rank3-wids.txt) > logs/lift94-all.out 2> logs/lift94-all.log; then
    echo "$(date -u +%H:%M:%S) LIFT_OK after extra prime '$P'"; break
  fi
  echo "$(date -u +%H:%M:%S) lift incomplete after extra prime '$P'"
done
echo CHAIN_DONE
