#!/usr/bin/env bash
# after the 4-prime group driver: lift all 171 words; add primes until every word lifts (max 8 primes)
cd "$(dirname "$0")/.."
source src/env.sh
export RANK3_MASK=94
while kill -0 $(cat logs/driver-groups94.pid) 2>/dev/null || kill -0 $(cat logs/driver-groups94b.pid) 2>/dev/null; do sleep 20; done
extra="2147482937 2147482921 2147482877 2147482859 2147482811"
for P in "" $extra; do
  if [ -n "$P" ]; then src/run_groups94.sh 10 "$P" g02 g01 g00 >> logs/driver-groups94.log 2>&1; fi
  if $PY src/lift_many.py out94/res-grp out94/obj-all --workers 6 $(cat out94/rank3-wids.txt) > logs/lift94-all.out 2> logs/lift94-all.log; then
    echo "$(date -u +%H:%M:%S) LIFT_OK after extra prime '$P'"; break
  fi
  echo "$(date -u +%H:%M:%S) lift incomplete after extra prime '$P'"
done
echo CHAIN_DONE
