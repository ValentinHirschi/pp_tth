#!/usr/bin/env bash
# after the 4-prime group driver: lift all 171 words; add primes until every word lifts (max 8 primes)
cd "$(dirname "$0")/.."
source src/env.sh
while kill -0 $(cat logs/driver-groups.pid) 2>/dev/null; do sleep 20; done
extra="2147482921 2147482877 2147482859 2147482811"
for P in "" $extra; do
  if [ -n "$P" ]; then src/run_groups.sh 10 "$P" g02 g01 g00 >> logs/driver-groups.log 2>&1; fi
  if $PY src/lift_many.py out/res-grp out/obj-all --workers 6 $(cat out/rank3-wids.txt) > logs/lift-all.out 2> logs/lift-all.log; then
    echo "$(date -u +%H:%M:%S) LIFT_OK after extra prime '$P'"; break
  fi
  echo "$(date -u +%H:%M:%S) lift incomplete after extra prime '$P'"
done
echo CHAIN_DONE
