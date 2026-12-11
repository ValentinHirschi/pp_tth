#!/usr/bin/env bash
cd "$(dirname "$0")"
PB_LAM0=4 PB_SEED=7000 PB_KSEARCH=16 ./run.sh cal-D107-nu1 ./py -u src/run4.py D107 nu1 300007 16 out/cal-D107-nu1.json 8 > logs/cal-D107-nu1.out 2>&1
for spec in "D107 A 7101" "D108 A 7303" "D107 B 7202" "D108 B 7404"; do
  set -- $spec
  PB_LAM0=4 PB_SEED=$3 PB_KSEARCH=40 PB_KPILOT_N=3001 ./run.sh v-$1-dq-$2 ./py -u src/run4.py $1 dq 1000003 16 out/v-$1-dq-$2.json 8 > logs/v-$1-dq-$2.out 2>&1
done
echo done > logs/batch1.done
