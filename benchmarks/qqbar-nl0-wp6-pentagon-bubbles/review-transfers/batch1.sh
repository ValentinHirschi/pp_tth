#!/usr/bin/env bash
cd "$(dirname "$0")"
s=9001
for g in D139 D054 D141 D056; do
  PB_LAM0=4 PB_SEED=$s PB_KSEARCH=40 PB_KPILOT_N=3001 ./run.sh d1-$g-metric ./py -u src/run3.py $g metric 1000003 16 out/d1-$g-metric.json 8 > logs/d1-$g-metric.out 2>&1
  PB_LAM0=4 PB_SEED=$s ./run.sh d1-$g-long ./py -u src/run3.py $g long 30011 16 out/d1-$g-long.json 8 > logs/d1-$g-long.out 2>&1
  s=$((s+17))
done
for g in D053 D140 D055 D142; do
  PB_LAM0=4 PB_SEED=$s PB_KSEARCH=16 ./run.sh d2-$g-metric ./py -u src/run3.py $g metric 300007 16 out/d2-$g-metric.json 8 > logs/d2-$g-metric.out 2>&1
  PB_LAM0=4 PB_SEED=$s ./run.sh d2-$g-long ./py -u src/run3.py $g long 30011 16 out/d2-$g-long.json 8 > logs/d2-$g-long.out 2>&1
  s=$((s+17))
done
echo done > logs/batch1.done
