#!/usr/bin/env bash
# core sample: 8 hosts x 2 events x 2 settings; at most 8 concurrent single-thread jobs, all pinned to cores 0-7
RD=$(cd "$(dirname "$0")/.." && pwd)
cd "$RD/out/core"
for s in nominal variation; do for e in archived500 authors1tev; do for h in D0470 D0478 D0498 D0506 D0463 D0497 D0472 D0458; do
  echo "$h $e $s"; done; done; done > "$RD/out/core/jobs.txt"
xargs -P 8 -L 1 sh -c 'f="$0-$1-$2"; [ -e "$f.json" ] || python3 -B "'"$RD"'/code/run.py" "'"$RD"'/logs/core/$f.receipt.json" "'"$RD"'/logs/core/$f.log" 0-7 6G -- "'"$RD"'/code/py" "'"$RD"'/code/hostC.py" "$f.json" "$0" "$1" "$2"' < "$RD/out/core/jobs.txt"
echo queue-done
