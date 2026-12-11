#!/usr/bin/env bash
# extension (pre-registered order D0500, D0491, D0486, D0504): 4 hosts x 2 events x 2 settings
RD=$(cd "$(dirname "$0")/.." && pwd)
cd "$RD/out/ext"
for s in nominal variation; do for e in archived500 authors1tev; do for h in D0500 D0491 D0486 D0504; do
  echo "$h $e $s"; done; done; done > "$RD/out/ext/jobs.txt"
xargs -P 8 -L 1 sh -c 'f="$0-$1-$2"; [ -e "$f.json" ] || python3 -B "'"$RD"'/code/run.py" "'"$RD"'/logs/ext/$f.receipt.json" "'"$RD"'/logs/ext/$f.log" 0-7 6G -- "'"$RD"'/code/py" "'"$RD"'/code/hostC.py" "$f.json" "$0" "$1" "$2"' < "$RD/out/ext/jobs.txt"
echo queue-done
