#!/usr/bin/env bash
# two extra integer-power workers (reverse order) while the main production uses six cores
cd "$(dirname "$0")"
source ./pyenv.sh
for w in 00 01; do
  (
    while IFS='|' read -r spec opts; do
      [ -z "$spec" ] && continue
      set -- $spec
      f=out/engine2/$3--$1--$2--$4.json
      [ -s "$f" ] && continue
      (cd engine2 && $PY tri.py "$2" --ch "$1" --ev "$3" --tag "$4" $opts --out ../out/engine2) >> logs/engine2int-x$w.log 2>&1
    done < logs/engine2int-rev-$w
  ) &
  echo $! >> logs/pids-engine2int.txt
done
wait
