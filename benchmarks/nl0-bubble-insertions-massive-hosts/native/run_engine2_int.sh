#!/usr/bin/env bash
# integer-power control runs of engine 2 (leading-pole prediction); starts after the main production (PID in $1)
cd "$(dirname "$0")"
source ./pyenv.sh
while kill -0 "$1" 2>/dev/null; do sleep 20; done
for w in 0 1 2 3 4 5; do
  (
    while IFS='|' read -r spec opts; do
      [ -z "$spec" ] && continue
      set -- $spec
      ch=$1; nm=$2; ev=$3; tag=$4
      f=out/engine2/$ev--$ch--$nm--$tag.json
      [ -s "$f" ] && continue
      (cd engine2 && $PY tri.py "$nm" --ch "$ch" --ev "$ev" --tag "$tag" $opts --out ../out/engine2) >> logs/engine2int-w$w.log 2>&1
    done < logs/engine2int-w$w.txt
    echo "worker $w done $(date -u +%FT%TZ)" >> logs/engine2int-w$w.log
  ) &
  echo $! >> logs/pids-engine2int.txt
done
wait
