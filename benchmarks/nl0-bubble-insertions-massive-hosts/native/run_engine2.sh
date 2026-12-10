#!/usr/bin/env bash
# engine-2 production: one worker per job list logs/engine2-w<i>.txt ; output out/engine2/<ev>--<ch>--<name>--<tag>.json
cd "$(dirname "$0")"
source ./pyenv.sh
for w in 0 1 2 3 4 5; do
  (
    while IFS='|' read -r spec opts; do
      [ -z "$spec" ] && continue
      set -- $spec
      ch=$1; nm=$2; ev=$3; tag=$4
      f=out/engine2/$ev--$ch--$nm--$tag.json
      [ -s "$f" ] && continue
      (cd engine2 && $PY tri.py "$nm" --ch "$ch" --ev "$ev" --tag "$tag" $opts --out ../out/engine2) >> logs/engine2-w$w.log 2>&1
    done < logs/engine2-w$w.txt
    echo "worker $w done $(date -u +%FT%TZ)" >> logs/engine2-w$w.log
  ) &
  echo $! >> logs/pids-engine2.txt
done
wait
