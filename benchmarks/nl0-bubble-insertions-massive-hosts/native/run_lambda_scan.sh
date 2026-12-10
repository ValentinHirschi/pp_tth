#!/usr/bin/env bash
# engine-B contour-strength scan over the 42 Abelian partners, both events; 6 workers; starts when $1 has exited
cd "$(dirname "$0")"
source ./pyenv.sh
while kill -0 "$1" 2>/dev/null; do sleep 15; done
names=$(tr '\n' ',' < logs/abelian-partners.txt | tr -s ',' | sed 's/,$//')
IFS=',' read -ra A <<< "$names"
for w in 0 1 2 3 4 5; do
  sub=$(printf '%s\n' "${A[@]}" | awk -v w=$w 'NR%6==w' | paste -sd,)
  ( for ev in archived500 authors1tev; do $PY engine/lambda_scan.py out/lambda-scan $ev "$sub"; done >> logs/lambda-w$w.log 2>&1 ) &
  echo $! >> logs/pids-lambda.txt
done
wait
