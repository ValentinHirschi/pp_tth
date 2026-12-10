#!/usr/bin/env bash
# engine B partner production: 4 single-threaded workers (two events each in sequence)
cd "$(dirname "$0")"; source pyenv.sh
i=0
while read -r chunk; do
  ( for ev in archived500 authors1tev; do /usr/bin/env time -f "%e s wall %U s user %M kB" $PY engine/run_partners.py out/partners $ev $chunk; done ) > logs/partners-w$i.log 2>&1 &
  echo $! >> logs/pids.txt
  i=$((i+1))
done < logs/abelian-partners.txt
wait
