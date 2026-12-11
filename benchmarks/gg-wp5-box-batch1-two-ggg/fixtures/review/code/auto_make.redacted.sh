#!/usr/bin/env bash
# redacted copy (sha256 of the original: 5bc8a5cdba86e01458ca1a42389edf18a2e60eacca996b850ca63ca0372df46a); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
# launch 'make pylink' for each template package as soon as its generation finished (rc=0); one-shot per package
R=$(cd "$(dirname "$0")/.." && pwd)
MK=<private path>; V=<private path>
export PATH=$V/bin:$MK:$PATH
cd $R/psd
while true; do
  left=0
  for n in X4a2ee4496e_metric X4c509f1973_metric X46cee4b052_metric X4c509f1973_long X46cee4b052_long X4a2ee4496e_long; do
    [ -e ../logs/rc-mkpl-$n.json.pid ] && continue
    left=1
    if grep -q "^rc=0" ../logs/gen-$n.log 2>/dev/null; then
      nohup python3 -B ../code/run.py ../logs/rc-mkpl-$n.json ../logs/mkpl-$n.log 0-7 3 7200 -- make -C $n pylink -j3 >/dev/null 2>&1 &
      sleep 2
    elif grep -q "^rc=" ../logs/gen-$n.log 2>/dev/null; then
      echo "gen failed $n"; touch ../logs/rc-mkpl-$n.json.pid.skipped; 
    fi
  done
  [ $left = 0 ] && break
  sleep 20
done
