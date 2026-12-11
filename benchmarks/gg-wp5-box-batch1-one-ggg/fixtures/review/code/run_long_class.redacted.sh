#!/usr/bin/env bash
# redacted copy (sha256 of the original: ada26c2ca646699108f078314b52e16a184b7770ca0bdfed08065fe890054a7b); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
# for one class: wait for the 'longs' package generation, build pylink, then integrate all its long fits
C=$1; shift
R=$(cd "$(dirname "$0")/.." && pwd)
MK=<private path>; V=<private path>
export PATH=$V/bin:$MK:$PATH
until grep -q "^rc=" $R/logs/gen-${C}_longs.log; do sleep 20; done
grep -q "^rc=0" $R/logs/gen-${C}_longs.log || { echo "gen failed $C"; exit 1; }
cd $R/psd && python3 -B ../code/run.py ../logs/rc-mkpl-${C}_longs.json ../logs/mkpl-${C}_longs.log 0-7 3 3600 -- make -C ${C}_longs pylink -j3 || exit 1
cd $R/code
for h in "$ at "; do
  python3 -B run.py ../logs/rc-int-long-$h.json ../logs/int-long-$h.log 0-7 4 900 -- ./py integ_pl.py ../out/fits/${h}_long.json ../out/psd-long 1e-5 200 4
done
echo "class $C done"
