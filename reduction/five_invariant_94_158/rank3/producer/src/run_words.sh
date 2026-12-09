#!/usr/bin/env bash
# usage: src/run_words.sh WORKERS "PRIMES" WID...   (resumable: finished (word, prime) skipped)
cd "$(dirname "$0")/.."
source src/env.sh
w=$1; primes=$2; shift 2
for W in "$@"; do
  [ -f out/deg/$W.json ] || $PY src/sparse3.py degrees $W out/deg/$W.json --npts 60 --workers 2 > logs/deg-$W.out 2> logs/deg-$W.log
  for P in $primes; do
    [ -f out/res/$W-$P.json ] && continue
    $PY src/sparse3.py recon $W out/deg/$W.json $P out/res --workers $w --chunk 1500 > logs/recon-$W-$P.out 2> logs/recon-$W-$P.log
  done
done
echo DONE
