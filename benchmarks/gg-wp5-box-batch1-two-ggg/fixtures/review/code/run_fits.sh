#!/usr/bin/env bash
# all numerator fits (sequential, one core)
set -e
cd "$(dirname "$0")"
O=../out/fits
for h in D0464 D0471 D0159 D0160 D0165 D0166 D0466 D0477 D0494 D0505; do
  for p in metric long; do ./py fit.py $O $h archived $p; done
done
for h in D0505 D0494 D0159 D0165; do
  for p in metric long; do ./py fit.py $O $h authors1tev $p; done
done
for h in D0466 D0159; do
  for p in metric long; do ./py fit.py $O $h archived $p ggg_mixed; ./py fit.py $O $h archived $p ggg_flip; done
done
