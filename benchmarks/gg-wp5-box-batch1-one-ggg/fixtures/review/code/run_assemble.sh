#!/usr/bin/env bash
# assemble my per-graph values for every host-event with both parts integrated (+ NC1b controls)
cd "$(dirname "$0")"; O=$1
for f in ../out/psd-long/*_long.psd.json; do
  b=$(basename $f _long.psd.json); h=${b%%_*}; e=${b#*_}
  ./py assemble.py ../out/psd-metric:../out/psd-long $O/${h}_${e}.json $h $e
  [ -e ../out/psd-metric/${h}_${e}_metric_ggg_mixed.psd.json ] && ./py assemble.py ../out/psd-metric:../out/psd-long $O/${h}_${e}_ggg_mixed.json $h $e ggg_mixed
done
