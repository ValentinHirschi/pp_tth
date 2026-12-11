#!/usr/bin/env bash
# final assembly: one-ggg hosts full (metric + long), two-ggg hosts metric only (+ NC1b controls)
cd "$(dirname "$0")"; O=../out/mine-final; P=../out/psd-metric:../out/psd-long
for he in D0464_archived D0471_archived D0466_archived D0477_archived D0494_archived D0505_archived D0505_authors1tev D0494_authors1tev; do
  ./py assemble.py $P $O/$he.json ${he%%_*} ${he#*_}
done
./py assemble.py $P $O/D0466_archived_ggg_mixed.json D0466 archived ggg_mixed
for he in D0159_archived D0160_archived D0165_archived D0166_archived D0159_authors1tev D0165_authors1tev; do
  METRIC_ONLY=1 ./py assemble.py $P $O/$he.json ${he%%_*} ${he#*_}
done
METRIC_ONLY=1 ./py assemble.py $P $O/D0159_archived_ggg_mixed.json D0159 archived ggg_mixed
