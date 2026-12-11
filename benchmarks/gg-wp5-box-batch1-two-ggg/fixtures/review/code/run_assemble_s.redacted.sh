#!/usr/bin/env bash
# redacted copy (sha256 of the original: db4de0a63c467d8fc8375c710e2fcfe5386d90c49c07ecd46240b9c411d540d7); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
# supplement assembly: two-ggg hosts full graph (metric + long) + controls, then comparison (same prereg rules)
cd "$(dirname "$0")"; O=../out/mine-supp; P=../out/psd-metric:../out/psd-long
mkdir -p $O
for he in D0159_archived D0160_archived D0165_archived D0166_archived D0159_authors1tev D0165_authors1tev; do
  if [ -f ../out/psd-long/${he}_long.psd.json ]; then
    ./py assemble_s.py $P $O/$he.json ${he%%_*} ${he#*_} || exit 1
  else
    echo "no long integral for $he (budget): metric only, stays withheld"; METRIC_ONLY=1 ./py assemble_s.py $P $O/$he.json ${he%%_*} ${he#*_} || exit 1
  fi
done
CTRL_NOMINAL_PARTS=long ./py assemble_s.py $P $O/D0159_archived_ggg_mixed.json D0159 archived ggg_mixed || exit 1
if [ -f ../out/psd-long/D0159_archived_long_ggg_flip.psd.json ]; then
  CTRL_NOMINAL_PARTS=metric ./py assemble_s.py $P $O/D0159_archived_ggg_flip_long.json D0159 archived ggg_flip_long || exit 1
fi
./py compare_s.py $O <private path> ../out/cmp/compare-supp.json
