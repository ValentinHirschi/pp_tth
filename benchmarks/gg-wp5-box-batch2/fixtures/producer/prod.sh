#!/usr/bin/env bash
# v5 production driver (glue), run from the repository root after the gate passed:
#   prod.sh K_ONE K_TWO ALT(0|1)
# route-A queue (12 single-threaded processes on cores 352-363, priority order): batch-1 core runs, sign controls,
# Born calibration, batch-1 lambda_alt runs (if ALT), batch-2 core runs, batch-2 lambda_alt runs (if ALT);
# pySecDec chain (cores 364-367, <= 4 threads): metric packages batch 1 then batch 2, then long_direct of the
# one-three-gluon-vertex hosts in plan order while budget.py projects <= 35.6 CPU-h (2000 CPU-s per package assumed)
set -u
KO=$1; KT=$2; ALT=$3; V=benchmarks/gg-wp5-box-v5; J=$V/runs/jobs; MJ="python3 -B $V/make_jobs.py"
B1O=D0466,D0477,D0494,D0505,D0462,D0474,D0490,D0502,D0464,D0471; B1T=D0159,D0160,D0165,D0166
B2O=D0492,D0499,D0459,D0468,D0487,D0496; B2T=D0156,D0158,D0162,D0164,D0155,D0157,D0161,D0163
EV=archived,authors1tev
for b in 1 2; do
  eval O=\$B${b}O T=\$B${b}T
  $MJ routeA $J/b$b-t80.txt $KT $T $EV c80; $MJ routeA $J/b$b-o80.txt $KO $O $EV c80
  $MJ routeA $J/b$b-t64.txt $KT $T $EV c64; $MJ routeA $J/b$b-o64.txt $KO $O $EV c64
  cat $J/b$b-t80.txt $J/b$b-o80.txt $J/b$b-t64.txt $J/b$b-o64.txt > $J/b$b-core.txt
  $MJ routeA $J/b$b-talt.txt $KT $T $EV alt64; $MJ routeA $J/b$b-oalt.txt $KO $O $EV alt64
  cat $J/b$b-talt.txt $J/b$b-oalt.txt > $J/b$b-alt.txt
done
$MJ sign $J/sign.txt 16 $B1O,$B1T,$B2O,$B2T archived
$MJ born $J/born.txt 8 D0466 $EV
if [ $ALT = 1 ]; then cat $J/b1-core.txt $J/sign.txt $J/born.txt $J/b1-alt.txt $J/b2-core.txt $J/b2-alt.txt > $J/prod.txt
else cat $J/b1-core.txt $J/sign.txt $J/born.txt $J/b2-core.txt > $J/prod.txt; fi
wc -l $J/prod.txt
bash $V/run_jobs.sh $J/prod.txt 12 352-363 $V/runs/logs > $V/runs/logs/prod-runner.out 2>&1 &
(
  for h in ${B1O//,/ } ${B1T//,/ } ${B2O//,/ } ${B2T//,/ }; do bash $V/psd_chain.sh 364-367 $h metric; done
  for h in $(python3 -B -c "import json;print(' '.join(h['name'] for h in json.load(open('benchmarks/gg-wp5-box-production/runs/plan-wp5.json'))['hosts'] if h['three_gluon_vertices']==1))"); do
    python3 -B $V/budget.py 35.6 2000 $J/prod.txt > $V/runs/logs/budget-psdlong-$h.json || { echo "budget stop before long $h"; break; }
    bash $V/psd_chain.sh 364-367 $h long_direct
  done
) > $V/runs/logs/psd-runner.out 2>&1 &
wait
echo prod finished
