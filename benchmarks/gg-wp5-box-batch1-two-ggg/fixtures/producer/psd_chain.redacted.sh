#!/usr/bin/env bash
# redacted copy (sha256 of the original: 72728764b229be23e0c42d0acb182c9a4f5be4536bae06cf8346c8e317526a88); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
# usage: psd_chain.sh CORES HOST PART(metric|long_direct)
# v5 pySecDec 1.6.6 chain for one union package (benchmarks/gg-wp5-box-v4/runs/export/union): generation from the
# archived union export (skipped if NAME.gen.json exists), `make pylink` (resumes), then QMC integration at both events
# (pilot psd_gen.py / psd_int.py, read-only); pinned, CPU from getrusage into the v5 ledger
set -u
WT=<private path>; PD=<private path>
LED=$WT/benchmarks/gg-wp5-box-v5/runs/cpu-ledger.jsonl; RU=$WT/benchmarks/gg-wp4-crossline-production/run_rusage.py
PI=$WT/benchmarks/gg-wp5-box-integration; UX=$WT/benchmarks/gg-wp5-box-v4/runs/export/union; OD=$WT/benchmarks/gg-wp5-box-v5/runs/psd
V=<private path>; export PATH=$V/bin:<private path>
C=$1; H=$2; PART=$3; T=$([ $PART = metric ] && echo m || echo l); N=u5$T$H
mkdir -p $PD $OD; cd $PD
export PSD_PROCS=1 PSD_FORM_THREADS=2 OMP_NUM_THREADS=2 RAYON_NUM_THREADS=2
if [ ! -e $PD/$N.gen.json ]; then
  taskset -c $C python3 -B $RU $LED psd-gen-$N -- $V/bin/python -B $PI/psd_gen.py $UX/U-$H-archived-$PART.json $N geometric 0 > $PD/gen-$N.log 2>&1 || { echo gen $N failed; exit 1; }
fi
taskset -c $C python3 -B $RU $LED psd-make-$N -- make -C $N pylink -j2 >> $PD/make-$N.log 2>&1 || { echo make $N failed; exit 1; }
for EV in archived authors1tev; do
  [ -e $OD/$N-$EV-e5.json ] && continue
  OMP_NUM_THREADS=4 RAYON_NUM_THREADS=4 taskset -c $C python3 -B $RU $LED psd-int-$N-$EV -- $V/bin/python -B $PI/psd_int.py $PD $N $UX/U-$H-$EV-$PART.json $OD/$N-$EV-e5.json 1e-5 5e7 > $PD/int-$N-$EV.log 2>&1 || { echo int $N $EV failed; continue; }
done
echo done $N
