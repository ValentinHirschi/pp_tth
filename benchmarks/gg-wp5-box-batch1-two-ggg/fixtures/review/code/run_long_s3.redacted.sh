#!/usr/bin/env bash
# redacted copy (sha256 of the original: 0e2a679e6107d6c67002c4756c159f7f55a970d24cdd2a5daaf487f7dbced237); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
# supplement-2 driver (coordinator approval reviewer v4, <= 2.5 CPU-h): regenerate ONLY sectors 7 and 9 of the X4a2ee4496e
# longitudinal package at FORM optimisation level 1 (sectors 1-6, 8, 10 are kept: their codegen/*.done and src/*.o exist),
# build pylink, then integrate the 6 two-ggg host-events + the D0159 archived longitudinal flipped-vertex control.
# CPU: build watched from /proc by cpuwatch.py (cap BUILD_CAP_S, stops the build session); integrations get the rest
# adaptively: WALL = min(300, ((GUARD_H*3600 - used)/jobs_left - OVH)/NTH), skipped below 30 s.
R=$(cd "$(dirname "$0")/.." && pwd)
MK=<private path>; V=<private path>
export PATH=$V/bin:$MK:$PATH
BUILD_CAP_S=5220; GUARD_H=2.42; NTH=4; OVH=40
cd $R/psd
python3 -B ../code/run.py ../logs/rc-mkpl3-X4a2ee4496e_longs.json ../logs/mkpl3-X4a2ee4496e_longs.log 0-7 1 9000 -- make -C X4a2ee4496e_longs pylink -j8 FORMOPT=1 &
RP=$!
sleep 3
python3 -B ../code/cpuwatch.py $RP $BUILD_CAP_S ../logs/cpuwatch-mkpl3.json &
WP=$!
wait $RP
wait $WP
BUILD=$(python3 -B -c "
import json
r=json.load(open('../logs/rc-mkpl3-X4a2ee4496e_longs.json')); w=json.load(open('../logs/cpuwatch-mkpl3.json'))
print(max(r['cpu_user_seconds']+r['cpu_sys_seconds'], w['max_total_cpu_s']))")
echo "build cpu ${BUILD}s"
python3 -B -c "import json,sys; sys.exit(json.load(open('../logs/rc-mkpl3-X4a2ee4496e_longs.json'))['exit_code'])" || { echo "build failed"; exit 1; }
used() { python3 -B -c "
import json,glob
print($BUILD + sum(json.load(open(f))['cpu_user_seconds']+json.load(open(f))['cpu_sys_seconds'] for f in glob.glob('$R/logs/rc-ints3-*.json')))"; }
cd $R/code
JOBS=(D0159_archived D0165_archived D0166_archived D0160_archived D0159_authors1tev D0165_authors1tev D0159_archived_ggg_flip)
n=${#JOBS[ at ]}
for i in "${!JOBS[ at ]}"; do
  h=${JOBS[$i]}; left=$((n - i)); u=$(used)
  WALL=$(python3 -B -c "print(int(min(300, (($GUARD_H*3600 - $u)/$left - $OVH)/$NTH)))")
  echo "job $h used=${u}s jobs_left=$left wall=$WALL"
  if [ "$WALL" -ge 30 ]; then
    f=../out/fits/${h%_ggg_flip}_long${h#${h%_ggg_flip}}.json
    python3 -B run.py ../logs/rc-ints3-$h.json ../logs/ints3-$h.log 0-7 $NTH $((WALL * 3 + 120)) -- ./py integ_pl.py $f ../out/psd-long 1e-5 $WALL $NTH
  else
    echo "SKIP $h budget used=${u}s wall would be ${WALL}s"
  fi
done
echo "supplement-2 integrations done used=$(used)s"
