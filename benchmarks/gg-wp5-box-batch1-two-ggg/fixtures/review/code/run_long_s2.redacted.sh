#!/usr/bin/env bash
# redacted copy (sha256 of the original: 0d70c709fd9c1b096c9f66a1f07de56f18754fc1bf4c34d27e35f3c8177b4c57); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
# supplement driver v2 (replaces run_long_s.sh, stopped by the reviewer because the incremental build used ~1.2 of the 1.5 CPU-h):
# wait for the X4a2ee4496e_longs pylink build, then integrate in priority order with an ADAPTIVE wall limit:
# remaining = GUARD_H*3600 - receipted supplement CPU; per job worst case = WALL*NTH + OVH;
# WALL = min(240, (remaining/jobs_left - OVH)/NTH); skip a job when WALL < 30 s.
R=$(cd "$(dirname "$0")/.." && pwd)
V=<private path>
export PATH=$V/bin:$PATH
NTH=4; OVH=40; GUARD_H=1.47
until [ -f $R/logs/rc-mkpl2-X4a2ee4496e_longs.json ]; do sleep 20; done
python3 -B -c "import json,sys; sys.exit(json.load(open('$R/logs/rc-mkpl2-X4a2ee4496e_longs.json'))['exit_code'])" || { echo "build failed"; exit 1; }
used() { python3 -B -c "
import json,glob
print(sum(json.load(open(f))['cpu_user_seconds']+json.load(open(f))['cpu_sys_seconds'] for f in glob.glob('$R/logs/rc-mkpl2-*.json')+glob.glob('$R/logs/rc-ints-*.json')))"; }
cd $R/code
JOBS=(D0159_archived D0165_archived D0166_archived D0160_archived D0159_authors1tev D0165_authors1tev D0159_archived_ggg_flip)
n=${#JOBS[ at ]}
for i in "${!JOBS[ at ]}"; do
  h=${JOBS[$i]}; left=$((n - i)); u=$(used)
  WALL=$(python3 -B -c "print(int(min(240, (($GUARD_H*3600 - $u)/$left - $OVH)/$NTH)))")
  echo "job $h used=${u}s jobs_left=$left wall=$WALL"
  if [ "$WALL" -ge 30 ]; then
    f=../out/fits/${h%_ggg_flip}_long${h#${h%_ggg_flip}}.json
    python3 -B run.py ../logs/rc-ints-$h.json ../logs/ints-$h.log 0-7 $NTH $((WALL * 3 + 120)) -- ./py integ_pl.py $f ../out/psd-long 1e-5 $WALL $NTH
  else
    echo "SKIP $h budget used=${u}s wall would be ${WALL}s"
  fi
done
echo "supplement integrations done used=$(used)s"
