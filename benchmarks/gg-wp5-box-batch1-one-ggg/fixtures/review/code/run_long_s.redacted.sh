#!/usr/bin/env bash
# redacted copy (sha256 of the original: 25965b102302c521bd7d5bbf0e71f72659a0d6a360544648c2095febb5685641); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
# supplement (coordinator approval 2026-12-11T11:23Z, <= 1.5 CPU-h): wait for the incremental X4a2ee4496e_longs pylink build,
# then integrate the 6 two-ggg long fits + the D0159 archived longitudinal flipped-3-gluon-vertex control.
# Budget guard: before each job, receipted supplement CPU + worst case (WALL x NTH) must stay <= GUARD_H CPU-h.
R=$(cd "$(dirname "$0")/.." && pwd)
V=<private path>
export PATH=$V/bin:$PATH
WALL=240; NTH=4; GUARD_H=1.40
until [ -f $R/logs/rc-mkpl2-X4a2ee4496e_longs.json ]; do sleep 20; done
python3 -B -c "import json,sys; sys.exit(json.load(open('$R/logs/rc-mkpl2-X4a2ee4496e_longs.json'))['exit_code'])" || { echo "build failed"; exit 1; }
used() { python3 -B -c "
import json,glob
print(sum(json.load(open(f))['cpu_user_seconds']+json.load(open(f))['cpu_sys_seconds'] for f in glob.glob('$R/logs/rc-mkpl2-*.json')+glob.glob('$R/logs/rc-ints-*.json')))"; }
cd $R/code
for h in D0159_archived D0160_archived D0165_archived D0166_archived D0159_authors1tev D0165_authors1tev D0159_archived_ggg_flip; do
  u=$(used)
  if python3 -B -c "import sys; sys.exit(0 if $u + $WALL * $NTH + 60 <= $GUARD_H * 3600 else 1)"; then
    f=../out/fits/${h%_ggg_flip}_long${h#${h%_ggg_flip}}.json
    python3 -B run.py ../logs/rc-ints-$h.json ../logs/ints-$h.log 0-7 $NTH 900 -- ./py integ_pl.py $f ../out/psd-long 1e-5 $WALL $NTH
  else
    echo "SKIP $h budget used=${u}s"
  fi
done
echo "supplement integrations done used=$(used)s"
