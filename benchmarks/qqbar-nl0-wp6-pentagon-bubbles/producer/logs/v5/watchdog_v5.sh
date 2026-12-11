# usage: bash watchdog_v5.sh  (detached). Every 20 s: finished v5 rusage (logs/v5/*.log time lines) + live CPU of every
# session named by logs/v5/*.pid (ps -s SID, all processes incl. compilers/integrators). At >= LIMIT_S it sends TERM to
# each live session's process group and logs it. Ends when logs/v5/WATCHDOG-END exists or after 5 h.
D=$(cd "$(dirname "$0")" && pwd); LIMIT_S=${LIMIT_S:-20520}   # 5.7 CPU-h
echo $$ > $D/watchdog.pid
end=$((SECONDS+18000))
while [ $SECONDS -lt $end ] && [ ! -e $D/WATCHDOG-END ]; do
  fin=$(cat $D/*.log 2>/dev/null | awk '/cpu_user_s/{s+=$2+$4} END{printf "%d", s}')
  live=0; sids=""
  for f in $D/*.pid; do [ "$f" = "$D/watchdog.pid" ] && continue; p=$(cat $f); kill -0 $p 2>/dev/null || continue
    sid=$(ps -o sid= -p $p | tr -d ' '); sids="$sids $sid"
    t=$(ps -s $sid -o times= 2>/dev/null | awk '{s+=$1} END{printf "%d", s}'); live=$((live+t)); done
  tot=$((fin+live)); echo "$(date -u +%T) finished $fin live $live total $tot" > $D/watchdog.status
  if [ $tot -ge $LIMIT_S ]; then for s in $sids; do kill -TERM -- -$s 2>/dev/null; done; echo "$(date -u +%FT%TZ) WATCHDOG stop at $tot CPU-s: sessions$sids" >> $D/process-log-v5.txt; fi
  sleep 20
done
