#!/usr/bin/env bash
# Checkpoint/resume wrapper for one UBELIX reduction job (sector220_table_v9, scaling_pilot_v3, or any solver that
# honours PP_TTH_CHECKPOINT, exits 75 after flushing on SIGUSR1/SIGTERM and 65 on an input mismatch).
#
# Called from ckpt-job.sbatch (or by hand / locally for tests) in the job directory with
#   CKPT_TAG=<tag>   and a file job-<tag>.env that sets
#     SOLVER       staged solver binary (e.g. ./sector220_table_v9)
#     MODE         solver mode (table, ff, select, points, survey, dump)
#     MANIFEST     manifest path
#     EXTRA_ARGS   further positional arguments after OUTPUT (optional, e.g. "160")
#     WORKERS      threads (RAYON_NUM_THREADS, PP_TTH_WORKERS)
#     CKPT_DIR     checkpoint directory on DURABLE project storage (never node-local scratch); default ./ckpt-<tag>
#     MAX_REQUEUES requeue cap (default 3)
#     LAUNCH       launcher prefix (default: ./with-symbolica ./libs/ld-linux-x86-64.so.2 --library-path ./libs)
#     plus any exported PP_TTH_* settings of the solver.
#   inputs_sha256 (optional, sha256sum format): binaries, libs, manifest; checked before every attempt.
#
# State, all next to the job (append-only logs, atomic small files):
#   attempts-<tag>.log  one line per event          state-<tag>      key=value, rewritten atomically
#   out-<tag>.json (+ .canonical.json, .sha256)      progress-<tag>.log solver stderr      mem-<tag>.tsv RSS samples
#   CKPT_DIR.harness/HARNESS_INPUTS   sha256 over inputs_sha256, manifest, solver, PP_TTH_* settings: a checkpoint is
#                                     never resumed with other inputs (the solver binds CKPT_DIR/INPUT itself)
#   CKPT_DIR.harness/manifests/attempt-NNN.sha256   "sha256  size  path" of every committed file after each attempt;
#                                     the sha256 covers the first `size` bytes, so for an append-only log it is the
#                                     hash of the committed prefix, re-verified before the next attempt
#   (harness files live next to CKPT_DIR, not in it: the solver refuses a non-empty directory it did not stamp)
#
# Signals: USR1/TERM/INT are trapped before any start-up check. Before the solver runs they end the attempt with
# exit 75 (requeue) after the current step, never with a refusal; once it runs they are forwarded to it as USR1.
# Exit: 0 done (or already done); 75 checkpointed and requeued (or requeue cap reached: resubmit by hand);
#       3 refused (previous hard failure); 4 inputs/setup; 5 licence; 65 checkpoint belongs to other inputs;
#       other: the solver's own failure (no automatic retry).
set -uo pipefail
umask 027
TAG=${CKPT_TAG:?CKPT_TAG}
J=${SLURM_JOB_ID:-local$$}
LOG=attempts-$TAG.log
STATE=state-$TAG
now() { date -u +%FT%T.%NZ; }
note() { echo "$(now) job=$J tag=$TAG restart=${SLURM_RESTART_COUNT:-0} $*" >> "$LOG"; }
state_get() { [[ -s $STATE ]] && awk -F= -v k="$1" '$1==k{v=$2}END{print v}' "$STATE"; }
state_set() { # key value: atomic rewrite
  local tmp=".$STATE.$$"
  { [[ -s $STATE ]] && grep -v "^$1=" "$STATE"; echo "$1=$2"; } > "$tmp" && mv -f "$tmp" "$STATE"; }

# Traps first: a signal during start-up (USR1 near the time limit, TERM on preemption) must not kill this shell
# untrapped, and a check it breaks (a killed sha256sum) must not be recorded as a refusal.
pid= signalled= nsig=0
forward() {
  signalled=$1; nsig=$((nsig + 1))
  if [[ -n $pid ]]; then note "$1 received, forwarding USR1 to the solver"; kill -USR1 "$pid" 2>/dev/null
  else note "$1 received before the solver started"; fi
}
trap 'forward USR1' USR1
trap 'forward TERM' TERM INT
attempt=$(( $(state_get attempts || echo 0) + 1 ))
state_set attempts "$attempt"
requeue() { # exit 75; under Slurm requeue first, up to MAX_REQUEUES attempts
  if (( attempt > ${MAX_REQUEUES:-3} )); then note "requeue cap ${MAX_REQUEUES:-3} reached; resubmit by hand"; exit 75; fi
  if [[ -n ${SLURM_JOB_ID:-} ]]; then
    note "requeueing"
    ${CKPT_REQUEUE_CMD:-scontrol requeue} "$SLURM_JOB_ID" || note "requeue failed; resubmit by hand"
  else
    note "not under Slurm: rerun this script to resume"
  fi
  exit 75
}
early_exit() { # a signal arrived before the solver started: nothing ran, checkpoint and status stay as they are
  [[ -n $signalled ]] || return 0
  note "$signalled arrived during start-up; the solver was not started; exit 75"
  requeue
}
refuse() { # status exit message: refuse to start, unless a signal interrupted the check
  early_exit; note "$3"; state_set status "$1"; exit "$2"; }

source "./job-$TAG.env" || refuse setup 4 "missing job-$TAG.env"
: "${SOLVER:?}" "${MODE:?}" "${MANIFEST:?}"
WORKERS=${WORKERS:-1}; MAX_REQUEUES=${MAX_REQUEUES:-3}; EXTRA_ARGS=${EXTRA_ARGS:-}
CKPT_DIR=${CKPT_DIR:-$PWD/ckpt-$TAG}
LAUNCH=${LAUNCH:-./with-symbolica ./libs/ld-linux-x86-64.so.2 --library-path ./libs}
OUT=out-$TAG.json
# No host name in the project files: a short hash still tells attempts on the same node apart (sacct has NodeList).
note "start attempt=$attempt node_sha=$(hostname -s | sha256sum | cut -c1-12) cpus=${SLURM_CPUS_PER_TASK:-?} mem_mb=${SLURM_MEM_PER_NODE:-?} ckpt=$CKPT_DIR"

if [[ -s $OUT && -s $OUT.canonical.json ]]; then note "output already present; nothing to do"; state_set status done; exit 0; fi
case "$(state_get status)" in
  failed|mismatch|setup) note "previous status $(state_get status); refusing automatic retry"; exit 3;;
esac
case "$CKPT_DIR" in
  /tmp/*|/scratch/local/*|/dev/shm/*|"${TMPDIR:-/nonexistent}"/*)
    refuse setup 4 "CKPT_DIR $CKPT_DIR is node-local; refusing";;
esac
if [[ -s inputs_sha256 ]]; then
  sha256sum --check --status inputs_sha256 || refuse setup 4 "input hash mismatch"
fi
[[ -s $MANIFEST ]] || refuse setup 4 "manifest $MANIFEST missing"
# Never run unlicensed (with-symbolica would otherwise serialise on its lock): require the preconfigured licence.
if [[ $LAUNCH == *with-symbolica* ]]; then
  [[ -r "${XDG_CONFIG_HOME:-$HOME/.config}/pp-tth/symbolica.env" || -n ${SYMBOLICA_LICENSE:-} ]] ||
    refuse setup 5 "no preconfigured licence; refusing unlicensed run"
fi

# Bind the checkpoint directory to the harness inputs (the solver binds it to manifest and settings itself).
HD=$CKPT_DIR.harness
mkdir -p "$HD/manifests"
# Bound: staged inputs, manifest, solver and every PP_TTH_* setting. Not bound: MODE, WORKERS, EXTRA_ARGS, the
# allocation, so a select job and later sampling jobs (other sizes) share one checkpoint directory.
hin=$( { [[ -s inputs_sha256 ]] && cat inputs_sha256; sha256sum "$MANIFEST" "$SOLVER"; env | grep '^PP_TTH_' | grep -v -E '^PP_TTH_(WORKERS|SELF_SIGNAL|CHECKPOINT)=' | sort; } | sha256sum | cut -c1-64)
if [[ -s $HD/HARNESS_INPUTS ]]; then
  [[ $(cat "$HD/HARNESS_INPUTS") == "$hin" ]] ||
    refuse mismatch 65 "checkpoint $CKPT_DIR was written with other inputs; refusing to resume"
else
  early_exit # $hin may come from a sha256sum the signal killed: never bind the directory to it
  echo "$hin" > "$HD/.HARNESS_INPUTS.$$" && mv "$HD/.HARNESS_INPUTS.$$" "$HD/HARNESS_INPUTS"
fi

# Committed files: everything but temporaries and locks. Each manifest line holds the size and the sha256 of the
# first `size` bytes. Immutable files must match it whole; append-only logs (partial-*.jsonl, ff-probes/*) may have
# grown, but their committed prefix must hash the same: a changed byte inside a committed sample line is refused,
# not replayed.
appendonly() { [[ $1 == *partial-*.jsonl || $1 == *ff-probes/* ]]; }
prefix_sha256() { head -c "$2" "$1" | sha256sum | cut -c1-64; } # FILE N: sha256 of the first N bytes of FILE
committed() { [[ -d $CKPT_DIR ]] || return 0; (cd "$CKPT_DIR" && find . -type f ! -name '.*' ! -name '*.tmp' ! -name '*.lock' | sort); }
write_manifest() { # attempt number
  local m="$HD/manifests/attempt-$(printf %03d "$1").sha256" tmp f s
  tmp="$HD/manifests/.attempt.$$"
  : > "$tmp"
  while IFS= read -r f; do
    s=$(stat -c %s "$CKPT_DIR/$f") # hash exactly these bytes, even if a concurrent slice appends meanwhile
    echo "$(prefix_sha256 "$CKPT_DIR/$f" "$s")  $s  $f" >> "$tmp"
  done < <(committed)
  mv -f "$tmp" "$m"
  echo "$m"
}
verify_last_manifest() {
  local m bad=0 h s f
  m=$(ls "$HD"/manifests/attempt-*.sha256 2>/dev/null | tail -1)
  [[ -n $m ]] || return 0
  while read -r h s f; do
    if [[ ! -f $CKPT_DIR/$f ]]; then note "manifest $m: $f missing"; bad=1; continue; fi
    if appendonly "$f"; then
      if (( $(stat -c %s "$CKPT_DIR/$f") < s )); then note "manifest $m: $f shrank"; bad=1
      elif [[ $(prefix_sha256 "$CKPT_DIR/$f" "$s") != "$h" ]]; then
        note "manifest $m: committed prefix ($s bytes) of $f changed"; bad=1
      fi
    elif [[ $(sha256sum "$CKPT_DIR/$f" | cut -c1-64) != "$h" ]]; then
      note "manifest $m: $f changed"; bad=1
    fi
  done < "$m"
  return $bad
}
t=$(date +%s.%N)
verify_last_manifest || refuse mismatch 65 "checkpoint failed its sha256 manifest; refusing to resume"
note "checkpoint verified files=$(committed | wc -l) bytes=$(du -sb "$CKPT_DIR" 2>/dev/null | cut -f1) seconds=$(awk -v a="$t" -v b="$(date +%s.%N)" 'BEGIN{printf "%.2f", b-a}')"

export SYMBOLICA_HIDE_BANNER=1 RAYON_NUM_THREADS=$WORKERS PP_TTH_WORKERS=$WORKERS OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PP_TTH_CHECKPOINT=$CKPT_DIR
cg=/sys/fs/cgroup$(awk -F: '$1=="0"{print $3}' /proc/self/cgroup 2>/dev/null)
early_exit
state_set status running
note "solver launch $SOLVER $MODE $MANIFEST $EXTRA_ARGS workers=$WORKERS"
t0=$(date +%s.%N)
n0=$nsig
# shellcheck disable=SC2086
$LAUNCH "$SOLVER" "$MODE" "$MANIFEST" "$OUT" $EXTRA_ARGS 2>> "progress-$TAG.log" &
pid=$!
(( nsig == n0 )) || { note "$signalled arrived while the solver was being launched; forwarding USR1"; kill -USR1 "$pid" 2>/dev/null; }
( while kill -0 $pid 2>/dev/null; do
    r=$(awk '/^VmRSS/{a=$2}/^VmHWM/{b=$2}END{print a"\t"b}' /proc/$pid/status 2>/dev/null)
    c=$(cat "$cg/memory.current" 2>/dev/null || echo -); p=$(cat "$cg/memory.peak" 2>/dev/null || echo -)
    printf '%s\t%s\t%s\t%s\t%s\n' "$(now)" "$J" "$r" "$c" "$p" >> "mem-$TAG.tsv"; sleep "${CKPT_MEM_EVERY:-60}"; done ) &
mon=$!
# A trapped signal makes `wait` return early (> 128). So poll with an interruptible sleep, and collect the status with
# one `wait` once the solver has gone: the status is reported once and a solver exit 75 cannot be replaced by the
# status of an interrupted wait. Only if a signal interrupts that final wait itself is it repeated.
while kill -0 "$pid" 2>/dev/null; do sleep "${CKPT_POLL:-1}" & wait $!; done
while :; do n0=$nsig; wait "$pid"; rc=$?; (( rc > 128 && nsig != n0 )) || break; done
kill $mon 2>/dev/null
wall=$(awk -v a="$t0" -v b="$(date +%s.%N)" 'BEGIN{printf "%.1f", b-a}')
peak=$(cat "$cg/memory.peak" 2>/dev/null || echo -)
t=$(date +%s.%N)
mf=$(write_manifest "$attempt")
note "solver end exit=$rc signal=${signalled:-none} wall=${wall}s cgroup_peak_bytes=$peak manifest=$(basename "$mf") files=$(wc -l < "$mf") bytes=$(du -sb "$CKPT_DIR" | cut -f1) manifest_seconds=$(awk -v a="$t" -v b="$(date +%s.%N)" 'BEGIN{printf "%.2f", b-a}')"

if [[ $rc == 0 && -s $OUT && -s $OUT.canonical.json ]]; then
  sha256sum "$OUT" "$OUT.canonical.json" > "out-$TAG.sha256"; state_set status done; note "done"; exit 0
fi
if [[ $rc == 65 ]]; then state_set status mismatch; note "solver refused the checkpoint (other inputs)"; exit 65; fi
if [[ $rc == 75 ]]; then
  # Progress guard: requeue only when this attempt committed something new.
  prev=$(ls "$HD"/manifests/attempt-*.sha256 | tail -2 | head -1)
  if [[ $prev != "$mf" ]] && cmp -s <(cut -d' ' -f1,3- "$prev") <(cut -d' ' -f1,3- "$mf"); then
    state_set status stalled; note "checkpointed but no new state since the previous attempt; not requeueing"; exit 75
  fi
  state_set status checkpointed
  requeue
fi
if [[ -n $signalled ]]; then
  state_set status interrupted; note "solver ended by signal before a flush (exit $rc)"; exit "$rc"
fi
state_set status failed
exit "$rc"
