# Checkpoint/resume for UBELIX reduction jobs

Interrupted cluster runs (time limit, preemption, node failure, `scancel --signal`) resume from durable state instead
of starting over. Three parts:

| part | file | what |
|---|---|---|
| solver library | `reduction/src/checkpoint.rs` | atomic durable writes, input binding, signal → flush → exit 75, snapshot files |
| solvers | `sector220_rank6/solver/sector220_table_v9.rs`, `scaling_pilot/scaling_pilot_v3.rs` | v8 / v2 plus checkpointing (v8 and v2 are unchanged, `scaling_pilot_v2.rs` is the byte-identical v2 source) |
| job harness | `cluster/ckpt/ckpt-job.sbatch`, `cluster/ckpt/ckpt-run.sh` | `--signal=B:USR1@900`, signal forwarding, requeue with cap, state file, sha256 manifest per attempt (committed prefix of append-only logs included) |

Build (one invocation, `CARGO_TARGET_DIR` only):
`cargo build --release --offline --example sector220_table_v9 --example scaling_pilot_v3`.

## What is saved

Set `PP_TTH_CHECKPOINT=DIR` (durable project storage, never node-local scratch). Without it the solvers behave like
v8 / v2. The modular elimination system is released after the selection unless `PP_TTH_KEEP_MODULAR=1`.

* `DIR/INPUT`: blake3 over the manifest bytes, the selection settings (`PP_TTH_EXTRA_S`, `PP_TTH_TRUNCATE`), the
  solver and the RustRed and Symbolica revisions. A directory stamped with other inputs, or not stamped but non-empty, is refused
  (exit 65).
* `DIR/selection.rrsess` + `selection.json`: the post-selection snapshot. This is RustRed's session codec
  (`to_native_bytes`): the selected rows with their identities, pivots, masters, demand and the selection hashes,
  bound by RustRed to the family, router and option set and blake3-checksummed. The sidecar is written last as the
  commit marker. It holds the byte count and blake3, the Kira box (extra_s, truncate), the statistics and the input
  hash.
  `from_native_bytes` restores a materialise-only session: any later process (another job, fewer cores, much less
  memory) goes straight to sampling. The worker count is not part of the binding (but see the `ff` note below on
  comparing canonical files across worker counts).
* `sector220_table_v9`:
  * `DIR/selection-attempts.json` records seed boxes already known to give the wrong master count.
  * `DIR/table-pMAX/` holds `survey.json`, `checks.json`, `images-RRR-P.json` (as v8),
    `partial-RRR-P.jsonl` (each completed sample of the open round, appended and fsynced; a torn tail is dropped),
    `verify-K.json` and `dump-Q.json`.
  * `PP_TTH_SLICE=i/n` works as in v8 inside that directory.
* `scaling_pilot_v3`:
  * `ff` sets `FfOptions.checkpoint_dir = DIR/ff-probes`. RustRed's `FileProbeLog` appends the probe values
    of every round of bunches per prime, keyed to session, request and point stream, and replays them on resume.
    RustRed already had this lane checkpoint; v2 did not set it.
  * `points` caches one `DIR/points/NNNNN.json` per completed point.
  * `PP_TTH_WORKERS` overrides the manifest `workers`.
* Both write `OUTPUT` (v8/v2 content plus a `checkpoint` block) and `OUTPUT.canonical.json` (no timings, pids,
  memory or checkpoint data). The canonical file is byte-identical across interrupted and uninterrupted runs with
  the same worker count. Across worker counts:
  * `sector220_table_v9`: also byte-identical (sampling a snapshot with 1, 2 or 4 workers gave the same file).
  * `scaling_pilot_v3 ff`: not always. With 1 worker (ff from a snapshot selected with 4), two RustRed per-prime
    point-count metadata fields, `report.primes[*].points` and `report.primes[*].good_points`, differed from the
    4-worker runs, while every rational coefficient was identical. Unchanged `scaling_pilot_v2` shows the same
    difference between 1 and 4 workers, so it comes from RustRed's ff lane, not from the checkpoint; 2 and 4
    workers agreed on the tested input. Compare `ff` canonical files at equal worker counts, or ignore those two
    fields.

## Signals and exit codes

* SIGUSR1 or SIGTERM **during sampling**: exit 75 at once, since everything completed is already on disk.
* **During selection**: the selection cannot be interrupted from outside RustRed. The solver finishes it, writes the
  snapshot and exits 75. SIGKILL at any time leaves a consistent directory.
* `select MANIFEST OUT` stops after the snapshot, so you can select once on a big node and then sample in small jobs.
* Exit 75 = resume by rerunning the same command; 65 = checkpoint belongs to other inputs.

## Harness

The harness copies `ckpt-job.sbatch` and `ckpt-run.sh` next to the staged solver and reads `job-<TAG>.env`
(`SOLVER`, `MODE`, `MANIFEST`, `EXTRA_ARGS`, `WORKERS`, `CKPT_DIR`, `MAX_REQUEUES`, exported `PP_TTH_*`). Submit with
`sbatch --job-name=<TAG> --export=ALL,CKPT_TAG=<TAG> --cpus-per-task=… --mem=… --time=… --wckey=… ckpt-job.sbatch`.

Behaviour:
* Idempotent: an existing output means exit 0.
* Refuses after a hard failure, an input mismatch or node-local `CKPT_DIR`.
* Checks `inputs_sha256`, binds the checkpoint to the inputs in `CKPT_DIR.harness/HARNESS_INPUTS`, and re-verifies
  the last per-attempt sha256 manifest (`CKPT_DIR.harness/manifests/attempt-NNN.sha256`) before resuming. Each line
  holds a file's size and the sha256 of its first `size` bytes:
  * immutable files must be unchanged;
  * append-only logs (`partial-*.jsonl`, `ff-probes/*`) may have grown, but their committed prefix must hash the
    same. A single changed digit in a committed sample line is refused (exit 65, then 3 on the next start) instead
    of being replayed into the output.

  Bytes a solver appended after the last manifest (an attempt killed together with its harness) are not covered
  by it; the solvers drop a torn tail themselves. The v9 partial lines carry no checksum of their own, so run
  checkpointed cluster jobs through the harness.
* Traps USR1/TERM/INT before its start-up checks. A signal before the solver starts ends the attempt with exit 75
  and a requeue once the current step is done; it is never recorded as a refusal. Afterwards it forwards the signal
  to the solver as USR1 and reports the solver's own exit status (75 is not lost when the signal arrives as the
  solver exits).
* On exit 75 requeues itself (`scontrol requeue`) up to `MAX_REQUEUES`, and only when the attempt committed new state.

Logs: `attempts-<TAG>.log`, `state-<TAG>`, `mem-<TAG>.tsv` (RSS and cgroup peak every 60 s),
`progress-<TAG>.log`. The attempt log records a short hash of the node name, not the name (`sacct` has the
node list).

Measurements on UBELIX, the in-selection checkpoint assessment, DMTCP, fitted limits and per-lane adoption notes:
[ADOPTION.md](ADOPTION.md).
