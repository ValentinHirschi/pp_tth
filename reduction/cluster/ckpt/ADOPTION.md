# Checkpointing: measurements, limits and adoption per lane

## Measured on UBELIX (T1 S247, gratis cpu-invest job_cpu_preemptable, 2026-12-11)

Input: `sector220_table_v9 table` on the T1 table lane's job-bank-S247-A manifest (86 targets, 70 literal masters,
6020 cells, 2714 distinct functions, 89 prime rounds, 1075 modular samples), MAX_PRIMES 160.

| job | what | attempts | wall | TotalCPU | MaxRSS (sacct) | cgroup peak |
|---|---|---|---|---|---|---|
| U | uninterrupted, 8 cpu | 1 | 11:21 | 24:48 | 7.73 GB | 8.42 GB |
| I | 20-min limit, `--signal=B:USR1@900`, self-requeue | 3 (USR1 in sampling twice) | 4:44 + 4:38 + 3:22 | 26:42 | 7.47 GB / 0.12 / 0.12 | 8.44 / 0.13 / 0.17 GB |
| J | `scancel --signal=USR1 --batch` 68 s into selection | 2 | 4:49 + 7:27 | 26:30 | 7.77 GB / 0.14 | 8.42 / 0.16 GB |
| S | `select` only, 16 cpu | 1 | 4:28 | 4:34 | 7.47 GB | 8.42 GB |
| T | table from S's snapshot, 4 cpu | 1 | 10:37 | 23:22 | 0.14 GB | 0.18 GB |

* **Byte-identity.** The canonical tables of U, I, J and T are identical: sha256
  `0a3cb71c1cf0217dfa971025167b42a2cdc7c45958d01d7aa805f4c495da3266`.
  * The S247 table content (targets, masters, rows, training) equals that lane's v8 table
    (sha256 `d4007591…`).
  * Only the verification audit primes differ, because that lane used a different MAX_PRIMES.
* **The selection is effectively serial.** S had 16 cpus but used 4:34 CPU over 4:28 wall (RustRed's parallel
  elimination is opt-in, `RUSTRED_SB_PARALLEL_ELIM`). Extra cores in a selection job are billed and idle.
* **Sampling from the snapshot needs about 2 % of the selection memory**: 0.12–0.18 GB against 8.4 GB. It is
  CPU-bound (T: 23:22 CPU on 4 cores).
* **Checkpoint costs.**
  * Snapshot: 3.43 MB, written in milliseconds, restored in 0.06 s.
  * Whole checkpoint directory at the end: 30.2 MB in 185 files.
  * Per-attempt sha256 manifest: 0.6–2.0 s.
  * Slurm delivers the `@900` signal up to about a minute early (I: USR1 at 281 s of a 1200 s limit).
* **Storage write bandwidth** (project file system, one node, zero-filled data, fsync): 2.7 GB/s single-stream,
  6.5–7.2 GB/s with 4–8 streams. An O_DIRECT single-stream read reached 0.2 GB/s.

## In-selection checkpoints (deliverable 2): assessment, no RustRed PR

* **Where the state lives.** With KiraBox seeding the selection is one seeding round followed by one elimination.
  `BoxLaportaSession::insert_level` feeds every row (bottom-up insertion, the default) as one batch into
  `GlobalDiscovery`. That is a `Discovery` over numerica's `SparseRowReducer<Zp64>` from the pinned Symbolica fork
  394f6e1:
  * U: CSR with `values: Vec<u64>`, `col_idcs: Vec<u32>`, `row_ptrs`; about 12 B per nonzero plus 8 B per row;
  * L, or its pattern: 4 B per entry, plus values when kept;
  * `pivots: Vec<Option<u32>>`;
  * scratch.

  RustRed's own part is small by comparison: columns (`Integral<11>`, 22 B each), provenance and the order.
* **Why it is not a RustRed-only change.**
  * The reducer's fields are private to numerica.
  * The long-running step is a single `add_matrix` / `add_csr_rows_parallel` call over the whole batch, with no
    cancellation point.

  A checkpoint during that step therefore needs a Symbolica/numerica patch: a cooperative stop flag checked per
  row window, a resumable row cursor, and export/import of U, L and pivots. RustRed would additionally need
  serialisation of `GlobalDiscovery` plus the seeds and a hook in `insert_level`. Checkpoints only between batches
  (`Insertion::TopDownLevels`, one batch per sector level) would need the same serialisation. That mode also
  changes U, the L patterns and the selected rows (pivots and masters stay the same), and the top level dominates
  the time, so it gains little. Neither fits one bounded RustRed PR; no RustRed PR was opened.
* **What a 600 GB state would cost.**
  * Writing raw CSR at the measured 2.7–7.2 GB/s takes 83–222 s, inside the 900 s USR1 window, provided the
    encoding streams memory to disk in parallel.
  * Restoring is the weak side: 0.2 GB/s O_DIRECT single-stream means about 50 min for 600 GB. Buffered parallel
    reads were not measured.
  * About 2× the state's memory is needed if the encoder copies.
* **Recommendation.** Rely on the post-selection snapshot. Size selection jobs from pilots (memory = measured peak
  × 1.15, time = 1.5 × expected selection wall, 1–2 cpus). Run the selection once (`select`) and sample in small,
  requeueable jobs.

  Hooks to request upstream if selections beyond about 3–4 days become routine:
  1. numerica `SparseRowReducer::{export, import}` with a stop flag in `add_csr_rows_parallel`;
  2. RustRed `GlobalDiscovery` encode/decode plus a level hook.

  For growth seeding (Demand/Staircase with `rebuild_rounds`), RustRed already offers per-round `set_round_hook`
  plus `resume_from(masters)`; a driver can checkpoint between rounds without any RustRed change.

## DMTCP and similar (deliverable 5)

Nothing is available:
* `module avail` and `module spider` find no dmtcp, criu, mana or blcr module;
* there is no `dmtcp_launch` or `criu` on the PATH;
* Slurm is 25.11.8 with JobRequeue=1, KillWait=60 s, PreemptMode=REQUEUE.

A user-space build was not attempted. A process image would equal the RSS (for example 600 GB, with the restore
cost above), and the application-level snapshot makes it unnecessary.

## Limits

Billing is max(cpus, mem_GB / 8) × hours.

The per-user cap is `MaxTRESRunMinsPU mem=10800T` on job_cpu and job_cpu_long, shared with pint-*. It is about
1.1e7 GB·min summed over running jobs, counting the remaining time limit. For example:
* 600 GB × 4 d = 3.46e6 GB·min (31 % of the cap);
* 600 GB × 16 d would exceed the cap, so it cannot start;
* 256 GB × 14 h = 2.15e5 GB·min (2 %).

Shorter limits plus requeue keep RunMins low. Long limits are needed only for the selection.

| phase | cpus | mem | time | QOS |
|---|---|---|---|---|
| select (`select` mode) | 1–2 (serial; 2 for seeding/IO) | measured selection peak × 1.15 | 1.5 × expected selection wall | job_cpu if ≤ 4 d, else job_cpu_long with mem × minutes inside the shared cap |
| sample (table/ff from snapshot) | = workers (8) | measured sampling peak × 1.3, at least 2 GB (S247: 0.18 GB) | ≤ 24 h per attempt; `--requeue`, harness `MAX_REQUEUES` 6–10 | job_cpu, or gratis job_cpu_preemptable (preemption now only costs the open round) |

S247 paygo example:
* one job: 8 cpus, 10 GB, 11.4 min, billed 8 × 0.19 h = 1.51 core-h;
* split: select (1 cpu, 10 GB → billed 1.25) for 4.5 min = 0.09 core-h, plus sampling (8 cpus, 2 GB → billed 8)
  for 10.6 min = 1.41 core-h.

The gain grows with memory. For TOP5-scale selections (hundreds of GB) the billing during sampling drops from
mem/8 (for example 75 cores) to the worker count (8).

## Adoption notes per lane (new submissions only; running jobs are not touched)

* **T1 / TOP5 table lane (`sector220_table`).**
  * Move to `sector220_table_v9` through `ckpt-run.sh`.
  * TOP5: submit `select` alone (2 cpus, mem = TOP5R5's measured peak × 1.15, job_cpu, time from the current
    TOP5R5 selection wall × 1.5, 4 d maximum). Then submit `table` jobs from the same CKPT_DIR (8 cpus,
    `--mem=16G` until the first attempt's mem-TAG.tsv is known, `--time=24:00:00 --requeue`). PP_TTH_SLICE=i/n
    fan-out works inside table-pMAX.
  * The selection itself is not interruptible. A signal in selection is honoured right after it, and a selection
    longer than the limit is lost, so do not give the select job a short limit.
  * T1 tables (S249–S254 class, minutes to hours): a single harnessed job is fine.
  * Gratis preemptable is now safe for sampling.
* **Masters lane (`scaling_pilot` ff; wave 2 and the masters pilot).**
  * Use `scaling_pilot_v3` through the harness: `select` (2 cpus, mem = wave-1 measured selection peak × 1.15,
    with selection RSS at 22–44 GB at 08:10Z), then `ff` from the snapshot. The ff resumes from RustRed's probe
    log in `DIR/ff-probes`.
  * ff from snapshot: workers = cpus = 8, mem from the select job's `vm_rss_kib_after` (release_modular) × 1.5.
    The ff lane rebuilds only the selected rows: locally 0.32 GB against 0.46 GB for select+ff on a small family,
    which is less dramatic than for sector220. Measure on the first family before shrinking further.
  * Use `--time` of 12–24 h with `--requeue`, instead of one 8–16 h job at 192–320 GB.
  * Wave-1 jobs 24858372–24858387 are untouched.
* **Native-array line-DE lane (native127 arrays).** The chunk runner is already resume-safe per chunk; tasks are
  1 cpu / 1 GB.
  * Add `--signal=B:USR1@900 --requeue` and use `ckpt-run.sh` as the task wrapper if a task should requeue
    itself. Any command that exits 75 after flushing works as `SOLVER`.
  * Fit `--time` to the chunk wall × 1.5 and `--mem` to peak × 1.3 (native127 arrays: 0.41 GB → 0.6 GB).
  * Gratis preemptable is viable.
* **b46 lane (`sector220_rank5_table` rules/dumps).**
  * The rank-5 driver is not converted; the same pattern (snapshot via `checkpoint.rs`, `select`, canonical
    output) applies and would be a `sector220_rank5_table` v-next (not in this PR).
  * Measured: Laporta selection 422–455 s, rules reconstructions 0.45–0.50 GB, 1–2 min. These are short jobs:
    harness requeue is enough; use mem = peak × 1.3.
* **Non-planar DE lane (nonplanar 239–251, native126/127).** Cluster jobs ran 1:51–2:05 h at 6.5–10.5 GB cgroup
  peak against 48 GB requested, 8 cpus, job_cpu_preemptable.
  * Fit `--mem=14G` (billing goes from 8 to max(8, 1.75) = 8, unchanged, but the job is easier to place and uses
    less of the per-user cap).
  * Keep preemptable plus `--requeue` with the harness when the drivers are v9/v3. The native126/127 pilots
    (tens of MB, seconds) need no checkpointing.
