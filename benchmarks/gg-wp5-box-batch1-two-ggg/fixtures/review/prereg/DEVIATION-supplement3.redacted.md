<!-- redacted copy (sha256 of the original: 828843b96d92e0e733f7065ac5f940b2bb2c806de9cdd8aee4b0721422687ccf); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at ' -->

# Deviation pre-registration: supplement-3 (coordinator dispatch reviewer v5)
Filed 2026-12-11T13:26:12Z, O_EXCL, before any supplement-3 computation. Reviewer: Claude Opus 5.5, fresh context, independent account.
Parent pre-registration: PREREGISTRATION.md sha256 63e8b2bfa1361fd32280d5535e51e753e00eb5956eb889d002e1021375d27c19 (all comparison, control,
near-cancellation and release rules unchanged). Pins: base 5233311934b5..., supplement-1 f0a53a08bf1e..., supplement-2 206efcb16d8e...,
quota receipt <quota receipt> 4627f45552c2c943b4a9669c593c0c983aedc13574bc8daf5bca2df79fbc9bac.

## Deviation (technical only)
1. In psd/X4a2ee4496e_longs/X4a2ee4496e_longs_integral/codegen/form.set the line `WorkSpace 4500000000` is set to `WorkSpace 8000000000`
   (bytes) BEFORE FORM starts. Free RAM at filing: 506 GiB available; previous peak FORM virtual memory 15 GB per process.
2. FORM optimisation level 1 (make variable FORMOPT=1) for sectors 7 and 9 ONLY; level 0 is NOT tested. Sectors 1-6, 8, 10 (level 2,
   codegen/*.done and src/*.o present) are reused unchanged; make regenerates only targets without .done.
3. Exactly two FORM processes (sectors 7 and 9) concurrently, make -j8, everything under taskset -c 0-7.
4. CPU: one /proc watchdog (cpuwatch.py) over the build session with hard stop 3.25 CPU-h (11700 s) for the build; integrations get
   the remainder adaptively with a total guard of 3.80 CPU-h: per job QMC wall W = min(300, ((13680 - used)/jobs_left/4 - 60)/1.5) s,
   run.py wall cap 1.5 W + 60 s, job skipped if W < 30 s. Absolute stop 3.85 CPU-h (dispatch), authorisation 4.0 CPU-h.
5. Integrations (pySecDec pylink QMC korobov3, epsrel target 1e-5, 4 threads), priority order: D0159 archived, D0165 archived, D0166 archived,
   D0160 archived, D0159 authors1tev, D0165 authors1tev, D0159 archived longitudinal flipped-3-gluon-vertex control (fit D0159_archived_long_ggg_flip).
6. Assembly and comparison with the supplement copies assemble_s.py / compare_s.py (control-part selection only); record writer derived
   from write_supp2.py. Host-events without a longitudinal integral stay metric-only and WITHHELD (pre-registered UNMET rule).
7. If FORM overflows 8e9 or the build hits its cap, the build is stopped and the 18 graph-events stay withheld (UNMET record).
