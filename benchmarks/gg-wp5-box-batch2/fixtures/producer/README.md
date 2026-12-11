# WP5 gg box hosts: v5 (final pre-registration), gate and production

Pre-registration: `runs/amendment-v5-preregistration.json`, commit 4090a7a (2026-12-11T06:44:55Z), written before any
v5 run. v5 code is new files only; v4 files are imported unchanged (`v4lib.py`, `watchdog_session.py`).

## Gate (archived, 500 GeV): passes

| piece | d | e_psd | u | pass |
|---|---|---|---|---|
| D0466 metric | 1.5e-7 | 1.3e-7 | 2.8e-7 | yes |
| D0466 long_direct | 3.4e-6 | 7.2e-6 | 1.2e-6 | yes |
| D0159 metric | 1.8e-9 | 1.6e-9 | 1.8e-8 | yes |
| D0159 long_direct | 3.8e-6 | 5.2e-6 | 8.8e-5 | yes |

Under the v4 rule the same lane failed (D0159 long_direct: u_A = 1.7e-3 from npts 48). The v5 gate covers both classes
(D0466: one three-gluon vertex, lambda 3; D0159: two, lambda 5).

- K check (0.1 u): fails for both classes, so K = 32 everywhere. D0466: 1.5e-7 / 1.6e-6 against u 2.8e-7 / 1.2e-6; D0159
  metric: 1.5e-7 against u 1.8e-8.
- rho_class (largest e_lambda / e_res at the gate host): 6.8 (one-ggg), 7.7 (two-ggg).
- lambda_alt runs: off. The pre-registered all-or-nothing projection gives 44.4 CPU-h with them, against the 35.6 limit
  (34.6 without). Production u = rho_class x |G80 - G64|; the gate hosts at archived use max(e_res, e_lambda).

## Files

| file | role |
|---|---|
| `v5lib.py` | uncertainties, per-class K check, graph norm (absolute per-chart U, M from the mu2=1 charts), status and labels |
| `gate.py` | `select` (route A only), then `compare` (pySecDec); also prints the v4-rule outcome next to it |
| `make_jobs.py`, `run_jobs.sh` | job lists and the pinned single-threaded runner (v5 ledger) |
| `psd_chain.sh` | pySecDec union package: generate, compile, integrate at both events |
| `budget.py` | CPU projection used for the pre-registered optional items |
| `prod.sh` | production driver (12 route-A processes on cores 352-363, pySecDec on 364-367) |
| `write_record.py` | gate-fail and batch records (O_EXCL) |

## Disclosed deviations and notes

- The pre-registration's `date_utc` field reads 06:50Z. It was an estimate typed before the commit; the commit time
  (06:44:55Z) is the real one, before any v5 run.
- The near-cancellation label is decided per chart: the chart's own U/M <= 1e-3 while U/|c0| > 1e-3. The pre-registration
  words it at graph level. If the graph fails the status bound, the same numbers appear in the flag reason.
- Production hosts are not K-checked individually; K comes per class from the gate host.
- The rank-1 lattice defect of d8506d9 is known and not used.
