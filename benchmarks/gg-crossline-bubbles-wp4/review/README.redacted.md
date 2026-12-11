<!-- Mechanical public copy. Source sha256 e55cd577ec9f61cc7d5359896c5aee204441aa90a507b96e8fd3e07a73021c28; every line passed through the redaction rule in fixtures/pins.json (redaction_rule). Nothing else changed. -->
# Independent review: gg WP4 cross-line bubble production (72 graphs)

Subject: milestones/gg-wp4-crossline-production.json (producer the producer, sha256 863d6d59...),
branch t3/gg-crossline-kernel-extensions  at  fe34df3, production binary a266842.
Record: milestones/gg-wp4-crossline-production-independent.json (written O_EXCL by code/write_record.py).
Reviewer: Claude Opus 5.5, fresh context, independent account.

## Layout
- prereg/PREREGISTRATION.md (+ .sha256): sample, tolerances, pass rules; written 2026-12-11T03:36:39Z, before any value was computed.
- public/: git archive of origin/main eaeae84 (public conventions: kin.py, dirac.py, fixtures).
- inputs/c1, inputs/c5: inventory and fixture inputs (WP4.ids, dashboard items at f4d00ab / eaeae84, fixtures at fe34df3 / eaeae84).
- code/from-wp3/: my own WP3 modules, copied unchanged (sha256 in code/FROM-WP3.sha256).
- code/numC.py (ggg loop-vertex numerators), routeC.py (route C integrator), hostC.py (driver; settings nominal/variation/raised),
  run.py (taskset 0-7 + rusage receipts), queue_*.sh, v1*_validate.py, c1_inventory.py, c3_controls.py, c4_lambda.py,
  c5_conventions_v2.py, compare_c2*.py, costs.py, write_record.py. *.v0.py and c5_conventions.py are kept earlier versions.
- out/core, out/ext, out/raised: route C values (one JSON per host x event x setting); out/c1..c5, out/v1*, out/costs.json: criterion outputs;
  out/extra.json: narrative inputs to the record. logs/: run logs and rusage receipts.

## Route C (independent of the producer's routes A and B)
Collinear top Feynman parameter in closed form (2F1), 1-D tanh-sinh in the remaining parameter with contour deformation,
exact soft-endpoint series, Laurent coefficients by discrete Cauchy circle; unreduced numerators (no Ward reduction).

## Reproduce
python3 -I -B code/write_record.py RD RUNS MILESTONE OUT  (RUNS = producer run directory in a clone at fe34df3).
