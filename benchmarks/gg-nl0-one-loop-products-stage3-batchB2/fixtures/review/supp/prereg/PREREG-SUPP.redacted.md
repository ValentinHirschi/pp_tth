<!-- redacted copy (sha256 of the original: d32d7768f35314305c373b1bd1815ac775f94eef9f725b1cf90e1d9907326e97); redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | a quota-receipt file name -> '<quota receipt>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'producer', also inside notation (u_<label> -> u_producer, |<reviewer label>-<producer label>| -> |reviewer-producer|; possessive -> "producer's"); the reviewer's -> 'reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at ' -->

# Supplement pre-registration: B2 [gttg] boxes through factor eps^2 (88 previously unreachable graph-event-orders)
Registered 2026-12-11T08:58:29Z. Coordinator dispatch 2026-12-11T08:57Z (quota receipt W/<quota receipt>, sha256 727d439c2589462224af2b0cd715fe4b8e03add7642e3e1f923e6330c6b94119).
Parent review record: milestones/gg-nl0-one-loop-products-stage3-batchB2-independent.json, sha256 7921a03195b2039dbf0f4670770c887538f59bf199a66e77ebd3c4d00fdc0590 (not edited).
Reviewer: Claude Opus 5.5; not fresh context).

## Disclosure of prior exposure
producer's files out5/graphs/B2-B-*-sub.json and out5/cmp/B2.json were loaded by my parent-review scripts, which compared only orders <= kmax. The values at the 88 entries were never printed, compared or inspected by me. I did see producer's per-graph metadata (coarse_orders, rel_u_by_order, flagged box keys) in the parent audit.

## Scope
Only the 8 IR-divergent [gttg] box classes (T27-T30, T49-T52), as they occur in the 20 [gttg] graphs (one box instance per graph and event: own numerator, open indices), at factor orders eps^-2..eps^2, events archived and 1TeV.
Partner factors: unchanged parent-review engine factors (evidence/fac3, orders eps^-2..eps^3, settings c/n/l).

## Route (no new value-producing Python)
Primary: existing RustFlow AMF (pure Rust) or an existing library (pySecDec 1.6.6) driven by thin verification drivers only. The concrete route and its precision settings are fixed in a dated addendum appended to this file BEFORE any new box value is compared with anything and before any producer value at the 88 entries is read.

## Calibration (must pass before assembly)
New box values at factor orders eps^-2..eps^0 vs my verified library-route values (LT = TIRust central), every box instance (20 graphs x 2 events): max |new - LT| / max|box| <= 1e-8. Failing instances: their graphs keep the 88-entry orders withheld.
Calibration negative controls (must FAIL the same test for every instance): (C1) new box vs LT x -1; (C2) new box vs conj(LT) (i0 flip), reported where the box has a non-negligible imaginary part.

## e_mine for the new orders
Box factor: max(|primary - secondary precision setting of the same route|, |primary - cross-check route| if a cross-check route is run on that instance, 1e-10 x max|box|), per entry. Partner: c/n/l spread as in the parent review.

## Comparison (unchanged parent rules)
Entries: 20 graphs x 2 events x 8 blocks x the 88 orders (D1334, D1336, D1340, D1341: eps^-1..eps^1; the other 16: eps^0..eps^1), Re and Im. G = max|B-sub| of the block, u_producer from out5/cmp/B2.json.
R1: |reviewer-producer| <= max(3 u, 3 e_mine, 1e-12 G). R2: |reviewer-producer| <= max(u, 3 e_mine, 1e-12 G). Release-with-label iff R1 and R2; else withhold.
Re-check of the parent orders <= kmax with the new box values (must still pass; any change reported).
T10/T11 (item c): D1340 and D1341 at eps^1, 1TeV (and archived) compared directly; any R1/R2 failure withholds that order.
Graph-level negative controls N1 (box x -1) and N2 (box conjugated) must fail R1 at every one of the 88 orders where the box contributes non-negligibly (reported per entry).
Audit (item d): |reviewer-producer|/u per order for graphs with poorly determined boxes d2b46faf, cd8d3f2c, c18f6e38, df73bb3e and for every producer-coarse [gttg] graph.

## Decision fixed now for D2852 archived eps^1 (parent F3, post-data, labelled as such)
Release-with-label with u >= max(u_producer, |reviewer-producer|) (R1 passes; |reviewer-producer| = 4.3e-12 max|f_G|, exceeds u by <= 5 %). Same treatment for any of the 88 entries only if R1 passes, R2 fails by <= 10 % of u, and |reviewer-producer| <= 1e-10 max|f_G|; otherwise withhold. The two parent R1 failures (D2840 1TeV eps^1, D3094 1TeV eps^0) stay withheld.

## Deliverable
milestones/gg-nl0-one-loop-products-stage3-batchB2-independent-supplement.json (O_EXCL), failed_or_unmet_first first, unified 28-graph release table (parent + supplement).
Budget 5 CPU-h (rusage).


## Addendum 1 (route, precision and calibration) - registered 2026-12-11T09:10:53Z, before any full-package box value exists and before reading any producer value at the 88 entries
Route: pySecDec 1.6.6 (existing library, venv of FastSecDecPathFinder), thin drivers only:
- src/psd_gen.py generates the raw tensor integrals I^(j)[n0..n3] of the box family m^2 = (1, 1, 0, 0) (propagators k^2-1, (k+q1)^2-1, (k+q2)^2, (k+q3)^2,
  numerator prod_a (k.v_a - r0_a)^n_a, v_a.v_b = diag(1,-1,-1,-1)), snapped zeros imposed symbolically (pattern A: s13 = 1, s23 = 0; pattern B: also s01 = 0).
  Packages: boxAj0 (D = 4-2eps, 35 monomials, through eps^3), boxBj0 (35, through eps^2), boxAj1 (D = 6-2eps, 5 monomials, through eps^2), boxBj1 (5, through eps^1).
  eps^3 only for pattern A: the 8 instances needing it (D1334, D1336, D1340, D1341, both events) are all pattern A.
- src/psd_make.py builds them (make disteval); src/psd_box.py evaluates one instance and contracts with my numerator exactly as src/libfac.py (orders eps^-2..eps^3).
Why not RustFlow AMF: the native AMF route provides scalar masters only; my numerators need tensor integrals, and a tensor-to-master reduction would be new value-producing code. Not used.
Convention check already done (test package, not a B2 value): raw I[0000] and I[1110] at 1TeV D1334 vs my parent TIRust raw integrals at eps^-2..eps^0: 1.3e-15 / 7.3e-10 / 1.0e-10 and 8.6e-10 (eps^0); normalisation and component convention agree.
Measured cost: epsrel 1e-8 needs ~300 CPU-s per integral (~130 CPU-h for all 40 instances x 40 integrals), far beyond the 5 CPU-h budget.
Therefore (changes to the registered plan, declared before data):
- Evaluation: one disteval call per (instance, j), 7 workers on the 8 pinned cores, epsrel 1e-8, epsabs 1e-14, wall timeout per call (j0: 60 s, j1: 15 s; may be lowered for later instances to stay inside 5 CPU-h; any change logged); the result at the timeout is used with pySecDec's error estimate.
- e_mine for the PS box (replaces the secondary-setting term): sigma_PS propagated as sum |C| sigma (QMC error from 32 random shifts), e = max(3 sigma_PS, 1e-10 max|box|), plus the partner c/n/l spread as before.
- Calibration (replaces 1e-8): per entry at eps^-2..eps^0, |PS - LT| <= max(1e-8 max|box|, 3 sigma_PS + |LT - LN|). An instance failing calibration: its graph keeps the 88-entry orders withheld. Negative controls C1 (vs -LT) and C2 (vs conj LT) must fail it.
- Resolution: an entry is 'resolving' for u honesty only if 3 e_mine < u_producer. Non-resolving entries that pass R1/R2 are released with label 'reviewer resolution 3 e_mine exceeds u_producer: u_producer not independently tested; use u >= max(u_producer, |reviewer-producer|, 3 e_mine)'.
- Re-check of parent orders <= kmax is done with the PS box but the parent verdicts (library route, higher precision) stand; PS is reported there as a diagnostic only.
- Uncounted CPU before this addendum: the first two pySecDec evaluations ran workers that were not reaped before rusage recorded (fixed with lib.close()); upper-bound estimate 0.15 CPU-h, added to the accounting.


## Addendum 2 (graph-level error propagation) - registered 2026-12-11T09:12:07Z, before any production box value exists
The box-entry bound sum |C| sigma (Addendum 1) is kept for calibration. At graph level the box error is propagated by an ensemble:
K = 16 perturbed boxes, each = central + contraction of (+-sigma_Re + i (+-sigma_Im)) on every raw integral coefficient (independent Rademacher signs,
seed crc32('event|graph'); src/psd_box.py), assembled like the central value. e_box(graph entry) = max_k |G_k - G_central| (about 2-2.5 standard
deviations for 16 draws); together with the 1e-10 max|box| floor (setting 'f': box x (1 + 1e-10)) and the partner c/n/l spread, summed per factor as in
src/assemble_o3.py. R1/R2 use 3 e_mine as registered. Evaluation settings are fixed in src/evalbatch.sh.


## Addendum 3 (evaluation settings; T10/T11 resolution rule) - registered 2026-12-11T09:38:02Z, before evaluating the other 39 instances and before reading any producer value at the 88 entries
- The disteval wall timeout is not honoured before the first QMC pass: instance 1TeV D1334 with points 1e4 / 32 shifts / epsrel 1e-8 cost 2645 CPU-s (tag 'main').
- Production setting for ALL 40 instances (tag 'lo'): initial lattice 2e3 points, 8 shifts, 1e3 presamples, epsrel 1e-4, epsabs 1e-14, no timeout (~104 CPU-s per instance).
- Check of the error estimates on 1TeV D1334: |lo - main| <= 0.48 x (bound_lo + bound_main) at every factor order eps^-2..eps^3 (bound = sum |C| sigma); lo bound / max|box|: 2.6e-13, 5.5e-6, 1.2e-4, 2.7e-4, 3.0e-4, 3.1e-4. 'main' is kept as a diagnostic only.
- Calibration (Addendum 1 rule) is applied to every 'lo' instance; 1TeV D1334 lo: 7.5e-14 / 1.6e-6 / 5.1e-5 vs LT at eps^-2..eps^0 within its bound.
- T10/T11 (item c): for D1340 and D1341 at graph order eps^1 (both events), release requires a RESOLVING check (3 e_mine < u_producer for every entry of that order) and R1/R2; otherwise WITHHOLD ('not resolvable at reviewer precision'), because the B1 T10 discrepancies were at 1e-10..1e-9 max|f_G|, far below this route's resolution.
- Expected resolution at the new graph orders: about 1e-4..1e-3 of max|box| at factor eps^1..eps^3, i.e. a check for gross errors (sign, missing terms, eps bookkeeping, the poorly determined boxes with u up to 1e-2 relative), not of u at the 1e-10 level.
