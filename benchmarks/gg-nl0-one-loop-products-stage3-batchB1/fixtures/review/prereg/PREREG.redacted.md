<!-- Redacted copy of the reviewer's pre-registration (sha256 of the original: 1a566a8a0e592c498d04e5a39474c5328642d5d2076e2f5d9d738119833393f3). Redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'the producer' (possessive: 'the producer's'); the reviewer's -> 'the reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at ' -->

# Pre-registration: independent review of gg n_l^0 stage 3, batch B1 (38 graphs)

Reviewer: Claude Opus 5.5 (independent account. Not fresh context: this session wrote the stage-3 A/A2/A3 review (fa52e8ce), the [gtg] sign audit (4580b8e2) and the factor-coverage addendum (183d121f).
Subject: W/milestones/gg-nl0-one-loop-products-stage3-batchB1.json (sha256 107ec8d8edac9d31c6ae9683ae1676032316ac2d7ba58c2af91c9534d7a26603; verified); pre-declaration out5/protocol-B.json (d9ac807a..., verified).
Written before any B1 factor or graph is computed and before any the producer B1 value is opened for comparison. the producer's file layouts were opened only to read keys.

## Engine
- Stage-3 engine, unchanged: src/gg.py, engine.py, alg.py, assemble.py; grids evidence/grids.json (c/n/l).
- New: src/coll0.py for the a3 = 0 collinear triangles (T09-T12). With a3 = 0, Delta = x_t (x_t + c x_g) exactly, so every tensor moment is B * B * (c - i0)^-A * 2F1 (exact in eps); Laurent coefficients come from a Cauchy circle. src/fac_b1.py is fac.py with this branch added: classify() fires only for a3 = 0.
- Calibration done before this registration, with no the producer value used:
  - Moments vs direct quadrature: <= 3.1e-9 at eps = -0.25 + 0.05i (evidence/calib-parse.json).
  - Scalar C0 of all 8 distinct a3 = 0 triangles (4 classes x 2 events) vs oneloopmaster, run through the wrapper after a present/absent check (printed: present): <= 9e-16 at eps^-2, eps^-1 and eps^0 in r_Gamma normalisation (evidence/scal-coll0-cmp-snapped.json).
  - Finding: oneloopmaster returns wrong values when the on-shell leg is passed as 1.0000000000000002-7 instead of exactly m^2. The requests were snapped to exact 1 (evidence/olm-req-coll0-perm.json shows the failure).
- e_mine for a coll0 factor: max deviation over the variants n (r = 0.3, N = 128) and l (r = 0.15, N = 96). Other factors and the graph assembly as in stage 3.

## Sample rule (src/sample.py -> prereg/sample.json)
Covered before = factors of my stage-3 graphs computed at both events (incl. A3) plus the factors of the 11 coverage-addendum graphs. The uncovered B1 factors are T09, T10, T11 and T12 (the 4 a3 = 0 classes). T05 is covered by D3269 (stage 3).
- (b) For each new class: the lowest-id B1 graph whose other factor is covered and not a T19-T22 collinear class. This isolates the class.
- (c) Every B1 graph carrying two new classes.
- (d) Every other uncovered factor: the lowest-id graph carrying it (none).
- (e) Every B1 graph pairing a new class with a T19-T22 class.
Result: 10 graphs, D1335 D1347 D1375 D1382 D1406 D1407 D2838 D2871 D3102 D3135. Every class appears at least 4 times.

## Comparison (stage-3 tolerance rule)
- Reference: the producer route B-sub (out5/graphs/B-<event>-sub.json), the candidate central values. Both events; 8 blocks (mt/1 x helicity/helicity_ref_top x raw/exp); orders eps^-4..eps^1; Re and Im.
- An entry passes iff |mine - B| <= T, T = max(3 u_DD, 3 e_mine, 1e-12 G), with u_DD = a_B (the producer's route-B allowance, out5/cmp/B1.json) and G = max|B| of the block. A graph passes iff every entry passes at both events.
- Sign: ratio mine/B-sub at the leading non-zero order of each block.
- Diagnostics, reported but not part of pass/fail: the B-sub variants (sublam03, subN45) spread; route P central (cmp/B1.json "value") vs mine, for the C failure analysis; library L (graphs/L-<event>.json) vs mine at graph orders <= -2; own/own-legswap (the post-data sign diagnostic) vs mine.
- Verdict: if all 10 pass, T09-T12 have independent values. Then every B1 graph has an independent value for both factors (coverage table), and graph orders eps^-1..eps^1 rest on B-sub plus my value. A failing graph: its new class is not covered, and the graphs carrying it are withheld or labelled.
Changes after the first comparison are appended below with a UTC time.

## Addendum 1 (2026-12-11T04:47:03Z), after the first comparison
The first comparison (evidence/cmp-b1.json) fails at every graph and event. The deviation is confined to graph order eps^1, at 0.02-0.9 of G, with one exception: order eps^0 at 3e-10..4e-10 G. Orders eps^-4..eps^-1 agree to <= 3e-12 G, and the leading-order ratio is +1 in every block.
Cause, on my side: a graph with an eps^-2 factor needs its partner factor up to eps^3 at graph order eps^1. My stage-3 factor setting stops at eps^2 (omax 2), so my eps^1 values were incomplete. In stage 3 every factor started at eps^-1 or later, so omax 2 sufficed; the producer computes the factors through eps^3.
Change: rerun the same 10 graphs with factor orders eps^-2..eps^3 (src/fac_b1o3.py, src/assemble_o3.py; outputs in evidence/fac3, evidence/graph3; sed copies of the registered files that change only omax, array length and paths). Rule, grids, sample and tolerance are unchanged. The first comparison stays on file and is reported. The eps^0 deviations (3e-10..4e-10 G) will be judged on the rerun.

## Addendum 2 (post-data diagnostic, written before running it; 2026-12-11)
The rerun (evidence/cmp-b1-o3.json) passes 19 of 20 graph-events. D2838 at 1TeV fails at graph order eps^1, Re part, in blocks 1|helicity|raw (d/T 2.09) and 1|helicity|exp (d/T 1.72), with d about 1.2e-10..1.4e-10 G. Every the producer route-B variant (sub, sublam03, subN45, own, ownls) sits at the same 1.2e-10..1.6e-10 G from my value. My c/n/l spread there is about 2e-14 G. The pre-registered verdict for D2838 stays FAIL and is reported as such. This diagnostic does not change it.
Diagnostic only: recompute D2838 (factors T15 = regular triangle, T10 = a3 = 0 triangle) at both events with finer settings, to locate the side of the deviation:
  xa: regular triangle N=256 lam=8, coll0 as c;
  xb: regular triangle N=256 lam=4, coll0 as c;
  xc: regular triangle as c, coll0 r=0.25 N=160 dps=50.
Each is assembled alone (src/fac_b1o3x.py, src/assemble_o3x.py; outputs in evidence/fac3x and evidence/graph3x). Reading: if xa/xb move my eps^1 value toward B-sub by about 1e-10 G, the deviation is on my side (regular-triangle quadrature at factor order eps^3, not covered by my c/n/l spread). If xa, xb and xc stay within about 1e-12 G of c, my value is stable under refinement and the deviation is unresolved between the routes.

## Addendum 3 (coverage gap found by me; written before any S2 value exists; 2026-12-11)
Result of addendum 2: under finer settings (xa, xb: regular triangle N=256; xc: coll0 r=0.25 N=160 dps 50) my D2838 values move by <= 6e-12 G at eps^1, against deviations from B-sub of 1.2e-10..1.4e-10 G in the failing blocks (and 1e-8..1e-7 G in the mt blocks, which pass under the producer's larger a_B there). My value is stable under refinement. The deviation is not located on my side and is not resolved. D2838 stays FAIL (evidence/diag-d2838.json).
Gap: in B1 every graph has an eps^-2 factor (T09-T12), so graph order eps^1 needs the partner factor at eps^3. Every earlier independent value for the regular factors (stage 3, coverage addendum) was computed through factor order eps^2 only. So for graph order eps^1, the partner factor at eps^3 has no independent value unless the graph is in my sample. Under the sibling standard (every factor without an independent value is covered), the first sample does not cover factor order eps^3 for T01-T03, T05-T08, T14, T16-T18, T23-T26.
Extension S2 (rule: all B1 graphs not in the first sample, 28 graphs; prereg/sample2.json): same code (src/fac_b1o3.py, src/assemble_o3.py), grids, settings c/n/l, tolerance rule and comparison as the rerun. Comparison: src/cmp_b1o3s2.py (a copy of src/cmp_b1o3.py reading prereg/sample2.json and writing evidence/cmp-b1-o3-s2.json). Each graph is judged on its own comparison. A graph that passes has independent values at every graph order eps^-4..eps^1, at both events.
