# Comparison criteria for the six cross-line routes (written before opening any producer value)

Reviewer: Claude Opus 5.5, fresh context, separate account. Written 2026-12-10, before the producer record
(qqbar-crossline-dressed-boxes-eight.json, SHA-256 b2651f42d412a1011a0eb92b5c80070d4942c6ca56bc1b68936411a817af8e3a,
hash checked, contents not yet read) or its workspace was opened.
Reviewer values: frozen file six-frozen-values.json, SHA-256 cfa72c426baff84112e014846f12ea83ca835db3daa7bdf138bae0dc46df49f1.

## Components
Graph in {D114, D115, D116, D119, D121, D122} x event in {archived500, authors1tev} x part in {metric, long, total}
x order n in {-3..1} x {Re, Im}: 360 real components. Observable and normalisation as in the frozen file (2 sum B* M per
light flavour, bare, HV, Feynman gauge, g_s = |y_t| = 1, GeV^-2, colour included). If the producer uses a different
normalisation or measure, the conversion is fixed from D113/D120 (already compared in the pair review) and applied
unchanged to the six; it may not be tuned on the six.

## C1 tight comparison (raw measure, mu^2 = 1 GeV^2)
d = |producer - reviewer|, a_R = reviewer frozen allowance, a_P = producer published allowance (same component).
- PASS: d <= a_R + a_P.
- FAIL: d > a_R + a_P. A FAIL is not explained away afterwards. It is classified, with no change of verdict class:
  "producer allowance understated" if d > a_R (my number resolves the gap; the producer's allowance is too small by d - a_R),
  otherwise impossible by construction.
- UNRESOLVED (reported, not a fail): a_P < d <= a_R + a_P, i.e. the producer is outside its own allowance only within
  my allowance; the count and the worst ratio d/a_P are reported.
- Value FAIL (do-not-release class): d > 10 (a_R + a_P) and d > 1e-6 x (largest |Re|,|Im| of metric/long/total at
  that order). This would mean a wrong value, not an allowance issue.
- Components that are analytically zero (long eps^-3, eps^-2) are treated like any other component.
- If the producer publishes no allowance for a component, a_P = 0 is used.

## C2 transport consistency (producer only)
Each producer chart other than raw mu^2 = 1 (exp measure, mu = m_t) must equal the exact transport of the producer's own
raw mu^2 = 1 series, multiplied by exp(2 eps (ln mu^2 + gamma_E [exp])) and summed over the full series from the
leading pole (eps^-3) up to the order considered. PASS: |chart - transport| <= 1e-12 x (sum of |terms| in the
transport sum) + 1e-15 x scale; otherwise FAIL (bookkeeping). The direct comparison at mu = m_t is reported but not used
for the verdict (my allowance there reaches 5e-4).

## C3 charge-conjugation pairs on the producer's values
Pairs (D113, D120), (D114, D119), (D115, D122), (D116, D121). If the producer record contains values for C-conjugated
events (p1 <-> p2, p3 <-> p4) or its own C-check outputs, test |X(e) - C(X)(Ce)| <= a_P(X) + a_P(CX) and report the
producer's C-check results. If not, compare the producer's X(e) with the reviewer's C(X) computed on Ce (my C-consistency
is 1e-13), with the C1 pass rule. Any FAIL here is a FAIL.

## C4 leading orders
- Producer eps^-5, eps^-4 (if published) consistent with zero within a_P; leading order eps^-3 for metric/total; long
  eps^-3, eps^-2 consistent with zero within a_P + a_R.
- eps^-3 metric of D114, D119 (soft undressed gluon) and of D115, D116, D121, D122 (soft dressed gluon, weight 1/8)
  against my analytic leading pole: PASS if |producer - analytic| <= a_P + 1e-10 |analytic| (the analytic value is exact
  up to its 4-dim numerator evaluation, checked against my numerics to <= 7e-9).

## C5 the producer's four failed checks and its allowance floor
- For each failed check, identify the published components it touches. With my numbers: if the touched components PASS
  C1, the failed check does not affect a published value; if they FAIL C1, the failed check is the likely cause and the
  value is not releasable until rerun.
- Allowance honesty (floor max(internal, 3|n64 - n80|)): per component, ratio d / a_P where my allowance resolves the
  difference (d > a_R). Honest if every such ratio <= 1; reported per graph as max ratio and count.

## C6 corruption controls (must each be detected, i.e. produce at least one C1, C2 or C4 FAIL)
Applied to a copy of the producer's values, never to the files:
1. conjugated i0: complex-conjugate every coefficient of one graph;
2. colour swap: multiply one -1/3 graph by -7/2 (= (7/6)/(-1/3)) and one 7/6 graph by -2/7;
3. dropped leading pole: set eps^-3 of one graph to zero in every chart;
4. swapped graphs: exchange the values of D115 and D122 (a C-pair, the hardest case), and separately D114 and D119.
An undetected corruption is reported as a failure of the comparison itself.

## Verdict rules
- RELEASE: all C1 PASS or UNRESOLVED, C2 PASS, C3 PASS, C4 PASS, every C6 control detected.
- RELEASE AFTER LISTED FIXES: only allowance-understated FAILs (no value FAIL), or C2 bookkeeping FAILs, or producer
  failed checks that touch published allowances; each fix gets a tick-off test.
- DO NOT RELEASE: any value FAIL, any C4 FAIL, or a C3 FAIL that indicates a wrong or swapped graph.
- The package is a gauge-dependent subset; no sum over graphs may be shown as physics, whatever the verdict.
