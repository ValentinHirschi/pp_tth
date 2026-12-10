# Independent review: q qbar cross-line dressed boxes pilot (D113 / D120)

Reviewer: Claude Opus 5.5 (claude-opus-5-5), fresh context, separate account; this review is the release gate.
Handoff reviewed: milestones/qqbar-crossline-dressed-boxes-pilot.json, SHA-256 108b47e5854fdf535cdc4bf4223db57cfbfa2c55af2910344eb05aaf2c244fba (unchanged at end).
Every number below: 2 sum_{spins,colours} B* M_G per light flavour, bare, HV, Feynman gauge, g_s = |y_t| = 1, GeV^-2,
colour -1/3 included; measure raw (mu^2)^eps/(16 pi^2) d^Dk/(i pi^{D/2}) per loop at mu^2 = 1 GeV^2 unless stated.

## Failed or unmet first
1. ALLOWANCE UNDERSTATED (resolved): D113, authors1tev, metric and total, eps^0 Im, raw mu^2 = 1 (and the same
   entry propagated): producer - reviewer = -6.64e-15 vs producer allowance 4.41e-15 (metric) / 4.69e-15 (total);
   reviewer uncertainty 4.1e-18. Ratio 1.5. Relative to that component 2.7e-8; relative to |eps^0| 4e-9.
   16 further entries exceed the producer allowance by <= 3.0x but at the 1e-12-relative level where my own
   uncertainty is larger than the difference (eps^-3 Re of D120; long eps^-1 Re at mu = m_t): unresolved, harmless.
2. The producer's "1e-8 allowances" are not uniform: the actual per-component errors (vs this review) reach
   2.7e-8 (metric eps^0) and 7.6e-8 (metric eps^1) relative to the component itself at 1 TeV; relative to the
   dominant component of each order they are <= 2.1e-9 (raw mu^2=1) and <= 1.9e-7 at mu = m_t (cancelling transports).
3. Producer failed check CC_cross_grid_authors1tev_int (2.0e-8 vs 1e-8) stays failed as recorded; the grid
   explanation is CONFIRMED (section 5).
4. Not done by me: no MadLoop rerun (I compared with the producer-recorded MadLoop numbers); no D132 recomputation;
   no other routes; only the two events.
5. Blindness: the brief disclosed D113/archived500/raw mu^2=1 eps^-3 and eps^0 total before I started; my
   conventions were confirmed on those two numbers (non-blind). All other entries (both parts, all orders,
   D120, 1 TeV, all charts) were frozen (frozen-predictions.json, SHA-256 71eb63ee..., 07:58:31Z) before any
   producer value was opened (first comparison 08:01:39Z). Before freezing I read only method text/code
   (kernel.md, census.py header, ml.py, mlfilter.py), not protocol.md, runs/* or the handoff.

## 1. Identification and colour
From the public one-flavour inventory (SHA-256 430f08aa...): D113 (8610e30e...) and D120 (be40f0e0...) each
have one closed light loop on a gluon joining the open light line and the open top line, a second undressed gluon
between the lines, H on the top line outside the loop (D113: t side, tree top p3+pH; D120: tbar side, -(p4+pH)).
Box lines: k (gluon), light quark (k+p1 resp. k+p2), dressed gluon k+p1+p2, top (k+p4 resp. k+p3); D120 is the
exact image of D113 under p1<->p2, p3<->p4. Colour (own explicit Gell-Mann algebra): both
T_F Tr(T^aT^bT^c)Tr(T^aT^bT^c) = T_F/16 (d.d - f.f) = -1/3 (crossed ordering gives +7/6). PASS.

## 2. Independent values (main result)
Representation (different from sector decomposition + contour deformation): Feynman parameters in Cheng-Wu form
with the dressed-line parameter x3 integrated IN CLOSED FORM: F = F0 + x3 F1 with F0 >= 0 >= F1 on the real
simplex, so int_0^inf t^(a-1)(1+t)^(-b)(F0+tF1-i0)^(-c) is a 2F1 continued by the connection formula (all i0
phases explicit, no contour deformation); remaining 2D integral on four hand-built corner sectors with first-order
subtraction; Laurent coefficients by Cauchy circle. Own numerators: explicit Clifford matrices in D = 4..12,
exact polynomial in D (HV). Longitudinal: own Ward reduction (triangle 1D + closed-form bubble).
Internal stability (grid 56/80/112, power maps, circles rho 0.07/0.1/0.15): <= 1e-11 relative.
Agreement with the producer, raw mu^2 = 1 (full table runs/compare_table.md, all 480 entries runs/compare.json):
| part | eps^-3 | eps^-2 | eps^-1 | eps^0 | eps^1 |
|---|---|---|---|---|---|
| metric, rel. to order max | <= 5.7e-11 | <= 1.9e-11 | <= 9.8e-10 | <= 8.0e-10 | <= 2.1e-9 |
| long, rel. to order max | 0 (both ~1e-20 abs) | 0 | <= 5.7e-10 | <= 3.0e-10 | <= 1.7e-10 |
| total | as metric | | <= 9.7e-10 | <= 7.9e-10 | <= 2.1e-9 |
The main gap (no Laurent-level second route at eps^-1..eps^1, metric and longitudinal) is CLOSED for both
graphs at both events: independently supported precision ~1e-9 of each order (raw mu^2 = 1), all charts
follow by exact transport.

## 3. Poles
eps^-3 analytic (soft gluon between massless quark and top: N(0)/(-s) x 1/(2 eps^2 a_t), a_t = m^2-(q2-q4)^2, times
the bubble 1/eps and c(4) = -4/3) = numeric to <= 7e-12, all four graph/event cases. The collinear structure
L_-1(eta) = B + C/(1+eta) - eta A ln(-s-i0) for dressed power 1+eta eps, fitted on eta = 0,1 and tested on eta = 2,
holds to <= 5e-9: this confirms the 1/2 along the dressed line and the sheet ln s - i pi; the +i0 sheet fails by 10%.
Longitudinal eps^-3, eps^-2: zero (soft dressed-line poles of triangle and bubble cancel exactly, derived).

## 4. Longitudinal part
Derived: vbar(p2) K (k+p1) = (k+p1)^2 vbar(p2) [D113], (k+p2) K u(p1) = -(k+p2)^2 u(p1) [D120]; top line
S K S = difference of propagators. Integrand identity direct = -D2 (dtree N_T1 + D4 N_T2) verified at random
D-dimensional k with explicit D = 6, 8 matrices to 4e-15. It is an exact algebraic identity of integrands (no
shift, no scaleless integral dropped), so by linearity of dimensional regularisation the Ward-reduced form IS the
regulated graph wherever either side is defined by analytic continuation. The producer's fixed-eps check in
-2 < Re eps < -1/2 therefore tests the implementation of the identity, not the Laurent expansion; the Laurent
expansion is now tested independently (section 2, <= 6e-10).

## 5. Cross-grid failure, lambda, D132
Against my integer-power box (normalisation-free ratio), producer 1 TeV D120 int: n48 3.3e-7, n64 2.3e-8,
n80 2.9e-9 (eps^0); lam5 (n64) 3.1e-7; D113 at C(E) n64 reproduces D120 n64 to 1e-14. The 2.0e-8 is the n64
error: explanation holds. lam = 8 at n = 80 is converged (int <= 3e-9, graph <= 2e-9 of order); lam = 5 is the
dominant term of the allowances, so the allowances are conservative except where a component happens to be
insensitive to lam (item 1). D132 (public) reproduced by the kernel at n64 only to 1.6e-7..5.2e-6: this does not
limit D113/D120 (independently confirmed), but it shows that kernel accuracy is topology-dependent and the
1e-8-level claim must not be carried to other routes without per-route independent checks.

## 6. MadLoop control
Filter dump: 39 loop diagrams; 2 pentagons and the same-group crossed boxes (17 resp. 20) rejected; exactly one
box selected (18 resp. 22) with loop lines {g, d, g, t}; 0 R2 amplitude calls in the generated code (protocol
said "R2 kept": there are none for this box). My own integer-power box reproduces the recorded MadLoop numbers to
<= 3.2e-13 of scale at eps^-2..eps^0 with MadLoop normalisation 1/Gamma(1-eps). Constrains numerator, Born,
colour, conventions and the integer-power box only, not the 1+eps power.

## 7. Uncertainties
Producer allowance = max(n80 vs n64, K32/rho, lam5) internal spread; total allowance = metric + long (linear, checked).
No factor-two slip: total = metric + long to 6e-13 and the reviewer's 2 sum B*M normalisation agrees at all orders.
One allowance understated by 1.5x (item 1). Independently supported: |producer - reviewer| per entry (compare.json).

## 8. Reach
Same-class routes (D114/D119, D115/D122, D116/D121): kernel can be scaled with the same code, but each route
needs (i) the production grid n >= 80 at lam 8 (n64 is 2e-8 off at 1 TeV), (ii) an allowance floor
max(internal, 3x n64-n80) per component, and (iii) a Laurent-level independent check (this review's representation
applies whenever F0 >= 0 >= F1 holds for the route; to be verified for the crossed-order boxes, colour 7/6).
Gluon channel: three-gluon vertex, gluon polarisation sums and non-Abelian longitudinal reduction (ghost-like
remainders, no pinch-only Ward reduction) and a second-order subtraction for t^(-2+B eps) sectors are new kernel
capabilities; each must be validated by an independent route before production. Not to be started on the present
evidence alone.

## Gates for a portable public release
G1 enlarge or floor the allowances (resolve item 1; e.g. delta >= max(internal, 3 |n64-n80|), or quote the
   independent difference) and state the allowance definition and the per-component levels honestly (not "1e-8").
G2 include this independent Laurent-level route (frozen record, comparison table) as the second route for metric
   and long; update "not_established".
G3 keep the failed CC cross-grid check visible with the confirmed diagnosis (n64 grid error 2.3e-8).
G4 disclose amendment A1 (lam 0.5 -> 8, node map) and the route-B re-attempts; state lam-5 dominance.
G5 state the D132 kernel accuracy (to 5e-6 at n64) as a topology caveat for further routes.
G6 remove or publish the private colour.py dependency; relative paths only; pin inputs.
G7 state that the MadLoop control has no R2 and constrains only the integer-power box.

## Conclusion
RELEASE AFTER THE LISTED FIXES (G1-G7) for the D113/D120 pair as a gauge-dependent pilot subset. The six further
routes may proceed with the same code, but each enters a release only with its own independent check.
