# Acceptance criteria (written 2026-12-10 ~07:50Z, BEFORE opening any producer graph value)

Reviewer: Claude Opus 5.5 (claude-opus-5-5), fresh context, independent review. Producer values not opened yet.
Already seen before writing this: producer protocol.md text, census-raw.json class lists (no values), the
handoff's key structure (no values), the brief (which quotes 1.33e-12, 4.7e-9, 2.0, 7.7e-9, 1.4e-12, 1.9e-15,
3.3e-39, 78/1004, 1.41x).

## C1 Census (done before this file; recorded here for completeness)
Own classifier (edge-removal block test, inflow-invariant scaleless test, no loop-momentum coefficients):
pass iff 2250 pure-gauge, 381 factorised, split 74/10/202/36/39/6/14 identical by stable id to producer census
and the 297 = audited inventory family 'one-loop-products' id for id; the 59 ids absent from every value file
on origin/main. Result: PASS (see census_rev.json, CENSUS.md).

## C2 Gauge-side factors (exact, own sympy/mpmath)
Own D-dim derivation of gluon, ghost, quark bubble tensors A_x q^2 g + B_x q q in Feynman gauge with P&S rules.
- Transversality of gluon+ghost: A+B... exact symbolic zero (A_gl+A_gh = -(B_gl+B_gh) * q^2) else FAIL of MY rules.
- UV coefficient check: (gl+gh)/quark-per-flavour transverse pole ratio = -(5/3 C_A)/(4/3 T_F) = -7.5 exactly.
- Producer test: for every current k, configuration (2 events x 2 scales x 2 refs) and order eps^-3..eps^1 the
  producer ratio G_k/H_k (gluon/ghost bubble x current graph) must equal my exact Laurent ratio A_gl/A_gh applied as
  series division: |G - R*H| <= 1e-10 * max_order|G| (exact-in-bubble relation; only the shared current cancels).
  Wrong ghost sign / symmetry factor would give O(1) failure.

## C3 Massless 20 graphs (6 bubble x bubble, 14 bubble x triangle): own exact computation
Feynman rules (P&S), own colour (explicit SU(3)), own ghost signs and symmetry factors, own Dirichlet-integral
closed forms, 4D tree top current, both events, mu=m_t and mu^2=1, both references, eps^-4..eps^1, raw and exp,
2Re and 2Im of sum_{h,c} B^* M (GeV^-2).
Tolerance: |mine - producer| <= 1e-11 * max over orders of |producer graph| per component (both are exact up to
rounding); reference zeros: |producer| <= 1e-30 GeV^-2 and mine exactly 0 analytically.
Graphs: all 20.

## C4 Bubble x current (39): two routes
(a) [500 GeV only] G_k = R_x(eps) * Q_k with Q_k the PUBLIC quark-bubble x current graph (101-set production
    values) for the 22 ggg-ggg graphs; R_x my exact ratio incl. colour, loop sign, symmetry factor.
    Tolerance 1e-9 * max_order|G| per order eps^-2..eps^1, mu=m_t and mu^2=1 (opposite-beam ref, the only
    reference in the public fixture).
(b) Own top-side one-loop structures (own HV numerator algebra in integer-d embedding + own Feynman-parameter
    quadrature with contour deformation), both events, both refs, mu=m_t (mu^2=1 by exact transport), orders
    eps^-2..eps^1 of the graph. Sample (minimum, frozen): 
      bubble x current: D0697 (gluon, abelian triangle current), D0313 (ghost, same current), D0251 (ghost,
      top self-energy current), D0523 (gluon, self-energy current), D0519 (gluon, non-abelian box current);
      seagull x current: D1806 (abelian) at top reference;
      shared-four-gluon-vertex: D0897, D0900 (and D3494 if cheap);
    abelian soft boxes only if a soft-safe method is implemented in time (else stated as blind).
    Tolerance: |mine - producer| <= max(5 * producer allowance, 1e-7 * max_order|graph|) per order and
    component; an excess is a FAIL of the pair, to be diagnosed (mine or theirs) by refinement.
C4 frozen-prediction rule: my values are written to predictions/*.json with SHA-256 recorded in
PREDICTIONS.sha256 before the comparison script opens producer values.

## C5 Reference zeros
For two graphs (D0608 and D1806) the opposite-beam value must be analytically zero in my derivation (structure
eps1 (q.eps2) - eps2 (q.eps1) or equivalent) and non-zero at the top reference.

## C6 Allowances / factor-two slips
Recompute from the producer's run files the component allowance (sum |shifts| of the five variations) and compare
with what the handoff reports; check whether 2Re/2Im allowances are formed from |complex| or per component
(2Re of a shift = 2*Re(shift): a missing factor 2 between complex and doubled components is a FAIL). Check the
N52/lambda6 refinement exceedances (78 of 1004) myself.

## C7 Depth in eps
A value at order eps^k is called independently supported only if every ingredient entering at that order has an
external or own independent determination (current kernels: MadLoop/COLLIER through eps^0; own Feynman-parameter
quadrature through eps^2 where implemented).

## 5a / 5c
5a: recompute q_mu(Pi_gl+Pi_gh)^{mu nu} exactly in mpmath at 50 digits; if exact zero, the 1.33e-12 is the
producer's floating-point cancellation (precision), else a defect.
5c: compute D1815/D1826 (public, closed-top bubble with s-channel seagull) myself with an exact/1D-integral massive
bubble; locate whether the 4.7e-9 is in the producer's massive 2-point kernel; check whether any of the 59 calls
that kernel family (SE currents are massive-massless 2-point functions -> must be checked explicitly).

## Blind / not blind
Census: blind to producer output until comparison (done). C2-C5: predictions frozen before comparison. 5a/5c
diagnosis and C6 are by construction not blind (they inspect producer files).
