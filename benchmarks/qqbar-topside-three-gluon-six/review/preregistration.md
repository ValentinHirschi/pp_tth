# Pre-registration (written 2026-12-10 ~07:35Z, before opening any producer result value)

Reviewer: Claude Opus 5.5 (claude-opus-5-5), fresh context, independent scientific review.
Handoff SHA-256 (verified at start): 933c20754a79bd4900eee47b0c354a25c9295d4ccae16be0a0b11ea38ccff966

## Blindness statement
- Blind at time of writing: all producer numbers (results.json, headline.json, out/*.json, milestone values, protocol.md earlier values).
- NOT blind: the brief (lists claimed pass categories and worst-case tolerances: 5e-9 contour variant,
  3e-11 integer control, 4e-10 Ward), the public eight-bubble package README (public values of D131/D132/D151/D160 etc.).
- I will read producer *code* (kernel/topology/colour) for census and conventions; any value I compute is frozen
  (file + SHA-256 logged) before the producer value file is opened.

## Targets (minimum)
- qq: one box (D040 or D041) and two triangles (from D043/D044/D046/D047), metric and longitudinal parts.
- gg: one box twin and one triangle twin.
- Orders eps^-3..eps^1 (eps^-3 expected zero for these graphs; poles of the 1+eps line), both events where feasible,
  raw measure mu^2=1 GeV^2 as primary chart; exp / mu=m_t via exact analytic transport (I will re-derive the transport).
- Components: 2Re, 2Im separately.

## Method (must differ from producer's contour-deformed sampler)
- Primary: Feynman-parameter representation with the dressed line raised to power nu=1+eps evaluated at several
  real fixed eps values (or complex eps) where integrals converge, with an independent integration scheme
  (sector/Feynman-param or Mellin-Barnes / one-dimensional representation where possible), then Laurent extraction
  by fitting / Cauchy circle of my own.
- Secondary: integer-power control (nu=1) against public bridge-graph values where the producer claims agreement.

## Acceptance criteria (frozen)
A1 (census): the 6 qq ids and 6 gg ids exist in the frozen graph lists, are disjoint from all public graph ids
    in released packages, and each gg twin shares the top-line edges and the light-loop/dressed-gluon structure with
    its qq partner (my own classification from graph records). Fail on any mismatch.
A2 (poles): eps^-2 and eps^-1 coefficients of my computation agree with producer to rel 1e-6 (or abs <= 1e-6*|Born-scale|
    reference for strongly cancelling components); eps^-3 consistent with 0.
A3 (finite): eps^0 agreement rel <= 1e-4 boxes, <= 1e-5 triangles, or within combined quoted+my uncertainty, whichever
    is larger; eps^1: rel <= 1e-3 boxes, 1e-4 triangles.  A discrepancy > 5 x (combined uncertainty) and > these
    tolerances is a FAIL for that cell.
A4 (lambda=4): producer value must be stable under my independent change of contour/representation at the level of
    its quoted allowance; agreement with bridge graphs alone does not count.
A5 (Ward): own derivation of colour weights (+,+,-) and -2 x outermost-insertion remainder; algebraic statement
    checked numerically at integrand level or by closed form at >= 1e-8.
A6 (uncertainty): each quoted delta must be >= |producer - my value| / 3 where I have a precise value; check the
    2Re/2Im vs total factor-two issue explicitly.
A7 (gg twins): pole structure and sign/normalisation consistent with independent construction; tree-level/Born-squared
    check at 1e-12.
Any criterion I cannot test is reported as UNTESTED, not passed.
