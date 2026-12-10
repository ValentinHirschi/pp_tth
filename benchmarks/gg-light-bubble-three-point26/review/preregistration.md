# Independent review of the 28 light-bubble three-point graphs (stage 1 + stage 2): pre-registration

Reviewer: Claude Opus 5.5 (fresh context, no access to the producer's reasoning). Written 2026-12-10 ~07:50Z,
BEFORE opening any producer result value (handoff values, results/*.json, runs/*). Up to this point I have read
only: the handoff's key structure (no values), the producer's protocol.md, the public README files of
benchmarks/gg-factorized-top-current and benchmarks/qqbar-topline-eight-bubble, the public kin.py header
(Feynman-rule conventions) and the public native fixture. The abandoned earlier review directory has not been opened.

Hashes at start: handoff_sha256_start.txt (handoff, branch-cut audit), producer_files_sha256_start.txt
(every producer file outside src/, 291 files). Public inputs copied to pub/ with hashes in this directory's notes.

## A. Census (done before this file, from the public fixture only; code/census.py)
My own classifier (bubble = two-edge closed light trace; collapse it into one dressed gluon; find the cycle of the
reduced graph; class = dressed gluon on a cycle that contains a top propagator, ids not in the public unique-101)
finds 120 such graphs outside the 101; restricting to three-propagator loops gives exactly 54:
24 collinear (external gluon at a three-gluon loop vertex), 4 twins (D0143/0144/0146/0147: non-Abelian
dressed+gluon+top triangle at the s-channel g* vertex), stage 1 D0433/D0434 (VH) and D0443/D0449 (Vg),
12 Abelian beam-vertex triangles (external g1/g2 at a top-gluon loop vertex), 6 Higgs-vertex triangles,
4 four-gluon triangles (D0845-D0848). Bonus boxes D0431/D0432 are four-propagator loops. The 14 graphs of the class
already in the 101 are the 14 dressed top self energies the producer used as calibrators.
Criterion: the producer's census must agree id-by-id with mine (54 ids, same split, same stage-1/2 ids). Any
difference = objection.

## B. Independent values (the core test)
Method (different from the producer's 2-D deformed Feynman-parameter grid + Cauchy circle):
* Numerators: my own Feynman rules (Peskin-Schroeder, g_s = |y_t| = 1, iM = sum of diagrams), written per graph by
  hand from the native edge list; D-dimensional algebra by explicit Clifford matrices in d_s = 4, 6, 8, 10 dimensions
  with polynomial interpolation to d_s = D; tensor reduction by the d'Alembertian (exact polynomial extraction).
  External spin sums by traces (p3slash + m)(p4slash - m), gluon polarisation sums by the physical projector with
  reference = opposite beam (and, for C8, the top momentum p3). Colour by explicit SU(3) matrices. Light bubble from
  my own derivation of Pi(k^2).
* Integration: nested Feynman parameters; the two (three for the box) undressed propagators are combined first, and
  the parameter of the dressed (power 1+eps or 2+eps) line is integrated in CLOSED FORM (Beta x Gauss 2F1, mpmath),
  leaving a one-dimensional (box: two-dimensional) numerical integral with my own complex contour deformation.
  Laurent coefficients from evaluations at REAL fixed eps nodes (polynomial fit of eps^k f(eps)), not a circle.
* Calibration before unblinding: (i) my Born against the public kin.py Born sum at the archived event;
  (ii) at least two PUBLIC graphs (one dressed top self energy of the 101 set, and the public quark-channel VH or Vg
  numbers of qqbar-topline-eight-bubble at archived500) must be reproduced to <= 1e-7 relative at eps^-2..eps^0.
  If my calibration fails I do not unblind until it is understood.
* Sample (covers every sub-class; graph ids by stable native id, recorded in my census output):
  Abelian beam-vertex: D1042 and D1085 (one with an on-shell external top leg in the loop, one with both top lines
  off shell); Higgs-vertex: D1044 and D1067 (same two topologies); four-gluon: two of D0845-D0848 (one t-side, one
  tb-side); stage-1 gluon-vertex triangle: D0443; bonus box: D0431 (if the 2-D integral is not feasible in the
  budget, an integer-power (bubble factor 1) check of D0431 against my own evaluation instead, declared as such).
* Components and orders: metric and longitudinal parts separately; raw measure, mu^2 = 1 GeV^2; eps^-3 .. eps^1;
  Re and Im. The other three charts are checked as exact transports of the raw mu^2=1 series (arithmetic check).
* Tolerances, per graph x component x order x {Re, Im}, with |c| = complex modulus of that coefficient:
  AGREE if |mine - theirs| <= max(1e-7 |c|, 3 (delta_mine + delta_theirs)) for eps^-3..eps^0 and
  <= max(1e-6 |c|, 3 (delta_mine + delta_theirs)) at eps^1.
  FAIL if the difference exceeds 1e-4 |c|. In between: UNRESOLVED (reported as such; not a pass).
  A coefficient that is zero analytically is compared on an absolute scale 1e-12 x |c_-2|.
  Predictions are written to predictions_frozen.json and hashed BEFORE I open any producer value.

## C. Post-hoc changes
For each listed post-hoc change: classify as legitimate correction vs fitted criterion. Derive the Ward-pair colour
factor myself from colour algebra before reading the producer's derivation. Decide if (r1-r2)^2 -> m_t^2 is exact
on-shell kinematics (it is exact iff r1-r2 equals an on-shell external top momentum in the route). Re-run the amended
checks from the stored producer numbers, counting compared non-trivial values and whether each check could fail
(a check whose two sides are algebraically identical counts as "cannot fail").

## D. Integrator question
Reproduce (or refute) the claim that the protocol's integrator (integ_ext.oneloop2) is off by up to 2.5e-3 on the
both-off-shell / four-gluon triangles, and that the 1e-8 control offset comes from phi_mode='auto' rotation and not
from the public sectors.py branch-cut defect. Accept the explanation only if I can reproduce the mechanism on at least
one integral. Decide whether any reported or public value can be touched.

## E. Unanchored pieces
eps^1: my independent values through eps^1 for >= 2 graphs. Longitudinal parts of Higgs-vertex and four-gluon graphs:
my direct evaluation (independent of any Ward pairing). Gluon-vertex stage-1: my direct evaluation of D0443
longitudinal part and, if time, the Ward closed form. Bonus boxes: as in B.

## F. Sign, phase, colour, reference
Pole structure: leading pole of each graph must equal the product of Gamma(eps) of the bubble with the expected UV/IR
pole of the dressed triangle (e.g. soft 1/eps for a dressed gluon between two on-shell tops); my values give this
independently. Reference: reproduce the producer's top-reference shift (C8) for two graphs.

## G. Uncertainties
Re-derive how the producer's delta is built and look for a doubled (or halved) error in totals.

Release recommendation categories: release / release after listed fixes / do not release.
