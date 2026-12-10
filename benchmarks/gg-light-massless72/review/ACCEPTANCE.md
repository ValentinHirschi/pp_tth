# Pre-registered acceptance criteria (written 2026-12-10 ~07:45Z, before opening any producer result value)

Reviewer: Claude Opus 5.5 (claude-opus-5-5), fresh context, independent of the producer.
Hashes of the handoff and of every producer file at start: logs/hashes-start.sha256 (re-hashed at the end).

What I have looked at before writing this: producer protocol.md, census.py, route.py, incidents.md, the
route file structure, the census graph *list* (names/ids/classes, no values), the public observable/measure
definitions and the public D0064/D0067 values (public calibration numbers, not producer results).
My census (src/census_mine.py, src/census_colour.py) was run before this file was written; its outcome is
recorded below as already-done, not as a prediction.

## Conventions I will use (must match the release)
2 Re / 2 Im of sum_{16 hel, colours} B* M, per light flavour, unit couplings, HV, Feynman gauge, bare,
D = 4 - 2 eps, per loop (i/16pi^2)(mu^2)^eps d^Dk/(i pi^{D/2}), exp measure = exp(2 gamma_E eps) x raw,
archived 500 GeV event (public), mu = m_t (and mu^2 = 1 GeV^2 by exact transport), propagators +i0.
Reference vectors: opposite beam (eps_in) and top momentum (e -> e - (e.p3)/(p.p3) p).

## 1 Census (done before this file; criteria fixed anyway)
- From the 443 native routes, with my own classifier (tree top line attached by one gluon, injection analysis,
  rotation-system planarity with legs outside): the 72 must equal {10 s-channel SE (tree ggg beam vertex),
  2 q-only (beam vertex on loop), 54 planar vertex, 6 nonplanar vertex}, by stable id; D0839-D0842 scaleless.
  Disjoint from public unique101, the 70-set and the 50 mixed parents read from origin/main (not the producer
  copy). Additionally: grep every existing milestone/receipt in W for the 72 ids.
- Twins: 36 groups of exactly 2 with identical gg side and opposite Born side.
- Colour zeros: |C^{abc}| <= 1e-14 for all 6 nonplanar (own SU(3) matrices); nonzero for the others.
  Outcome (already run): PASS on all of the above except the milestone grep (pending).

## 2 Master integrals
- Derive my own closed forms (Gamma functions) for every two-loop massless master that the producer's
  reduction uses for the 72 (identify them from the producer's master *definitions* only), plus the one-loop
  building blocks. Independent numerical check of each closed form by Feynman-parameter integration at
  (a) Euclidean s < 0 and (b) at least two values of eps where the parametric integral converges.
- Compare to the producer's master values order by order eps^-4 .. eps^(needed): PASS if relative agreement
  <= 1e-30 (both high precision) per order, or <= 1e-12 where one side is only double precision; time-like
  continuation checked separately: phase (-s - i0)^(-n eps) with s > 0 giving exp(+i pi n eps).
- If a master is not of Gamma type, state that it is not independently checked.

## 3 Independent graph values (blind)
Sample (frozen now): self-energy D0120 and D0365 (or D0367 if D0365 has an identical integrand class);
q-only D0837; planar vertex D0069, D0124, D0373, D0906, D0909 (colour structures 3/4, 3/8 (f,d), 3/8 (f,d
real/imag swapped), 1/3, 1/24), each with both references; plus public D0064 and D0067 as my own
calibration (must reproduce the public values before any comparison with the producer).
Method: own Feynman rules (P&S conventions), own D-dim Dirac/Lorentz algebra, own tensor projection, own
IBP reduction (or loop-by-loop Gamma integration where the topology is nested), own masters, own
Born/top current and helicity sums.
- Prediction file frozen (sha256 recorded) before reading any producer value for the sample.
- Comparison per graph, per order eps^-4..eps^1, per component (2Re, 2Im), raw and exp, mu = m_t:
  PASS if |mine - producer| <= 1e-10 x max_k |producer_k| over the orders of that graph (binary64 kinematics
  on both sides; the form factors themselves are compared at <= 1e-25 relative if both sides are high
  precision). Values whose magnitude is below 1e-25 x the graph scale are compared as zeros.
- D0064/D0067 calibration: same tolerance against the public values. If calibration fails, nothing else in 3
  is quoted as a pass.

## 4 Post-hoc changes (C3, C4a, N2, N4, noise floor)
For each: read the producer code and logs, re-run the final version myself where cheap, and record
(i) the number of non-trivial values compared, (ii) whether a deliberately broken input makes it fail,
(iii) whether the criterion was modified after seeing the data in a way that could only make it pass.
A check that cannot fail is reported as "not a test", regardless of its pass status.

## 5 Structure
- D0837/D0838: vanish with opposite-beam reference identically (structural argument + my numbers),
  non-zero with top reference.
- Furry pairs: f-part equal, d-part opposite (my own amplitudes where computed).
- Reference shift of the all-72 eps^0 sum: recompute from the producer's per-graph values (sum) and check the
  quoted 1.7 percent; check consistency with my sample.
- Pole structure / sign / phase: compare my sample's leading poles with what is implied by one-loop x
  universal factors where applicable; check the i0 sheet of time-like logs via Im parts.

## 6 Uncertainties
State what each quoted error means; compare with my independent differences.

## Decision rule
- "release" requires PASS in 1, 3 (all sample graphs and orders), 2 for every master used, and no
  check in 4 found to be non-failing while presented as a test without disclosure.
- "release after fixes" if numbers pass but disclosure/portability items are missing.
- "do not release" if any sampled graph value disagrees beyond tolerance without explanation.
