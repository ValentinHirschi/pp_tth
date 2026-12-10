# Independent review: 59 factorised pure-gauge gg graphs (n_l^0) of pp -> ttH, bare two-loop Born interference

Reviewer: Claude Opus 5.5 (model id claude-opus-5-5), fresh context, different account from the producer; no
subagents; independent code (src/) written in this directory. Date 2026-12-10.
Handoff reviewed: gg-pure-gauge-factorised95.json, SHA-256 1d9c324285d0e3a50d55db299d120d326d500c92c45e253c8c1ca1bdde0d9c89.

## Conventions of every number in this review
f_G = sum over 16 helicities and SU(3) colours (summed, not averaged) of B^* M_G, GeV^-2; bare, 't Hooft-Veltman,
D = 4 - 2 eps; Feynman gauge with Faddeev-Popov ghosts (closed ghost loop -1); Peskin-Schroeder rules, g_s = |g_Htt| = 1,
i M = sum of diagrams; each loop (i/16 pi^2)(mu^2)^eps d^Dk/(i pi^{D/2}), +i0 ("raw" measure); "exp" = exp(2 gamma_E eps)
times the whole two-loop series; mu^2 = m_t^2 ('mt') and 1 GeV^2 ('1'); events: archived 500 GeV point and authors'
1 TeV point (m_t 173.3, m_H 125); gluon polarisation reference: opposite beam ('helicity'/beam) or outgoing top
momentum ('helicity_ref_top'/top); orders eps^-4..eps^1; per-graph native weight (ghost sign, 1/AutG) included.
"rel to graph max" = |difference| / max over orders of |f_G| in the same configuration.

## Verdict: RELEASE AFTER THE LISTED FIXES
53 of the 59 graphs are independently reproduced at every order eps^-4..eps^1, both events, both scales, both
references, raw and exp. The 6 soft abelian-box graphs are not independently checked beyond what the producer had;
they must be withheld or released explicitly flagged (fix F1).

## Failed or unmet checks (first)
U1. Six soft abelian-box graphs NOT independently checked by me: D0313, D0314 (ghost bubble), D0697, D0698 (gluon
    bubble), D1805, D1806 (s-channel four-gluon bubble); currents a0-G-H-a0 / a0-H-G-a0 (soft divergent, needs a
    soft-safe integration I did not implement). Existing support: MadLoop through current eps^0 (graph eps^-2..eps^-1)
    at 500 GeV; my C4a ratio relation to the public quark-bubble graphs at 500 GeV/opposite beam (consistency with the
    public engine, not independent of the shared top kernels). At 1 TeV and at the top reference: none external.
    D1805/D1806 are exactly zero at the opposite beam (analytic), so their non-zero (top-reference) values have no
    external check at all. These graphs also carry the largest internal allowances (up to 2.1e-4 rel to graph max at
    1 TeV eps^1) and the largest N52/lambda6 refinement shifts (up to 3.3e-5).
U2. Allowances are not bounds. Producer refinement: 78 of 1004 values exceed (worst 1.41x), reproduced exactly.
    Against my independent values (only where my own error < |difference|/10): 17 of 208 exceed (worst 1.97x,
    D1827 archived mu=m_t top ref eps^0). All 17 sit at <= 1.6e-13 rel to graph max, i.e. at the allowance floor
    (1e-14 x graph max + variation shifts); the internal variations under-sample the binary64/contour floor.
U3. Factor two trap (not an arithmetic slip): the per-graph allowance is |complex shift| ('allowance_abs_complex_
    modulus') but is printed beside raw_2Re/raw_2Im. The bound on 2Re/2Im is 2a. Applied as 1x to components, 111 of
    1004 refinement component shifts exceed (vs 78 with 2a). Class sums ('allowance_2x_abs') and reference shifts use
    2x correctly; no slip found in the producer's arithmetic (recomputed all 552 per-graph allowances from the run
    files: identical; 2Re/2Im = 2 x complex exactly).
U4. Producer check 5c fails (4.7e-9 vs 1e-9): cause established (below); does not touch the 59.
U5. Producer check 5b non-discriminating: replaced (below). Producer 5a narrow failure: precision, not physics.
U6. My own frozen C4b sample mislabelled four ids (D0697, D0313, D1806 are soft boxes; D0251, D0523 are non-abelian
    triangles). Recorded in DEVIATIONS.md before computing; the sample was widened to all 33 non-soft graphs.
U7. The 1 TeV refinement of my two box currents (N 120/160) was run after unblinding (non-blind, disclosed).

## C1 Census (blind, own classifier) - PASS
2250 pure-gauge, 381 factorised = 74 scaleless + 10 public + 202 both-on-top-line + 36 triangle x current +
39 bubble x current + 6 bubble x bubble + 14 bubble x triangle, identical by stable id to the producer census; the
297 non-scaleless non-public ids equal the audited 'one-loop-products' inventory family id for id; the 59 ids are
absent from every public value file. (census_rev.json, ids59.txt)

## Rule controls (own engine)
Born Ward identity (eps_i -> p_i) <= 1.1e-15 both events; flipped ggg sign gives 5.0 / 7.2 (fails as required).
gg -> gg tree Ward identity 7.5e-17; flipped four-gluon-vertex sign 0.63 (fails as required). Public 8 iterated
self-energy graphs (exp, mu=m_t, 500 GeV, beam) reproduced to ~1e-16 at eps^-2..eps^0.

## C2 Gauge-side factors - PASS
Own D-dim bubble tensors: gluon/ghost transverse coefficients A_gl = 3(6d-5)/(4(d-1)), A_gh = 3/(4(d-1)) (colour
and ghost sign included), quark A_q = -(d-2)/(d-1); exact relations gluon = (19-12 eps) x ghost, gluon/quark =
-3(6d-5)/(4(d-2)), ghost/quark = -3/(4(d-2)). Since V.q = 0 for the on-shell ggg vertex only the transverse
coefficient enters graph values, so transversality itself cannot be tested on the 59 graph values; the exact ratio
can and does: producer gluon/ghost pairs (11 currents x 8 configurations) obey it to <= 1.1e-13. A wrong ghost sign or
symmetry factor would fail at O(1).

## C3 The 20 graphs without a top loop - PASS (all orders, both events)
Own exact computation (Feynman parameters, polynomial numerators fitted in integer d, exact Dirichlet integrals,
mpmath series): all 20 graphs, 2 events x 2 scales x 2 references, eps^-4..eps^1: worst componentwise deviation
2.4e-13 (raw) / 3.0e-13 (exp) rel to graph max. Frozen before comparison (C3-massless.json).

## C4 The 39 bubble x current graphs
(a) 500 GeV, opposite beam: G = R_x(eps) x Q (public quark-bubble x current) for the 22 three-gluon/ghost graphs:
    <= 1.4e-12 per order eps^-4..eps^1 (44 configurations). Frozen before comparison.
(b) Own top-side engine (HV numerator algebra with explicit Dirac matrices in d = 4..12, external states 4D; own
    Feynman-parameter quadrature with contour deformation, corner-local re-expansion and two-level Duffy maps at
    massless vertices; own four-gluon vertex, seagull and shared-vertex tensors). Calibrated against PUBLIC
    quark-bubble x current values (500 GeV, beam, both scales): 8 triangle/self-energy currents <= 1.4e-11, the
    non-abelian box <= 4.8e-10 (N 120), all orders eps^-2..eps^1.
    Blind predictions for all 33 non-soft graphs (27 currents x gauge factor + the 6 shared-vertex graphs), both
    events, both references, both scales, raw and exp: 3168 values (432 reference-zero values; 2736 compared).
    Result: 0 failures. Reference zeros: mine exactly 0 for all 432; producer <= 2.6e-38 GeV^-2.
    Max |mine - producer| rel to graph max, by event and order (values with adequate own precision):
      500 GeV: eps^-2 1.9e-14, eps^-1 3.1e-11, eps^0 2.1e-10, eps^1 2.1e-10 (all values incl. boxes: eps^1 8.0e-10)
      1 TeV:   eps^-2 6.2e-15, eps^-1 2.4e-10, eps^0 1.7e-10, eps^1 7.9e-11; box currents (N 160 refinement):
               eps^-1 4.4e-10, eps^0 2.7e-9, eps^1 8.3e-9 (own precision there ~1e-7).
    By current: triangles/self-energies <= 4.2e-12 (except G-a0-H-a0 at 1 TeV 7.9e-11); boxes nggg-H-nggg and
    ngggg-H-ngggg <= 8e-10 (500 GeV), <= 8.3e-9 (1 TeV).

## Gauge structure (task 3)
- Transversality and coefficient: q_mu (Pi_gl + Pi_gh)^{mu nu} = 0 exactly in my symbolic algebra; the individual
  gluon bubble is not transverse; coefficient as in C2.
- 5a explained: the 1.33e-12 at eps^3 is binary64 cancellation (residual grows ~10x per order; my 50-digit evaluation is
  exactly zero). The bubble's eps^3 does not enter any released order.
- 5c cause: my exact D1815/D1826 agree with the public values to <= 8.1e-14 at all orders and both events; the
  producer's values deviate by 3.8e-9 (500 GeV) and 4.7e-9 (1 TeV), located in its massive equal-mass (m,m) two-point
  kernel (closed top loop); the four-gluon vertex is correct. None of the 59 has a closed top loop, so none uses that
  family. The two self-energy currents (massive-massless two-point) are reproduced by my independent engine to
  <= 3e-12 at both events and both references, so they are empirically untouched.
- 5b replaced by tests that can fail: (i) the exact gluon/ghost ratio (19-12 eps) on graph values (C2; wrong ghost
  sign or symmetry factor -> O(1)); (ii) exact per-graph values of the gluon triangle, both ghost orientations, the
  seagull, the figure-eight and the double-seagull graphs (C3); (iii) gg -> gg Ward identity (flipped four-gluon vertex
  -> 0.63); (iv) the 11 seagull x current graphs at the top reference reproduced independently (C4b; a wrong
  four-gluon sign flips them, a dropped seagull removes them).

## Shared four-gluon-vertex graphs (task 4)
D0897, D0900, D0903 (ggg-gggg bubble) and D3494, D3495, D3496 (gggg-gggg bubble): independently recomputed with my own
four-gluon-vertex numerators (three colour channels, bubble rank <= 1 at the midpoint, symmetry 1/2) and my own top-side
integration, both events, both references, both scales: agreement <= 8e-10 (500 GeV) and <= 8.3e-9 (1 TeV) rel to graph
max, triangles (H-ngggg-ngggg, ngggg-ngggg-H) <= 3e-12. This is the requested independent check (second
implementation, not MadLoop). They can be released as validated at that precision.

## Depth in eps (task 5)
Graph eps^k needs the current through eps^{k+1} (bubble from eps^-1).
- 20 graphs without a top loop: independently supported eps^-4..eps^1 (exact), both events.
- 33 non-soft bubble x current: independently supported eps^-4..eps^1 at both events (my currents through eps^2,
  log expansion to j = 5); precision as in C4b.
- 6 soft boxes: externally supported only through graph eps^-1 at 500 GeV (MadLoop current eps^0); otherwise internal.
- eps^1 at 1 TeV: reliable for the 53 graphs (agreement <= 8.3e-9 rel to graph max, independent precision ~1e-7 for the
  five box-current graphs D0248, D0519, D0945, D0897, D3494 and ~1e-10 for the rest). For the 6 soft boxes it is internal
  only, allowance up to 2.1e-4 rel to graph max, N52/lambda6 shift up to 3.3e-5.

## Allowances (task 6)
Recomputed exactly; 78/1004 reproduced; all exceedances are dominated by the contour-lambda variation, sit at eps^-1..eps^1
and at <= 1.6e-11 rel to graph max. No factor-two slip in the producer's arithmetic; the trap is presentational (U3).
Recommended released uncertainty per graph, configuration and order (complex value):
  u = max(2 a, eps_ind x max_order |f_G|), with eps_ind = 1e-9 for the 53 independently checked graphs, except
  eps_ind = 1e-7 for D0248, D0519, D0945, D0897, D3494 at 1 TeV; for the 6 soft-box graphs u = 2 a and the label
  "internal convergence only, no independent value". For 2Re and 2Im publish 2u explicitly.
Independently supported precision: <= 1e-9 rel to graph max (53 graphs, 500 GeV; 48 graphs at 1 TeV), ~1e-7 for the five
1 TeV box-current graphs; none for the 6 soft boxes beyond 500 GeV eps^-1.

## Signs, phases, colour, ghosts, symmetry factors, references (task 7)
All fixed independently in src/rev_engine.py, src/massless.py, src/topside.py (P&S rules, explicit SU(3) generators,
f from [T^a,T^b] = i f^{abc} T^c, ghost loop -1, 1/2 for identical-gluon bubbles, real linear polarisation bases with
e.p = e.n = 0 for both reference choices) and confirmed by the controls and C2-C4. Reference zeros: the 17 opposite-beam
zeros (D0284, D0286, D0608, D0611, D1650, D1652 and the 11 seagull x current graphs D0945, D0949, D0953, D1805-D1808,
D1818, D1819, D1827, D1828) all contain the g1 g2 four-gluon seagull structure S ~ e1 (q.e2) - e2 (q.e1), which vanishes
identically for the opposite-beam reference (q.e1 = p2.e1 = 0, q.e2 = p1.e2 = 0) for every polarisation pair; checked
in detail on D0608 and D1806 (and numerically: mine exactly 0 for all 17 where computed; the soft boxes D1805/D1806 are
zero by the same factor) and non-zero at the top reference. The producer's statement is correct.

## Objections (with evidence) and fixes required before release
F1. Withhold the 6 soft-box graphs (or release flagged 'internal only') until a soft-safe independent evaluation at
    both events and references exists (U1); recompute class sums with and without them.
F2. Publish explicit component allowances (2a) and the floor/independent uncertainty u above (U2, U3).
F3. Correct the statement that none of the 39 uses a two-point family: the self-energy currents contain a
    massive-massless two-point function; state instead that the (m,m) closed-top kernel of 5c is not used and that the
    self-energy currents are independently confirmed (5c section).
F4. Fix or retire the (m,m) two-point kernel (5c) before any later set with closed top loops.
F5. Replace 5b by the discriminating tests above; restate 5a as a precision check with order-scaled tolerance.

## Gates for a portable public release
G1 Pinned fixtures: event file, inventory family list, census by id, the handoff values, this review's independent
   values (predictions/*.json) with SHA-256.
G2 A standard-library verifier (python3 -B, json/hashlib/math only) that recomputes from the pinned files: census counts by
   id; 2Re/2Im = 2 x complex; allowance sums from variation files; class sums = sum of graphs; the exact gluon/ghost
   ratio relation; reference zeros; and |producer - independent| <= u per value.
G3 Clean-archive replay: export the committed benchmark into an empty directory, run the verifier, compare output hashes.
G4 Negative controls that fail for the stated reason: ghost sign flipped -> ratio test fails O(1); four-gluon sign flipped
   -> top-reference seagull graphs fail and gg->gg Ward 0.63; seagull dropped -> top-reference values fail; reference
   swapped -> zeros fail; component allowance without factor 2 -> refinement test fails on 111 values; one graph value
   perturbed by 2u -> verifier fails on that value only.
G5 No private paths; relative imports instead of the pub/ archive.

## Release timing
Release the 53 independently checked graphs now (after F1-F3, G1-G5), not together with the 36 triangle x current
graphs. The 36 need currents through eps^3, where the only weak ingredients are exactly the soft-box currents (N-dependence
1.4e-5 at eps^3 per the producer); coupling the releases would hold back well-validated values without adding
evidence. Release the 6 soft-box graphs with the 36 once the soft-box currents have an independent check.

## Blindness
Blind: census, C2, C3, C4a, C4b (frozen 08:47Z, hashes in PREDICTIONS.sha256). Not blind: 5a/5c diagnosis, C6, the
post-unblinding 1 TeV box refinement (N 120/160), and this assessment of allowances.

## Files (this directory)
ACCEPTANCE-CRITERIA.md, DEVIATIONS.md, PREDICTIONS.sha256, INPUT-HASHES.start.sha256, INPUT-HASHES.end.sha256,
census_rev.json, results-C2-C4a.json, results-C3.json, results-5c.json, results-C6.json, results-C4b.json,
results-C4b-analysis.json, results-C4b-analysis-refined.json, predictions/*.json, logs-*.log, src/*.py.
