# Independent review of GG-NL1-MASSLESS72

Reviewer: Claude Opus 5.5 (model id claude-opus-5-5), fresh context, acting as the release gate because the
external reviewers were out of quota. This is a single-model review. I did not run the producer's code, except
that `src/cmp_masters.py` imports the producer's master evaluator read-only to compare master values.

Handoff: `milestones/gg-light-massless72.json`, sha256 ae4f72844fe10dd25a32b9d3b4b498247b90460bc07ff42ab60b40675a5c9a5c
(re-verified; its internal canonical-body hash 6291a169... also verifies).
Pre-registered criteria: `ACCEPTANCE.md` (sha256 b7fd98a8...) and `ACCEPTANCE-addendum.md`, both written before I
opened any producer result value (hashes in `logs/acceptance.sha256`).
Start hashes of the handoff and all 210 producer files: `logs/hashes-start.sha256`. End re-hash: `logs/hashes-end.check`.

## Conventions for every number below (unless a line says otherwise)
- Observable: 2<B|M_G> = 2 sum over 16 helicities and SU(3) colours (not averaged) of B* M_G, per light flavour
  (n_l = 1), bare (no renormalisation), unit couplings g_s = g_Htt = 1, T_F = 1/2, (16 pi^2)^-2 included,
  in GeV^-2. Two components: 2Re and 2Im.
- Scheme HV, D = 4 - 2 eps, Tr 1 = 4; Feynman gauge; Peskin-Schroeder Feynman rules.
- Measure per loop (i/16 pi^2)(mu^2)^eps d^Dk/(i pi^{D/2}), shown as "raw"; "exp" = exp(2 gamma_E eps) x raw.
- Event: the archived 500 GeV point (s = 250000 GeV^2, m_t = 173.3 GeV, m_H = 125 GeV); scales mu = m_t and
  mu^2 = 1 GeV^2; physical sheet (-s - i0)^(-2 eps).
- Polarisation reference: "beam" = opposite beam (centre-of-mass transverse vectors, the public convention);
  "top" = e -> e - (e.p3)/(p.p3) p.
- Form factors: X^{mu nu rho,abc} = sum_c COL_c sum_P F_{c,P} T_P, c in {f, d}. Mine use the
  basis in `src/graph_mine.py` (s = -1, Euclidean). I map them to the producer's basis (s = +1, time-like, factor
  e^{2 pi i eps}) only for the comparison. Form-factor numbers are dimensionless Laurent coefficients.
- "rel" = |mine - producer| / max over the graph's orders of |producer| for that graph and chart
  (the pre-registered measure), unless stated otherwise.

## Failed or unmet (read first)
1. **My own process-limit breaks (disclosed in `logs/incidents.md`).** Twice I briefly had three compute
   processes instead of two: (a) about 2 min at 08:01-08:03Z, when numcheck auto-backgrounded while w2 and w3
   ran (stopped by its harness task id); (b) about 5 s at 08:12Z, when w5 started while w4 and numcheck ran
   (stopped by its recorded PID [redacted]). In both cases I signalled only my own processes. Memory stayed far
   below 8 GB: every worker is a single-thread Python process using under 100 MB.
2. **Pre-registered comparison "fails" for D0837/D0838 with the beam reference: 8 charts each, rel 0.72-0.92.**
   Both sides are zeros. Mine are about 1e-68 (exact rational arithmetic); the producer's are 2.0e-21 to 3.7e-23
   (double-precision noise in the overlaps). With the beam reference, a graph whose loop contains both beams
   vanishes analytically: only the g^{mu nu}(p1 - p2)^rho structure survives, and the q-only graphs have no such
   term. The producer's delta (2.3e-22 at mu = m_t) covers its own noise. My pre-registered rule compared values
   below 1e-25 x scale as zeros, but the graph scale here is itself zero, so the rule does not apply as written.
   I record this as a non-pass by the letter of the rule and as a physics agreement.
3. **The producer's delta is not conservative against an independent binary64 reproduction.** In 14 % of the
   compared non-zero values, |mine - producer| > delta_producer; the largest ratio is 2.94. Every difference
   is still at binary64 level (worst rel 4.0e-15, except the cancellation-dominated q-only top values at 1.5e-13).
   delta covers route a against route a at a second radius and route a against route b, plus a floor of
   4.4e-16 x S. It does not cover the rounding of an independent overlap computation.
4. **Master integrals have no literature or Mellin-Barnes anchor per master.** All 97 distinct producer masters,
   used 150 times, are nested Gamma-function integrals: one-loop bubbles inserted into a sunrise or a one-loop
   massless triangle. Numerically they reduce to just 3 distinct Laurent series. I anchored them three
   independent ways: (i) my own closed forms G2 and T3, derived from scratch, agree with the producer's values at
   orders eps^-4..eps^6 to <= 1.5e-44 relative; (ii) Feynman-parameter integration at non-integer D and powers
   (one-loop triangle exact to 12 digits; sunrise nested formula to 1.1e-6 and 1.0e-7, at the integration error;
   triangle with a bubble on the outer or middle leg: 4 points agree within 0.9-1.7 sigma of quasi-Monte-Carlo
   error, rel 1.1e-5..6.4e-3, and a swapped-formula negative control fails at 91 sigma); (iii) my IBP plus masters pipeline
   reproduces the literature planar two-loop ladder
   [1/(4 eps^4), 0, 5 pi^2/(24 eps^2), 29 zeta3/(6 eps), 3 pi^4/32] (exp(-gamma_E eps) per loop) to 1e-60.
   This is an independent re-derivation, not a citation of a published table for each master.
5. **The C3 1e-25 threshold was never meaningful.** It compares values built on binary64 helicity overlaps
   (Born rel 6.7e-16), so the achievable level is about 1e-16. The producer reports 9.8e-17, which is correct at
   binary64 level. Thresholds belong at series level (the producer's Pi_T against public q qbar Pi_T: 1.3e-45; I did not
   recompute Pi_T) or at binary64 level. Remove the 1e-25 wording from the release; do not report it as an
   outstanding failure.
6. **Not done, by me or the producer:** the 1 TeV event; a channel-level pole check (the public light poles
   exist only per channel, and the 72 are a gauge- and reference-dependent subset); orders above eps^1 in the
   interference.
7. **The producer's analyse.py was not rerun.** It writes into the producer directory, which this review must not
   modify. Instead I re-implemented every check it performs (Ward, Furry, reference shift, N2/N4 logic)
   independently on my own form factors.
8. **Cross-reference missing.** 20 of the 72 (D0120-D0127, D0367, D0371, D0385, D0386, D0388, D0389, D0837,
   D0838, D0909, D0914, D0923, D0928) are listed as "closed" in `milestones/t1-family-grouped-reduction-plan.json`
   (reduction pilot jobs [job identifiers redacted]; no amplitude values). The public fixture
   `reduction/fixtures/two-loop-nf-campaign.json` names D0367 (649e5403...) as the native id of the gg
   "light-kite" sector. The six nonplanar ids appear in the public A6 bindings list as direct A6 graphs, without
   values. The producer's narrower claim holds: none of the 72 is in the public 101, the 50 mixed parents or the
   70-set. The ids do appear elsewhere, though, so "new" should say "first amplitude values" and list these
   references. No public commit after the producer's base (51ca579 .. f1ac043, 62 files) mentions any of the 72
   stable ids. The producer's public inputs are byte-identical between 51ca579 and f1ac043.

## Which parts were blind
- Blind: the graph values (step 3). The sample predictions `out/predictions_sample.json` (sha256 aa73be19...) and
  the extension `out/predictions_all.json` (sha256 5199708f...) were frozen before I read any producer value;
  their hashes are in `logs/`. My calibration on public D0064/D0067 and the Born was done before unblinding.
- Not blind: the census (I had seen the producer's id list before running mine), the master comparison (I read
  the producer's master definitions to know which closed forms to derive), the form-factor comparison (done after
  unblinding, but my form factors were the inputs to the frozen predictions), and every step-4/5 analysis.

## 1 Census: PASS
My classifier (`src/topo.py`, `src/census_mine.py`) runs on the 443 native routes and finds 118 n_l^1 gg routes
with a tree top line. They split as 42 public unique101 + 72 + 4 scaleless (D0839-D0842). The 72 are exactly the
producer's 72 by stable id: 10 s-channel self-energy, 2 q-only (D0837, D0838), 54 planar vertex
(27 gg sides x 2 twins), 6 nonplanar. They form 36 twin groups of exactly 2. None involves a ghost. The six
nonplanar colour tensors have max |C^{abc}| about 4e-17 in SU(3) numerics, consistent with the producer's exact
algebraic zero. The 72 do not overlap the public 101, 70-set or 50 mixed parents (read from origin/main), and
they have no overlap with BUB54 (28 light-bubble insertions + 6 twins) or QQ-NL1-3G6.

## 2 Master integrals: PASS with the disclosure in item 4
`out/masters_compare.json` lists all 97 producer masters with their per-order agreement (orders -4..6, worst
1.5e-44 relative, both sides at 50 digits). The producer master equals e^{2 pi i eps} x mine (time-like
continuation (-s - i0)^{-2 eps}, s > 0); this phase was checked separately.

## 3 Independent graph values: PASS (see items 2 and 3 for the two caveats)
- Calibration (public, before unblinding): D0064 and D0067 with the beam reference, mu = m_t, raw and exp,
  eps^-2..eps^0, reproduced to about 2e-15 relative. Born 2<B|B> = 0.0027450736166469048 GeV^-2 (summed, not
  averaged), all digits, independent of the reference.
- Comparison: 66 non-zero graphs (the sample of 10 + twins, and the 23-group extension) x 8 charts
  ({beam, top} x {raw, exp} x {mu = m_t, mu^2 = 1 GeV^2}) x eps^-4..eps^1 x {2Re, 2Im} = 6336 real values,
  4512 of them non-zero.
  - Sample + twins, beam: worst rel 2.9e-15, excluding D0837/D0838 (zeros, item 2).
  - Sample + twins, top: worst rel 1.9e-15; D0837/D0838 1.5e-13 (internal cancellations of about 1e-2).
  - Extension, beam and top: worst rel 4.0e-15.
  - The milestone values and the producer's results.json agree exactly (0 mismatches).
- Form factors (event-independent, `out/compare_ff.json`): 33 gg sides, 4844 compared coefficients (346 colour-part x tensor rows x 14 orders).
  The f parts agree to about 1e-32, the producer's stored precision. The d parts agree to 2.1e-18 after I
  rationalise my binary64 colour factors; the worst case is D0837's d part, which is numerically zero.
  The six nonplanar graphs are colour zeros (section 1); they have no form factors to compare.
- Poles: no eps^-4 term anywhere. The self-energy and q-only classes start at eps^-2, the planar vertex class at
  eps^-3, with both references. The producer's eps^-4 and eps^-3 entries for the self-energy class (about 1e-52)
  are zeros.

## 4 Post-hoc changes
- **C4a.** The original test (A1 + A2 summed over the s-channel routes) cannot fail: A1 + A2 vanishes route by
  route (W1 = 0 exactly in all my routes; Pi_L does not enter). The first revision, E111 alone, was wrong
  because Pi_T enters E111. The final L1 = E111 + E112 and L2 = E221 + E222 are the p1p1 and p2p2 coefficients of
  q_rho X^{mu nu rho}, which is proportional to Pi_L. That is a legitimate, physics-motivated test, not a fitted
  one. My recomputation: the L1 and L2 sums over the 6 self-energy gg sides (D0120, D0121, D0365, D0366, D0367 and
  public D0064) vanish to 1.75e-45 relative, with individual sides up to 62.8 in my normalisation (the producer
  quotes 217 in its normalisation) and all six non-zero. Negative control: dropping D0064 gives rel 1.54, so the
  test fails as it should. Non-trivial values: 5 private + 1 public side x 2 combinations x 11 orders (f part;
  the d part is identically zero for self-energies).
- **C4b, vertex Ward (my own).** Over the 27 planar gg sides: W1 = F0 + F1 vanishes to 8.0e-47 (f) and
  1.2e-51 (d); W2 vanishes to 6.9e-46 (f) and 1.8e-51 (d), orders -4..3. Eighteen sides (f) and 16 (d) have
  non-zero own combinations, up to 119. Dropping D0373 gives rel 1.0 and 0.98, so the test fails. The q-only
  sides D0837, D0310 and D0311 have vanishing Ward combinations of their own, so including D0311 or omitting
  D0310 changes nothing.
- **N2.** The first implementation, on C4b, could not fail: D0124's own Ward combinations are zero in my
  computation too. Moving N2 to the Furry check (C6), the criterion the protocol actually names, is legitimate,
  and the flipped orientation then fails (mismatch 2.0).
- **N4.** The first implementation could not fail. The interference factors K are real, so 2Re is blind to the
  i0 sheet (the flip conjugates every series and 2Re is invariant). Redefining N4 against the complex public
  q qbar Pi_T (10 real values) is legitimate. The sheet is visible in 2Im, and my 2Im agrees independently
  (sample worst 1.9e-15).
- **Noise floor.** It was added after the q-only beam zeros came out at 2.9e-23. Its size (2.3e-22 for that
  class) is appropriate. It does not change any central value. As item 3 says, delta as a whole is not
  conservative against an independent binary64 reproduction.
- **C3 1e-25.** See item 5.
Overall, no post-hoc change made a test pass that should fail. Two tests (original C4a and original N2/N4) were
not tests, and the producer disclosed that.

## 5 Structure
- D0837/D0838: zero with the beam reference (structural reason above; mine about 1e-68). Non-zero with the top
  reference: eps^0 2Re raw mu = m_t = -1.351e-9 and -1.383e-9 GeV^-2. This matches the public D0311/D0313
  behaviour.
- Furry (criterion: f equal and d opposite to 1e-25 relative, all 14 form factors and orders): 24 graphs carry a d
  part, and each has exactly one partner, with the f part equal and the d part
  opposite: D0124-D0125, D0128-D0129, D0132-D0133, D0373-D0375, D0379-D0381, D0385-D0386, D0906-D0913,
  D0907-D0908, D0909-D0914, D0911-D0917, D0912-D0916, D0918-D0919.
- Reference shift (my numbers, 2Re eps^0, raw, mu = m_t, sum over all 72): beam -6.9332745064e-6, top
  -6.8153869245e-6 GeV^-2, relative 1.700e-2. By class: planar 1.657e-2, self-energy 2.215e-2, q-only from
  5.8e-68 to -2.734e-9. All agree with the producer's 1.7 %. This is a bookkeeping sum, not a physical quantity.
- Sign, phase, colour, normalisation: fixed by the D0064/D0067 calibration and the Born (above). The i0 sheet is
  fixed by my independent 2Im agreement, and in the producer's work by the public q qbar Pi_T
  (series level 1.3e-45).

## 6 Uncertainties
The producer's delta is an internal-consistency estimate: two routes, two contour radii, and a binary64 floor.
It is not a statistical error and does not cover a shared systematic. My reproduction shares no code with the
producer: Feynman rules, Dirac algebra, IBP and masters, colour and overlaps are all my own, and only the
public event and Born conventions are common. It removes the shared-systematic concern at the level of
<= 4e-15 relative, or 1.5e-13 for the q-only top values. The release should quote "agreement with an
independent reproduction <= 4e-15 rel (1.5e-13 for the q-only top-reference values)" next to, or instead of,
delta.

## numcheck (Feynman-parameter checks of the nested closed forms)
All values are Euclidean (s = -1), at non-integer D and powers, comparing the parametric integral (my U, F) with
the nested closed form.
- One-loop triangle, a = (0.7, 0.9, 0.8), D = 4.6: 11.0445750821 for both; a = (1.2, 0.6, 0.9), D = 5.1:
  6.08836871508 for both (`logs/numcheck.log`).
- Sunrise: rel 1.06e-6 and 1.03e-7 (nquad, `logs/numcheck.log`).
- Triangle with a bubble on the outer or middle leg (`logs/numcheck_qmc.log`, scrambled Sobol, 8 x 2^19 points):
  outer leg (1,1,0.6,0.6), D = 3: 71.608 vs 71.571 +- 0.04; outer leg (1.1,0.9,0.7,0.7), D = 3.2: 79.945 vs
  79.43 +- 0.3; middle leg (1,1,0.6,0.6), D = 3: 63.19476 vs 63.1940 +- 0.0006; middle leg (1.1,0.9,0.65,0.75),
  D = 3.2: 53.0239 vs 53.0200 +- 0.004. Negative control (outer-leg integral against the middle-leg formula):
  off by 91 sigma.
- Process note: my first 3-D attempt (nquad, PID [redacted], and a first QMC version) used points outside the
  convergence region (bubble subintegral UV-divergent). It gave no or non-convergent results, and I stopped my
  own processes by their recorded PIDs. Only the convergent-point results above are quoted. I chose the new points
  after the failure, by a convergence criterion fixed before seeing their outcome.

## Objections (with evidence)
1. The delta claim must be weakened or widened (item 3; `out/compare_all.json`, max_dev_over_delta 2.94).
2. The "1e-25 C3" wording should go (item 5).
3. "New" needs the cross-references in item 8.
4. The master disclosure should say "3 distinct Gamma-type series, independently re-derived and numerically
   checked", not "no independent evaluation". After this review that statement is out of date, but only as a
   review result, not as a producer claim.
5. The q-only beam values should be published as exact zeros (with the structural reason), not as 1e-23 noise.

## Gates for a portable public release
1. Pinned fixtures: form_factors.json (with sha256), event momenta, Born value, per-graph value table for the 8
   charts, the 4 public calibration sides, and the masters table (3 distinct series plus a 97-entry map).
2. Stdlib-only verifier (fractions/decimal, no mpmath/numpy, no private paths). It must recompute 2<B|M> from the
   form factors and the event, to <= 1e-13 rel against the table. It must check C4a (with public D0064) and C4b
   at series level (<= 1e-40), Furry pairs exactly, and the six colour zeros with rational SU(3).
3. Clean-archive replay: `git archive` of the release commit into an empty directory, run the verifier, and
   record its output and hashes in clean-replay.json.
4. Negative controls that fail for the stated reason: drop D0373 (Ward rel about 1); drop D0064 from C4a
   (rel 1.54); flip the sheet in 2Im or in Pi_T; flip D0124's orientation colour (Furry mismatch 2); swap the
   reference (1.7 % shift detected); perturb one form-factor coefficient by 1e-20 (Ward sum fails).
5. Uncertainty statement amended as in section 6, and q-only beam values given as exact zeros.
6. Disclosure text updated per objections 2-4, and my process incidents included in the review record.

## Release scope
Release the 72 on their own. The package is closed under the Ward checks it uses: C4a needs only public D0064,
and C4b closes on the 27 planar sides alone. It is disjoint from BUB54 (28 light-bubble insertions + 6 twins of
quark-channel three-gluon routes) and QQ-NL1-3G6. Every per-graph number is independently reproduced. Label it
as a gauge- and reference-dependent subset, never to be added into a channel total. The channel-level pole check
becomes a gate for the later combined gg n_l^1 release, not for this one.

## Recommendation
**Release after the listed fixes** (gates 1-6). The physics numbers are confirmed: 4512 non-zero values in 66
graphs and 8 charts agree with an independent computation to binary64 precision. The remaining items are
disclosure, uncertainty wording and portability.
