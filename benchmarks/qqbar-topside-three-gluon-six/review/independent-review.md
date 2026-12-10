# Independent review: QQ-NL1-3G6 (six q qbar top-side three-gluon routes + six gg twins)

Reviewer: **Claude Opus 5.5** (claude-opus-5-5), fresh context, on an account other than the producer's.
This review is the release gate because the external reviewers are out of quota.
Handoff reviewed: milestone `qqbar-topside-three-gluon-six`, sha256 933c2075…c966. The hash was verified at the start
and again at the end. Every producer file is byte-identical at the end (sha256 lists 01/90 in this directory).

Conventions for every number below, unless a line says otherwise:
- Quantity: value = 2 Σ_{spins,colours} B* M_graph per light flavour, unaveraged, in GeV⁻², stored as [2Re, 2Im].
- Theory: bare (g_s = |y_t| = 1, no counterterms), HV scheme, Feynman gauge for the undressed and s-channel gluons.
  The dressed gluon is i c(D) T_F G(ε)[g/(−k²)^{1+ε} + kk/(−k²)^{2+ε}]/(16π²), with its metric (g) and longitudinal (kk) parts kept separate.
- Measures: raw measure (μ²)^ε d^Dk/(iπ^{D/2})/(16π²) per loop. The primary chart is μ² = 1 GeV²; the exp charts carry an extra e^{2γ_E ε}.
- Events: archived500 is √s = 500 GeV with m_t = 173.3; authors1tev is √s = 1 TeV with m_t = 175.
- qq closure: spin-summed light-quark trace.
- gg closure: 16 helicities with physical polarizations in the opposite-beam reference (ε_i·p_1 = ε_i·p_2 = 0), unless stated.
- "rel. to graph scale" means |difference| / max over orders and components of |value| for that graph, part, event and chart.

## 1. Failed or unmet checks (listed first)

**F1. The reviewer's own pre-registered criterion A2 failed on 52 cells (strict reading).**
- Cells: the box longitudinal part (and the totals built from it) at authors1tev, order ε⁻¹, qq and gg, all charts.
- Size: my frozen direct value differs from the producer's by up to 5e-4 of graph scale (2% of the component).
- Every one of these cells is inside my own frozen uncertainty, with |diff|/(δ_mine + δ_prod) ≤ 0.74.
- Cause: my frozen setting (λ = 1, N = 50) is under-converged for this part.
- Post-unblinding resolution, declared as such:
  - (i) An exact Ward route built from my frozen triangles alone reproduces the producer's box longitudinal parts to ≤ 7.2e-8 of graph scale.
  - (ii) My own λ/grid scan, run after unblinding, converges onto the producer's values: 3.7e-8 at N = 60, λ = 4.
- Verdict on F1: this is reviewer imprecision, not a producer error.

**F2. The gg twins depend strongly on the polarization reference vector (new, quantified here).**
- The producer listed reference dependence as "not established".
- I recomputed the four gg triangle twins (metric and longitudinal, archived500, raw μ² = 1) with physical polarizations for other reference vectors:
  - reference (q₁, q₂) = (p₃, p₄): every value moves by **8.0%**;
  - reference (p_H, p_H): every value moves by **38%**;
  - the sum of the four triangles moves by the same fractions.
- Control: gg Born² is unchanged to 4e-16 under both changes.
- Control: the opposite-beam reference reproduces my frozen values exactly.
- This is expected physics, not an error. Contracting the s-channel current with p₁ gives J(p₁, ε₂) = s ε₂ ≠ 0, so individual graphs are not reference invariant.
- Consequence: a gg twin value means nothing without its reference vector.

**F3. Producer-unmet items:**
- (a) Producer's second route C4a: still not built by the producer. Replaced by this review's independent route (section 3).
- (b) gg twins: still have no published external reference. They now have an independent reconstruction in the same conventions (section 6).
- (c) Ward partner classes: still an expectation. Not verified here.

**F4. Minor items:**
- **Box ε⁻² zeros.** At ε⁻² the boxes are analytically zero.
  - In 8 cells the producer's δ is 3–5× smaller than the observed noise: values ~1e-23, which is ~1e-18 of graph scale.
  - Immaterial, but the release should print these cells as 0 (analytic) or quote δ at the noise floor.
- **C1 timing.** The archived C1 outputs were written before the last edit of the integrator source. That edit is not itemised in the producer's change log, which lists only "λ = 4".
  - The C1 graphs use the 2-D (n1/t) integrator mode, so C1 never exercises the box (tu1) path.
  - C1 is therefore not evidence about the post-fix box code.
  - Independent evidence that the fixes did not move anything else comes from this review (section 3).

## 2. Census (A1: pass)
- **qq routes and topologies.** The qq ids are:
  - D040 dHu (box), D041 uHd (box);
  - D043 Hud, D044 Hdu, D046 duH, D047 udH (triangles).
  - Slot order runs from ubar(p₃) to v(p₄).
- **Five-flavour copies.** There are 30 five-flavour copies. None of the 24 non-d copies appears in any public package.
- **gg twins.** D0140, D0141, D0143, D0144, D0146 and D0147 have the same slot sequences as their qq partners and the same top-line and loop edges.
  - The only change is the beam vertex.
  - The fermion-ordering sign is +1 for gg and −1 for qq.
- **Claimed check counts.** I checked the counts the producer claims against the handoff check list. They match:
  - C1 128, C2 72, C3 40 + 36, C5b 40 + 40, C6 288 + 288.

## 3. Independent values (A2/A3)
**Method.** My route shares none of the producer's integration choices. It uses:
- all lines, including the 1+ε dressed line, on one Feynman simplex;
- primary sectors, Duffy blow-up at the massless corners, and a √u map for quadratic variables;
- tanh-sinh quadrature;
- deformation of all variables with an exact Jacobian;
- fixed complex ε on a K = 32, ρ = 0.1 circle;
- my own D-dimensional Dirac algebra, my own Feynman rules and colour, and my own gg current and polarizations.

**Blindness.**
- The values were frozen at 09:14:56Z (sha256 0a0657da…f1) before any producer value was opened.
- Coverage: all 12 graphs, both events, all four charts, ε⁻³…ε¹.
- 2828 cells were compared.

**Agreement, orders ε⁻¹..ε¹, all charts, rel. to graph scale (qq and gg alike):**

| class | archived500 | authors1tev | cells with \|diff\| > δ_mine + δ_prod |
|---|---|---|---|
| triangles, metric | ≤ 2.5e-9 | ≤ 2.9e-9 | 0 |
| triangles, longitudinal | ≤ 6.2e-9 | ≤ 2.0e-8 | 0 |
| boxes, metric (frozen) | ≤ 9.7e-9 | ≤ 2.8e-5 | 0 |
| boxes, longitudinal (frozen direct) | ≤ 1.2e-5 | ≤ 1.7e-2 | 0 |
| boxes, longitudinal (Ward route, frozen triangles) | ≤ 6.8e-9 | ≤ 7.2e-8 | — (ratio ≤ 0.18) |
| boxes at 1 TeV, post-unblinding scan (raw μ² = 1) | — | metric 3.2e-10 (N60 λ2), long 3.7e-8 (N60 λ4) | — |

**Other independent checks.**
- Born²: my qq value matches the public one to 3e-16, and my gg value to 2.5e-15.
- Transport: my own transport to all four charts agrees. This covers C6 independently.
- Integer-power control against the public bridge graphs D045 and D048: ≤ 4e-9.
- Integer-power box D042: 4.4e-8 at N = 40, converging exponentially.

## 4. Post-hoc changes (A4: pass; not tuning)
- **(1a) Duffy corner coordinates: a bug fix.** The producer's smooth test integrals were wrong at 2e-2 before the fix.
- **(1b) Cancellation-free form of A: a precision fix.** The form is algebraically identical on Σx = 1.
- **(1c, 3) λ: a convergence parameter.**
  - λ went from 1 to 2 to 4 in two steps. The brief says "1 to 4"; the protocol records the step through 2.
  - The analytic value does not depend on λ, as long as the deformation stays causal. The producer kept max Im F ≤ 0.
- **My independent λ scan.** In my integrator, a different representation, larger λ converges faster onto the *same* numbers the producer reports. At 1 TeV the box metric deviates from the producer by:
  - λ = 0.5: 3e-4;
  - λ = 1: 1e-6 to 6e-6;
  - λ = 2: 4e-9 to 9e-9 at N50, and 3e-10 at N60.
  - The box longitudinal part goes from 2e-2 (λ1 N40) to 3.7e-8 (λ4 N60).
  - My values never depended on the producer's λ.
- **The fixes did not move anything else.**
  - The triangles, computed with the post-fix code, agree with my independent values to ≤ 2e-8.
  - The box metric agrees with them at 500 GeV to ≤ 1e-8.

## 5. Box second route and supported precision
- Independently supported precision through ε¹, rel. to graph scale:
  - box metric: ≤ 1e-8 at 500 GeV, and ≤ 1e-8 at 1 TeV (≤ 3e-10 where rescanned);
  - box longitudinal: ≤ 7e-9 at 500 GeV and ≤ 7e-8 at 1 TeV;
  - triangles: ≤ 2e-8.
- The producer's headline "1e-10 relative or better" is an internal-convergence allowance. It is not independently supported at that level.

## 6. Ward structure (A5: pass)
**Derived independently:**
- The contraction identity: k_μV^{αμν} = [Q²g − QQ] − [k_c²g − k_ck_c].
- On the top line, k̸ telescopes. The colour-stripped sum over the three insertion points is zero, because the end terms vanish on shell.
- Colour: f^{abc}T^cT^b = −f^{abc}T^bT^c. This gives dressed-value weights (+, +, −) for (dHu, Hdu, Hud) and (+, −, −) for (duH, udH, uHd).
- Hence the plain colour-dressed sum of each group equals 2 × V(outermost), where V is the colour-dressed value. Equivalently it equals −2κ × the colour-stripped outermost insertion.
- The outermost insertion equals the Born diagram times the massless two-point function Q²B(2+ε,1) + A_g.

**Numerical checks:**
- My closed form matches the producer's remainder values to ≤ 1.3e-15, for qq and gg at both events, ε⁻²…ε¹.
- The integrated identity, using my triangles and the producer's boxes, closes to ≤ 7e-8 (this is the Ward route of section 3).

**Public eight-bubble parts:**
- The −C_A/2 longitudinal parts of D131/D151 and D132/D160 cancel pairwise exactly (0.0) in the public file. They are ±Π_X from the same closed form.
- So they cannot absorb the remainder.

**Ten-graph sum:**
- The public parts are copied exactly (0.0 difference), and the arithmetic closes to 2.3e-16.
- With my six graphs substituted (Ward-route box longitudinal), the sum agrees to ≤ 3e-6.
- Its longitudinal part is identically the remainder.

**Partner classes:** the incoming-side dressed 3g class D032/D034/D037/D039, plus the two-loop s-channel gluon self-energies with a bubble-dressed internal gluon.
- This is plausible, because the remainder has an s-channel two-point × Born pinch form.
- **Not verified:** signs, factors and completeness.

## 7. gg twins (A7: pass for the stated reference)
- Sign, colour (κ = ±(i/2)C_A T_F inside the full gg Born colour overlap) and normalisation are reproduced by my independent construction. Agreement is ≤ 3e-9 for triangles and the box metric, and ≤ 7e-8 for the box longitudinal part via the Ward route.
- External sewing control: the public gg bubble × non-Abelian current graphs D0145 and D0148 agree to ≤ 5.6e-10; D0142 agrees to 1.9e-7.
- **Reference dependence is large (F2).** Values are valid only for the opposite-beam reference.

## 8. Uncertainties (A6: pass, with the F4 nit)
- **No factor-two slip.**
  - The values are 2Re and 2Im of 2ΣB*M, and agree numerically with my independent 2·ΣB*M.
  - The δ values are computed in the same units: kin-level spreads times the colour factor, with Re and Im swapped correctly for the imaginary colour.
- **Producer δ coverage.** In 287 cells my value is more precise than the difference. The producer's δ covers |diff|/3 in all of them except the 8 box ε⁻² zero cells (F4).
- **Scope of the producer's δ.** It is internal only and typically 1e-12 relative. Releases must quote the independently supported precision from section 5 next to it.

## 9. Release gates
- **G1.** State the independently supported precision per class: triangles ≤ 2e-8, box metric ≤ 1e-8, box longitudinal ≤ 7e-8 (rel. to graph scale, through ε¹). Label the internal δ as internal allowances, and name this review as the second route.
- **G2.** Put the gg reference vector next to every gg twin number, and disclose the measured reference dependence: 8% for (p₃,p₄) and 38% for (p_H,p_H), on all four triangles.
- **G3.** Write the Ward remainder unambiguously: "plain colour-dressed sum of each group = 2 × colour-dressed outermost = −2κ × colour-stripped outermost". Keep the partner classes labelled as an expectation.
- **G4.** Keep the ten-graph sum labelled as a gauge-dependent subset whose longitudinal part equals the remainder. No claim of progress toward a gauge-invariant total.
- **G5.** Print box ε⁻² as analytic 0, or inflate δ to the noise floor.
- **G6.** Disclose the two-step λ change (1 → 2 → 4). Also disclose that the archived C1 outputs predate the last integrator edit and do not exercise the box path; alternatively, rerun C1 with the final code.
- **G7.** Do not release any combination (class sums, the ten-graph sum) as physics until the Ward partners exist.

**Release the twelve alone or hold them?**
- Release the twelve per-graph values now, as bare, gauge-dependent per-graph benchmarks, under G1–G6. They are well defined in the stated conventions and have been reproduced independently. This matches how the programme already releases per-graph values.
- Hold any statement about cancellation or a combined result until the Ward partners have been computed.

**Verdict: release after the listed fixes.**
