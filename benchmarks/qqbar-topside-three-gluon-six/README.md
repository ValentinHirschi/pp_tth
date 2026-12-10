# q q̄ → t t̄ H top-side three-gluon graphs, six + six gg twins (QQ-NL1-3G6)

This package gives the bare two-loop Born interference 2Σ B*M_G of **six q q̄ n_l¹ graphs** and of **their six gg twins**.

- **q q̄ graphs:** two boxes, D040 and D041, and four triangles, D043, D044, D046 and D047.
- **gg twins:** D0140, D0141, D0143, D0144, D0146 and D0147.

In every graph, the s-channel gluon splits at a three-gluon vertex into two gluons, and both of those gluons end on the open top line. One of them is dressed with a massless-quark bubble.

The values cover:
- two events: archived 500 GeV with m_t = 173.3, and authors 1 TeV with m_t = 175;
- four charts: raw and exp measures, each at μ² = 1 GeV² and at μ = m_t;
- the orders ε⁻³ to ε¹;
- the metric (g) and longitudinal (k k) parts of the dressed gluon separately, plus their total.

They are released **only as bare, gauge-dependent per-graph benchmarks**. The gg twins also depend on the polarisation reference vector. `verify.py` checks every number with the Python standard library alone. `run.sh` regenerates them with numpy and mpmath.

## 1. Read first: what failed, what is not established, what the numbers are not

**Status of the numbers (gates G7 and G4).**
- No class sum and no combination of these graphs is physics. None is released.
- In particular, the *ten-graph signed sum* is not released. That sum is the six q q̄ graphs plus the −C_A/2 colour parts of the public D131, D132, D151 and D160.
  - It is a gauge-dependent subset whose longitudinal part is identically the Ward remainder of section 1.4, because the public −C_A/2 longitudinal parts cancel exactly in pairs (checked by `verify.py`).
  - It is not a channel total. It is not a step towards a gauge-invariant result.
- Further limits:
  - No counterterms of any kind.
  - Values are per light flavour (multiply by n_l). The 30 five-flavour copies are 5 × these.
  - The values hold only in the stated gauge (Feynman gauge for the undressed and s-channel gluons).
  - The gg values hold only for the stated polarisation reference.

### 1.1 Precision: independently supported, not the producer's internal allowance (G1)

**Two routes.**
- The producer's own second route for the boxes was **never built**:
  - the closed-form-x₀ route (protocol C4a) was not implemented;
  - the full-simplex route did not converge for these graphs.
- The producer's only second route was a contour and ε-circle variant of the same integrator (C4b).
- **The second route for this release is the independent review** (`review/`). It is the reviewer's own integrator, Dirac algebra, Feynman rules, colour, gg current and polarisations.

**Producer allowances are not the release precision.**
- The per-number `d2Re`, `d2Im` (`internal_allowance` in `results.json`) are the producer's **internal-convergence allowances**. They are typically 1e-12 relative.
- The producer's headline "1e-10 relative or better" is such an internal allowance. It is **not** independently supported at that level.

**Released precision.**
- The released precision is the agreement with the independent values, relative to the graph scale, through ε¹ in all four charts.
- **Graph scale** is the maximum over orders and components of |value| for that graph, part and event in the primary chart raw μ² = 1. The same absolute scale is used for all four charts.
- `verify.py` fails if any cell exceeds the quoted value.

| class | 500 GeV quoted | 500 GeV measured | 1 TeV quoted | 1 TeV measured | independent source |
|---|---|---|---|---|---|
| triangles, metric | 2e-8 | ≤ 5.0e-11 | 2e-8 | ≤ 2.4e-10 | review, frozen (N80, λ 1) |
| triangles, longitudinal | 2e-8 | ≤ 2.7e-10 | 2e-8 | ≤ 4.2e-9 | review, frozen (N80, λ 1) |
| boxes, metric | 1e-8 | ≤ 5.2e-10 | 1e-8 | ≤ 7.3e-10 | 500 GeV: review, frozen (N60, λ 1); 1 TeV: λ = 2 runs of the review's code, see below |
| boxes, longitudinal | 7e-9 | ≤ 2.1e-9 | 7e-8 | ≤ 4.1e-8 | Ward route from the review's frozen triangles |

**The μ = m_t charts.**
- In these charts the values themselves are 20 to 35 times smaller than at μ² = 1, through cancellation of the logarithms.
- Measured against each chart's *own* graph scale (the review's definition), the same differences read:
  - triangles ≤ 2.1e-8;
  - box metric at 500 GeV ≤ 9.8e-9;
  - box longitudinal ≤ 6.8e-9 (500 GeV) and ≤ 7.7e-8 (1 TeV);
  - box metric at 1 TeV ≤ 3.8e-8.
- `verify.py --json` prints both measures for every class.

**Box metric at 1 TeV.**
- The review's frozen grid is under-converged there: it agrees only to 2.8e-5.
- The review's post-unblinding λ = 2 runs agree to 9.9e-9 for q q̄ D040 at N50, and to 4.4e-10 for q q̄ D041 at N60 (3.2e-10 by the review's own measure).
- They agree only to 1.39e-8 for the gg twins at N50.
- **Post-unblinding release-steward runs (declared as such):**
  - The release steward reran the reviewer's code, unchanged and copied, at N60, λ = 2 for q q̄ D040, gg D0140 and gg D0141.
  - The runs are stored with `run_by` in `fixtures/independent-values.json`.
  - Agreement with them is ≤ 7.3e-10 of graph scale (≤ 6.2e-10 for q q̄ D040, which was 9.9e-9 at N50; ≤ 7.3e-10 and ≤ 4.9e-10 for gg D0140 and D0141). Together with the review's own N60 run for q q̄ D041 (4.4e-10), every box metric at 1 TeV is supported at 1e-8.
- The verifier uses, per graph, the review-code λ = 2 run with the largest N.

**Box longitudinal.**
- The reference is the exact Ward route: box = −(sum of the other two insertions) from the review's frozen triangles.
- At 1 TeV, the review's own direct values (λ = 1) are under-converged. See F1 and negative control N4.

### 1.2 Failed or unmet items of the independent review (listed before any headline)

**F1. The reviewer's own pre-registered criterion A2 failed (strict reading) on 52 cells.**
- Cells: the box longitudinal part, and the totals built from it, at 1 TeV, order ε⁻¹, q q̄ and gg, all charts.
- Size: the reviewer's frozen direct value (λ = 1, N = 50) differs from the producer's by up to 5e-4 of graph scale, which is 2% of the component.
- All 52 cells are inside the reviewer's own frozen uncertainty (|diff|/(δ_rev + δ_prod) ≤ 0.74).
- Cause: the reviewer's setting is under-converged for this part.
- **Settled after unblinding, declared as such:**
  - the exact Ward route from the reviewer's frozen triangles reproduces the producer's box longitudinal parts to ≤ 7.2e-8;
  - the reviewer's λ/grid scan converges onto the producer's values (3.7e-8 at N60, λ 4).
- Verdict of the review: reviewer imprecision, not a producer error.
- The pre-registration is shipped in `review/preregistration.md`.

**F2.** The gg twins depend strongly on the polarisation reference. See 1.3.

**F3. Unmet items.**
- The producer's box second route was never built (1.1).
- The gg twins have no published external reference. Their only independent reconstruction is the review, in the same conventions.
- The Ward partner classes are an expectation (1.4).

**F4. Minor.**
- The box ε⁻² analytic zeros: see 1.5.
- The archived C1 outputs predate the last integrator edit: see 1.6.

**Not established:**
- the gauge (ξ) independence of any combination (every subset is gauge dependent);
- any external check of the ε¹ coefficients beyond the independent review;
- any channel total;
- the counterterms;
- the cross-line (12) and light-triangle (6) routes, which are out of scope.

### 1.3 gg twins: the polarisation reference is part of every number (G2)

**The convention.**
- Every gg value is computed with physical gluon polarisations in the **opposite-beam reference (q₁, q₂) = (p₂, p₁)**, so that ε_i·p₁ = ε_i·p₂ = 0.
- This is the "helicity" basis of `benchmarks/gg-factorized-top-current/kin.py`.
- `results.json` prints this reference inside every gg graph entry.
- The catalogue entry names it in every gg title.

**The dependence is large.** The review recomputed the four gg triangle twins (metric and longitudinal, 500 GeV, raw μ² = 1) for other references. This probe was post-unblinding, and its values are in `fixtures/gg-reference-dependence.json`.
- With **(q₁, q₂) = (p₃, p₄)**, every value moves by **8.0%** (7.9–8.1% over all cells).
- With **(p_H, p_H)**, every value moves by **38%** (37.4–38.3%).
- The sum of the four triangles moves by the same fractions.
- The gg Born² is unchanged under both changes, to 4e-16 (2.2e-16 between the three stored values).
- The opposite-beam probe reproduces the released values to 2.7e-10.

**Why.**
- Contracting the s-channel current with p₁ gives J(p₁, ε₂) = s ε₂ ≠ 0.
- So individual graphs are not reference invariant.
- A gg twin value means nothing without its reference vector.

### 1.4 Ward structure of the longitudinal parts (G3)

**The identity.** For fixed relative order of H and the undressed gluon, the dressed end has three insertion points. The groups are:
- A = {D040 dHu, D044 Hdu, D043 Hud}, with outermost insertion D043;
- B = {D041 uHd, D047 udH, D046 duH}, with outermost insertion D046;
- the gg twins correspondingly.

The colour-stripped longitudinal sum over the three insertion points is zero. With the three-gluon colour weights (+, +, −) for A and (−, −, +) for B, this leaves:

> **plain colour-dressed sum of each group = 2 × colour-dressed outermost = −2κ × colour-stripped outermost**

**What the symbols mean.**
- κ = (i/2) C_A T_F. For q q̄ it includes the Born colour sum 2, which gives 3i/2. For gg it is 3i/4.
- The colour-stripped outermost insertion is the Born diagram of the same H ordering times a massless two-point function of s.
- Its closed form is in `verify.py` (`remainder_series`).

**What `verify.py` checks.**
- It evaluates the closed form with its own complex Γ function.
- It checks both equalities in all charts, at both events, for both closures:
  - group sum against the outermost insertion: ≤ 7.1e-10 of graph scale;
  - group sum against the closed form: ≤ 5.0e-10;
  - this closed form against the producer's: ≤ 1.7e-13.

**Partner classes: an expectation only, not computed.** The remainder has an s-channel two-point × Born pinch form. It is expected to combine with:
- the incoming-side dressed three-gluon class D032, D034, D037 and D039;
- the two-loop s-channel gluon self-energies with a bubble-dressed internal gluon.

Signs, factors and completeness are **not** established.

**A correction to the review's wording.** The pairwise cancellation in the public eight-bubble file is D132 (BOX_A) with D151 (Vg_A), and D131 (BOX_B) with D160 (Vg_B). The review lists the pairs as D131/D151 and D132/D160. The cancellation itself is exact (0.0).

### 1.5 Analytic zeros printed as 0 (G5)

`results.json` prints these cells as `"0 (analytic)"` and gives the reason:
- **ε⁻³ of every graph and part.** The deepest pole is the bubble's 1/ε times the one-loop 1/ε.
- **ε⁻² of the boxes.** The one-loop box is UV and IR finite, so the bubble's 1/ε is the only pole. This is producer check C3b, and C3d ties ε⁻¹ to the one-loop box at ε⁰.

The producer's numerical residuals stay in `fixtures/producer-values.json`. `verify.py` requires them to be ≤ 1e-15 of graph scale; they measure ≤ 3e-16.

This settles review item F4. In 8 box ε⁻² cells, the producer's internal δ was 3–5× smaller than the observed noise of ~1e-23, which is ~1e-18 of graph scale.

### 1.6 Changes after seeing results, and the C1 timing (G6)

All of these were made by the producer before the review. The review judged none of them to be tuning.

1. **Duffy corner coordinates: a bug fix.**
   - `cube_duffy` assembled its three Duffy sectors with scrambled coordinates.
   - Smooth test integrals over the corner block were wrong at 2e-2. They now reproduce mpmath references to 1e-12.
   - Found after the first C2 box runs failed at 1e-3.
2. **Cancellation-free form of the Feynman-parameter polynomial: a precision fix.**
   - The new form is Σ m_i² x_i² + Σ_{i<j} x_i x_j (m_i² + m_j² − (r_i − r_j)²).
   - It is algebraically identical to the earlier one on Σx = 1. The equivalence was checked to 5e-15 on all routes and both events.
   - The complements 1 − t and 1 − u are now carried exactly near the massless-gluon corner.
3. **Box contour strength λ: 1 → 2 → 4, in two steps** (the triangles keep λ = 1).
   - λ = 2 came with fix 1.
   - λ = 4 followed because the box longitudinal part converged only to ~4e-5 in the u direction with λ = 2 (D040, 1 TeV).
   - With λ = 4 it converges to ~1e-8, and the box metric C2 at 1 TeV improves from 1.8e-7 to 2.6e-11.
   - The causality diagnostic max Im F/|F| stays ≤ 0.
   - The analytic value does not depend on λ while the deformation stays causal.
   - In the review's independent integrator, larger λ converges onto the same numbers.

**C1.**
- The archived C1 outputs (the public Abelian D151, D160, D130 and D128 recomputed by the producer's code path) were written **before the last integrator edit**.
- C1 uses the 2-D integrator mode, so it **does not exercise the box (tu1) path**.
- **C1 was rerun at release with the shipped code**, after every change above: 128/128 pass, worst 1.2e-9 of the public scale. The rerun is in `fixtures/c1-rerun-final-code.json` and is checked by `verify.py`.
- Its values differ from the archived C1 by ≤ 3.3e-16 of scale (round-off).
- It still says nothing about the box path. For that, the evidence is:
  - the independent values of 1.1;
  - `verify.py --replay`, which recomputes two box grids with the shipped code bit for bit.

## 2. The twelve graphs

| q q̄ | stable id | slots (ū(p₃) → v(p₄)) | topology | gg twin | stable id |
|---|---|---|---|---|---|
| D040 | abee8f5975eabd9c2559adc3b37a0e43 | d H u | box (6 denominators) | D0140 | 1068e6cf867611fa187b103aa0ec7909 |
| D041 | 56a279035d7a6d6e2c4db4e560260ee5 | u H d | box (6) | D0141 | ec79cb24f749d692fcdeb122a6cf3c69 |
| D043 | e92aad2763f290924a031643da01c2d1 | H u d | triangle (5) | D0143 | bf154f4859189c8007a731af83d1a51f |
| D044 | d9e56c9498318744e164080416c66aab | H d u | triangle (5) | D0144 | 8c964f741f4652786b4d062bd4ed12ff |
| D046 | 501b542387e9d0cad60c2c4ffb8dcea1 | d u H | triangle (5) | D0146 | c90e690592c8378833d3111af91ea157 |
| D047 | e5633b11ca34b68c1b264982accc7393 | u d H | triangle (5) | D0147 | 2b7be0dc6415dfc0eed4938fcd4eb537 |

**Slot labels.** H is the Higgs. d is the dressed gluon (light bubble, power 1+ε) to the three-gluon vertex. u is the undressed gluon to the same vertex.

**The gg twins** have:
- the same slot sequence and the same top-line and loop edges as their q q̄ partner;
- only the beam vertex changed;
- fermion-ordering sign +1, where the q q̄ graphs have −1.

**Sources.**
- q q̄ ids: `benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz`.
- gg ids: `benchmarks/gg-factorized-top-current/fixtures/native-one.json.gz`.

**Five-flavour copies.** There are 30 of them (6 topologies × loop flavours 1–5). None of the 24 non-d copies appears in any other public package.

**Example values.** Total (metric + longitudinal), 500 GeV, raw μ² = 1 GeV², in GeV⁻², as 2Re + i·2Im. The precision is that of section 1.1. Every gg row is in the opposite-beam reference (q₁, q₂) = (p₂, p₁).

| graph | reference | ε⁻² | ε⁻¹ | ε⁰ |
|---|---|---|---|---|
| D040 | — | 0 (analytic) | −1.872946e−07 + 8.987972e−07 i | −3.340189e−07 − 1.884273e−05 i |
| D041 | — | 0 (analytic) | −1.868845e−07 + 8.937493e−07 i | −3.222244e−07 − 1.878770e−05 i |
| D043 | — | −7.319948e−08 | +1.021813e−06 − 8.089783e−10 i | −6.356567e−06 − 1.868645e−06 i |
| D044 | — | −7.319948e−08 | +1.033222e−06 − 5.386629e−08 i | −6.075417e−06 − 1.642212e−06 i |
| D046 | — | −6.699161e−08 | +9.528950e−07 − 1.705284e−08 i | −6.100609e−06 − 1.300452e−06 i |
| D047 | — | −6.699161e−08 | +9.638939e−07 − 6.506225e−08 i | −5.839684e−06 − 1.086697e−06 i |
| D0140 | (p₂, p₁) | 0 (analytic) | −7.453390e−08 + 3.570383e−07 i | −1.289996e−07 − 7.488442e−06 i |
| D0141 | (p₂, p₁) | 0 (analytic) | −7.476694e−08 + 3.554980e−07 i | −1.198816e−07 − 7.472961e−06 i |
| D0143 | (p₂, p₁) | −2.884541e−08 | +4.025359e−07 + 2.424770e−10 i | −2.503997e−06 − 7.479950e−07 i |
| D0144 | (p₂, p₁) | −2.884541e−08 | +4.067891e−07 − 2.062645e−08 i | −2.388950e−06 − 6.611350e−07 i |
| D0146 | (p₂, p₁) | −2.677014e−08 | +3.806040e−07 − 6.703409e−09 i | −2.434773e−06 − 5.227301e−07 i |
| D0147 | (p₂, p₁) | −2.677014e−08 | +3.850902e−07 − 2.603205e−08 i | −2.331544e−06 − 4.342083e−07 i |

The triangle ε⁻² values are printed with their real part only; the imaginary parts are noise of order 1e−23. All numbers, every chart, the 1 TeV event, the parts and ε¹ are in `results.json`.

## 3. Conventions

**Quantity.** value = 2 Σ_{spins, colours} B* M_graph per light flavour, unaveraged, in GeV⁻². It is stored as [2Re, 2Im].

**Theory.**
- Bare: g_s = |y_t| = 1, no counterterms.
- HV scheme: 4-dimensional external states and s-channel index, D-dimensional loop algebra, using the public `dirac.py` engine (pinned in `src/`).
- Feynman gauge for the undressed and s-channel gluons.
- Three-gluon vertex in the Peskin–Schroeder convention, all momenta incoming.

**Dressed gluon.** i c(D) T_F G(ε) [g/(−k²)^{1+ε} + k k/(−k²)^{2+ε}]/(16π²), with c = −2(D−2)/(D−1) and G = Γ(ε)Γ(1−ε)²/Γ(2−2ε). The metric and longitudinal terms are released separately, and total = metric + long.

**Colour.**
- Exact SU(3).
- Per-graph q q̄ colour ±3i/2: + if the dressed gluon precedes the undressed one along the line. This includes T_F and the Born colour sum.
- gg: κ = ±(i/2) C_A T_F inside the full gg Born colour overlap.

**Closures.**
- q q̄: spin-summed light-quark trace (public `common.Kin`).
- gg: 16 helicities, opposite-beam reference.

**Measures.** (μ²)^ε d^Dk/(iπ^{D/2})/(16π²) per loop. The charts are:
- `raw_mu2=1`;
- `raw_mu=mt`;
- `exp_mu2=1`, which is raw × e^{2γ_E ε} overall;
- `exp_mu=mt`.

Chart transport: multiply the series by exp(L ε), with L = 0, 2 ln m_t², 2γ_E and 2 ln m_t² + 2γ_E respectively.

**Events.**
- **archived500:** archive_index 0 of `reduction/fixtures/point-table-campaign.json`. √s = 500 GeV, m_t = 173.3, m_H = 125.
- **authors1tev:** `benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json`. √s = 1 TeV, m_t = 175.
- The momenta are copied into `fixtures/events.json`. `--replay` re-reads them through the public code.

## 4. What `verify.py` checks (standard library only, about 0.2 s)

**Files and inputs.**
- **Manifest:** the SHA-256 of every package file (`provenance.json`).
- **Pinned public inputs:** the 11 public files the code and the verifier read.
  - These include `benchmarks/qqbar-topline-eight-bubble/{dirac,common,integ}.py` and `results.json`, and the gg and q q̄ route files.
  - `src/dirac.py` is the pinned copy of the public engine.
- **Census:** the 12 stable ids in every closure, event and chart. **Events:** momentum conservation, on-shell masses and s.

**Values.**
- **Analytic zeros** (1.5).
- **Parts:** metric + long = total.
- **Transports between charts:** the producer's values, and separately the review's values, are transported from raw μ² = 1 to the other three charts with exp(L ε), to ≤ 1e-11 of graph scale.
- **Independent agreement** per closure, class and event (1.1), with the quoted precision as the failure threshold.

**Analytic structure.**
- **Ward identity** (1.4), against the closed form evaluated in the verifier.
- **The ten-graph subset:** the public −C_A/2 longitudinal parts cancel pairwise, exactly.
- **C1 rerun** with the final code (1.6).
- **Triangle ε⁻² poles:** = −(3/2)/(16π²)² × 2Σ B*B_X, using the Born traces T_X of the same H ordering. Agreement ≤ 2e-14.
- **gg reference dependence** (1.3).
- **`results.json`:** rebuilt from the fixtures and required to be byte-identical.

**Negative controls.** Each must fail for its stated reason, or the verifier fails:

| control | what is changed | why it must fail | measured |
|---|---|---|---|
| N1 | gg reference swapped to (p₃, p₄) | gg triangles move by ~8%, far above the 2e-8 precision | 0.11 of graph scale |
| N2 | colour-weight sign of one group member dropped (D043/D0143 taken with + instead of −) | the group sum misses the closed-form Ward remainder by O(1) | ≥ 2.4 of graph scale |
| N3 | sign of i0 flipped in the two-point functions (−s + i0) | the anti-causal closed form misses the integrated longitudinal sum | ≥ 2.8 of graph scale |
| N4 | λ = 1 for the 1 TeV box longitudinal part (the review's direct runs, N40 and N50) | an under-deformed contour converges too slowly; every run misses by more than 7e-8 | ≥ 1.8e-3 of graph scale |
| N5 | exp μ² = 1 chart without e^{2γ_E ε} | the transport check (1e-11) fails | ≥ 0.11 of graph scale |

## 5. The independent review

The review was done by **Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate.** The external reviewers were out of quota.

`review/independent-review.json` is the review record, and `review/independent-review.md` is its report. `review/preregistration.md` holds the frozen acceptance criteria, including the failed A2. All three are byte-identical to the originals (`review/REDACTION.json`: no redactions).

**Blindness.** The reviewer's values were frozen at 09:14:56Z on 2026-12-10 (SHA-256 0a0657da…f1), before any producer value was opened. 2828 cells were compared.

**Verdict:** release after the listed fixes. Its gates G1–G7 are implemented in section 1:
- G1: 1.1;
- G2: 1.3;
- G3: 1.4;
- G4 and G7: the head of section 1;
- G5: 1.5;
- G6: 1.6.

The review's working files (its code, runs and logs) stay private. Their SHA-256 are in the record's `review_artifacts_sha256`. The independent values this package uses are copied into `fixtures/independent-values.json` with the SHA-256 of their source files.

## 6. Reproducing

```
python3 -B verify.py                  # standard library: every check above, about 0.2 s
python3 -B verify.py --json OUT.json  # the same, plus the report as JSON
python3 -B verify.py --replay         # numpy + mpmath: recompute six production grids with src/ and compare
PY=python3 bash run.sh WORKDIR        # full regeneration (about 3.2 CPU-h on two single-threaded workers)
```

**`--replay`.**
- It reruns four triangle grids at 128³ and two box grids at 64³ (q q̄ D040 metric at 500 GeV; gg D0141 longitudinal at 1 TeV, λ = 4). It takes about 70 s.
- It requires agreement to 1e-12 with the production run files (`fixtures/replay-reference.json`). On the reference host they were bit-identical.
- It also re-reads the events and Born traces through `common.events()` and `ward.T_born`.

**`run.sh`.**
- It runs the producer's job lists (`jobs/`) and then `src/c1.py`, `src/checks_misc.py` and `src/assemble.py`. Results go to `WORKDIR/out/`.
- The full regeneration was not repeated at release. The production run took 11,453 CPU s, with peak memory 0.4 GB per job.

**Requirements.**
- `verify.py` needs only Python ≥ 3.9.
- `src/`, `--replay` and `run.sh` need numpy and mpmath.
- None of it needs a licence, a scheduler or network access.

## 7. Files

**Code.**
- `src/`: the producer's code, ported.
  - `kernel.py`, `integ2.py`: the open-index kernel and the deformed-contour integrator.
  - `gg.py`: the gg closure.
  - `ward.py`, `colour.py`, `topo.py`.
  - `setup.py`, the only changed file: paths only (`provenance.json` → `port`).
  - `unc.py`, `run.py`, `assemble.py`, `c1.py`, `checks_misc.py`, `cost_tables.py`.
  - `dirac.py`: the pinned copy of the public engine.
- `jobs/`: the production job lists.
- `run.sh`: the full regeneration.
- `verify.py`: the verifier.

**Fixtures.**
- `fixtures/producer-values.json`: every producer value with its internal allowance, the census, conventions and closed-form Ward remainder.
- `fixtures/independent-values.json`: the review's frozen values, every box run, and the Ward-route box longitudinal parts.
- `fixtures/gg-reference-dependence.json`: the gg reference-dependence probe.
- `fixtures/events.json`: the events and Born traces.
- `fixtures/replay-reference.json`: the reference grids for `--replay`.
- `fixtures/c1-rerun-final-code.json`: the C1 rerun with the final code.

**Results, review and provenance.**
- `results.json`: the released values.
- `review/`: the review record, report and pre-registration.
- `catalogue-entry.json`: the source rows for the dashboard steward.
- `provenance.json`: the SHA-256 of every package file and pinned input, the release base and the source records.
