# gg → tt̄H class-D 3t1g boxes: independent physical-cut finite check and root cause of the first review's residuals

This package supplements the release of the 24 class-D closed-Higgs open-top boxes
([`../gg-closed-higgs-open-top-boxes`](../gg-closed-higgs-open-top-boxes/README.md), science commit `ae36ad8`, docs-only
`698eb5c`). It is a separate scientific result for the eight **3t1g** graphs only.

**Pre-registered outcome first.** The calculation was run under a protocol and gate set frozen before any comparison
with the release (§5). **By that protocol it FAILED in all 8 computed cells** (4 direct graphs × 2 events): 3 of the
12 frozen gates fail in each cell at 1 TeV and 6 of 12 at 500 GeV. **The original classifier says UNRESOLVED for all 16
event-graph combinations.** The 16 are the 8 cells counted twice, because each directed graph's orientation partner is a
copy of the same calculation (§2) and inherits its status. Everything that passes below is **post hoc**:

- a six-condition rule applied after the freeze;
- a 192-task follow-up at higher order, run after unblinding (§5, §6);
- the agreement with the release (§4).

None of these replaces the strict result.

With that understood, the package provides:

1. a finite reference for all eight directed graphs at both released events.
   - It is **independent of the release**: no shared code, fixture value, Passarino–Veltman reduction, OneLOop or
     COLLIER.
   - It uses **the same analytic formulation as the first independent review**: Born projector, colour overlaps,
     bridge tensor, Feynman parametrisation and the φ/ψ kernels (§9).
   - The physical t t̄ cut is checked by a Cutkosky integral that shares those formulas.
2. the root cause of the first independent review's 3t1g residuals. The release recorded that its D4813 ε⁰ value at
   1 TeV differed from the review's scaled table by 6.4538 × (review error + release allowance), and by the same 6.4538
   (to five digits) × the review error alone.

**The 24-box release is unchanged.** Its central values and allowances stand. Against this reference, every 3t1g ε⁻¹
and ε⁰ field of the release lies inside the release's own allowance (§4). That statement rests on 8 independent
calculations, i.e. 32 real numbers (4 graphs × 2 events × 2 orders × 2 components); the rest are copies or exact
transports (§4).

- **At 1 TeV** this reference's frozen allowance is at most 1.2 % of the release allowance.
- **At 500 GeV** its frozen allowance is larger than the differences it is compared with, so the 500 GeV agreement
  rests on convergence data rather than on that allowance (§4).

The historical D4813 exception stays recorded in the release exactly as it was observed.

**Scope.** The check covers the eight 3t1g graphs only. It gives no support for the other 16 published boxes, for ε¹,
for sums over graphs or for a physical total.

**Follow-up replay status:** the 192-task post-protocol follow-up was computed once for the release (commit
`a78e039`). It was then replayed once, by the release agent, from a clean `git archive` of that commit with a fresh
GCC build, and all 2328 compared values agree **bitwise** with the shipped fixtures (§12). No third party has replayed
it.

```
python -B verify.py               # 942 checks incl. 24 negative controls; rebuilds results.json bitwise (~3 s, standard library only)
python -B verify.py --quick       # without the negative controls
python -B replay.py --out-dir OUT --set quick                # opt-in fresh GCC build + 8 tasks; 10 values from 7 of them vs frozen values (~1 min)
python -B replay.py --out-dir OUT --set original,rootcause   # the whole pre-registered campaign, both events (~10–15 min)
python -B replay.py --out-dir OUT --set followup             # the post-protocol follow-up, both events (~45 min on two workers)
```

`verify.py` needs only Python ≥ 3.10. `replay.py` needs `g++` with libquadmath (`__float128`; tested with GCC 15.2),
Python with `mpmath` (C++ and mpmath sets) and `numpy` (`rootcause`). `OUT` must be new or empty and outside the
package; a retry never overwrites earlier output, package inputs or any existing file. At most two single-threaded
worker processes run; OMP/OpenBLAS/MKL/numexpr are pinned to one thread. Physics goes to `OUT/physics`, timings to
`OUT/timing` (never mixed), comparisons to `OUT/compare`.

## 1. Scope

- **Graphs:** the eight directed Class-D 3t1g graphs D4813/D4836, D4819/D4842, D4794/D4838 and D4800/D4846. There are
  four direct calculations; each partner is the same graph with the closed top loop reversed (§2). No other family,
  no sum over graphs and no physical total is computed or claimed.
- **Events:** the two released events. *authors1TeV* has √s = 1 TeV with the binary64 m_t = 175.00000000000017 GeV;
  *archived* has √s = 500 GeV with the binary64 of m_t = 173.3 GeV.
- **Observable:** the same as the release: [2Re, 2Im] of 2⟨B|M₂⟩ for one directed graph, in GeV⁻². The setup is bare
  HV, n_h¹ n_l⁰, Feynman gauge and opposite-beam polarisation references. All 16 helicities and the colour Gram
  metric are summed, not averaged; g_s = y_t = 1.
- **Orders and conventions:** ε⁻² (exactly 0 for 3t1g), ε⁻¹ and ε⁰. Each is given for the raw and exp measure
  (exp = e^{2γ_E ε} raw), at μ = m_t and at μ² = 1 GeV², which makes four combinations per order. ε¹ is not
  computed or claimed.
- **F3:** the closed-top form-factor coefficient F3 is an unused placeholder that the C++ sets to 0. The package makes
  no F3 claim; F3 cannot enter at these orders.

## 2. Selection, open-top order and orientation

`src/inputs.py: directed_pairs()` re-derives the selection from public inputs. It uses the labelled native census
(`benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz`) and the Class-A partition script. For each pair
it checks all of the following, and all checks pass (`results.json → selection`):

- the two IDs share the H placement (g1H or g2H);
- the open-top edges are identical;
- the open-top order t(p3) → … → t̄(p4) matches `ord`:
  - ord 1 is q → g;
  - ord 2 is g → q;
- the closed top loop of the partner is the exact reversal of the direct graph's loop, and is not self-reversed.

The partner value is a **copy** of its direct calculation. A copy is accepted only with this fixture evidence plus
Furry equality of the closed-top form factor. The closed-top Furry difference is exactly 0, but the C++ evaluates both
loop orientations algebraically at the same nodes. It therefore shows that the code uses the reversal identity; it is
not an independent numerical check. If either piece of evidence is missing, the partner is marked `COPY_REFUSED`
instead of inheriting a status; the negative controls test this.

## 3. Values and units

`results.json → values[event][graph]` gives, for all eight graphs, both events and all four combinations, the signed
`[2Re, 2Im]` of ε⁻² (`"0"` exactly), ε⁻¹ and ε⁰ in GeV⁻², as 36-significant-digit strings of the float128 anchor
(Method B at N = 128). Some ε⁰ values in the raw, μ = m_t combination:

| event | graph | 2Re ε⁰ | 2Im ε⁰ |
|---|---|---|---|
| 1 TeV | D4813 = D4836 | 3.34027819865525770e-9 | 5.20871351352688107e-9 |
| 1 TeV | D4819 = D4842 | 8.19603891385006299e-9 | 9.74677369854238883e-9 |
| 1 TeV | D4794 = D4838 | 6.28104022373389974e-8 | 2.61283979696782530e-8 |
| 1 TeV | D4800 = D4846 | 2.32604644363172581e-8 | 3.61263271307963229e-8 |
| 500 GeV | D4813 = D4836 | 4.26261780518033075e-7 | −1.43105226783511601e-7 |
| 500 GeV | D4819 = D4842 | 5.40352475332327524e-7 | −2.51201668090289450e-7 |
| 500 GeV | D4794 = D4838 | 7.71577266607148892e-7 | −3.90356691951022289e-7 |
| 500 GeV | D4800 = D4846 | 7.13284760261382587e-7 | −2.84050257025667716e-7 |

**Structure:** the closed-top triangle form factor is F(ε) = F0 + F1 ε + F2 ε², and the open-top box is J = J₋₁/ε + J₀
with J₋₂ = 0. This gives:

- M₋₁ = F0 J₋₁;
- M₀ = F0 J₀ + F1 J₋₁.

`split_raw_mu_mt` stores each piece, and `verify.py` checks the identities to 1e-33. The F1 J₋₁ term is 35–41 % of
|ε⁰| at 1 TeV and 19–24 % at 500 GeV.

**Transports:** since M₋₂ = 0, M₋₁ is the same in all four combinations, and M₀' = M₀ + a M₋₁. The coefficient a is
recomputed with 60-digit decimals:

- exp: a = 2γ_E;
- μ² = 1: a = 2 ln(1 GeV²/m_t²), with m_t the event's binary64 value;
- exp at μ² = 1: the sum of the two.

The direct μ² = 1 C++ run agrees with the transport to ≤ 1.1e-32 relative at N = 192 and 256 (§6).

## 4. Uncertainty model and agreement with the release

Three different quantities are reported. None of them is a Gaussian standard deviation.

1. **Fixed-chart allowance** (`uncertainty[...].fixed_chart_allowance`). This is the pre-registered conservative rule,
   frozen before any comparison: a componentwise linear sum of the quadrature, contour, Method-A, float128-vs-mpmath
   and form-factor differences at ε⁰, transported to the other combinations with |a| × the ε⁻¹ term. Relative to
   |ε⁰| (raw, μ = m_t):
   - 1 TeV: 2.16–2.93e-16;
   - 500 GeV: 1.05–1.45e-11.

   It is dominated by the squeezed contours at N = 96, which §6 shows to be unconverged quadrature, not a property of
   the integral.

   The post-protocol estimate of the same components at N = 256 is 9e-21 to 4.6e-20. It is in turn dominated by the
   C++/mpmath difference, which §7 traces to a binary64 defect in the mpmath cross-check. The pre-registered allowance
   is therefore conservative, cell by cell, by a factor 6.4e3 to 2.4e4 at 1 TeV and 6e8 to 1.6e9 at 500 GeV. It is kept unchanged
   because it was frozen first.
2. **Chart sensitivity** (`chart_sensitivity_raw_mu_mt_eps0`). This is how much ε⁰ moves when the binary64 kinematics
   are read in a different way:
   - p_H = p1 + p2 − p3 − p4 (`p5_conserved`);
   - exact decimal parsing;
   - at 1 TeV, also m_t = 175 exactly.

   The shift is 2.5–4.8e-15 relative at 1 TeV and 6.4–6.6e-15 at 500 GeV.
   - At 1 TeV that is 10 to 20 times the fixed-chart allowance (cell by cell, in moduli).
   - At 500 GeV it is 1,600 to 2,300 times below it.

   These are differences between physically distinct inputs (the binary64 event is not exactly on shell),
   not errors. The release used `p5_conserved` with the binary64 m_t at 1 TeV, but the exact decimal 173.3 at 500 GeV.
3. **Release agreement** (`release_comparison`). For each 2Re/2Im field this is |release − new| divided by the
   **release allowance alone** (`ratio_release_only`), and also by release allowance + new allowance
   (`ratio_combined_linear`).

   | event | ε⁰ fields | worst ratio, release allowance alone | worst ratio, combined (linear) |
   |---|---|---|---|
   | 1 TeV | 64 | 0.36544 (D4794 raw μ=m_t 2Re) | 0.36544 |
   | 500 GeV | 64 | 0.19254 (D4838 raw μ=m_t 2Im) | 0.15334 (D4819 raw μ²=1 2Im) |

   **All 128 ε⁰ fields are within the release allowance alone**, and so are all 128 ε⁻¹ fields (worst 0.272 and
   0.233). The 128 ε⁻² fields are exact zeros on both sides and are not part of this claim.

   **What this rests on.** There are 256 compared fields, but only 8 independent calculations (4 direct graphs × 2
   events) behind them, i.e. 32 independently computed real numbers (× 2 orders × 2 components):
   - the four partners are copies of their direct graphs (§2);
   - ε⁻¹ is one and the same number in all four scale and measure choices;
   - ε⁰ in three of the four choices is an exact transport of the raw μ = m_t value (§3).

   **What the two events' agreement rests on.**
   - At 1 TeV this reference's frozen allowance is at most 1.2 % of the release allowance in all 64 ε⁰ fields, so
     the ratios above are essentially |release − new| / release allowance.
   - At 500 GeV this reference's frozen allowance (1.05–1.45e-11 relative) is 12 to 26 times the raw μ = m_t
     differences it is compared with (moduli). It exceeds the release allowance in 28 of 64 ε⁰ fields, by up to
     4.36 times. The 500 GeV statement therefore rests on convergence data, not on that allowance:
     - the frozen N96 → N128 step is ≤ 1.35e-18;
     - frozen Method A at N128 agrees to ≤ 7e-24;
     - the post-protocol N128 vs N256 difference is 2.0–5.1e-24 and the squeezed contours converge (§6). These runs
       were computed once and replayed from a clean archive as stated at the top.

   Complex relative differences between release and new values at raw μ = m_t ε⁰, 1 TeV:

   | graph | relative difference |
   |---|---|
   | D4813 | about 1e-14 (8.88e-15 on the fixture chart, 1.10e-14 on the release's momentum chart) |
   | D4819 | about 3e-15 (2.8e-15 on the fixture chart, 2.7e-15 on the release's chart) |
   | D4794 | 6.24e-10 |
   | D4800 | 6.33e-9 |

   At 500 GeV they are 4.5e-13 to 1.07e-12.

   **Reading convention.** `results.json` reads every release float as its shortest round-trip decimal (Python
   `repr`), so it stores 0.3654395969, 0.1925426993, 8.877810462e-15 and 2.777702026e-15. Reading the release
   floats as their exact binary64 values instead gives 0.365439559469, 0.192541763809, 8.882139611e-15 and
   2.793208783e-15. Only the digits common to both readings are quoted above; the verifier checks them to that
   precision. D4813 and D4819 are of the size of the input-reading (chart) ambiguity, 2.5–4.8e-15 (item 2), so only
   "about 1e-14" and "about 3e-15" are meaningful. The release's own allowance is set by the release's methods; this package
   does not re-grade it.

## 5. The original gates, and how they are disposed of

The private investigation froze twelve gates and a classifier before comparing with the release (protocol sha256
`e92cf2ce…`, frozen predictions `f2b27d6b…`; both are in `fixtures/investigation`). `build.py` recounts every gate from
the stored measurements, not from the stored booleans, and the recount matches the frozen booleans.

**Strict, pre-registered disposition: FAILED in all 8 cells.**

- 1 TeV: 3 gates fail per direct graph:
  - deformation spread `contour_invariance < 1e-22`;
  - `cpp128_vs_mp50 < 1e-25` (mpmath was run at N = 80);
  - off-shell Ward/reference shift `< 1e-25`.
- 500 GeV: 6 gates fail per direct graph: the three above plus
  - N96→128 convergence `< 1e-24`;
  - conjugate sheet `< 1e-22`;
  - direct scale `< 1e-22`.
- The original classifier therefore says **UNRESOLVED** for every cell, and each partner inherits UNRESOLVED.

**Post-hoc six-condition rule.** The investigation's post-comparison audit applied this rule after the freeze: the
fixed-chart allowance, B vs A, Cutkosky, analytic ε⁻¹, Furry and evanescent. It passes everywhere. It was **not**
pre-registered and is reported only as what it is.

**Post-protocol follow-up** (this package, unblinded and **not pre-registered**). The pre-registered thresholds were
re-applied to runs at higher order:

- N = 160/192/256;
- both squeezed contours at N = 128/192/256;
- all other contours and Method A at a common N;
- conjugate sheet and direct μ² = 1 at matched N;
- the reference shift and Cutkosky on the exact on-shell chart;
- mpmath at the C++ order N = 128.

**Every re-thresholded gate passes at both events except one**, C++ vs the shipped mpmath module at matched
N = 128. §7 traces that failure to a binary64 defect in the mpmath module. The verifier requires exactly this
disposition.

The convergence and contour gates were re-pointed to N = 192/256. **The published values are the N = 128 anchor**, and
at 500 GeV that anchor itself does not pass the pre-registered 1e-24 convergence gate:
- it is 2.0–5.1e-24 from N = 256, a miss by a factor 2 to 5;
- its squeezed contours at N = 128 are still 1.7–2.5e-15 off.

Both are immaterial in size: at least 1e11 below the differences with the release.

## 6. Follow-up results (post-protocol)

All values below are relative to |ε⁰|, raw μ = m_t (`results.json → followup`).

| check | 1 TeV | 500 GeV |
|---|---|---|
| B: N128 vs N256 | 0.6–2.2e-32 | 2.0–5.1e-24 |
| B: N192 vs N256 | ≤ 9.7e-33 | ≤ 5.4e-33 |
| squeezed η_u = 0.4, same N: N96 (frozen) / N128 / N192 / N256 | 2.2–2.9e-16 / 1.0–1.3e-21 / ≤ 2.4e-32 / ≤ 4.2e-33 | 1.05–1.45e-11 / 1.7–2.5e-15 / 4.8–8.0e-23 / ≤ 6.8e-30 |
| squeezed η_w = 0.4 at N256 | ≤ 4.3e-33 | ≤ 1.03e-28 |
| η_w 1.3, η_u 1.2, shifted contour at N192 | ≤ 5.5e-33 | ≤ 1.4e-31 |
| Method A vs B, same N (192, 256) | ≤ 8.8e-33 | ≤ 3.1e-32 |
| conjugate sheet (+i0): 2Re invariance, 2Im sign flip at N192/256 | 0 (to 2.5e-34) | 0 |
| direct μ² = 1 vs transport, N192/256 | ≤ 4.1e-33 | ≤ 1.1e-32 |
| reference shift r → (other) on the **fixture** chart | 3.3e-17 – 6.6e-16 | 2.0e-18 – 1.1e-17 |
| reference shift on the **exact on-shell** chart | ≤ 1.3e-33 | ≤ 3.4e-34 |
| Cutkosky 2Im (Method C, N128) vs B on the exact on-shell chart | ≤ 3.5e-32 | ≤ 8.2e-32 |
| Cutkosky 2Im vs anchor on the fixture chart | 1.6e-17 – 5.9e-16 | 5.4e-16 – 2.0e-15 |
| mpmath dps50 N128 (shipped frozen module) vs C++ float128 N128 | 1.06–4.56e-20 | 0.93–1.73e-20 |
| mpmath dps50 N128, corrected module (§7) vs C++ float128 N128 | ε⁰ 1.7e-32 – 2.1e-30; J₀ 3.6–8.8e-33 | ε⁰ 1.3–1.6e-32; J₀ 6.8–9.0e-33 |

What these results show:

- **Squeezed-contour failures.** At N = 96 the squeezed contours were unconverged quadrature. They converge
  geometrically with N to the nominal value, at a constant 0.167 decades per node at 1 TeV and 0.117–0.118 at 500 GeV
  (η_u = 0.4, N96 → 128 → 192). So so the pre-registered "deformation spread" failure was a resolution
  failure, not contour dependence of the integral.
- **500 GeV convergence and controls.** The N96→128 convergence gate failed at 500 GeV because the 500 GeV anchor
  converges more slowly. N128 is 2–5e-24 from N256, still 13 orders below the allowance. The 500 GeV sheet and scale
  controls were N96 runs compared with the N128 anchor (difference 1.2e-18 to 2.1e-18, the N96→128 step); at matched N they agree to rounding.
- **Exact conjugation.** The conjugate-sheet run is the exact complex conjugate, bitwise or to one ulp. Like Furry,
  this shows a symmetry of the code; it is not an independent numerical check.
- **Reference shift and Cutkosky.** On the fixture chart the reference shift and the Cutkosky 2Im differ at 1e-17 to
  2e-15. On the exact on-shell chart both agree to 1e-32. The fixture-chart differences are therefore off-shellness of
  the binary64 external states (Ward identities hold only on shell), not an error of the integrator. They stay below
  the chart sensitivity (§4) and are a property of the input, not of these values.

**Scope of these statements:**

- They hold for this discontinuity sign (−i0, physical sheet).
- They hold for the event's binary64 m_t (the m_t + 1 % control only shows the expected sensitivity).
- They hold for the opposite-beam polarisation reference: the reference shift tests gauge independence only on the
  exact on-shell chart.
- They hold for the binary64-rounded external states as given (the fixture chart).

## 7. C++ vs mpmath at the 1e-20 level: a binary64 defect in the mpmath cross-check

`src/box3t1g_mp50.py` is the investigation's Python/mpmath (dps 50) reimplementation of Method B, a line-by-line
transliteration of the same algorithm and contour. At the same order N = 128 it differs from the C++ float128 value
by 1.06–4.56e-20 (1 TeV) and 0.93–1.73e-20 (500 GeV). That failed the pre-registered and the re-thresholded 1e-25
gate (§5).

**Where it sits.** F0, F1 and J₋₁ agree to ≤ 5e-30, so the difference is entirely in the box finite part J₀.

**It is not a convergence effect.**
- At 1 TeV the ratio of the difference at N80 to that at N128 is 1.028, 1.017, 1.0015 and 0.969 (D4813, D4819,
  D4794, D4800); it does not shrink with N.
- At 500 GeV the frozen N80 comparison was 5.45–7.25e-16, dominated by mpmath's own N80 quadrature. There the
  pre-registered N80-vs-N128 order mismatch did inflate the gate failure, but at matched N128 the 1e-20 difference
  remains.
- It is not C++ rounding: at 1 TeV, float64/float80/float128 at N96 give 4e-15/5e-18/1e-32 against the anchor.
- It is not C++ quadrature: C++ N128 vs N256 is ≤ 2.2e-32 at 1 TeV and ≤ 5.1e-24 at 500 GeV, and Methods A and B
  agree to ≤ 3.1e-32 at N256.

**Cause (post-protocol, found by an adversarial recheck and reproduced here).** In `eval_phi_psi` of the mpmath module
the Taylor coefficients of the small-|z| branch are built with Python int/int division (lines 578–582, for example
`sgn * mp1 / (m + 2)`). Those coefficients are therefore binary64 numbers, with relative errors up to ~1e-16, inside a
50-digit calculation. The C++ builds the same coefficients in the working precision (`R(...)`). The same five lines
are in the frozen investigation copy.

`src/box3t1g_mp50_taylorfix.py` is the module with only these five lines evaluated in mpmath; the verifier checks that
it differs from the frozen module in nothing else. Run at N = 128 for all 8 cells (`replay.py --set mp50fix`, fixture
`fixtures/followup/mp50-taylorfix-N128.json.gz`), it agrees with the C++ float128 anchor to:

| event | ε⁰ (M₀) | J₀ | ε⁻¹ |
|---|---|---|---|
| 1 TeV | 1.7e-32 – 2.1e-30 | 3.6–8.8e-33 | 1.3e-32 – 1.4e-30 |
| 500 GeV | 1.3–1.6e-32 | 6.8–9.0e-33 | 7.0–8.5e-33 |

The two largest values (D4813 and D4819 at 1 TeV, about 2e-30) come from the closed-top form factor: the mpmath
module computes it with 72 Gauss–Legendre nodes, the C++ with 100. The box itself (J₀) agrees to ≤ 9e-33 everywhere.

The D4813 point at 1 TeV and N = 48 was also rerun against the frozen C++ N48 value. The shipped module is 4.0e-20
from it; the corrected module is 1.98e-30. Both numbers are as the recheck reported.

The corrected run took 352 s elapsed on two workers (686 s summed wall, 673 s CPU).

So the C++ anchor was right, and the defect was in the cross-check. The frozen module and its frozen and follow-up
results are kept unchanged as the record. The pre-registered and re-thresholded gates it failed stay failed (§5); the
corrected comparison is a post-protocol addition.

**Size.** Even before the correction the difference was a factor 6.4e3 to 2.4e4 below each cell's fixed-chart
allowance at 1 TeV (4.7e3 against the smallest allowance, 2.16e-16; componentwise down to 1.5e3), and 6e8 to 1.6e9
below at 500 GeV. No value or allowance depends on it. It is still a component of the post-protocol estimate of §4,
which is computed from the frozen module and therefore overstated.

## 8. Root cause of the first review's 3t1g residuals

The first independent review computed 3t1g with its own float64 Python integrator. This package ships it verbatim
(`src/first_review/box_integrator.py`) together with its numerator extraction. The scaled table compared the value
at N = 112, η = 1.0 with N = 88 at **η = 0.6**, and quoted |N112 − N88| as the error. `replay.py --set rootcause`
re-runs that code against the new float128 anchor (`fixtures/rootcause/rootcause.json`, `results.json → root_cause`).

**Replay of the review table.** All eight N112 table entries are reproduced bitwise. The quoted errors are reproduced
to 1 ulp; D4813's is 1.6353213701107118e-15 against the published …116e-15.

The split below is established for **2Re**. The last-node term carries no 2Im, and the 2Im error is discussed at the
end of the list.

**At 1 TeV, two contributions add:**

1. **A last-node artefact.**
   - The reviewer's code integrates the [wb_crit, 1] interval on real u. At its last Gauss–Legendre node, next to the
     smooth endpoint w = 1 − wb → 0, the u-quadratic coefficient c2 = w² s_tt → 0.
   - The recursion I1 → I2 → I3 of `int_um_inv_quad_01` divides by c2 three times, so I3 there is ~1e25–1e32 instead
     of its true scale 1/(4 m_t²) ≈ 8.2e-6.
   - The cubic finite-difference coefficient p3 of the float64 numerator fit (`poly_coeffs_deg3`) stays at float64
     noise instead of scaling like w³: at that node |p3|/w³ = 4.5e28, against 1.5e8 at an interior node. The
     product is a spurious cubic contribution.
   - This single node's term carries the following share of the 2Re error:

     | graph | N64 | N88 | N112 | N144 | N176 |
     |---|---|---|---|---|---|
     | D4813 | 0.66 % | 66.2 % | 86.0 % | 100.2 % | 100.02 % |
     | D4819 | 0.28 % | −138 % | 102.7 % | 99.9 % | 100.09 % |
     | D4794 | 0.005 % | −5.5 % | −112 % | 95.9 % | 99.8 % |
     | D4800 | 0.08 % | −14616 % | 111.6 % | 101.1 % | 100.005 % |

     A share outside [0, 100 %] means that the last-node term and the residual have opposite signs, or that the total
     error happens to be near zero (D4800 at N88).

     At the review's own N = 112 the shares are 86.0 %, 102.7 %, −112.2 % and 111.6 % (D4813, D4819, D4794, D4800).
     The 95.9–101.1 % range holds at N = 144 and 176, which the review never ran. The residual is the remainder by
     construction.

   - The artefact grows with N instead of converging. For D4813 the error is 1.06e-14 at N112 and −3.6e-13 at N144.
2. **A smooth N⁻³ pinch residual.**
   - It is what remains after the last-node term: the pinch error of the cluster map at the square-root pinch wb_crit,
     plus, at 1 TeV, the unmapped exterior discriminant root wb_ext inside (wb_crit, 1). Its log–log slope from N88 to N176 is −2.7 to −3.3. For D4813 it is
     1.47e-15 at N112, i.e. 14 % of the N112 error.
   - At 500 GeV there is no exterior root inside the interval. The last-node share at N112 is < 0.12 %, and the whole
     **2Re** error (0.8–1.2e-12 at N112) is this residual. The 2Im error at 500 GeV is 3–8 % of the N112 error, is
     not a power law and changes sign with N; for D4813 it is 2.4e-14 at N112, −1.8e-15 at N144 and −6.2e-14 at N176.

**Why the review missed it.** The η (contour-height) variation cannot see this: the [wb_crit, 1] interval is
integrated on real u, so η = 0.6 and η = 1.0 share the identical corrupted node. η = 0.6 and η = 1.0 differ by −1.0e-22 at N112 for D4813, against
an error of 1.06e-14. The quoted |N112 − N88| therefore compared two values that each carried a different,
N-dependent last-node error plus the residual. That error estimate has no reason to bound the error, and for D4813 it
did not.

**The release's D4813 exception.** The release's |release − review| = 1.0554e-14 GeV⁻².

- The ratio of moduli |new − review| / |release − review| is 1.0000000001. This holds under either reading of the
  release floats: the shortest-decimal reading gives 1.000000000068 and exact binary64 gives 1.000000000052.
- As complex vectors the two differences differ by |release − new| / |release − review| = 5.2e-9. The release and new
  values agree to 8.88e-15 relative, so the whole difference is the review's error.
- In units of the quoted error this is 6.453812, and 6.453804 when the release allowance is added (the release's
  `over_combined`). These digits do not depend on the reading convention. The review's blind-frozen 3t1g values (a separate
reviewer run) differ from the new anchor by 1.8e-7 to 2.7e-6 relative.

**How complete the accounting is.** For D4813 at N112, the last node carries 86.0 % of the error and the N⁻³ residual
the rest. At N ≥ 144 the last node carries 95.9–101.1 % for every graph. We call this a *near-complete accounting*, not a
literal 100 %. The private 02 milestone's "100.000 %" wording is not reproduced (§11).

## 9. Methods and shared inputs

**The three methods:**

- **B** (the anchor): complex wb contour with exact analytic subtraction of the wb → 0 endpoint, and complex u
  contours around the u pinch. Float64, float80 and float128 come from the same template.
- **A**: real wb with a pinch-desingularised u path (sinh-mapped rays around the pinch). It is a different contour
  topology and quadrature, but shares the numerator, form factor and kernels φ/ψ.
- **C**: the Cutkosky on-shell t t̄ discontinuity. It gives 2Im only, by a separate integral over the cut.

**Inputs shared by all three:**

- the public event bytes;
- the labelled census;
- the numerator algebra and polarisation sums;
- the closed-top triangle form factor (Gauss–Legendre, N = 100);
- the colour weights 1/18 and 5/9.

No Passarino–Veltman reduction, OneLOop or COLLIER is used, and the release's code is not imported.

**The mpmath implementation** shares the algorithm but not the code, and computes its triangle with its own n_gl = 72.

**Independence.**
- *From the release:* complete. No code, fixture value, PV reduction, OneLOop or COLLIER is shared. The common inputs
  are the two event files, the labelled census, the Class-A classifier and the conventions.
- *From the first review:* the numbers are independent, but the formulation is not. The review's integrator is used
  only to diagnose (§8), and its numbers enter no value here. However, this reference uses the same analytic set-up:
  - Born projector;
  - colour overlaps 1/18 and 5/9;
  - bridge tensor and phase;
  - Feynman parametrisation;
  - the φ/ψ kernels.
- *Internally:* Methods A, B, C and the mpmath module share the numerator, kernel and form-factor formulas, and the
  mpmath module is a line-by-line transliteration of Method B. The agreement rests on 8 independent calculations; the
  partners are copies.

## 10. Mutations and negative controls

- **ζ₂/2 is blind.** ζ₂/2 enters only F2, which multiplies J₋₂ = 0. Mutating the ζ₂/2 coefficient cannot change any
  order computed here, so it cannot test anything. The verifier does not count it as a check. The pre-registered
  "flip ζ₂/2 sign" control (§11) is void for the same reason.
- **What the verifier counts.** It runs 918 named checks plus 24 negative controls (942; `--quick` runs the 918 named checks only, `--mpmath` adds 3 mpmath re-evaluations). Every named check compares a
  stored or recomputed quantity and can fail; three earlier tautologies (the ζ₂ statements, the m_t self-comparison
  and a bit-flip "control" that compared two digests) were replaced. Each control corrupts the in-memory results (or,
  for the bit flip, the bytes the manifest check reads) and must trip the named check given in `verify.py`, not only
  the bitwise rebuild.
- **Sensitive mutations** (all caught by named checks, not only by the bitwise rebuild):
  - omit F1 J₋₁ from ε⁰ (shift > 10⁶ allowances);
  - label an exp value as raw;
  - plant an orientation error that preserves the pair and 8-graph sums;
  - swap ord 1 and ord 2, preserving the g1H sum;
  - use the wrong sheet;
  - give a nonzero ε⁻²;
  - flip gate metadata;
  - relax a pre-frozen bound;
  - relabel the classifier as solved;
  - hide the failed C++ vs frozen-mpmath gate;
  - understate the allowance;
  - remove the reversal evidence (the verifier reruns `build.partner_classification`, which must refuse the copy);
  - break Furry;
  - drop a graph;
  - promote a partner to a direct calculation;
  - overstate the root-cause share as 100 %;
  - round m_t (checked against the public event bytes);
  - flip one bit in a shipped file (the manifest check runs on the tampered bytes);
  - set all per-field allowances to 1e-40;
  - alter a root-cause share (D4794);
  - zero the 500 GeV root-cause numbers;
  - relabel a residual slope as −4;
  - rewrite the N128-vs-N256 anchor numbers to 1e-2;
  - shift a graph consistently by 1e-13 relative, below the release allowance (caught against the frozen anchor).

## 11. Discrepancies found in the private record (documented, not corrected)

- The private 02 milestone states a "100.000 %" root-cause accounting. The replay gives 86.0 % (last node) for D4813
  at N112, with the N⁻³ residual making up the rest (§8).
- The protocol's Furry rule mentions F3, but the code sets F3 = 0 (§1). The Furry "check" is an algebraic identity
  (difference exactly 0).
- The pre-registered precision gate compared mpmath at N80 with C++ at N128.
  - At 1 TeV the mismatch was not the reason for the failure: the matched-N128 difference is the same size.
  - At 500 GeV the mismatch inflated the difference from ~1e-20 to 5.45–7.25e-16.
  - At matched N the gate still fails at both events (§7).
- The shipped verbatim post-comparison audit (`fixtures/investigation/results/post_comparison_audit.json.gz`) has
  wrong labels. It gives the comparison with the release the verdict `CONFIRMED_WITHIN_BUDGET` for all 16 event-graph
  combinations (its log prints the label 8 times). It also gives 14 of the comparisons with the first review the
  verdict `TENSION_OR_INTERMEDIATE`.
  - The frozen protocol's `verdict_rules` grant `CONFIRMED_WITHIN_BUDGET` only to a cell that is
    `SOLVED_HIGH_PRECISION`. There are none: every cell is UNRESOLVED (§5), so the label is not valid under the
    protocol.
  - `TENSION_OR_INTERMEDIATE` is not defined in the protocol.
  - Both are post-hoc audit labels and do not override the strict result. The file is kept verbatim because it is
    hash-pinned evidence.
- **Contour default.** The protocol's nominal contour has t_split = min(0.35, 3 wb_crit), but the C++ code uses
  min(0.45, max(1.5 wb_crit, 3 wb_crit)). The two differ only where 3 wb_crit > 0.35, which is the g2H graphs
  (D4794, D4800) at 1 TeV: there t_split is 0.376 instead of 0.35. All contour variants agree to ≤ 1.4e-31 at N192
  (§6), so the value is unaffected; the deviation is listed because the protocol was frozen.
- **Void ζ₂ control.** The pre-registered control "wrong_gamma_c2_sign (flip ζ₂/2 sign): must produce O(1e-1..1)
  finite shift on ε⁰ via ε⁻¹ pole" cannot produce any shift, because J₋₂ = 0 for 3t1g (§10).
- The gate-diagnostic addendum JSON has no generating script in the record. It is shipped verbatim
  (`results.json → investigation_addendum_values`) and nothing here depends on it.
- The review's scaled table compared N88 at η = 0.6 with N112 at η = 1.0, not a pure N ladder.
- The release chart differs between events (§4.2).
- The investigation's logs and scripts are shipped with host paths and tokens replaced by placeholders such as
  `<EVIDENCE>` (`fixtures/investigation/PINS.json` gives original and shipped hashes). The protocol, frozen
  predictions, post audit, addendum and C++ source are verbatim.

## 12. Replays and costs

| set | what it does | stored reference | compared |
|---|---|---|---|
| `quick` | 8 tasks of the frozen campaign; 7 of them have frozen values (the triangle task `tri_pl1_mt_N80` has none and is exempt from coverage) | frozen predictions | 10 values, bitwise |
| `original` | the frozen campaign's C++ tasks (114 at 1 TeV, 108 at 500 GeV, plus cold/warm) and mpmath N80 jobs | frozen predictions | 296 values, bitwise |
| `rootcause` | the first-review replay | `fixtures/rootcause/rootcause.json` | 912 values, bitwise |
| `followup` | 2 × 96 tasks (92 C++ + 4 mpmath N128 per event) | `fixtures/followup/*.json.gz` | every physics field of every task, tolerance 1e-28 (bitwise expected) |
| `mp50fix` | post-protocol: the corrected mpmath module (§7), 8 cells at N128, no C++ build | `fixtures/followup/mp50-taylorfix-N128.json.gz` | M₀, M₋₁, F0, F1, J₀, J₋₁ of every cell, tolerance 1e-28 (bitwise expected); about 6 min on two workers |

**Follow-up replay:** the follow-up was computed once (two invocations, a deadline stop and a resume). It was replayed
once from a clean archive of `a78e039`, again in two invocations (the first stopped by a session time limit,
checkpoints kept, then `--resume`). Result: 2328 values from 192 tasks, all bitwise, none missing. Costs: about 1800 s
+ 554 s elapsed, and 4582 s summed per-task wall / 4485 s CPU (`costs.json → followup_replay_clean_archive`).

`followup` is labelled *computed only* if no reference is shipped. A set whose reference exists but that compares 0
values fails, and every expected key must be covered. `replay.py` keeps per-task atomic checkpoints. `--resume` reuses
only checkpoints with identical inputs, and `--max-minutes` stops cleanly with exit code 3.

`costs.json` (timings only, never in a physics file) records the following. The host is shared and heavily loaded
(load average 250–460), so walls are indicative.

- **Build:** a fresh GCC 15.2 `-O3` build takes 38–50 s.
- **Quick set:** 15 s for 8 tasks.
- **Frozen campaign:** 570 s elapsed on 2 workers (cold vs warm D4813 N96 within 3 %).
- **Follow-up:**
  - 192 tasks;
  - 2772 s elapsed in two invocations (one deadline stop and one resume);
  - 5424 s of summed per-task wall and 5214 s of CPU.
- **Single evaluations:**

  | evaluation | time |
  |---|---|
  | C++ float128 B, N128 | ≈ 10 s |
  | C++ float128 B, N256 | ≈ 35–45 s |
  | mpmath N128 | 90–150 s |
  | first-review float64 `integrate_3t1g`, N112 | 0.4 s |

## 13. Files

- `results.json`: rebuilt bitwise by `build.py`.
- `costs.json`: timings only.
- `MANIFEST.sha256`: hashes of every package file.
- `fixtures/investigation`: the private campaign's protocol, frozen predictions, audit, addendum, logs and scripts
  (hash-pinned).
- `fixtures/followup`: the follow-up physics.
- `fixtures/rootcause`: the first-review replay.
- `fixtures/first_review`: the review's closed-top triangle.
- `fixtures/release-pins.json`: hashes of the released files read here.
- `src`: the C++ source (verbatim, sha256 `ae14c2d3…`), the mpmath module, the inputs, tasks and campaign drivers,
  the root-cause diagnosis and the review's code.

Public inputs are read from this repository and hash-pinned:

- the 1 TeV event bytes in `benchmarks/gg-single-heavy-closed-higgs-vp/fixtures/replay-inputs.json.gz`;
- the 500 GeV event in `benchmarks/two-loop-complete-mixed-gg.json`;
- the labelled census;
- the Class-A partition script;
- the released Class-D files.
