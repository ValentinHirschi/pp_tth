# Direct positive-order scalar controls for the 500 GeV one-loop square

At the archived 500 GeV event, a Feynman-parameter calculation evaluated four physical boxes and five pentagons through ε² independently of the native transport. It checks nine gg master columns and the six q q̄ columns with exactly the same ordered masses and pair intervals. The raw scalar convention is `dᴰk/(iπᴰᐟ²)` with D = 4−2ε, propagators q²−m²+i0, and μ² = mₜ² = 1 in the scalar integrals. The dimensionful squared amplitude uses the published μ² = 1 GeV² projection, with HV external states, unaveraged spin and colour and five light flavours. [Finite-square release](../../ONE_LOOP_SQUARED.md) · [Numerical comparison and sensitivity tables](summary.json)

| gg column | q q̄ column | Lines | Frozen I⁽¹⁾ at 500 GeV | Frozen I⁽²⁾ at 500 GeV | Absolute difference from transport at ε¹ / ε² |
| ---: | ---: | ---: | --- | --- | --- |
| 38 | 22 | 4 | −0.1209318020 − 0.4217324005i | +0.3897905700 − 0.1503334205i | 2.30e−9 / 3.92e−9 |
| 41 | 24 | 4 | −0.0468261878 + 0.8081660825i | −0.3385655192 + 0.2569725424i | 2.84e−10 / 2.67e−9 |
| 44 | 26 | 4 | −0.0443287935 + 0.7780494926i | −0.2121538428 + 0.2030220869i | 1.22e−8 / 3.23e−8 |
| 45 | 27 | 4 | −0.6501110906 + 0.7923324607i | −1.0868576835 + 0.0864101909i | 1.15e−11 / 3.41e−10 |
| 70 | 31 | 5 | −0.0900003624 + 0.4008642429i | −0.3580980938 + 0.0928814701i | 1.89e−10 / 7.34e−10 |
| 71 | 32 | 5 | −0.0565195006 + 0.4459925334i | −0.3497809082 + 0.1228466241i | 2.60e−9 / 6.06e−9 |
| 72 | — | 5 | +0.2246681162 − 0.2350290762i | +0.5831786432 − 0.0947173984i | 3.35e−8 / 1.94e−7 |
| 74 | — | 5 | +0.2047228360 − 0.1975909644i | +0.4638887842 − 0.0532448319i | 2.04e−8 / 6.22e−8 |
| 75 | — | 5 | +0.0296924868 − 0.1596090773i | +0.2796235899 − 0.0928622852i | 6.14e−8 / 2.21e−7 |

At ε² the largest observed ratio of the complex difference to the sum of the transport's modelled error and the independent quadrature spread is 0.0301. At ε¹ this ratio reaches 1.78 for gg 72. OneLOop supplies an independent lower-order comparison at the same nominal 500 GeV event. Its maximum absolute differences at ε⁻², ε⁻¹ and ε⁰ are 4.99e−10, 1.86e−9 and 5.27e−9 respectively. These results measure agreement at the reported events. The numerical integrations use the binary64 chart recorded as exact rationals. The lower-order OneLOop calculation used the archived decimal chart.

## Frozen calculations and the D061 refinement

The first freeze at 02:46:53 UTC on 9 December 2026 contains six 500 GeV masters (38, 41, 44, 70, 71, 72) and 1 TeV controls for 38, 44 and 70. The second freeze at 03:14:13 UTC adds masters 45, 74 and 75 at 500 GeV. Each freeze preserves its primary coefficients, cross-method spreads, excluded coarse rules and byte digests of every numerical run. The first comparison began at 02:47:12. The extra three calculations started at 02:56:04, after comparison of the first six and before comparison of their own results. The final evaluator source dates from 01:55:27. Across the 40 original integration records, 36 use `evaluator_sha256_at_start` and four use the older `evaluator_sha256`. Reading both fields gives four distinct digests with 28, 7, 4 and 1 records. The independent review groups the four older records together under a missing start field. [First original snapshot](freeze-1.json) · [Second original snapshot](freeze-2.json)

At 02:55:36 UTC the original campaign finished an additional gg 72 evaluation at ten times the per-pinched-sector budget. Its ε¹ value (+0.2246681118 − 0.2350290415i) is 5.37e−9 from both the 500 GeV transport and the independently accepted native D061 scalar. Its ε² value (+0.5831787855 − 0.0947172307i) is 2.72e−8 from the transport. The frozen ε¹ is 3.35e−8 from D061 (1.85 times its quadrature spread). The refined ε¹ is 8.2 times the transport error from D061. There was one high-budget deformation for this refinement. D061 supplies ε⁻² through ε¹ only. The table and all quoted selections use the original gg 72 freeze. A separate gg 38 rerun with the final evaluator differs from the first primary by 2.48e−9 at ε² and also remains outside both freezes. [D061 record](../../benchmarks/native-gg-first-pentagon-refinement.json) · [Original and post-freeze records](records.json.gz)

At the published 1 TeV event the comparison uses Laurent coefficients obtained by fitting the eight finite-ε AMFlow samples of Buccioni, Kreer, Liu and Tancredi. The direct integrations for gg 38, 44 and 70 differ at ε² by 2.44e−9, 1.06e−10 and 2.59e−10 respectively. For the second box, this difference is 3.91 times its two-rule spread. The 1 TeV files also supply the boundary of the distinct 500 GeV transport. The direct integrations at each event use only its masses, external intervals and chart. [Published finite-ε source](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow) · [Conditioned 1 TeV table](../fixtures/squared_masters_gg_1tev.json.gz)

A third integration developed for the independent review uses the Cheng–Wu projective constraint x₂+x₃=1 and a hypergeometric connection formula to integrate out two Feynman parameters analytically. The physical continuation produces an explicit exp(2πiε) term. Two real Gauss–Legendre grids and Cauchy circles (64 nodes, 24 regulator samples, radius 0.10 and 96 nodes, 32 samples, radius 0.07) supply the remaining coefficients without sector decomposition or contour deformation. The ε² differences from transport at 500 GeV are 1.10e−11 (gg 41), 2.31e−12 (44) and 8.32e−13 (45). At 1 TeV gg 44 differs from the conditioned published value by 8.64e−13. Five of the 25 pentagon pinches use these three box geometries and 23 have counterparts in the gg bank. The D+2 pentagon terms use the original integrations. [Independent box calculation](independent_boxes.py) · [Original complex results and convergence record](independent-boxes.json) · [Other independent review receipts](review.json.gz)

The full box/pentagon master lists give the following ordered correspondences. q q̄ columns 20–32 map respectively to gg 36, 37, 38, 39, 41, 42, 44, 45, 48, 53, 58, 70 and 71. The six shared evaluations in the table are a subset. All 13 pairs have identical symbolic masses and intervals, and equal complex transported ε¹ and ε² at binary64 precision. The largest lower-order difference is 7.27e−33. The two pairs q q̄ 29/30 with gg 53/58 complete the original routing list. [Routing and error checks](review_checks.py)

## Which directions the finite square tests

The 47 native projector exports comprise a baseline and real ε¹ perturbations of +0.001 to each of 46 gg and 13 q q̄ box/pentagon columns, with channels paired where possible. The baseline reproduces the published amplitudes for all 16 helicities. The perturbations leave all three orders ε⁻² through ε⁰ intact. The packet stores both positive orders for every perturbed helicity, scheme and colour component, plus the hashes of all 188 channel inputs and outputs. From their changes the replay obtains the native weight coefficients c₀ and c₁. A change to I⁽²⁾ induces δM₂ = c₀ δI⁽²⁾. A change to I⁽¹⁾ induces both δM₁ = c₀ δI⁽¹⁾ and δM₂ = c₁ δI⁽¹⁾. The finite variation is 2 Re[⟨M₋₂|δM₂⟩ + ⟨M₋₁|δM₁⟩] in the channel colour metric, summed over helicities. The replay also inserts all nine replacements into the amplitude vectors simultaneously and contracts their finite variation. [Native sensitivity packet](sensitivity-exports.json.gz) · [Colour and helicity contractions](sensitivity.py)

| Renormalized result | gg | q q̄ |
| --- | ---: | ---: |
| Sum of 46 / 13 measured ε² directions, ∑ⱼ ‖∇ⱼT‖ σⱼ, GeV⁻² | 1.03172056e−6 | 2.42578561e−8 |
| Part covered by the independent 9 / 6 columns, GeV⁻² | 1.01129097e−6 | 2.40123319e−8 |
| Fraction of **that box/pentagon ε² sum** | **98.01985%** | **98.98786%** |
| Born double pole times the master error of the ε² interference, GeV⁻² | 1.03282375e−6 | 2.42862049e−8 |
| Same numerator as a fraction of this Born-pole term | 97.91515% | 98.87231% |
| Same numerator as a fraction of the *entire* finite-error model | 97.55455% | 98.75054% |
| Signed shift from replacing all selected ε¹ coefficients, GeV⁻² | +1.14008e−9 | +2.67300e−12 |
| Signed shift from replacing all selected ε² coefficients, GeV⁻² | +5.06939e−11 | +2.17432e−15 |
| Simultaneous signed shift, GeV⁻² | **+1.19077e−9** | **+2.67518e−12** |
| Published finite square and conditional uncertainty, GeV⁻² | 0.0581614122393 ± 1.03664e−6 | 0.00820165028083 ± 2.43162e−8 |

The intermediate denominator includes the c₁σ(I⁽¹⁾) contribution to M₂ and the 1–3-line masters. The full model also includes the colour-resolved M₋₁ with M₁ error (3.82e−9 and 2.99e−11 GeV⁻² for renormalized gg and q q̄), finite terms, the measured deviation of the double pole from its Born value and roundoff. Its near agreement with the sum of directional master errors partly reflects cancellations in the signed colour and helicity contractions. These percentages use scalar sensitivity or error denominators. They give no percentage of the amplitude.

The combined substitutions give +1.27417e−9 (gg) and +3.55885e−12 GeV⁻² (q q̄) for the bare finite squares. The replay checks these by subtracting two fully contracted squares, including both orders at once. The quadratic response vanishes exactly at finite order because every perturbed amplitude starts at ε¹. The flavour-quadratic coefficient stays zero in all four comparisons. Of the flavour-linear coefficients, renormalized gg changes by +2.70314e−12 and bare q q̄ by −2.98360e−14 GeV⁻². The table totals use nₗ=5. [Signed responses for each column, flavour and scheme](summary.json)

The entries with the largest weight are gg 70/71 (q q̄ 31/32). Alone their ε² directions account for about 56% and 31% of the entire gg conditional error and 85% and 10% of the q q̄ error. Parity-related helicities cancel the imaginary ε² response in the spin-summed square, which is linear in these replacements at finite order. Conjugating all selected ε² entries changes the finite spin sum at the 10⁻¹⁶ GeV⁻² scale, but one helicity changes by up to 2.531e−4 (gg) and 1.102e−6 GeV⁻² (q q̄). Conjugating the selected ε¹ entries changes the same renormalized finite spin sums by +4.635e−2 and +3.770e−4 GeV⁻². The substitutions are diagnostics on this event. The public central values and full error model continue to come from the earlier release. A single gg ε² replacement gives at most 1.5e−10 GeV⁻² in magnitude. A single renormalized gg ε¹ entry shifts the finite square by up to 5.695e−10 GeV⁻².

The independent spread is the maximum displacement of a primary complex coefficient across its accepted rules. Seven of the twelve two-event entries vary only λ=2 and 4 at fixed algorithm, budget and double-exponential cutoff T=3. They comprise all five 500 GeV pentagons and 1 TeV gg 44 and 70. At this cutoff tₘᵢₙ=2.1471e−14 and ∫₀ᵗᵐⁱⁿ|log t|⁴dt=2.40e−8 measures the tail of this test function. The integration error of an actual master depends on its full integrand. The largest observed reference discrepancy is 3.91 times a rule spread. Six of the nine independent ε¹ spreads exceed the corresponding transport error by factors from 1.06 to 73.5. The transport error includes the propagated uncertainty of the eight-regulator boundary fit (input precision plus twice the largest leave-one-out shift) and the solver's local truncation and rounding. The square model additionally includes projection and numerator roundoff and the light-source error. Correlations, a common boundary systematic and the binary64/decimal chart offset have no separate estimated error. The ε³ coefficients of the 3–5-line masters remain open, so the ε¹ coefficient of the full square is incomplete. [Prior error model](../../ONE_LOOP_SQUARED.md#uncertainty-500gev-positive)

## Integral and dimension recurrence

For Sᵢⱼ = (mᵢ² + mⱼ² − pᵢⱼ²)/2, F = xᵀSx and ∑xᵢ=1, use Iᴰₙ = (−1)ᴺ Γ(N−D/2) ∫ Fᴰᐟ²⁻ᴺ with F−i0 understood. The numerical evaluator expands the dimensionally regulated endpoint subtractions after iterated Feynman-parameter sectors, deforms all integration variables and integrates with adaptive degree-7/5 Genz–Malik cubature and a double-exponential map. It tests Im F ≤ 10⁻¹²|F| and Re U > 0 on a fixed multidimensional node grid and endpoint layers, reducing the deformation if needed. This is a sampled sheet check. An alternative finite-ε circle uses 24 regulator values at |ε|=0.15. Product rules and coarse pentagon runs that failed internal convergence are explicitly labelled in the freezes. [Original numerical evaluator](secdec1l.py)

The constants of the dimension recurrence follow analytically. Let b solve Sb=1, B=∑bᵢ and k=D/2−N+1. The tangent field V=b−Bx has divergence −(N−1)B on the simplex, and V·∇F=2(1−BF). Integrating div(VFᵏ) gives the facet flux −∑ᵢ bᵢ∫ᵢFᵏ. Combining the Γ factors, first in a convergent continuation and then in dimensional regularization, gives

$$
I_N^{D}=-\frac12\sum_i b_i I_{N-1,i}^{D}
+\frac12(N-D-1)B I_N^{D+2}.
$$

The replay checks Sb=1 and B=∑b exactly on the fixed rational chart, and reconstructs all 21 frozen recurrence runs plus the separate post-freeze gg 72 result. At D=4−2ε the second term uses (N−5)Iᴰ⁺²ₚ + 2Iᴰ⁺²ₚ₋₁ for Laurent order p. For N=5, the explicit 2ε multiplies the dimension-shifted pentagon. The historical gg 38 calibration fit the two constants over five complex orders and found (−0.49999999695, +0.49999990141), with a second deformation giving (−0.49999999974, +0.49999992287). These fits check the signs and normalization. Each published recurrence uses the analytic halves. [Recurrence reconstruction](recurrence.py)

For every master at both positive orders the replay also checks the opposite sheet, an overall sign flip, discarded imaginary part, exchanged ε¹/ε², and extra factors exp(γ_E ε), Γ(1+ε) or rΓ = Γ(1+ε)Γ(1−ε)²/Γ(1−2ε). Double poles require these factors through Taylor order four for ε². The historical comparison truncated parts of the Γ and rΓ negative controls. The public replay retains their original receipt and uses the complete expansions. For gg 70 at ε², the full Γ control differs by 10,016 combined allowances and full rΓ by 3,629. The smallest wrong-convention/sheet discrepancy is 1.18e3 times the combined allowance at ε² and 2.51e6 at ε¹. Discrete input controls exercise the recurrence signs, routing and freeze identity. An independent +0.1% box mass-ratio change and μ²→2μ² change the gg 44 result by 249 and 1.19e5 combined allowances.

## Reproduction and cost

From a clean checkout the first two commands need only Python 3.11 or newer. The last two need NumPy. One recalculates four independent analytic box comparisons. The other runs a fresh reduced-budget gg 38 integration plus expanded and finite-ε comparisons to three independent triangle anchors. It uses the frozen value-free geometries. The stdout includes the counted evaluations and the differences at every Laurent order.

```sh
p=one_loop_squared/physical_box_pentagon
python -B -I "$p/replay.py" --check
python -B -I "$p/test_controls.py" -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --with numpy python -B -I "$p/independent_boxes.py" --check
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --with numpy python -B -I "$p/regenerate.py" --check-small
```

A full numerical reproduction for a chosen master can use the original budget encoded separately in each freeze. For example the first gg 38 primary was a direct integral with deformation 2, per-sector tolerance argument 10⁻⁹, and budget 2,000,000. For gg 70 the primary used deformation 2, tolerance 10⁻⁷, pinched-box budget 20,000,000 and shifted-pentagon budget 1,200,000. The portable recurrence program evaluates the pieces sequentially.

```sh
OPENBLAS_NUM_THREADS=1 uv run --no-project --with numpy python -B -I "$p/regenerate.py" --column 38 --method direct --budget 2000000 --tolerance 1e-9
OPENBLAS_NUM_THREADS=1 uv run --no-project --with numpy python -B -I "$p/regenerate.py" --column 70 --method recurrence --budget 20000000 --shifted-budget 1200000 --tolerance 1e-7
```

| Original stage | Measured wall time | Measured CPU |
| --- | ---: | ---: |
| Direct box cubature across recorded budgets and both events | 130.60–964.38 s | 89.37–730.12 s |
| Four pinches plus D+2 box | 41.89–277.64 s | 29.61–257.74 s |
| Adaptive finite-ε circle on two boxes | 1,777.52–2,106.59 s | 1,549.87–1,913.07 s |
| Single-process pentagon recurrence | 377.63–1,425.77 s | 354.38–1,327.32 s |
| Direct pentagon cubature, two original diagnostics | 1,169.63–1,348.40 s | 938.42–1,090.18 s |
| Six-part pentagon recurrence, eight original runs | 414.86–547.36 s for the slowest part | 1,331.77–1,880.03 s summed |
| Post-freeze gg 72 refinement, six parts | 473.34 s for the slowest part | 1,155.50 s summed |
| Native projector perturbations, 47 runs | 31.59 s mean per paired-channel run | peak reported RSS 949.25 MiB |

The stages ran on a shared host with one thread per numerical process and up to 16 concurrent processes in the original campaign. Each of the eight parallel recurrence runs used 297,993,120–536,983,710 integrand evaluations across six pieces. The slowest-part time excludes inter-process scheduling gaps. The data support per-master timing at these two events. Fresh point generation, complete scan throughput and integration of every missing positive-order master were unmeasured. The portable replay imports the released transport, 1 TeV fit, OneLOop and D061 files from Git. Original integrations and lower-level partial integrals are losslessly archived with their timings, hashes and method labels. Separate packers reproduce the three compact archives from the original records. The independent review reran the original production controls (8/8 in 10.98 s), compared four original output files byte for byte (0.07 s) and checked all 178 entries of the pre-existing square release (3.18 s). [Original-record packer](archive.py) · [Sensitivity-export packer](archive_gradients.py)
