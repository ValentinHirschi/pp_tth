# Complete native-247 row on natives 23 and 86: T1[20] and T1[21] at the 500 GeV Born point

This release gives the coefficient of the fixed native mask-247 row on two T1 masters:
- **T1[20]**: paper T1 sector 89, native mask 23.
- **T1[21]**: paper T1 sector 90, native mask 86.

Each is the **complete grouped class**: every daughter source of the row is grouped by label before every reduction. Each value is a *partial lower projection* of one row of the 247 reduction at one fixed event. It is a building block. It is not an amplitude, not a physical parent total, not a full-channel total and not a second-point result. The two directions are independent results and are never added. [Projections](projections.json) · [Exact coefficients](coefficients.json.gz) · [Provenance](provenance.json) · [Sanitized evidence](evidence.json.gz)

**T1[20] (native 23)**

| Flavour | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ (finite raw) | finite exp |
|---|---:|---:|---:|---:|---:|
| n_l¹ (D0937+D0939) | +9.385188584811e−7 | +6.429072957322e−5 | −3.188171592021e−4 | **−1.780576573466125e−3** | −2.105547931277e−3 |
| n_l⁰ (D0496) | −1.228931327979e−4 | −1.232696155165e−3 | −5.591004869488e−3 | **−1.031757227185662e−2** | −1.762493009140e−2 |

**T1[21] (native 86)**

| Flavour | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ (finite raw) | finite exp |
|---|---:|---:|---:|---:|---:|---:|
| n_l¹ (D0937+D0939) | 0 | −4.334755353769e−6 | +9.232028936813e−5 | −4.776009888857e−5 | **+7.198727177754327e−4** | +7.251436070231e−4 |
| n_l⁰ (D0496) | 0 | +8.670915679090e−5 | −2.711676270494e−3 | +2.043983035501e−2 | **−4.539904910076492e−2** | −2.358737588103e−2 |

**Conventions.**
- Units are GeV⁻². The tables show the raw Born interference at boundary s4. The exp column multiplies the Laurent series by $e^{2\gamma_E\epsilon}$.
- The observable is the bare, unaveraged $2\operatorname{Re}\sum_h B_h^\dagger G M_h$, with $g_s=|g_{Htt}|=1$ and $m_t=\mu=173.3$ GeV.
- Each loop has the raw measure $d^Dk/(i\pi^{D/2})$ with $D=4-2\epsilon$. The native phase is $-i/[(16\pi^2)^2m_t]$.

**Leading orders.** Every raw coefficient starts at ε⁻¹, so the canonical series starts at ε⁻³ (T1[20] = ε²·X) and ε⁻⁴ (T1[21] = ε³·…).
- The ε⁻⁴ coefficient of T1[21] is **exactly 0**: weight 0 of T1[21] vanishes identically, and is exactly 0 in s4, s0 and the bank.
- The first nonzero pole of both rows is therefore **ε⁻³**.

| Finite raw, s4 | T1[20] n_l¹ | T1[20] n_l⁰ | T1[21] n_l¹ | T1[21] n_l⁰ |
|---|---:|---:|---:|---:|
| total | −1.780576573466e−3 | −1.031757227186e−2 | +7.198727177754e−4 | −4.539904910076e−2 |
| induced (eight-line tails) | +3.552005388235e−4 | −1.500482158079e−2 | +8.023620060623e−4 | −4.907083892912e−2 |
| direct = total − induced | −2.135777112290e−3 | +4.687249308931e−3 | −8.248928828685e−5 | +3.671789828356e−3 |

The projection file gives, for all three classes and both flavours:
- every raw order;
- the exp measure;
- three master sources: s4 from the [primary transport](../../benchmarks/two-loop-D0409-matched-masters.json), s0 from the [independent boundary](../../benchmarks/two-loop-D0409-independent-sources.json), and the [e951f88 native planar bank](../../benchmarks/oracle/native_planar/README.md);
- the transport-free scalar anchor of this package.

Direct is formed exactly on the coefficients before contraction.

## Mapping, literal rows and census

The replay derives the crossing from the literal T1 propagators (eq:T1props) and the native edge momenta, as in the [native-165 release](../sector247_common_native165/README.md). The top-crossed chart maps native 247 onto T1 223 via D1, D2, D3, D5, D6, D7, D8 → ρ1, ρ4, ρ5, ρ7, ρ8, ρ2, ρ3. Under it:
- native 23 = D1 D2 D3 D5 goes to ρ1 ρ4 ρ5 ρ7 = **T1 sector 89**, which has the single basis.m row 20;
- native 86 = D2 D3 D5 D7 goes to ρ4 ρ5 ρ7 ρ2 = **T1 sector 90**, which has the single basis.m row 21.

[Literal tables](paper-tables.json)

The literal rows fix two raw directions with no root:
* T1[20] = (1−3ε)(1−2ε)ε²·UNIT, so **X23 = (1−5ε+6ε²)·UNIT23 = T1[20]/ε²**.
* T1[21] = ε³(qsq − v15 + v23)/z5, so **X86 = c21·Ḋ3 = T1[21]/ε³**. The dot sits on z5 = ρ5 = native D3.

The invariant is c21 = qsq − v15 + v23 = s + t14 − 1 = Q² − (Q − p1)², where Q = p1 + p2 − p̄t and m_t = 1. On the crossed chart:
- c21 = 13514190191011047/2⁵¹;
- the triangle invariants satisfy A = 1 − Q² < 0 < B = 1 − (Q−p1)², with B − A = c21;
- v45 = s.

The replay checks these identities exactly at all three bank events (archived, fresh, paper1). The archived four-vectors reproduce c21 to 1.5e−16. On the uncrossed native chart c21 would be 12529195749261119/2⁵¹; that variant is a negative control.

**Census.**
- Native 23 is fed by sources **215, 183 and 119**. Its reachable five-line mids are 55, 87 and 151; superset 31 contains D4, which native 247 lacks, so it is unreachable.
- Native 86 is fed by **246, 215 and 119**. Its reachable mids are 87, 118 and 214; superset 94 is unreachable.
- Source 183 never feeds 86, and 246 never feeds 23. Adding either as a non-feeding parent leaves every fitted function unchanged in 96/96 cells.
- The k-triangle mids 55 and 118 have no master. The 87/151/214 mids use the released five-line UNIT/DOT3 bases.

**No unprojected higher master weights.** Through the finite order, the contraction needs weights 0–3 of T1[20] and 0–4 of T1[21]. All of them are transported, and the replay rejects a missing top weight.

## Exact checks

The exact coefficients come from four CRT fits:

| Fit | Primes | Modulus | Largest height H | log₂(M/2H²) |
|---|---:|---:|---:|---:|
| native 23, main | 82 | 5,084 bits | 2,474 bits | 135.05 |
| native 23, spin | 82 | 5,084 bits | 2,465 bits | 154.91 |
| native 86, main | 130 | 8,060 bits | 3,920 bits | 220.01 |
| native 86, spin | 130 | 8,060 bits | 3,915 bits | 230.86 |

All four satisfy **M > 2H²**. Each fit used 40 points and 4 hold-outs per prime, 2 stability primes and 4 fresh primes. This is a reconstruction check conditional on the recovered height and the held-out primes. It is not an a-priori bound on the numerators.

* **Fresh-field ledger.** The chain was evaluated on the cluster at three primes and four regulators used by no fit. Every shipped function equals the sum of its single-source shares in 96/96 cells. This holds in the default chain, with alternate pivoting and in the other 247 ordering (k-alt). [Ledger](ledger.json.gz)
* **Same-order shares, opposite-order counterexamples.** The class is the same in both orderings (96/96). The following all give **0/96**, for every source:
  - mixing one k-alt share with default-order shares;
  - omitting any parent;
  - doubling any parent.

  Each doubled run equals the exact class plus one more default share of that source in 480/480 cells. Only the complete class is a coefficient; a share is an ordering-dependent ledger.
* **Poles.** In the k ordering, the 119 and 246 shares of X86 carry ε⁻² poles that cancel exactly (mod p) in the complete class. The class starts at ε⁻¹. The shipped ε⁻¹ coefficients are tied to the exact fixture.
* **Dropped mids.** Dropping any reachable mid (55/87/151, or 87/118/214) is rejected by the chain's coverage check.
* **Mids against the released five-line package.** The 87, 151 and 214 mid functions equal the [released five-line coefficients](../sector247_common_five_line/README.md) in 16/16 column-16 components and 12/12 spin components.

**Mutations that are blind on one function.** Each is stated so that no single function is over-trusted:
- **Doubled sources on the mids.** On native 23, doubling 119 leaves A151/B151 unchanged and doubling 183 leaves A87/B87 unchanged. On native 86, doubling 119 leaves A214/B214 unchanged and doubling 246 leaves A87/B87 unchanged.
- **Mid 55 or 118 routed from 119 only.** This changes **only** the target function X; all four mid functions stay equal in 96/96 cells.
- **The target functions X23 and X86** detect every mutation.
- **Contraction-level factors.**
  - The uncrossed c21 cannot affect T1[20].
  - Dropping the (1−3ε)(1−2ε) factor cannot affect T1[21].
  - The ε⁻⁴ order of T1[21] is blind to every coefficient mutation, because it multiplies the exactly-zero weight 0.
- **The causal sheet on the Born observable.** Both raw coefficients are imaginary to |Re c|/|c| ≤ 6.9e−11 (X23) and 1.1e−8 (X86) at every order. The Born observable 2 Im(c M) is then Im(c)·Re(M), so it hardly changes under M → conj(M): a wrong-sheet master moves the finite value by only 5.1e−11 and 1.1e−11 relative. The sheet is therefore fixed at master level, by the S95 control and the scalar anchor's sheet control, not by the Born value.

## Masters and the transport-free scalar anchor

The scalar anchor recomputes the masters directly, without IBP, a differential equation or T1 transport:
- **T1[20]** in closed form: ½Γ(1+ε)Γ(1+2ε)Γ(1−ε)²Γ(1−2ε)/Γ(1−3ε)·(−s−i0)^(−2ε).
- **T1[21]** in a representation of its own:
  - the dotted massless k-bubble analytically;
  - the l-triangle's dotted-line Feynman parameter in closed form, as a ₂F₁;
  - the massive-line parameter t on a complex contour on the causal −i0 sheet. The contour is t = u − iμ·a·u/(a+u)² with a = |A|, so it passes the near-singularity c = 0 at a distance μ/4 at every event. Two strengths, μ = 1 and 2, serve as the convergence control. An unscaled or weaker deformation does not converge at 40 digits: the first unscaled attempt disagreed by 1.2e−5 at paper1, where |A| = 13.6;
  - the ε expansion by a Cauchy circle (N = 32, R = 1/16, 40 digits).

The metric is the largest, over weights 0–4, of |anchor − reference| / max(1, |reference|).

| Event | reference | T1[20] | T1[21] | T1[21] deformation spread |
|---|---|---:|---:|---:|
| archived 500 GeV | s4 / s0 / e951f88 bank | 1.08e−28 / 1.34e−34 / 1.08e−31 | 3.21e−28 / 2.49e−29 / 2.50e−29 | 1.23e−32 |
| fresh 500.77 GeV | e951f88 bank (s4/s0 exist only at the archived event) | 7.00e−32 | 2.50e−29 | 1.38e−32 |
| paper1 1054.8 GeV | e951f88 bank | 6.87e−32 | 1.25e−28 | 1.11e−33 |

The T1[20] anchor also equals the closed form evaluated independently in release.py to 1.6e−36. The T1[21] weight 0 comes out at 2e−29, consistent with its exact zero.

**Sheet control at ε = 1/20.** Against the s4 series, the causal sheet differs by 1.17e−4 (T1[20]) and 2.24e−4 (T1[21]) relative (the truncation) and the wrong sheet by 0.62 and 2.0. With the anchor masters, the complete class differs from s4 by +4.97e−30 (n_l⁰) and −6.10e−32 (n_l¹) for T1[20], and −4.03e−31 and −1.14e−31 for T1[21] (finite raw). [Portable anchor script](scalar_anchor.py) · [Anchor values](anchor.json)

The independent reviewer also evaluated both masters analytically: T1[20] as a closed Γ series and T1[21] as a subtracted 1D ₂F₁ ε-series quadrature. Both match the five arXiv:2312.08131v2 paper benchmarks s0–s4 (T1[20] to 6.7e−39; T1[21] to 4.7e−36 at s0, 4.0e−35 at s1 and ≤ 5.6e−39 at s2–s4). The release replays those benchmark comparisons from the frozen review record.

**S95/D0409 convention control.** The [released S95 fixture](../fixtures/two-loop-gg-d0409-complete-95-ordinary.json.gz) belongs to **another graph** (D0409, sector 95 = native 215). Its exact raw S89_unit and S90_5 weights, taken through X23/X86 and the literal T1[20], T1[21] factors, reproduce its published rows to 1.3e−40. Every mutation fails:

| Mutation | Relative difference |
|---|---:|
| un-crossed c21 | 0.079 |
| dropped (1−3ε)(1−2ε) | 5.85 |
| ε power off by one | 667 |
| swapped rows | 851 |
| wrong causal sheet | 1.98 |

This fixes the directions, the factors, the ε powers, the chart, the causal sheet and the table. It does **not** fix the 247-row coefficients of D0496 or D0937+D0939, and it is not a second Born event.

**No external complete-247 coefficient anchor and no second physical Born event exist.** The scalar anchor checks masters, not the 247 coefficient. The masters exist at fresh and paper1, but the signed 247 reduction is specific to the archived chart.

## Mass control: binary64 m_t against decimal 173.3

The central values use the decimal m_t = 1733/10. The replay regenerates **both** full alternate series, every class and both rows, with the binary64 value float(173.3) = 3048725841497293/2⁴⁴. Only the explicit 1/m_t of the native phase changes. The signatures, the causal sheet, the chart, the coefficients and the masters stay fixed. The prefactor changes by exactly −1/15243629207486465 ≈ −6.56e−17. The signed shift is binary64 minus decimal, finite raw:

| | T1[20] | T1[21] |
|---|---:|---:|
| n_l⁰ | **+6.76844872794e−19** | **+2.97823100279e−18** |
| n_l¹ | +1.16807916883e−19 | −4.72244967374e−20 |

This controls one explicit external prefactor. It is **not** evidence about any other degree-0/1 binary64 effect of the numerators, which remains unmeasured.

**Which reviewer mass statements hold.** The raw review originals are kept byte-identical and hash-pinned in the evidence; only the statements are superseded.
* **Valid:**
  - every decimal-m_t entry of the frozen blind predictions (72 values, plus 12 exact ε⁻⁴ zeros);
  - the absolute values of the review milestone's `mt_decimal_vs_binary64` entries: 6.76845e−19, 1.16808e−19, 2.97823e−18 and 4.72245e−20.
* **Superseded:**
  - **The binary64 series in the frozen blind predictions.** They used 4877960949324185/2⁴⁸ = 17.33 GeV, ten times too small, instead of float(173.3). The replay reproduces every one of them as that wrong rescaling, to 4.8e−28 relative. The same constant as a central value is a corruption the replay rejects.
    *Correction (2026-12-09): this line first printed the exponent as 2⁴⁴ (≈ 277.28 GeV); the constant is 4877960949324185/2⁴⁸ = 17.329998589 GeV, as in projections.json (MT_FROZEN). Prose only: no number, fixture or test changed.*
  - **The spin file's** 0.0928582 and 0.408591, which follow from the same wrong constant.
  - **The report's** 4.230e−19 and 1.861e−18, which match neither the correct shift nor the wrong constant.

## Spin and orientation, signed (total kind, exact)

| Effect, GeV⁻² | T1[20] finite raw | T1[20] finite exp | T1[21] finite raw | T1[21] finite exp |
|---|---:|---:|---:|---:|
| n_l⁰ D0496 P − L68 = packed + c′ε² | **+5.92408560883e−13** | +1.67135145536e−13 | **−2.02549215308e−12** | −5.04273044042e−13 |
| n_l⁰ packed column 19 (2c′ + 3c′ε) | +6.15896104604e−13 | +1.91943799145e−13 | −1.93871562136e−12 | −4.16308738793e−13 |
| n_l⁰ c′ε² | −2.3487543721e−14 | −2.48086536087e−14 | −8.67765317211e−14 | −8.79643052493e−14 |
| n_l⁰ L67 − L68 = c′(1+ε)/2 | +1.87370483147e−13 | +8.83517371961e−14 | −6.94865950421e−13 | −2.8904844268e−13 |
| n_l⁰ L78 − L68 = −c′(1+ε/2) | −4.41533880287e−13 | −2.57435049212e−13 | +1.810105991e−12 | +9.48039401322e−13 |
| n_l¹ D0939 − D0937 orientation (column 19) | **+2.82937175673e−14** | +4.59922233526e−14 | **+8.55737139467e−16** | −1.39442152627e−15 |
| n_l⁰ column 19 − (2+3ε)c′ (quantization) | −4.92e−29 | −1.54e−29 | +1.08e−28 | +9.02e−29 |

All of these are formed exactly on the producer's coefficients before contraction. They are **total kind only**.

### Induced/direct split (one reviewer evaluation, not exact)

The reviewer evaluated the split once, from the raw numerator packets. The replay checks that induced + direct closes on the reviewer's total (to ≤ 5.3e−28). It also checks how that total agrees with the exact producer total above: to ~1e−12 relative, which is the reviewer's binary64 evaluation level.

| Effect | Row | Measure | total | induced | direct | max part/total | agreement with exact |
|---|---|---|---:|---:|---:|---:|---:|
| P − L68 | T1[20] | raw | +5.924e−13 | +1.946e−12 | −1.353e−12 | **3.28** | 6.4e−13 |
| P − L68 | T1[20] | exp | +1.671e−13 | +1.148e−12 | −9.808e−13 | **6.87** | 9.0e−13 |
| P − L68 | T1[21] | raw | −2.025e−12 | −1.969e−12 | −5.645e−14 | 0.97 | 4.7e−13 |
| P − L68 | T1[21] | exp | −5.043e−13 | −3.778e−13 | −1.264e−13 | 0.75 | 4.3e−13 |
| D0939 − D0937 | T1[20] | raw | +2.829e−14 | +3.369e−14 | −5.396e−15 | 1.19 | 1.4e−12 |
| D0939 − D0937 | T1[20] | exp | +4.599e−14 | +4.380e−14 | +2.192e−15 | 0.95 | 4.0e−13 |
| D0939 − D0937 | T1[21] | raw | +8.557e−16 | +4.227e−16 | +4.330e−16 | 0.51 | 5.3e−13 |
| D0939 − D0937 | T1[21] | exp | −1.394e−15 | +5.046e−15 | −6.441e−15 | **4.62** | 2.2e−12 |

Opposite-sign cancellations occur in T1[20] P − L68 (raw and exp), T1[20] orientation (raw) and T1[21] orientation (exp).

**Which raw-packet probes are independent.**
- **Independent of the producer chain:** the reviewer's own below-247 eliminator, consisting of analytic k-bubble tensor integration, k-triangle plans of its own and a one-loop outer reducer, plus its analytic masters.
- **Shared with the producer:**
  - the binary64 numerator packets (D0496, D0939 − D0937);
  - the upper eight-line chain;
  - the k-alt native-247 normal-form plan;
  - the Born projectors;
  - the archived chart.
- **Single source**, with no second evaluation:
  - the split above;
  - the vanishing-colour column (the reviewer's "col17", the packet's 18th column): 8.44e−18 (T1[20]) and 1.78e−17 (T1[21]);
  - the Cartesian-level column minus route A: 1.36e−18 and 9.01e−17 raw.

  The reviewer indexes packet columns 0-based. Its col16/17/18 are the producer's columns 17/18/19.
- **Invalid:** the reviewer's binary64-mass probe, which used the wrong constant.

**Scope correction of the producer's label.** The producer listed the "induced/direct split of the spin/orientation effects" as not established. After the review it reads as follows. The producer's exact spin fits are total kind only. The split exists as **one** independent reviewer evaluation from the raw packets. It is not an exact fit, and it has not been reproduced a second time.

## Uncertainties, kept separate

| Component, finite raw | T1[20] n_l¹ | T1[20] n_l⁰ | T1[21] n_l¹ | T1[21] n_l⁰ | Nature |
|---|---:|---:|---:|---:|---|
| Modelled T1 transport radius, s4 table | 2.95e−29 | 1.51e−27 | 1.68e−28 | 4.20e−27 | masters only |
| s4 − s0 | −6.10e−32 | +4.97e−30 | −1.30e−31 | +7.74e−32 | masters, measured |
| s4 − e951f88 bank | −6.10e−32 | +4.98e−30 | −1.31e−31 | +6.72e−32 | masters, measured |
| s4 − scalar anchor | −6.10e−32 | +4.97e−30 | −1.14e−31 | −4.03e−31 | masters, measured |
| Reduction, projection, CRT | exact | exact | exact | exact | none |
| binary64 − decimal m_t prefactor | +1.17e−19 | +6.77e−19 | −4.72e−20 | +2.98e−18 | one explicit prefactor |
| Vanishing colour (single source) | — | 8.44e−18 | — | 1.78e−17 | numerator, reviewer only |
| Cartesian − route A (single source) | — | 1.36e−18 | — | 9.01e−17 | numerator, reviewer only |
| **D0939 − D0937** (exact) | **+2.83e−14** | — | **+8.56e−16** | — | numerator diagnostic |
| **D0496 P − L68** (exact) | — | **+5.92e−13** | — | **−2.03e−12** | numerator diagnostic |
| Common degree-0/1 bias of the binary64 numerator fits | unmeasured | unmeasured | unmeasured | unmeasured | numerator |

The tiers are:
1. transport, 1e−32 to 1e−27;
2. the explicit mass prefactor, the vanishing-colour and the Cartesian controls, 5e−20 to 9e−17;
3. light orientation, 9e−16 to 5e−14;
4. D0496 P − L68, 6e−13 to 2e−12.

None of them is a total error. **P − L68 tests one analytically zero quadratic c′ mode of the binary64 D0496 spin fit. It is not a bound on the degree-0/1 numerator bias**, which remains unmeasured.

## Do not double count

- **Isolated shares.** A share of one parent (from119, from183, from215, from246) is an ordering-dependent ledger, not a coefficient. Every share differs between the k and k-alt orderings, and the shares are contained in the complete class. Never add a share to these values, and never form a numerical subtotal with results for other or concurrent parents.
- **The S95 rows 20/21** belong to the D0409 graph. They are not this row.
- **Only the two directions T1[20] and T1[21] are new.**

## Coverage

Thirty-six T1 rows lie below T1 223, the image of native 247. The replay derives them from the basis.m topologies. At the release parent, 5623f7e, the Git objects publish 26 of them. The same 26 are public at ae42e20, where the candidate was verified; the intervening commits 47fc4f2, 6a4f050 and 5623f7e touch only the dashboard and qqbar/Class C benchmarks, and no pinned input. The 26 rows are:
- the sixteen five-line rows of [9740de1](../sector247_common_five_line/projections.json);
- 18/19 and 25/26 of the [four-line release](../sector247_common_four_line/projections.json). It landed while this package was being verified, so the union was recomputed at its commit; it touches no input of this package.
- 23/24 of the [native-165 release](../sector247_common_native165/README.md);
- 78/79 of the [native-247 feed](../sector247_feed/README.md) through native 215 (cross-referenced by the [sector-215 release](../sector215_born/README.md); attribution corrected 2026-12-09, count unchanged);
- 85/86 of the [sector-245 feed](../sector245_feed/README.md).

This release adds 20 and 21, so **28/36 are public**. That equals the reviewed union: no other reviewed row is waiting.

Open rows are 5–10, 17 and 22. In-progress private work is never counted, and no claim is made about any of these rows. If any 247 row ships first, the union is recomputed from the actual public Git objects ([provenance.py](provenance.py)). Physical totals remain blocked by the open rows and by every parent outside the 247 row.

## Publication conditions of the review, resolved

1. **Portable code.** The [replay](release.py) imports nothing private. It reads only:
   - the tracked fixtures;
   - the public benchmarks;
   - the public native-165 [release.py](../sector247_common_native165/release.py) and [build.py](../sector247_common_native165/build.py), for the exact algebra, the basis.m parser and the sanitizer, with both pinned by SHA-256.
2. **Exact fixtures.** The exact rational coefficients cover both rows, both flavours, all three classes, the mids and the spin fits. They ship as plain JSON fractions with the fit parameters and prime lists. The fresh-field ledger and the modular pole files are plain integers. No pickles are needed.
3. **Private names.** Every shipped fixture, script, log and receipt is sanitized:
   - absolute local and remote paths, user, host, node and scheduler-account names are rewritten;
   - the reviewer's inventory of other private milestones is dropped, along with every name, directory, job and row list of concurrent private lanes;
   - every remaining JSON numeric leaf is checked unchanged, and each file keeps the SHA-256 of its immutable original.

   Binary products are pinned, not shipped. The replay scans 268 shipped texts against 14 forbidden patterns, an absolute-path rule and the concurrent-lane rule. Two tests inject a leak and must be caught. [Evidence](evidence.json.gz)

   *Correction (2026-12-09): the first release shipped the reviewer's provider model name in clear in three sanitized review texts (its report, a build script and its milestone); a new sanitizer rule `provider_model` now replaces it with `<provider-model>` (each file keeps the SHA-256 of its original; numeric leaves unchanged). As in native165, the extra sanitizer rules here, the evidence's `sanitizer` record and the synthetic leaks in [test_release.py](test_release.py) no longer write private fragments with one-character regex classes or string splits: they are stored reversed inside `{~…~}` markers and decoded at run time. projections.json is unchanged. Git history keeps the earlier encoding.*
4. **Timestamps.** All are quoted as measured. No freeze order is inferred beyond "cluster outputs, then producer receipts, then blind freeze, then review". [Provenance](provenance.json)
   - The cluster attempts log is UTC: 15:34:57Z–17:28:19Z.
   - The scheduler accounting is local CET without a suffix: 16:34:56–18:28:20, which is 15:34:56Z–17:28:20Z.
   - The workstation records the submission at 15:35:07Z, so its clock or hand-entered time runs about 11 s behind the cluster clocks.
   - The producer contracted early-fetched fits at 16:16Z–16:45Z while the job still ran.
   - Receipts: cluster 17:29:39Z, producer 17:29:40Z, blind predictions frozen 18:23:59Z, review 18:39:19Z.
5. **Public versus private counts.** The count comes from the Git objects of the parent: 26/36 before and 28/36 after this release. The reviewer's private 28/36 now coincides with it, because the four reviewed rows were published at the parent. Private lanes are never counted.
6. **Scope and hierarchy.** The scope is one event, a partial projection and not an amplitude. The tiered hierarchy is given above, with the corrected mass entry.

## Evidence, counts and costs

* **Pins.** The release pins:
  - the producer receipt (770ace3a…), the cluster receipt (c57d4dde…) and the independent receipt (67666a07…);
  - the frozen blind predictions (27e40973…);
  - 385 evidence files: 251 sanitized texts shipped, 134 byte-identical copies pinned to them, and 28 binary products pinned but not shipped.
* **Producer.** One cluster job on the cost-free allocation, with 8 CPUs and 48 GB reserved. It ran 42 stages in **1 h 53 m 24 s** wall and **5 h 38 m 14 s CPU**, with a cgroup peak of 8.26 GiB.
  - The fits took 725.9 s (native 23) and 1,673.9 s (native 86); the spin fits 522.5 s and 1,222.4 s.
  - The plans took 67–154 s each, except plan 86 at 705.0 s and plan 86-alt at 226.3 s.
  - Locally, the producer's mpmath direct masters took 196 s and the contract/spin replay 1.3 s.
* **Independent review.** Local only: at most two single-threaded Python processes, zero cluster jobs and zero Rust builds. Its seven stage wall times sum to **709.7 s**. Stages overlapped, so the sum is neither CPU time nor elapsed time.
* **This release (measured on the release host).** On a clean Git archive of the 2026-12-10 corrections candidate, the full replay takes 5.6 s and the 35 tests 61.9 s. The optional scalar anchor takes 462.1 s: 136.6, 134.1 and 191.2 s for archived, fresh and paper1 (the first release measured 5.1 s, 80.1 s and 484.9 s). It was first computed with two single-threaded workers in 143, 135 and 194 s per event. No cluster job, Rust build or subagent was used for the release.
* **Not measured.** No end-to-end cold reproduction and no new-point cost were measured; none is quoted. The cluster CRT fits were not rerun for publication.

## Reproduce

From the repository root, use Python 3.11 or later with mpmath. On the release host, `uv run --offline --no-project --with mpmath` supplies it.

```sh
src=reduction/sector247_common_native23_86
python -B -I "$src/release.py"            # recompute and compare with projections.json
python -B -I "$src/test_release.py"       # positive replay and 34 corruption tests
python -B -I "$src/scalar_anchor.py" --output "$(mktemp -d)/anchor.json"   # optional, about 2.5–3.5 min per event
```

**What the replay does.** It first checks the SHA-256 of every repository input and fixture. It then:
1. derives the crossing, the census and the literal rows;
2. checks the CRT thresholds;
3. re-evaluates the exact functions against the fresh-field ledger, the pole files and the released mids;
4. contracts all classes with four master sources and the closed form;
5. regenerates the binary64-mass series;
6. forms the spin ledger and scores the reviewer's split;
7. replays the S95 convention control;
8. runs the negative controls and the privacy scan;
9. makes three comparisons:
   - 132 producer values, to ≤ 3.7e−16 of the largest order;
   - 24 spin values, identical at the quoted 12 digits;
   - the 72 frozen decimal blind predictions, to ≤ 5.2e−17.

**Negative controls.** Each must move both flavours' finite values by more than 10⁻³ relative, or be rejected, unless the mutated factor is absent or blind (as stated):
- flipped native phase;
- swapped rows 20/21;
- ε power lowered or raised by one (raised on T1[21]: rejected, needs weight 5);
- the frozen 17.33 GeV constant: ×10;
- dropped induced tails;
- dropped (1−3ε)(1−2ε) (T1[20] only);
- c21 on the uncrossed chart (T1[21] only);
- a wrong causal sheet: Born-blind, detected at master level;
- a missing top weight: rejected.

**Tests.** The tests reject each of the following:
- a changed coefficient digit, a sign flip of X86, an ε shift of X23;
- a wrong parent in the chain sources, an extra census source;
- a doubled 183 share, the 215 single-source share added again, order-independent shares, a non-zero non-feeding parent;
- a broken ε⁻² cancellation;
- a bad master value, a non-zero T1[21] weight 0, a missing transported weight;
- a wrong causal sheet of the anchor, a changed anchor value, an unconverged anchor deformation;
- the uncrossed chart, swapped row definitions, a root added to row 20, a wrong T1 sector;
- a corrupted c′ chain, a corrupted mid function, a silent drop of mid 55;
- a public-union overlap, a privacy leak, a named concurrent private lane;
- a misread review mass entry, the frozen binary64 series taken as valid, the 17.33 GeV constant as central value;
- a review spin split that does not close;
- a changed S95 linear map;
- a flipped native phase, the wrong exp convention (e^{γε} instead of e^{2γε});
- a changed pinned fixture.

A corruption counts as detected when it raises or when the recomputed projections differ from the tracked file.

The tracked fixtures were cut from the frozen campaign products by [build.py](build.py) and [provenance.py](provenance.py). Both need the untracked `checks/` tree and are not part of the replay.

To verify a clean Git archive with repository inputs only:

```sh
rev=HEAD
work=$(mktemp -d); mkdir "$work/source"
git archive "$rev" | tar -x -C "$work/source"
python -B -I "$work/source/reduction/sector247_common_native23_86/verify_archive.py" \
  --revision "$(git rev-parse "$rev")" --output-dir "$work/results" [--with-scalar-anchor]
```

The clean-archive receipt is of the 2026-12-10 corrections candidate `f5fe4d9` (a local commit, not itself public), identical to the public corrections commit apart from the three packages' clean-replay.json receipts, the README paragraphs and the native165 provenance note that describe them, and the T1[17]/T1[22] package's MANIFEST.sha256. It passed on the release host in **529.6 s**, excluding the archive extraction. The replay took 5.6 s, the 35 tests 61.9 s and the optional scalar anchor 462.1 s. The anchor reproduced all 42 recorded values exactly, and projections.json regenerated byte for byte. The archive contained no Git metadata and no campaign or `checks/` tree; it ran with Python 3.14.8 and mpmath 1.4.1. (Earlier receipts: candidate `d3a8298` of the first release, 570.1 s; candidate `3317d89` of the 2⁴⁸ docs fix, 530.1 s.) [Clean replay receipt](clean-replay.json)
