# Complete native-247 row on native 100: T1[9] and T1[10] at the 500 GeV Born point

This release gives the coefficient of the fixed native mask-247 row on the two three-line masters of paper T1 sector 146 (native mask 100, lines D3 D6 D7 → ρ5 ρ8 ρ2, a one-mass sunset):
- **T1[9]** = ε²(qsq + mTsq + v23)/(z2 z8);
- **T1[10]** = ε²(2 mTsq/z2 − (qsq + v23)/z5)/z8.

Each value is the **complete grouped class**: every daughter source of the row is grouped by label before every reduction, in both flavour sectors:
- **n_l⁰**: graph D0496.
- **n_l¹**: graphs D0937 + D0939 (per light flavour).

**What this is not.** Each value is the per-row term of **one parent row** (the 247 row) of the two-loop gg → tt̄H amplitude, at **one kinematic point** (the archived 500 GeV event), **through the finite order only** (ε¹ is not available). It is **not an amplitude**, not a per-row total (other parents also feed T1[9] and T1[10], see [Do not double count](#do-not-double-count)), has **no helicity split** and is not a second-event result.

[Projections](projections.json) · [Exact coefficients](coefficients.json.gz) · [Fresh-field ledger extract](ledger.json.gz) · [Provenance](provenance.json) · [Clean replay](clean-replay.json) · [Manifest](MANIFEST.sha256)

**Complete class, column 16, boundary s4 (GeV⁻²), T1[9] + T1[10].**

| Flavour | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ (finite raw) | finite exp |
|---|---:|---:|---:|---:|---:|---:|
| n_l⁰ (D0496) | −8.721170573624e−5 | +8.876165424217e−4 | −6.290766697575e−4 | −2.272994574895e−2 | **+2.267236770306642e−2** | −3.765833570242e−3 |
| n_l¹ (D0937+D0939) | +4.359264331067e−6 | −2.762878871947e−5 | −4.652473801654e−5 | +1.152569165303e−3 | **−1.300644145802641e−3** | see below |

**The n_l¹ exp value is a cancellation: quote it only with its parts.** In the exp measure the n_l¹ total is a 0.6 % residual of two nearly opposite classes:

| n_l¹, s4 (GeV⁻²) | induced | direct | total |
|---|---:|---:|---:|
| finite raw | −5.630074685231001e−4 | −7.376366772795413e−4 | −1.300644145802641e−3 |
| finite exp | +1.297111528209555e−3 | −1.304957736658688e−3 | **−7.846208449133109e−6** |

In the raw measure the two classes have the same sign and there is no cancellation; the cancellation comes from the e^{2γ_E ε} mixing of the poles. A relative bias δ in **one class only** (a class-specific bias, induced versus direct) moves the exp total by about 165 δ (165.3 for the induced class, 166.3 for the direct class). A bias **common to all classes** only rescales the total by (1 + δ). Nothing in this release bounds such a bias (see [Not established](#not-established)).

The n_l⁰ classes are in [projections.json](projections.json) (`physics`, `n_l1_cancellation`): induced −5.080241849248e−3, direct +1.314408279005e−3 in the exp measure (no comparable cancellation: total/induced = 0.741).

**Conventions.**
- Units are GeV⁻². The tables show the raw Born interference at boundary s4. The exp column multiplies the whole Laurent series by $e^{2\gamma_E\epsilon}$.
- The observable is the bare, unaveraged $2\operatorname{Re}\sum_h B_h^\dagger G M_h$, with $g_s=|g_{Htt}|=1$, summed over helicities (no helicity split).
- The scale is $m_t=\mu=173.3$ GeV, taken as the decimal 1733/10. The chart is the crossed paper chart with $m_t=1$.
- Each loop has the raw measure $d^Dk/(i\pi^{D/2})$ with $D=4-2\epsilon$. The native phase is $-i/[(16\pi^2)^2m_t]$.
- Raw directions: X100 = T1[9]/ε² = (1+u) W76 and Y100 = T1[10]/ε² = 2 W76 − u W36, with u = qsq + v23 = 2556317058669939/1125899906842624 on the crossed chart; W76 = I(D3, D6², D7²) and W36 = I(D3², D6², D7) in the native index order.
- The sunset virtuality is s = (p1+p4+p5)² = 1 + u = 3.27046… > 1, taken on the +i0 side; no square root enters.
- Spin scheme: the D0496 numerators of the central values are the linear spin fit L68 through D_s = 6, 8. See [Spin and orientation](#spin-and-orientation-total-class-exact-fits-gev).
- Column 16 is Born route A. The classes are **total** (every weighted 247 word), **induced** (the eight-line upper-row tails) and **direct** (total − induced, exact).
- Master sources: **s4** (the D0409-matched transport; central values), **s0** (the independent boundary) and the **native planar bank**. The bank is built from the s0 boundary: it is a **transport-route check with s0 lineage, not an independent master source**. (The producer called it a "third master source"; that wording is withdrawn.)

## Split by direction (complete class, s4, GeV⁻²)

| | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ |
|---|---:|---:|---:|---:|---:|
| n_l⁰ via T1[9] | 0 | 0 | −6.970214122e−4 | −1.127829672e−2 | +5.299651063e−2 |
| n_l⁰ via T1[10] | −8.721170574e−5 | +8.876165424e−4 | +6.794474248e−5 | −1.145164903e−2 | −3.032414292e−2 |
| n_l¹ via T1[9] | 0 | 0 | +4.893476315e−5 | +9.151085052e−4 | −1.609021378e−3 |
| n_l¹ via T1[10] | +4.359264331e−6 | −2.762878872e−5 | −9.545950117e−5 | +2.374606601e−4 | +3.083772326e−4 |

X100 starts at ε⁻¹ and Y100 at ε⁻². Weight 0 of T1[9] is zero in all three tables (and in the closed form); weight 0 of T1[10] is not. So T1[9] starts the Born series at ε⁻³ (with an exact zero there) and T1[10] at ε⁻⁴. Through ε⁰ the contraction needs T1 weights 0…4, which all three tables provide; ε¹ would need weight 5, which is not tabulated.

## Mapping, literal rows and census

The replay derives every structural statement from the tracked files, not from the producer:
- **Crossing.** The unique (gluon, top) crossing of the literal T1 propagators onto native 247 is the top-crossed one; native lines map D1→ρ1, D2→ρ4, D3→ρ5, D5→ρ7, D6→ρ8, D7→ρ2, D8→ρ3, and native 247 maps onto T1 223. There are 36 T1 rows below T1 223.
- **Literal rows.** T1[9] and T1[10] are byte-checked against the literal basis.m text in [paper-tables.json](paper-tables.json) (all 111 rows; their topologies equal those released with the T1[17]/T1[22] package). The Insertion text is parsed exactly and re-expressed as dotted native integrals; the result equals the fixture's raw directions, with (1 + u) and u read off the crossed chart.
- **Virtuality.** The massive line ρ2 = l1 + p1 and the massless lines ρ5 = l1 + l2 and ρ8 = l2 + p4 + p5 make a one-mass sunset with external momentum p1 + p4 + p5. Through the crossing this is k1 + k2 − p_t̄; from the exact native event (h, s, t13, t14, t23, t24) its square is exactly 1 + u. The invariant convention is checked against the explicit event momenta (4e−16). The uncrossed native chart would give 1 + u′ = 3.4895.
- **Released D0409 map.** The released complete-215 raw-to-canonical map gives S146_28 = W76 and S146_58 = W36 exactly through the same literal rows: an independent public cross-check of the directions.
- **Census.** The parents of 247 that contain native 100 are 246, 245, 231 and 119 (each lacks none of D3, D6, D7); 243, 215 and 183 do not. The fixture, the producer census (both orderings) and the review agree.

## Closed-form sunset

Sector 146 is a one-mass sunset, so the two masters have a closed form: a massless bubble (Γ functions) inside a one-mass bubble (Γ functions × ₂F₁ at s + i0, evaluated above threshold with the 1/z transformation). The replay evaluates it in pure Python (Decimal, 52 digits; Laurent coefficients from a 64-point Cauchy contour at |ε| = 1/10), measure $d^Dl/(i\pi^{D/2})$ per loop, m_t = 1:

| Table | T1[9], weights 0–4 | T1[10], weights 0–4 |
|---|---:|---:|
| s4 | 7.567e−28 | 4.683e−28 |
| s0 | 1.165e−30 | 5.911e−31 |
| bank (s0 lineage) | 3.487e−31 | 1.703e−31 |

(max over weights of |closed form − table| / max(1, |table|)). The ε⁻² and ε⁻¹ terms vanish (< 2e−45). These are master-level checks of the tables and conventions, not of the 247-row coefficient.

**Controls that must fail, and do** (minimum over sources and rows, same metric): the −i0 side 1.83; s = 1 − u 1.08; the uncrossed chart (s = 1 + u′) 0.153; s = u without m_t² 1.07. Each equals the review's own closed-form control to the printed digits.

## Exact checks

- **Reconstruction.** Both fits (column 16; spin columns 19 and c′) use 256 CRT primes (15872 bits), 45 fit and 4 hold-out points per prime, 2 stability and 4 fresh primes, degrees ≤ 18. The shipped functions satisfy M > 2H² with a margin of 2^196.8 (main) and 2^217.5 (spin). This is a check conditional on the recovered height H, not an a-priori bound.
- **Fresh-field ledger** ([ledger.json.gz](ledger.json.gz), an **extract** of the independent review's evaluations). The shipped exact functions are evaluated modulo the review's primes, which no fit uses, and must equal every recorded value: runs A (default ordering, 4 primes, 1408/1408 complete-class cells) and B (other ordering with the alternate plans, 3 primes, 1056/1056), and C1–C4 (one prime each, both orderings, 396/396 each including column 19). In every run the single-source shares sum to the complete class (256/256, 192/192, 96/96 ×4). Between the two orderings at the same points the complete class is identical (528/528, twice) while every share cell differs (384/384, twice).
- **Exact identity with the released packages.** Every intermediate function this chain shares with a released fixture is identical as an exact rational function of ε: four-line 228 (X228, Y228: 16/16 column 16; with the mids A/B229, A/B244: 36/36 spin columns), five-line 244, 229, 117 (16/16 column 16 and 12/12 spin each) and T1[17]/T1[22] target 101 (X101, A/B117, A/B229: 40/40 and 30/30). The column-16 counts equal the review's.
- **Empty groups fail.** Every check group must compare something: a group that compared nothing fails the replay (the producer's cross-check script exited 0 on an exception; this verifier does not inherit that).

## Recontraction and comparisons

- **126 producer numbers.** For both flavours and all three classes: Born s4 and s0 at ε⁻⁴…ε⁰, the finite exp values at s4 and s0, and the T1[9]/T1[10] split at s4. The replay reproduces all 126 to 3.8e−16 relative (the producer printed 16 digits).
- **s4 − s0 and the bound.** max_k |Born s4 − s0|, max_k |z s4 − z s0| and the propagated T1 bound at every order (36 figures) agree with the producer to its printed 5 digits.
- **The review's 22-digit values** (raw and exp finite, both flavours, three classes): 12/12 to 3.5e−20.
- **Negative controls in the contraction**, each reproducing the producer's own control contraction to 3.8e−16 and each moving the finite values (by 2.8 %–10 % for the uncrossed chart, much more for the others): uncrossed chart (the same W76/W36 combination re-expressed with u′), X100 sign flip, Y100 sign flip, row swap 9 ↔ 10. The bank, contracted the same way, differs from s4 by 1.8e−30 (n_l⁰) and 5.5e−32 (n_l¹) in the Born orders.

## Uncertainties, kept separate (GeV⁻², finite raw, complete class)

| | n_l⁰ | n_l¹ |
|---|---:|---:|
| propagated T1 error bound (s4 table errors × \|coefficients\|) | 8.4421e−27 | 3.7365e−28 |
| max over orders \|Born s4 − s0\| | 1.8065e−30 | 5.5107e−32 |
| binary64 m_t instead of 1733/10 (prefactor only, −6.56e−17 relative) | −1.487e−18 | +8.532e−20 |
| spin scheme P − L68 (D0496, total class) | −1.938e−12 | — |
| orientation D0939 − D0937 (total class) | — | +3.867e−14 |

The producer quotes a direct-class bound equal to the sum of the total and induced bounds (1.7071e−26, 8.4525e−28); the bound computed from the direct coefficients themselves is 2.2464e−27 and 1.2275e−28. Both are in [projections.json](projections.json). None of these numbers bounds a bias of the binary64 numerator inputs.

## Spin and orientation (total class, exact fits, GeV⁻²)

Formed exactly from the producer's spin fit (column 19 and c′ = column 1 of the c′ fit) before contraction; s4 masters.

| Effect | finite raw | finite exp |
|---|---:|---:|
| n_l⁰ P − L68 = packed col 19 + c′ε² | −1.93846075397e−12 | −4.51012193170e−13 |
| … packed col 19 (2c′ + 3c′ε) | −2.02285247337e−12 | −5.05725315841e−13 |
| … c′ε² | +8.43917193985e−14 | +5.47131226709e−14 |
| n_l⁰ L67 − L68 = c′(1+ε)/2 | −6.33093613247e−13 | −2.73917988174e−13 |
| n_l⁰ L78 − L68 = −c′(1+ε/2) | +1.52094821631e−12 | +8.42809294777e−13 |
| n_l¹ orientation D0939 − D0937 | +3.86733316499e−14 | +7.79667848150e−14 |

All agree with the producer and with the review. **The induced/direct split of these effects is not established**: neither the producer nor the review computed it.

## Do not double count

- **Shares are never added.** The single-source shares (from246, from245, from231, from119) are ordering-dependent routing ledgers contained in the complete class. They carry spurious poles and must never be added to it, to each other across orderings, or to anything else.
- **Mask-231 rows 9 and 10 are contained here.** The private mask-231 ledger's rows 9 and 10 are the from231 share of this same row (the review matched them cell for cell, 2688/2688).
- **Other parents feed T1[9] and T1[10].** The D0409 complete-215 diagram and the mask-255 masters are disjoint parents that also project onto these rows; they are outside this row and the per-row sum over parents is open.
- **Other 247 projections.** The four-line, five-line and T1[17]/T1[22] packages share intermediate functions with this chain (identical, above) but project onto other rows.

## Coverage

At the release parent the public 247-row projections cover 30 of the 36 rows below T1 223; this release adds T1[9] and T1[10], so **32/36**. Rows 5–8 remain open. Work in progress elsewhere is not counted, and no amplitude total is formed.

## Publication gates of the review

The independent review's verdict was "release after the listed fixes (no fix changes a number)". Its gates and how this package meets them:

| # | Gate | How met |
|---|---|---|
| 1 | Pinned exact fixture (X100/Y100 and spin functions, T1[9,10] rows) with a SHA-256 manifest | [coefficients.json.gz](coefficients.json.gz) holds both fits; [MANIFEST.sha256](MANIFEST.sha256) pins every shipped file and every repository input; the replay refuses a missing, extra or changed file. |
| 2 | Standard-library verifier | [release.py](release.py) re-derives u and the literal rows, the virtuality and the closed form, recontracts the 126 numbers and the s4 − s0 and bound figures, checks exact identity with the released four-line, five-line and T1[17]/T1[22] fixtures, and fails on any empty check group. |
| 3 | Clean-archive replay | [verify_archive.py](verify_archive.py) runs the replay and the tests from a `git archive` with no Git metadata, no campaign tree, no network and no native binary, and checks that the extracted tree is unchanged; receipts in [clean-replay.json](clean-replay.json). |
| 4 | Negative controls that fail for the stated reason | [test_release.py](test_release.py): uncrossed chart, X/Y sign flip, row swap 9 ↔ 10, the −i0 side, s = 1 − u and a mutated coefficient (ledger, overlap and contraction), each asserting the failure message; plus manifest, empty-group, ledger, share, class, spin, convention, bookkeeping and privacy controls. |
| 5 | Hygiene scanner; UTC cluster times | The replay scans every shipped text (its own sources included, no exemption) for private paths, user, host, cluster, account, provider and model names, tokens, keys, e-mail addresses and private lanes, storing its patterns reversed so that it matches its own source; every time in [provenance.json](provenance.json) carries a UTC label. |
| 6 | README disclosures | This file: not an amplitude; one point; finite order only; no helicity split; the n_l¹ exp cancellation with its split; the numerator-input bias is unbounded; shares never added; mask-231 rows 9/10 contained; other parents feed T1[9,10]; coverage 30 → 32/36; the corrective job; the bank's s0 lineage. |

## Reach of the independent review

The review had **no fully independent IBP solver**. Its fresh-prime evaluations use the shared reduction engine and the stored plan IBP systems, with its own routing, rotation, source extraction and comparison code. It compensated with a closed-form sunset check of every scalar sector-100 normal form of the producer's two plans and the mask-231 plan (max relative residual 8.8e−15). Its own sector-100 plan discoveries were stopped after 30 CPU-minutes each, so **master-basis invariance at sector 100 rests on the producer's two plans** (default and alternate) run through the reviewer's driver.

The review worked in a fresh context, wrote and hashed its criteria before opening producer results, and re-derived the literal basis, the routing lattice, the closed-form sunset and the contraction without producer code. The headline numbers were in its brief.

Further review notes, disclosed: at the exceptional point ε = 5 (D = −6) the reduction engine stops at sector 229 with a pivot guard in both orderings (loud, not silent; the replay here runs no engine and evaluates the exact functions only at the review's points); a first alternate-ordering run with the mask-231 plans for masks 100–103 failed with a missing-plan error (plan coverage, not a discrepancy).

## The corrective job

The producer's full cluster job ran two swapped-argument cross-check stages with the primes and regulators in the wrong argument slot. They aborted with an exception, yet the producer's cross-check script records the exception and **exits 0**, so the stages were marked done. A corrective job (4 CPUs, 4 min 46 s) reran them with the intended arguments: the other-ordering rows with the default plans 208/208 and the other processing order 1248/1248. That script is not shipped; every check shipped here fails on error.

## What is shipped and what stays private

Shipped: the exact coefficient functions of the target (X100, Y100) and of every shared intermediate function (A/B244, A/B229, A/B117, X228/Y228, X101), column 16 (total and induced) and the spin columns (total); the literal T1 tables; **extracts** of the review's fresh-field evaluations, of the producer's reference numbers and of the review's numbers and statements; provenance by role and SHA-256.

Left out, and why:
- the 16 source functions alpha245/beta245 of the fit (not needed by any shipped check);
- the producer's and the review's logs, scripts, plans and run directories: about 60 producer files embed absolute remote paths with the user name, and the cluster milestone names a workstation host and prints local times without a zone; none of it is shipped, the private files are pinned by SHA-256 in [provenance.json](provenance.json) and were not edited;
- the producer's cross-check script (exits 0 on error, above);
- private sibling fits in review: the review found every shared function equal (240/240); they are not named here.

## Evidence, counts and costs

| Stage | What |
|---|---|
| Producer cluster | pilot 8 CPUs 30 min 16 s (peak 5.7 GB); full job 16 CPUs, 5 h 52 min elapsed, 31 h 6 min CPU (fit 10672 s, spin fit 7892 s, peak 29.8 GB); corrective job 4 CPUs 4 min 46 s; cost-free allocation. Times in [provenance.json](provenance.json), UTC. |
| Producer local | census 70 s; scalar checks, contractions and replay under 1 min. |
| Independent review | local single-threaded runs, no cluster job. |
| This release's replay | clean `git archive` of the local candidate `8540da2` on CPython 3.11, 3.12, 3.13 and 3.14 (standard library only) and 3.14 with mpmath: `release.py` 36–43 s, `test_release.py` 210–259 s (67 tests, 0 failed; the mpmath cross-check of the constants, Γ and ₂F₁ runs only where mpmath is installed). The receipts in [clean-replay.json](clean-replay.json) are of that candidate, because a receipt cannot be inside the commit it certifies; the public commit differs from it only in that file, this row and MANIFEST.sha256, and was re-verified from a clean archive after the push. |

## Reproduce

```
python3 -B -I reduction/sector247_common_native100/release.py            # replay, compares with projections.json
python3 -B -I reduction/sector247_common_native100/test_release.py       # positive replay and corruption controls
rev=HEAD; work=<an empty directory>
git archive "$rev" | tar -x -C "$work"
python3 -B -I "$work/reduction/sector247_common_native100/verify_archive.py" --revision "$(git rev-parse "$rev")"
```

Standard-library Python 3.10 or newer; no network, no temporary files, no native binary. `build.py` is the steward's extraction from the private campaign tree; it is not needed to replay.

**Siblings.** Other one-mass-sunset directions of the same 247 row need a new `TARGET` block at the top of `release.py`, their own fixtures and README; the literal-row parser, the crossing, the virtuality, the closed form and the checks read everything else from the literal tables.

## Not established

- Any bound on a bias of the binary64 numerator inputs, common or class-specific.
- The induced/direct split of the spin and orientation effects (not computed by anyone).
- A helicity split.
- ε¹ (needs T1 weight 5).
- A second kinematic point: the coefficients are exact in ε at one fixed event, not functions of the kinematics.
- An external anchor of the 247-row coefficient on T1[9,10]: the closed form, the D0409 map and the bank fix the masters and conventions only.
- An amplitude or a per-row sum: other parents feed T1[9] and T1[10]; rows 5–8 below T1 223 are open.
