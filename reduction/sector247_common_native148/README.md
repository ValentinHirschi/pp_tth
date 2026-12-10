# Complete native-247 row on native 148: T1[7] and T1[8] at the 500 GeV Born point

**Scope, read first.**
- **Not an amplitude.** Each value is the per-row term of **one parent row** (the 247 row) of the two-loop gg → tt̄H amplitude, not a per-row total: other parents also feed T1[7] and T1[8] (see [Do not double count](#do-not-double-count)). No helicity split.
- **One phase-space point.** The archived 500 GeV event; the coefficients are exact in ε at that event, not functions of the kinematics.
- **Binary64 numerator inputs, with an unbounded common degree-0/1 bias.** Nothing in this release bounds a bias of the binary64 numerator inputs, common to all classes (degree 0/1) or class-specific.
- **No external anchor of the complete-class coefficient on rows 7/8.** The closed form, the released complete-95 map, the bank and the released 215-only share fix masters, conventions and one share, not the coefficient.
- **The part of the 246, 245 and 183 contributions that passes through the last four-line → 148 step** (212/180/150/149 → 148) **has internal checks only** (exact IBP identities, ordering independence, alternate plans, fresh fields); no released function covers it.
- **Never add to this class:** the single-parent shares (from246, from245, from215, from183); the released `sector247_feed` whole-word 17-lower-direction diagnostic (it contains the from215 S84 share of this row); the D0409 S95 / complete-215 rows 7/8 (another graph); the native-220 rank-six table rows 7/8 (another parent).

This release gives the coefficient of the fixed native mask-247 row on the two three-line masters of paper T1 sector 84 (native mask 148, lines D3 D5 D8 → ρ5 ρ7 ρ3, a one-mass sunset):
- **T1[7]** = ε²(mTsq + v34)/(z3 z7);
- **T1[8]** = ε²(2 mTsq/z3 − v34/z5)/z7.

Each value is the **complete grouped class**: every daughter source of the row is grouped by label before every reduction, in both flavour sectors (**n_l⁰**: graph D0496; **n_l¹**: graphs D0937 + D0939, per light flavour), through the finite order (ε¹ is not available).

[Projections](projections.json) · [Exact coefficients](coefficients.json.gz) · [Fresh-field ledger](ledger.json.gz) · [Provenance](provenance.json) · [Clean replay](clean-replay.json) · [Manifest](MANIFEST.sha256)

**Complete class, column 16, boundary s4 (GeV⁻²), T1[7] + T1[8].**

| Flavour | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ (finite raw) | finite exp |
|---|---:|---:|---:|---:|---:|---:|
| n_l⁰ (D0496) | +1.070251970506e−6 | −4.124319069880e−4 | −1.291905303667e−4 | +1.132063746964e−3 | **+1.665368811365657e−2** | **+1.776881423534258e−2** |
| n_l¹ (D0937+D0939) | +6.671081857967e−7 | +1.824071103663e−5 | +7.672627351073e−5 | +5.664264512841e−5 | **+7.470394073037444e−4** | **+8.682831175102653e−4** |

**Class split** (s4, GeV⁻²; [projections.json](projections.json) `physics`, `class_split`):

| | induced, raw | direct, raw | induced, exp | direct, exp |
|---|---:|---:|---:|---:|
| n_l⁰ | +2.058131968285e−2 | −3.927631569192e−3 | +2.161554366401e−2 | −3.846729428663e−3 |
| n_l¹ | +3.871566579034e−4 | +3.598827494003e−4 | +7.381059698669e−4 | +1.301771476434e−4 |

There is no strong cancellation between the classes: a relative bias confined to one class moves the exp total by at most 1.22 times that bias (the n_l⁰ induced class); a bias common to all classes rescales the total. Neither kind of bias is bounded here.

**Conventions.**
- Units are GeV⁻². The tables show the raw Born interference at boundary s4; the exp column multiplies the whole Laurent series by $e^{2\gamma_E\epsilon}$.
- The observable is the bare, unaveraged $2\operatorname{Re}\sum_h B_h^\dagger G M_h$, with $g_s=|g_{Htt}|=1$, summed over helicities.
- $m_t=\mu=173.3$ GeV, taken as the decimal 1733/10; crossed paper chart with $m_t=1$.
- Each loop has the raw measure $d^Dk/(i\pi^{D/2})$ with $D=4-2\epsilon$; native phase $-i/[(16\pi^2)^2m_t]$.
- Raw directions: X148 = T1[7]/ε² = (1+v34) W37 and Y148 = T1[8]/ε² = 2 W37 − v34 W57, with v34 = −6215252534647353/2251799813685248 on the crossed chart; W37 = I(D3, D5², D8²) and W57 = I(D3², D5², D8) in the native index order (named by the dotted T1 ρ indices).
- The sunset momentum is K = p1 + p2 + p5 (k2 − p_t̄ through the crossing); s = K² = 1 + v34 = −1.7601… < 0, equal to the native invariant t13 exactly: below threshold, real, no cut, so the i0 side plays no role.
- Spin scheme: the D0496 numerators of the central values are the linear spin fit L68 through D_s = 6, 8.
- Column 16 is Born route A. Classes: **total** (every weighted 247 word), **induced** (the eight-line upper-row tails), **direct** (total − induced, exact).
- Master sources: **s4** (the D0409-matched transport; central values), **s0** (the independent boundary) and the **native planar bank** (built from s0: a transport-route check with s0 lineage, not an independent master source).

## Split by direction (complete class, s4, GeV⁻²)

| | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ |
|---|---:|---:|---:|---:|---:|
| n_l⁰ via T1[7] | 0 | +1.660501415e−6 | −7.776912837e−4 | +6.044898343e−3 | +1.468568265e−2 |
| n_l⁰ via T1[8] | +1.070251971e−6 | −4.140924084e−4 | +6.485007534e−4 | −4.912834596e−3 | +1.968005466e−3 |
| n_l¹ via T1[7] | 0 | +1.808985418e−6 | +3.778251703e−5 | +7.296920123e−6 | +6.241629044e−4 |
| n_l¹ via T1[8] | +6.671081858e−7 | +1.643172562e−5 | +3.894375648e−5 | +4.934572501e−5 | +1.228765029e−4 |

X148 and Y148 both start at ε⁻². Weight 0 of T1[7] is exactly zero in all three tables (and in the closed form), so the ε⁻⁴ term comes from Y148 only; weight 0 of T1[8] is −1. Through ε⁰ the contraction needs T1 weights 0…4; ε¹ would need weight 5, which is not tabulated.

## Mapping, literal rows and census

The replay derives every structural statement from the tracked files:
- **Crossing.** The unique (gluon, top) crossing of the literal T1 propagators onto native 247 is the top-crossed one; D1→ρ1, D2→ρ4, D3→ρ5, D5→ρ7, D6→ρ8, D7→ρ2, D8→ρ3; native 247 maps onto T1 223, with 36 T1 rows below it.
- **Literal rows.** T1[7] and T1[8] are byte-checked against the literal basis.m text in [paper-tables.json](paper-tables.json). The Insertion text is parsed exactly and re-expressed as dotted native integrals; the result equals the fixture's raw directions, with (1 + v34) and v34 read off the crossed chart. The uncrossed native chart would give 1 + v34′ = t14.
- **Released D0409 map.** The released complete-95 raw-to-canonical map gives S84_37 → T1[7]/(ε² t13) and S84_57 → 2T1[7]/(ε² t13 v34) − T1[8]/(ε² v34): exactly the inverse of the literal rows, so S84_37 = W37 and S84_57 = W57.
- **Census and routing.** The parents of 247 that contain native 148 are 246, 245, 215 and 183; 231, 119 and 243 do not. Lattice between 247 and 148: 15 masks below 247 on {D1, D2, D6, D7}, 32 Hasse edges, 24 paths; the fit's chain order 244, 214, 182, 213, 181, 151, 212, 180, 150, 149, 148 visits every lower mask once, parents first (mids 182, 180 and 150 have no master). The routing is 28 adjacent edges plus 4 skip feeds (215→212, 215→150, 215→149, 245→180), the Mu11 definition words of the sources; the review's "32 edges" is this 28 + 4. Row words into 148 (212: 12232, 180: 21120, 150: 12808, 149: 15968) equal the review's.

## Closed-form sunset and the complete-95 control

Sector 84 is a one-mass sunset with a closed form (Γ functions × ₂F₁; for s < −1 by the 1/z transformation with a real logarithm), evaluated in pure Python (Decimal, 52 digits; 64-point Cauchy contour at |ε| = 1/10), m_t = 1:

| Table | T1[7], weights 0–4 | T1[8], weights 0–4 |
|---|---:|---:|
| s4 | 4.162e−28 | 1.809e−28 |
| s0 | 3.783e−30 | 8.297e−31 |
| bank (s0 lineage) | 3.720e−31 | 6.460e−32 |

(max over weights of |closed form − table| / max(1, |table|)). The ε⁻² and ε⁻¹ terms vanish (2.3e−45). The producer's own closed-form check (4.162e−28) and the review's Feynman-parameter sunset (7.7e−29) agree. **Controls that must fail, and do** (minimum over sources and rows): s = 1 − v34: 4.43; s = −v34 (the producer's rejected Q² = −v34): 4.37; s = v34 without m_t²: 0.229; the uncrossed chart (s = 1 + v34′): 0.108. These are master-level checks, not of the 247-row coefficient.

**Complete-95 control.** The released complete-95 diagram (another graph, disjoint from this row) carries exact coefficients of S84_37 and S84_57. Rotated onto X148/Y148 with the literal rows and contracted with the s4 masters they reproduce its published T1[7], T1[8] contributions at all ten orders to 3.54e−40. Four corruptions fail by the review's figures: uncrossed chart 0.2416, rows swapped 3.448, Y sign flipped 2.0, ε power 3 instead of 2: 428.4.

## Exact checks

- **Reconstruction.** Both fits (column 16, 152 functions; spin columns 19 and c′, 114 functions) use 268 CRT primes (16616 bits), 45 fit and 4 hold-out points per prime, degrees ≤ 18. The shipped functions satisfy M > 2H² with **log2(M / 2H²) = 185.59 bits (main) and 206.84 bits (spin)**: a check conditional on the recovered height, not an a-priori bound; hold-out, stability and fresh primes and the fresh-field cells below agree.
- **Fresh-field ledger** ([ledger.json.gz](ledger.json.gz): the independent review's evaluations, shipped whole as a pinned fixture, at primes 2^61 − 1 and 1152921504606846883 and regulators ε = 271828 and 314159265, which no producer record uses). Every shipped column-16 function is evaluated modulo those primes and must equal every recorded value: **1368/1368** cells (default ordering at both primes and both regulators, the other 247 ordering k-alt, the alternate plans). The W-basis route agrees (400/400). The four single-parent shares sum to the class (480/480). The class is the same in both orderings (32/32) and every share differs between them (0/32 equal). Fresh-field negatives (each parent doubled, omitted or taken alone, in both orderings, and two mixed-ordering share sums) differ from the class in every cell (32/32 each).
- **The released 215-only share.** The released `sector247_feed` rows S84_37/S84_57 are the from215 share of this row. Rotated onto X148/Y148 they equal the review's from215 share in both orderings (64/64), differ between the orderings (16/16), and equal the complete class in 0/16 functions: **never add them to the class**. The producer's own 215 ledgers agree (192/192 in each ordering).
- **X149 = T1[17] identity** (replaces the producer's open item 1). X149, the coefficient of I149(D3²) = T1[17]/(ε³ c17) with c17 = qsq + v12 − v34 read off the literal T1[17], is a fitted function of this chain; it is identical as an exact rational function of ε to the released native-149/101 coefficient (with A/B 151, 181, 213: 56/56 column 16 and 42/42 spin, the review's 98/98); X149 × c17 equals it in 0/8 (control).
- **Exact identity with the other released packages.** Five-line 244, 214, 213, 181, 151 (A/B: 16/16 and 12/12 each), four-line 212 (X212, Y212: 16/16 and 12/12; its spin fixture's other functions: 60/60), native 23/86 (32/32, 24/24), native 165 (16/16, 12/12), native 100 (A/B 244: 16/16, 12/12) and native 84 (alpha/beta 245 and 215, A/B 244, 214, 213, X/Y 212: 96/96, 72/72). The cell counts equal the review's. The review's overlap file also pairs c′ column 1 with the five-line `cprime0` record and finds 0/20; that record is not the c′ column-1 function (the `cprime1` pairing matches, 20/20), so the review's "806/806" is 786 equal of 806 compared, with the 20 non-matching cells from a wrong pairing, not a disagreement.
- **Empty groups fail.** A check group that compared nothing fails the replay.

## Disclosure (i): the two cluster cross-checks, corrected

The producer's handoff said the cluster cross-check stages s43 (k-alt rows and mids with the default new plans) and s44 (another processing order of the mids) failed for an unidentified two-thread cause. **That is wrong.** Their job lines omit the empty MUTATE slot that every other cross-check call passes, so the check script read MUTATE = `1210039931` (a no-op string), PRIMES = [13, 901] (901 = 17 · 53, not prime) and its default ε list [13, 1234567, 98765431, 901]. At p = 13, ε = 13 is 0 mod p: the script stopped with "base is not invertible", **exited 0 after the error**, and the job gated only two other stages, so both were marked done with no comparison. The recorded failures are in [producer.json](producer.json) `xchecks` and are re-read by the replay. Every other check ran with its intended arguments (the main, alternate-plan and k-alt cross-checks and all 16 negatives; checked from their recorded primes, ε and MUTATE). They were **not re-run on the cluster**.

- **Substitute:** the reviewer's fresh-field ledger above (1368/1368; both 247 orderings, the alternate plans; primes 2^61 − 1 and 1152921504606846883; ε = 271828 and 314159265), shipped whole and re-checked here.
- **What it replaces:** the purpose of s43/s44, exact agreement of the complete class across a different 247 ordering (k-alt) and across different plans, at primes outside the fit.
- **What it does not replace:** the two specific configurations, the mixed one (k-alt rows and mids with the default new plans) and the other processing order of the mids. The reviewer's driver uses its own interleaved order, the k-alt runs use the k-alt plans, the alternate runs the alternate plans.
- **Local reruns by the producer:** x-order at p = 1210039931 and at the 62-bit prime 4611686018427387761 (304/304 each); **x-kalt-defaultplans at the 62-bit prime only** (304/304; one run, not the two the handoff states).
- **Fix in this package:** `release.py xcheck RUNSET MUTATE PRIMES EPS` requires all four slots; a missing slot, a MUTATE that is not a mutation (`''` or double/omit/only + a parent), a composite or ≤ 40-bit prime, ε = 0 mod p or a point without a pinned record stops with an error and exit status 1, and a wrong cell gives exit status 1. The replay runs negative controls with the cluster's shifted list (and with the list shifted into the fourth slot, 901, ε ≡ 0, a small prime, an unpinned point), each failing for its stated reason, and the correct list (152/152).

## Recontraction and comparisons

- **132 producer numbers** (Born s4 and s0 at ε⁻⁴…ε⁰, finite exp at s4 and s0, the T1[7]/T1[8] split at s4; both flavours, three classes): reproduced to 4.1e−16 relative (the producer printed 16 digits). s4 − s0 and the propagated bounds (36 figures) agree to the printed digits.
- **The review's 20-digit contraction**: 100 values to 9.6e−20; its corruption contractions (rows 7 ↔ 8, X or Y sign flipped): 60 values to 4.1e−20; its headline values (4) to 1e−15.
- **Negative controls in the contraction**, each moving the finite values: uncrossed chart (22 %–73 %), X148 sign flip (167 %–326 %), Y148 sign flip (14 %–126 %), row swap 7 ↔ 8 (279 %–871 %). They reproduce the producer's own control numbers to 4.0e−16. The bank differs from s4 by 3.1e−30 (n_l⁰) and 3.2e−31 (n_l¹).

## Uncertainties, kept separate (GeV⁻², finite raw, complete class)

| | n_l⁰ | n_l¹ |
|---|---:|---:|
| propagated T1 error bound (s4 table errors × \|coefficients\|) | 2.0429e−27 | 1.3676e−28 |
| max over orders \|Born s4 − s0\| | 3.1882e−30 | 3.1504e−31 |
| binary64 m_t instead of 1733/10 (prefactor only, −6.56e−17 relative) | −1.0925e−18 | −4.9007e−20 |
| spin scheme P − L68 (D0496, total class) | −2.426e−12 | — |
| orientation D0939 − D0937 (total class) | — | +9.645e−15 |

The producer quotes a direct-class bound equal to the sum of the total and induced bounds (5.5815e−27, 4.2070e−28); the bound from the direct coefficients themselves is 1.9221e−27 and 2.1977e−28. **A common degree-0/1 bias of the binary64 numerator inputs is not bounded** (the transport bound covers the masters only).

## Spin and orientation (total class, exact fits, GeV⁻²)

Formed exactly from the producer's spin fit (column 19 and c′ = column 1 of the c′ fit) before contraction; s4 masters. **The spin inputs are total-only**, so **the induced/direct split of these effects is not established**.

| Effect | finite raw | finite exp |
|---|---:|---:|
| n_l⁰ P − L68 = packed col 19 + c′ε² | −2.42613402616e−12 | −2.41214617159e−12 |
| … packed col 19 (2c′ + 3c′ε) | −2.44310844481e−12 | −2.39963146727e−12 |
| … c′ε² | +1.69744186460e−14 | −1.25147043213e−14 |
| n_l⁰ L67 − L68 = c′(1+ε)/2 | −6.13503042944e−13 | −6.03340976353e−13 |
| n_l⁰ L78 − L68 = −c′(1+ε/2) | +1.23245794937e−12 | +1.21354817178e−12 |
| n_l¹ orientation D0939 − D0937 | +9.64492921662e−15 | +1.33313230357e−14 |

All agree with the producer and the review; the packing quantization col 19 − (2 + 3ε)c′ is 3.1e−29 (raw). **Not verified by the review:** the per-parent share pole statements (the ε⁻³ cancellation between the 246 and 183 shares) at Laurent level; the review verified the class's lowest order and the ordering dependence of the shares.

## Do not double count

- **Shares are never added.** from246, from245, from215 and from183 are ordering-dependent routing ledgers contained in the complete class (they differ between the two 247 orderings while the class does not). Never add one to the class, to each other across orderings, or to anything else.
- **`sector247_feed`.** Its whole-word 17-lower-direction diagnostic contains the from215 S84 share of this row (equal to the review's share, above): never add it.
- **Other graphs and parents.** The D0409 S95 / complete-215 rows 7/8 (another graph, used here only as a rotation and master anchor) and the native-220 rank-six table rows 7/8 (another parent, disjoint words) also project onto these rows; the per-row sum over parents is open.
- **Other 247 projections.** The released four-line, five-line, native 23/86, 149/101, 165, 100 and 84 packages share intermediate functions with this chain (identical, above) but project onto other rows.

## Coverage

Counted by the replay from the Git objects of the released packages at the parent the package was built on (recorded in [projections.json](projections.json) `coverage.parent`; the release commit was then rebased over later commits that change no file under `reduction/`, and the count at the final parent is identical): the public 247-row projections cover **34/36** rows below T1 223; this release adds T1[7] and T1[8], so **36/36**, and no row of the complete 247-row direction count remains open. That is a count of directions, not an amplitude total; work in progress elsewhere is not counted.

## Provenance

Both products were made by the same scripts: fitK.py 90534ae19a7f6c01361d54c45018d9e58e30c6dc6609b8781998ff3618b8fb49 and chainK.py 2dd6c8c6136ccee7c412dc9ea2b24764bfe58fca4d8edd5be4bbe5d403468dad (fit148, column 16; spin148, columns 19 and c′). The producer's provenance hashes 91 files (the review brief said 90); all 91 match. The fit file carries a schema label naming native 84 (a copied script); its content is native 148.

**Public digest pins** of the private chain inputs (the files stay private; all 42 with the configurations that use them are in [provenance.json](provenance.json) `chain_inputs_by_file`):

| File | SHA-256 |
|---|---|
| rows183-spinT.pkl (total-only spin rows of source 183; spin fit only; requested by the review) | 6392b2f3407caff635e829de7c38bc175cdd7670ebbee9f59983b9f02a48ada8 |
| rows183.pkl | 92e479afd8006daa4e0f38ea5bb047f75e3beaaa523f0a9506ce41c5abffa2ee |
| plan148.pkl / plan148-alt.pkl | 47cb400c09d7265f631e2b2eb79bb0ae7639de3a35123072b2c8dc673c4af2b3 / 20e8a4f0309afd7b483a8a4392d860e076957d7428b62effb13545662517e81c |
| plan149.pkl / plan149-alt.pkl | 864dac7b823af37ec842c461417a4325f95c22efd623155f0e1168d3e3a56917 / 1f1506caecc383bf795f04cf0e6e3584fcde471bcebd4d4e54cb4ea3804795ce |
| plan150.pkl / plan150-alt.pkl | cb437ee274f5c43bc03594c6f2f5f88b80b66374d87b2582f0ca2023d98190e0 / 8d9d7f37df6fe784532468666a5c8bbbe671df8b8254226fdff131017bacd7f5 |
| plan180.pkl / plan180-alt.pkl | 6ee3cbb82100478ed8deb3841a89df8692de0357e72c70c7aa157ffeebb350a2 / 278b02f3d5c4f4144715e421ea4d90c42b6f3c0af25aab2118b585a038559939 |
| plan182.pkl / plan182-alt.pkl | 7e0827690650d9b2dd6247b6f1f1008c9b7063f941dcdb52ab122e517b96bab3 / 917e6df0ea3829d6e07c05ed3130060f0af6f1c0d1a017785df8b03f52dbee39 |
| the other 30 (rows, plans and k-alt inputs of 246, 245, 215, 183 and the mids) | [provenance.json](provenance.json) |

## Independent review

Claude Opus 5.5, fresh context, separate account, single-model review

The review froze its criteria before opening result values, derived target, basis and routing blind, and ran its own modular eliminator and driver on the stored plan IBP systems at two fresh primes and two regulators (1368/1368 fit cells, both orderings, alternate plans), with its own IBP-identity check of 72,926 sampled rows of all 30 plans (0 failures). Its verdict: "release after the listed fixes (science passes; fixes are disclosure and packaging)". Its eight gates and how this package meets them:

| # | Gate | How met |
|---|---|---|
| 1 | Correct disclosure (i) with the cause; local substitutes documented exactly; xcheck errors fatal | [Disclosure (i)](#disclosure-i-the-two-cluster-cross-checks-corrected); not re-run on the cluster; `release.py xcheck` fails on every error, with negative controls including the shifted list. |
| 2 | Replace producer open item 1 by the X149 = T1[17] identity | Replay check, 56/56 + 42/42 (98/98), with the c17 control. |
| 3 | Pinned fixtures; public pin for rows183-spinT.pkl | Exact X148/Y148 and spin coefficients, the fresh-field ledgers (both orderings, alternate plans, from215), rows 7/8 text, t13/v34; pins above. |
| 4 | Stdlib verifier recomputing all tables; S95 and D0409 anchors | [release.py](release.py) recomputes every table from the fixtures; both anchors are replay checks. |
| 5 | Negative controls failing for the stated reason, including a mutated argument list | [test_release.py](test_release.py): each control must match its stated failure message. |
| 6 | Clean-archive replay without system temp writes or private paths | [verify_archive.py](verify_archive.py): clean `git archive`, TMPDIR/TEMP/TMP pointed at a new empty directory that must stay empty, tree snapshotted before and after, static import check; [clean-replay.json](clean-replay.json). |
| 7 | Hygiene scanner over its own sources; cluster record and job script not shipped | The scanner in [release.py](release.py) covers every shipped file (compressed fixtures included) for hosts, nodes, accounts, partitions, QOS, scheduler options, absolute paths and unlabelled local times; neither the cluster record nor the job script is shipped (pinned by SHA-256 in [provenance.json](provenance.json)). |
| 8 | Coverage at the actual parent; scope statements | [Coverage](#coverage); the scope lines at the top. |

## What is shipped and what stays private

Shipped: the exact coefficient functions of the whole chain fit (X148, Y148 and every intermediate and source function: A/B 244, 214, 213, 181, 151; X/Y 212; X149; alpha/beta 245, 215), column 16 (total and induced, 152 functions) and the spin columns (total, 114 functions); the literal T1 tables; the review's fresh-field evaluations; extracts of the producer's and the review's numbers and statements; provenance by role, file name and SHA-256.

Left out: the producer's and the review's logs, scripts, plans, pickles and run directories (they embed absolute paths and none is needed to replay; pinned, not edited); the cluster record and the job script (they name infrastructure; the jobs are listed in UTC in [provenance.json](provenance.json)); the producer's replay script (it needs a temporary directory and private sibling directories; `release.py` is the verifier).

## Evidence, counts and costs

| Stage | What |
|---|---|
| Producer cluster | attempt 1 cancelled after about 21 min without computation (a module missing from staging); pilot 8 CPUs about 28 min (6.05 GB); full job 16 CPUs, 12 h 13 min 30 s wall, 56.8 CPU-h, max RSS 30.3 GB; cost-free allocation. UTC times in [provenance.json](provenance.json). |
| Producer local | one-prime cross-check reruns 42–95 s each (≤ 2.3 GB); contraction, spin, S95 and closed-form controls a few seconds each. |
| Independent review | local, at most two single-thread workers (1.5 GB each), no cluster job: own chain evaluations 11,386 s (9 points), IBP identity check 2,304 s, the rest about 120 s. |
| This release's replay | clean `git archive` of the local candidate `e6b818d` on CPython 3.11, 3.12, 3.13 and 3.14 (standard library only) and 3.14 with mpmath: `release.py` 53–74 s, `test_release.py` 413–521 s (109 tests, 0 failed; the mpmath cross-check of the constants, Γ and ₂F₁ runs only where mpmath is installed); TMPDIR guard empty and tree unchanged in every run. The receipts in [clean-replay.json](clean-replay.json) are of that candidate, because a receipt cannot be inside the commit it certifies; the public commit differs from it only in that file, this row, the coverage-parent sentence and MANIFEST.sha256, and was re-verified from a clean archive after the push. |

## Reproduce

```
python3 -B -I reduction/sector247_common_native148/release.py            # replay, compares with projections.json
python3 -B -I reduction/sector247_common_native148/test_release.py       # positive replay and corruption controls
python3 -B -I reduction/sector247_common_native148/release.py xcheck default '' 2305843009213693951 271828,314159265
rev=HEAD; work=<an empty directory>
git archive "$rev" | tar -x -C "$work"
python3 -B -I "$work/reduction/sector247_common_native148/verify_archive.py" --revision "$(git rev-parse "$rev")" \
    --tmp-guard <a path outside "$work" that does not exist yet>
```

Standard-library Python 3.10 or newer; no network, no temporary files, no native binary. `build.py` is the steward's extraction from the private campaign tree; it is not needed to replay.

## Not established

- Any bound on a bias of the binary64 numerator inputs, common (degree 0/1) or class-specific.
- The induced/direct split of the spin and orientation effects (the spin inputs are total-only).
- A helicity split; ε¹ (needs T1 weight 5); a second kinematic point.
- An external anchor of the 247-row coefficient on T1[7], T1[8]; the last four-line → 148 step of the 246/245/183 contributions has internal checks only.
- The per-parent share pole statements at Laurent level (not re-verified by the review).
- The two specific cluster cross-check configurations s43/s44 (see Disclosure (i)).
- An amplitude or a per-row sum: other parents feed T1[7] and T1[8].
