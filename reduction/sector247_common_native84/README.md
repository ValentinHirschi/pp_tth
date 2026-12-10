# Complete native-247 row on native 84: T1[5] and T1[6] at the 500 GeV Born point

This release gives the coefficient of the fixed native mask-247 row on the two three-line masters of paper T1 sector 82 (native mask 84, lines D3 D5 D7 → ρ5 ρ7 ρ2, a one-mass sunset):
- **T1[5]** = ε²(mTsq + v15)/(z2 z7);
- **T1[6]** = ε²(2 mTsq/z2 − v15/z5)/z7.

Each value is the **complete grouped class**: every daughter source of the row is grouped by label before every reduction, in both flavour sectors:
- **n_l⁰**: graph D0496.
- **n_l¹**: graphs D0937 + D0939 (per light flavour).

**What this is not.** Each value is the per-row term of **one parent row** (the 247 row) of the two-loop gg → tt̄H amplitude, at **one fixed kinematic point** (the archived 500 GeV event, binary64 inputs), **through the finite order only** (ε¹ is not available). It is **not an amplitude**, not a per-row total (other parents also feed T1[5] and T1[6], see [Do not double count](#do-not-double-count)), has **no helicity split** and is not a second-event result. **No external anchor of the 247-row coefficient on T1[5,6] exists**: the closed form, the released complete-95 map, the bank and the released 215-only share fix masters, conventions and one share, not the coefficient.

[Projections](projections.json) · [Exact coefficients](coefficients.json.gz) · [Fresh-field ledger extract](ledger.json.gz) · [Provenance](provenance.json) · [Clean replay](clean-replay.json) · [Manifest](MANIFEST.sha256)

**Complete class, column 16, boundary s4 (GeV⁻²), T1[5] + T1[6].**

| Flavour | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ (finite raw) | finite exp |
|---|---:|---:|---:|---:|---:|---:|
| n_l⁰ (D0496) | +8.721170573624e−5 | −1.062166245911e−3 | +5.885462155299e−3 | −1.382406508045e−2 | **+4.820547968227685e−2** | **+3.590245067452033e−2** |
| n_l¹ (D0937+D0939) | −4.359264331067e−6 | +6.233650027824e−5 | −3.536991903178e−4 | +9.655585003793e−4 | **−2.588000975716328e−3** | **−1.693357754969615e−3** |

**Class split** (s4, GeV⁻²; [projections.json](projections.json) `physics`, `class_split`):

| | induced, raw | direct, raw | induced, exp | direct, exp |
|---|---:|---:|---:|---:|
| n_l⁰ | +4.680524684604e−2 | +1.400232836234e−3 | +3.573598334535e−2 | +1.664673291719e−4 |
| n_l¹ | −3.106190450727e−3 | +5.181894750106e−4 | −2.197599737295e−3 | +5.042419823255e−4 |

There is no strong cancellation between the classes: a relative bias confined to one class moves the exp total by at most 1.30 times that bias (the n_l¹ induced class); a bias common to all classes rescales the total. Nothing in this release bounds either kind of bias of the binary64 numerator inputs.

**Conventions.**
- Units are GeV⁻². The tables show the raw Born interference at boundary s4. The exp column multiplies the whole Laurent series by $e^{2\gamma_E\epsilon}$.
- The observable is the bare, unaveraged $2\operatorname{Re}\sum_h B_h^\dagger G M_h$, with $g_s=|g_{Htt}|=1$, summed over helicities (no helicity split).
- The scale is $m_t=\mu=173.3$ GeV, taken as the decimal 1733/10. The chart is the crossed paper chart with $m_t=1$.
- Each loop has the raw measure $d^Dk/(i\pi^{D/2})$ with $D=4-2\epsilon$. The native phase is $-i/[(16\pi^2)^2m_t]$.
- Raw directions: X84 = T1[5]/ε² = (1+v15) W57 and Y84 = T1[6]/ε² = 2 W57 − v15 W35, with v15 = −8401556073671169/2251799813685248 on the crossed chart; W57 = I(D3, D5², D7²) and W35 = I(D3², D5², D7) in the native index order.
- The sunset virtuality is s = (p1+p5)² = 1 + v15 = −2.7310… < 0, equal to the native invariant t24 exactly: below threshold, the sunset is real and has no cut, so the i0 side plays no role.
- Spin scheme: the D0496 numerators of the central values are the linear spin fit L68 through D_s = 6, 8. See [Spin and orientation](#spin-and-orientation-total-class-exact-fits-gev).
- Column 16 is Born route A. The classes are **total** (every weighted 247 word), **induced** (the eight-line upper-row tails) and **direct** (total − induced, exact).
- Master sources: **s4** (the D0409-matched transport; central values), **s0** (the independent boundary) and the **native planar bank**. The bank is built from the s0 boundary: it is a **transport-route check with s0 lineage, not an independent master source**.

## Split by direction (complete class, s4, GeV⁻²)

| | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ |
|---|---:|---:|---:|---:|---:|
| n_l⁰ via T1[5] | 0 | 0 | +1.367335798e−3 | −3.382176718e−3 | +1.038657868e−2 |
| n_l⁰ via T1[6] | +8.721170574e−5 | −1.062166246e−3 | +4.518126357e−3 | −1.044188836e−2 | +3.781890100e−2 |
| n_l¹ via T1[5] | 0 | 0 | −1.542455423e−4 | +2.724427263e−4 | −1.409868777e−3 |
| n_l¹ via T1[6] | −4.359264331e−6 | +6.233650028e−5 | −1.994536480e−4 | +6.931157741e−4 | −1.178132199e−3 |

X84 starts at ε⁻¹ and Y84 at ε⁻². Weight 0 of T1[5] is zero in all three tables (and in the closed form); weight 0 of T1[6] is −1. Through ε⁰ the contraction needs T1 weights 0…4, which all three tables provide; ε¹ would need weight 5, which is not tabulated.

## Mapping, literal rows and census

The replay derives every structural statement from the tracked files, not from the producer:
- **Crossing.** The unique (gluon, top) crossing of the literal T1 propagators onto native 247 is the top-crossed one; native lines map D1→ρ1, D2→ρ4, D3→ρ5, D5→ρ7, D6→ρ8, D7→ρ2, D8→ρ3, and native 247 maps onto T1 223. There are 36 T1 rows below T1 223.
- **Literal rows.** T1[5] and T1[6] are byte-checked against the literal basis.m text in [paper-tables.json](paper-tables.json) (all 111 rows; their topologies equal those released with the T1[17]/T1[22] package). The Insertion text is parsed exactly and re-expressed as dotted native integrals; the result equals the fixture's raw directions, with (1 + v15) and v15 read off the crossed chart.
- **Virtuality.** The massive line ρ2 = l1 + p1 and the massless lines ρ5 = l1 + l2 and ρ7 = l2 + p5 make a one-mass sunset with external momentum p1 + p5. Through the crossing this is k2 − p_t̄; from the exact native event its square is exactly 1 + v15 = t24. The invariant convention is checked against the explicit event momenta (4.3e−16). The uncrossed native chart would give 1 + v15′ = −2.0747.
- **Released D0409 map.** The released complete-95 raw-to-canonical map gives S82_27 = W57 and S82_57 = W35 exactly through the same literal rows.
- **Census and routing.** The parents of 247 that contain native 84 are 246, 245, 215 and 119; 243 (lacks D3), 231 (lacks D5) and 183 (lacks D7) do not. The lattice between 247 and 84 has 15 masks below 247, 32 Hasse edges and 24 paths; the fit's chain order visits the 11 lower masks once, parents first. The producer's row-word counts into 84 (212: 12608, 116: 17656, 86: 15752, 85: 10560) equal the review's; the skip-level feeds 215→212, 215→86, 215→85 and 245→116 are the Mu11 definition words of the sources.

## Closed-form sunset and the complete-95 control

Sector 82 is a one-mass sunset, so the two masters have a closed form: a massless bubble (Γ functions) inside a one-mass bubble (Γ functions × ₂F₁; for s < −1 by the 1/z transformation with a real logarithm). The replay evaluates it in pure Python (Decimal, 52 digits; Laurent coefficients from a 64-point Cauchy contour at |ε| = 1/10), measure $d^Dl/(i\pi^{D/2})$ per loop, m_t = 1:

| Table | T1[5], weights 0–4 | T1[6], weights 0–4 |
|---|---:|---:|
| s4 | 2.823e−28 | 1.204e−28 |
| s0 | 2.682e−30 | 4.011e−31 |
| bank (s0 lineage) | 2.294e−31 | 9.682e−32 |

(max over weights of |closed form − table| / max(1, |table|)). The ε⁻² and ε⁻¹ terms vanish (< 3e−45). The review's own closed form agrees (5.5e−27 and 1.7e−27 against s4, 1.4e−29 and 8.4e−30 against s0, absolute). These are master-level checks of the tables and conventions, not of the 247-row coefficient.

**Controls that must fail, and do** (minimum over sources and rows, same metric): s = 1 − v15: 3.89; s = −v15 (the producer's rejected Q² = −v15): 3.80; the uncrossed chart (s = 1 + v15′): 0.122; s = v15 without m_t²: 0.181. The uncrossed control equals the review's (26.2 % and 12.2 % relative against s4).

**Complete-95 control.** The released complete-95 diagram (another parent, disjoint from this row) carries exact coefficients of S82_27 and S82_57. Rotated onto X84/Y84 with the literal rows and contracted with the s4 masters they reproduce its published T1[5], T1[6] contributions at all ten orders to 1.35e−40; with the uncrossed chart they miss by 82 % (the review: 1.35e−40 and 0.82417).

## Exact checks

- **Reconstruction.** Both fits (column 16, 152 functions; spin columns 19 and c′, 114 functions) use 262 CRT primes (16244 bits), 45 fit and 4 hold-out points per prime, 2 stability and 4 fresh primes, degrees ≤ 18. The shipped functions satisfy M > 2H² with **log2(M / 2H²) = 55.53 bits (main) and 76.97 bits (spin)**; the reviewer quotes 55.5 and 77.0 bits. That is a smaller margin than the 168–227 bits of the T1[17]/T1[22] release. It is a check conditional on the recovered height H, not an a-priori bound; the hold-out points, the stability and fresh primes of both fits and the review's fresh-prime cells below all agree.
- **Fresh-field ledger** ([ledger.json.gz](ledger.json.gz), an **extract** of the independent review's evaluations at primes 2^61 − 1 and 3·10^18 + 37 and regulators no producer record uses). Every shipped function is evaluated modulo those primes and must equal every recorded value: column 16 **2128/2128** (main ordering at both primes, the alternative lower plans, the other 247 ordering k-alt, and the main ordering swept in reverse; 152 functions each) and spin **456/456** (114 functions). The four single-source shares (from246, from245, from215, from119) sum to the complete class (32/32); the 215-only share equals the class in 0/32 cells. The review's three route corruptions all differ from the shipped functions in every X84/Y84 cell (32/32 each): mid 244 rotated onto span{UNIT, D5dot}, master-free sector 118 silently dropped, row words routed to 212 lost.
- **The released 215-only share.** The released `sector247_feed` rows S82_27/S82_57 are the 215-only share of this row. Rotated onto X84/Y84 they equal the review's from215 share at its fresh primes in both orderings (128/128), differ between the orderings, and equal the complete class in 0/16 functions: **never add them to the class**.
- **Exact identity with the released packages.** Every function this chain shares with a released fixture is identical as an exact rational function of ε: five-line 244, 214, 213, 117, 87 (A/B: 80/80 column 16, 60/60 spin), four-line 212 (X212, Y212: 16/16 and 12/12; its spin fixture's other functions A/B 213, 214, 244 and alpha/beta 215, 245: 60/60), T1[20]/T1[21] (A/B 214, 87: 32/32 and 24/24; X86 = c21 × the released X86 with c21 = qsq − v15 + v23 read off the literal T1[21]: 8/8 and 6/6, while X86 without c21 equals in 0/8), T1[17]/T1[22] (A/B 213 via 149, A/B 117 via 101: 32/32 and 24/24) and T1[9]/T1[10] (A/B 244, 117: 32/32 and 24/24). The column-16 counts equal the review's; the review compared 48 cells with the native-100 fit before its release, including alpha/beta 245, which that package does not ship.
- **Empty groups fail.** Every check group must compare something: a group that compared nothing fails the replay.

## Recontraction and comparisons

- **126 producer numbers.** For both flavours and all three classes: Born s4 and s0 at ε⁻⁴…ε⁰, the finite exp values at s4 and s0, and the T1[5]/T1[6] split at s4. The replay reproduces all 126 to 3.6e−16 relative (the producer printed 16 digits).
- **s4 − s0 and the bound.** max_k |Born s4 − s0|, max_k |z s4 − z s0| and the propagated T1 bound at every order (36 figures) agree with the producer to its printed 5 digits.
- **The review's 19–22-digit contraction** (every order, s4 and s0, raw and exp, both flavours, three classes): 60/60 to 8.9e−19.
- **Negative controls in the contraction**, each moving the finite values: uncrossed chart (the same W57/W35 combination re-expressed with v15′; about 20 %), X84 sign flip (43 %–122 %), Y84 sign flip (78 %–157 %), row swap 5 ↔ 6 (161 %–233 %). The uncrossed, flip and bank contractions reproduce the producer's own control numbers to 2.9e−16 (the producer ran no row swap). The bank differs from s4 by 2.1e−30 (n_l⁰) and 1.1e−31 (n_l¹) in the Born orders.

## Uncertainties, kept separate (GeV⁻², finite raw, complete class)

| | n_l⁰ | n_l¹ |
|---|---:|---:|
| propagated T1 error bound (s4 table errors × \|coefficients\|) | 5.7609e−27 | 3.3515e−28 |
| max over orders \|Born s4 − s0\| | 2.0653e−30 | 1.0472e−31 |
| binary64 m_t instead of 1733/10 (prefactor only, −6.56e−17 relative) | −3.162e−18 | +1.698e−19 |
| spin scheme P − L68 (D0496, total class) | +1.047e−12 | — |
| orientation D0939 − D0937 (total class) | — | −3.214e−14 |

**Binary64 m_t control.** Replacing the decimal m_t = 1733/10 by its binary64 value changes only the explicit 1/m_t of the native phase, by −6.56e−17 relative: the shifts above, far below every other uncertainty. The producer quotes a direct-class bound equal to the sum of the total and induced bounds (1.1428e−26, 7.5284e−28); the bound from the direct coefficients themselves is 1.5678e−27 and 8.2548e−29. **A common degree-0/1 bias of the binary64 numerator inputs is not bounded** by anything here: the transport bound covers the masters only.

## Spin and orientation (total class, exact fits, GeV⁻²)

Formed exactly from the producer's spin fit (column 19 and c′ = column 1 of the c′ fit) before contraction; s4 masters. **The spin inputs are total-only** (the amended rows119-spinT and the total spin rows of the other sources), so **the induced/direct split of these effects is not established**.

| Effect | finite raw | finite exp |
|---|---:|---:|
| n_l⁰ P − L68 = packed col 19 + c′ε² | +1.04718583048e−12 | +6.22498985405e−13 |
| … packed col 19 (2c′ + 3c′ε) | +1.02838348863e−12 | +6.06171285808e−13 |
| … c′ε² | +1.88023418574e−14 | +1.63276995976e−14 |
| n_l⁰ L67 − L68 = c′(1+ε)/2 | +3.11934441165e−13 | +2.01344778733e−13 |
| n_l⁰ L78 − L68 = −c′(1+ε/2) | −7.33546020346e−13 | −5.02293472027e−13 |
| n_l¹ orientation D0939 − D0937 | −3.21449602687e−14 | −2.21341067583e−14 |

All agree with the producer and with the review; the packing quantization col 19 − (2 + 3ε)c′ is 1.0e−29 (raw), as the review found.

## Do not double count

- **Shares are never added.** The single-source shares (from246, from245, from215, from119) are ordering-dependent routing ledgers contained in the complete class. They carry spurious poles and must never be added to it, to each other across orderings, or to anything else.
- **The released 215-only share is contained here.** The `sector247_feed` rows for S82_27/S82_57 are the from215 share of this same row (equal to the review's share, above). They must never be added to the class.
- **Other parents feed T1[5] and T1[6].** The released complete-95 diagram, for example, is a disjoint parent that also projects onto these rows; the per-row sum over parents is open.
- **Other 247 projections.** The four-line, five-line, T1[20]/T1[21], T1[17]/T1[22] and T1[9]/T1[10] packages share intermediate functions with this chain (identical, above) but project onto other rows.

## Coverage

Counted by the replay from the Git objects of the released packages at the release parent: the public 247-row projections cover **32/36** rows below T1 223; this release adds T1[5] and T1[6], so **34/36**. Rows 7 and 8 remain open. Work in progress elsewhere is not counted, and no amplitude total is formed. (The producer's handoff said 22/36 → 24/36 and the review, before the T1[9]/T1[10] release, 30/36 → 32/36; both are superseded by the count above.)

## Provenance of the two fits

| Product | fitK.py | chainK.py |
|---|---|---|
| fit84 (column 16, 152 functions) | 90534ae19a7f6c01361d54c45018d9e58e30c6dc6609b8781998ff3618b8fb49 (before the amendment) | 2dd6c8c6136ccee7c412dc9ea2b24764bfe58fca4d8edd5be4bbe5d403468dad |
| spin84 (columns 19 and c′, 114 functions) | bfccc6406c8c2594868d204f6e47024edbdab03857f40be0cc04cdf77a723967 (amended: a fail-fast row-key precheck) | same |

The producer's provenance-inputs.json was overwritten after the spin amendment and lists the amended fitK.py for every product; that is wrong for fit84, whose script digest comes from the producer's first provenance record and staging receipts. **The fitK.py that produced fit84 is not kept in the native-84 producer directory**; a byte-identical copy (same SHA-256) is kept in another producer directory of the same campaign. **The reviewer validated fit84 independently** of that script, by its fresh-prime evaluations (2128/2128), which this replay re-checks.

**Public digest pins** of the private chain inputs (file name and SHA-256; the files stay private; which configuration uses each is in [provenance.json](provenance.json) `chain_inputs_by_file`):

| File | SHA-256 |
|---|---|
| rows246.pkl | 8d7f155d13dd87b9c1d88e327a819a300da5a7b4fdb33e55340a35c9f7c64481 |
| plan214.pkl | 96814cda7a7b3faf067da842cdc9bb12f0ddb8af64183e0bae62e4a5eb452a27 |
| plan87.pkl | 6317c4f24c8d65466ae5bfd6b6d0a71c6d7660aaf1daf398526290d1a270a716 |
| plan118.pkl / plan118-alt.pkl | 5bc65e645603e548b07861fb7c43639ca2c96da1e8aad3cc3e994b9b2e8d5644 / c3ee9b7e15598753e68116c7310f28ad98d8540df1235d93b9ba55e15c349376 |
| plan116.pkl / plan116-alt.pkl | fa92fff65c589ef70ed6dd3c4a2f17178a37967fc2994d542c4699e6e86dfcf4 / 48fb256083f115ec3fcf7d11d8d2d42a7a3185707eb6cd792e7f1c77fb937910 |
| plan86.pkl / plan86-alt.pkl | 4d4c208043529d5bc4c6234a2b91e8bfbdd1ace068d848d518f4e33252987267 / 5fc1d55710622aee24aed6424910b7276d24e2043e147632a83e4a42450c1967 |
| plan85.pkl / plan85-alt.pkl | f027f421898b074821bfae53e3694bab7b9340f86feb7aee2917ece11c5db39d / f23baed7910a6ccaba59a80d67f416a6a9f740bddb03adffc72c9bbca58eeaed |
| plan84.pkl / plan84-alt.pkl | aae107eaa3a0f98822c5b7bd750f9e9f947aadc38cd3727f13c3b220d6cd6f4a / 8d9dd22e8ec4972fea2fd6e6e342c267fdb0b55ab00d70908590e1319e1ccf02 |
| rows119-spinT.pkl (amended, total-only; spin fit only) | f3a7ff83827573771cb4e211fe6c69fb925c24e2ffbd890fd7b253f95b21474a |
| sec.py | 3be83d5b52be3e0ac4ec0e90f2f1ed6fe052ce19935ff9e25eda289d6f949b5a |
| k-alt inputs: rows119/215/245/246-kalt.pkl, plan119/215/245/246-kalt.pkl, plan244/214/213/117/87-kalt.pkl | 13 digests in [provenance.json](provenance.json) `chain_inputs_by_file` |

## Disclosures

- **The k-alt KeyError.** With the default plan212, the producer's k-alt cross-check stopped on a KeyError. It means: 708 words on mask 212 are absent from the default plan212 target list; all of them are covered by plan212-alt (which the complete k-alt cross-check uses); they arise only in the k-alt ordering (from k-alt rows and k-alt plan normal forms); the main ordering drops no word (the review's driver checks every word at every mask). Plan coverage only; no value is affected. The review's word ledger is summarised in [ledger.json.gz](ledger.json.gz) (`kalt_default_plans`).
- **Spin inputs are total-only** (above).
- **A common degree-0/1 bias in the binary64 numerator inputs is unbounded** (above).
- **Scope:** one fixed event with binary64 inputs; the coefficients are exact in ε at that event, not functions of the kinematics.
- **The 215-only share must never be added to the class** (above).
- **Inherited, not re-derived by the reviewer:** the six-line source rows and the Mu11 direction of 245/215 come from released work; the review checked them only through exact agreement of the released mids.
- **Reach of the reviewer's own solver.** The reviewer's own sector-84 solver confirms sector 84 directly only up to rank 2 with one dot (180/180 targets at a fresh prime; a rank-4/dots-3 run was stopped unfinished). Higher ranks are covered through the exact fresh-prime agreement of the plan-engine reduction with the shipped functions (2128/2128). A first version of that solver had a pivot-substitution sign error of its own (fixed; its output kept by the reviewer).

## Independent review

Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate

The review froze its criteria before opening any result value, derived target, basis and routing blind and ran its own driver (dynamic sector discovery, one global block-triangular basis change) on the shared reduction engine and the stored plan IBP systems at fresh primes. Its verdict was "release after the listed fixes". Its gates and how this package meets them:

| # | Gate | How met |
|---|---|---|
| O1 | Coverage recounted from Git | 32/36 → 34/36, counted by the replay from the released packages at the parent ([Coverage](#coverage)). |
| O2 | Per-product script digests; public digest pins | [Provenance of the two fits](#provenance-of-the-two-fits); every pin in [provenance.json](provenance.json). |
| O3 | Reconstruction margin and fresh-field ledgers | 55.53 / 76.97 bits; [ledger.json.gz](ledger.json.gz) re-checked in full. |
| O4 | Portable stdlib package | Pinned fixtures and [MANIFEST.sha256](MANIFEST.sha256); byte-identical [projections.json](projections.json); clean `git archive` replay on several CPython versions ([clean-replay.json](clean-replay.json)); [test_release.py](test_release.py) negative controls that each fail for their stated reason (flipped Y sign, uncrossed v15, ε power off by one, swapped rows 5/6, wrong 244 span, dropped 118, dropped 212 row words, the 215-only share used as the class, shares added to the class, stale coverage, binary64 m_t as central value, planted host/user/path and more); a hygiene scanner that also scans its own sources. The producer's replay script is not shipped: it needs a package runner, a temporary directory and private sibling directories. |
| O5 | Binary64 m_t control; no external anchor | Both above. |
| O6 | Disclosures | [Disclosures](#disclosures). |

## What is shipped and what stays private

Shipped: the exact coefficient functions of the whole chain fit (X84, Y84 and every intermediate and source function: A/B 244, 214, 213, 117, 87; X/Y 212; X86; alpha/beta 245, 215), column 16 (total and induced, 152 functions) and the spin columns (total, 114 functions); the literal T1 tables; **extracts** of the review's fresh-field evaluations, of the producer's reference numbers and of the review's numbers and statements; provenance by role, file name and SHA-256.

Left out, and why:
- the producer's and the review's logs, scripts, plans, pickles and run directories: they embed absolute paths, and none is needed to replay; the private files are pinned by SHA-256 in [provenance.json](provenance.json) and were not edited;
- from the cluster record: job descriptions, local scheduler times without a zone, thread and account labels and a check file with an absolute cluster path; the jobs are listed in UTC in [provenance.json](provenance.json);
- the producer's replay script (above);
- private sibling fits in review: the review found every shared function equal; they are not named here.

## Evidence, counts and costs

| Stage | What |
|---|---|
| Producer cluster | pilot attempt failed after 9 s (staging omission, no computation); pilot 4 CPUs 8 min 19 s (peak 5.96 GB); full job 16 CPUs, fit 15126 s (peak 43.5 GB), its spin stage crash-looped and the job was cancelled after 9 h 15 min (about 4.1 h lost); spin rerun 16 CPUs, 3 h 13 min 32 s elapsed, 25 h CPU (spin fit 11604 s, peak 29.7 GB); cost-free allocation. Times in [provenance.json](provenance.json), UTC. |
| Producer local | plans 118 52 s, 116 8.0 min, 86 9.5 min, 85 1.7 min, 84 9.7 min (≤ 4.5 GB, single thread). |
| Independent review | local, at most two single-thread workers, no cluster job: about 900 s of driver and solver runs, about 1200 s lost to a faulty solver run of its own and a rank-4 solver run stopped after 40 CPU-min. |
| This release's replay | clean `git archive` of the local candidate `a49aa55` on CPython 3.11, 3.12, 3.13 and 3.14 (standard library only) and 3.14 with mpmath: `release.py` 40–46 s, `test_release.py` 271–331 s (92 tests, 0 failed; the mpmath cross-check of the constants, Γ and ₂F₁ runs only where mpmath is installed). The receipts in [clean-replay.json](clean-replay.json) are of that candidate, because a receipt cannot be inside the commit it certifies; the public commit differs from it only in that file, this row and MANIFEST.sha256, and was re-verified from a clean archive after the push. |

## Reproduce

```
python3 -B -I reduction/sector247_common_native84/release.py            # replay, compares with projections.json
python3 -B -I reduction/sector247_common_native84/test_release.py       # positive replay and corruption controls
rev=HEAD; work=<an empty directory>
git archive "$rev" | tar -x -C "$work"
python3 -B -I "$work/reduction/sector247_common_native84/verify_archive.py" --revision "$(git rev-parse "$rev")"
```

Standard-library Python 3.10 or newer; no network, no temporary files, no native binary. `build.py` is the steward's extraction from the private campaign tree; it is not needed to replay.

## Not established

- Any bound on a bias of the binary64 numerator inputs, common (degree 0/1) or class-specific.
- The induced/direct split of the spin and orientation effects (the spin inputs are total-only).
- A helicity split.
- ε¹ (needs T1 weight 5).
- A second kinematic point: the coefficients are exact in ε at one fixed event, not functions of the kinematics.
- An external anchor of the 247-row coefficient on T1[5,6]: none exists.
- An amplitude or a per-row sum: other parents feed T1[5] and T1[6]; rows 7 and 8 below T1 223 are open.
