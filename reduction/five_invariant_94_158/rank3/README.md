# Numerator-rank-3 five-invariant maps for native 94 and 158

This directory gives exact maps over $\mathbb Q$ for **all 171 numerator-rank-3 words of each native mask**, 342 in total. They express each word in the literal T1 rows of its sector as a rational function of $\epsilon$, $h=m_H^2/m_t^2$ and the five invariants $s,t_{13},t_{14},t_{23},t_{24}$, all independent. Together they contain **2,900 word/row coefficients and 34,250,260 integer monomials**. They extend the rank ≤ 2 release in the parent directory (124 words per mask) to 295 of the 580 native words per mask. The remaining 285 words per mask have numerator rank 4–6 and are a separate research problem. [Rank ≤ 2 release](../README.md) · [Object inventory](data/inventory.json)

| Native mask | T1 sector | Canonical rows | Words | Coefficients | Monomials | Largest integer | gzip |
|---:|---:|---|---:|---:|---:|---:|---:|
| 158 | 124 | 2, 3, 4, 7, 8, 16, 51, 52 | 171 | 1,363 | 9,517,434 | 39 bits | 52.8 MB |
| 94 | 122 | 1, 4, 5, 6, 14, 15, 21, 49, 50 | 171 | 1,537 | 24,732,826 | 53 bits | 161.8 MB |

Each word is one gzip JSON file under `data/objects/<mask>/`. These are the producer's grouped reconstructions, byte for byte, and each is stored once. Every value is an **overlap** with the existing fixed-chart 500 GeV result of its mask, never a new amplitude increment.

## Evaluate a new point

From a Git checkout or an unpacked Git archive, run this at the repository root. Evaluation needs Python 3.11 or later and nothing else. Coordinates and $\epsilon$ may be integers or fraction strings.

```sh
python3 -B reduction/five_invariant_94_158/rank3/point3.py \
  --mask 158 --chart '3/7,41,-23,-6,-5,-14' --eps 7/19 --out /tmp/ttH-r3-158.json
```

The chart is $(h,s,t_{13},t_{14},t_{23},t_{24})$ in units of $m_t^2$, as in the rank ≤ 2 release. The default word is the representative A, `(0,1,2,1,2,0,-1,1,0,0,-2)`, with the largest single-word 500 GeV contribution. Its row-2 coefficient is `3143409825923/189295608320` and its row-16 coefficient is `400067714937/338027872`; row 16 multiplies $T1[16]/\sqrt{G_4}$. For mask 94 the default word is its mirror `(0,1,2,1,2,0,1,-1,0,0,-2)`. `--word` selects another word, `--all` evaluates the 171-word block, and `--restrict` prints every $b_{w,r}$ as an exact rational function of $\epsilon$ at fixed kinematics. The replay checks both documented outputs against an exact scalar IBP solve. [Point evaluator](point3.py) · [Expected outputs](data/examples3.json)

The reader is a single standard-library module. `load_word(mask, word).at(eps, h, s, t13, t14, t23, t24)` returns `{row: Fraction}`. `.restrict(h, x)` returns numerator and regulator-denominator coefficients in ascending $\epsilon$ powers, and the kinematic denominator. `.at_mod(eps, h, x, p)` evaluates modulo a prime. `Block(mask)` loads all words. It offers `at_Q`, `restrict` and `at_mod` with the same `(word, row)` keys as the rank ≤ 2 reader. A point on a declared denominator raises `PoleError` and names the factor. [Readable evaluator](evalobj3.py)

## Map, coordinates and conventions

$$
I_w=\sum_r b_{w,r}\,\frac{T1[r]}{\mathrm{root}_r},\qquad
b_{w,r}=\frac{N_{w,r}(\epsilon,a_1,a_2,a_3,r_1,r_2,r_3)}{\mathrm{scale}_{w,r}\;\prod_{(a,b)}(a+b\epsilon)^{k_{a,b}}\;\prod_f f(x)^{k_f}}.
$$

The numerator has integer coefficients. It is stored in **adapted coordinates**, a unimodular affine change of the six kinematic variables:

| Mask | $a_1$ | $a_2$ | $a_3$ | Rational axes $(r_1,r_2,r_3)$ | Inverse |
|---:|---|---|---|---|---|
| 158 | $1-t_{14}$ | $1-t_{24}$ | $h+2-s-t_{13}-t_{14}-t_{23}-t_{24}$ | $s,t_{13},t_{23}$ | $t_{14}=1-a_1,\ t_{24}=1-a_2,\ h=a_3+s+t_{13}+t_{23}-a_1-a_2$ |
| 94 | $1-t_{13}$ | $1-t_{23}$ | $h+2-s-t_{13}-t_{14}-t_{23}-t_{24}$ | $s,t_{14},t_{24}$ | $t_{13}=1-a_1,\ t_{23}=1-a_2,\ h=a_3+s+t_{14}+t_{24}-a_1-a_2$ |

Here $a_1=2p_1\!\cdot p$, $a_2=2p_2\!\cdot p$ and $a_3=2p_t\!\cdot p_{\bar t}$, where $p$ is the spectator top ($\bar t$ for 158, $t$ for 94). The spectator top enters the integrand only through these three invariants. The $(a_1,a_2,a_3)$ total degree of each word equals its spectator-top numerator rank, which was measured for all 342 words. The 48 words per mask with spectator rank 0 have no $a_3$ dependence and are therefore independent of $h$. The other invariants and the Mandelstam conventions are those of the rank ≤ 2 release. [Coordinate conventions](../README.md#evaluate-a-new-point)

In each JSON object, `rows` lists `row`, `den_exponents`, `scale` and `terms`. A term is `[[k_eps,k_a1,k_a2,k_a3,k_r1,k_r2,k_r3], "integer"]`. `kinematic_factor_polynomials` gives each named factor as monomials in $(s,t_{13},t_{14},t_{23},t_{24})$. A regulator factor `eps:a+be` means $a+b\epsilon$. Rows absent from an object are exactly zero. This holds for row 52 or 51 of five 158 words and row 50 or 49 of two 94 words. The other metadata (`fit_primes`, `holdout_primes`, `seconds`) is producer provenance.

**Declared poles.** These are all the denominator factors that occur, with the largest power in any coefficient:

| Mask | Kinematic factors (max power) | Regulator factors $a+b\epsilon$ (max power) |
|---:|---|---|
| 158 | $1-t_{23}$ (7), $1-t_{23}-s$ (4), $G_3=(1-t_{13})(1-t_{23})-s$ (3), $1-t_{13}$ (3), $\lambda=(t_{13}+t_{23}-2)^2-4s$ (2), $s$ (2), $t_{13}$ (2), $s+t_{13}+t_{23}-1$ (2), $s+t_{13}+t_{23}-2$ (2) | $\epsilon$ (4), $\epsilon-1$, $2\epsilon-1$ (2 each), $3\epsilon-1$, $3\epsilon-2$, $2\epsilon-3$, $\epsilon+1$, $3\epsilon+1$ (1 each) |
| 94 | $s+t_{24}-1$ (7), $s+t_{14}-1$ (4), $1-t_{24}$ (4), $U_4=(1-t_{24})(2-t_{14}-t_{24})-s(2-t_{24})$ (4), $G_3=(1-t_{14})(1-t_{24})-s$ (3), $s$ (3), $s+t_{14}+t_{24}-1$ (3), $\lambda=(t_{14}+t_{24}-2)^2-4s$ (2), $t_{24}$ (2), $s+t_{14}+t_{24}-2$ (1) | $\epsilon$ (4), $\epsilon-1$, $2\epsilon-1$ (2 each), $3\epsilon-1$, $3\epsilon-2$, $2\epsilon-3$, $\epsilon+1$, $2\epsilon+1$, $4\epsilon+1$ (1 each) |

The factor $2\epsilon-3$ first appears at rank 3. No denominator depends on $h$ or on the spectator invariants. The independent review evaluated every numerator at generic points of each encoded surface in a fresh field, so no encoded factor is spurious. [Independent review](#independent-review-and-release-conditions)

**Poles versus pivot-plan singularities.** The scalar oracle replays a *recorded* Laporta pivot plan, which is valid only at generic points. It therefore fails on more surfaces than the map has poles. The validator separates the two cases on word A and its mirror. On $\lambda=0$, $G_3=0$ and $s+t_a+t_b-1=0$, exactly the rows carrying the vanishing factor have a pole. The other rows stay finite, and the recorded plan reports "replay pivot changed". On $t_{14}=1$ and $t_{24}=1$ for 158, the map and the oracle are both finite and equal. On $t_{13}=1$ and $t_{23}=1$ for 94 ($p_1\!\cdot p_t=0$ or $p_2\!\cdot p_t=0$), **the recorded plan breaks but the map has no pole**: it is polynomial in those variables. In $\epsilon$, the oracle also fails at $\epsilon=\pm1/2$ through its $\Gamma$-function prefactors, and at $2/3$ and $3/2$ through pivot changes, where word A has no declared pole. At $\epsilon=0$ and $1/3$ it has declared poles. Off its declared factors the map is the polynomial or rational continuation. A finite map value on an oracle-breakdown surface is therefore meaningful but has no direct oracle value. [Singular-surface records](data/evidence/validate3.json)

**Roots, sheets and masses.** Each $b_{w,r}$ is rational. The only root among these rows is $\sqrt{G_4}$ on row 16 of 158 and $\sqrt{G_3}$ on row 14 of 94. In both cases the radicand equals the declared $\lambda$ of that mask exactly, which the 500 GeV fold checks symbolically. At a physical endpoint, use the T1 values on its physical sheet with the principal-sheet root, as in the rank ≤ 2 release. The 500 GeV chart uses the archived binary64-derived $h=2343056035488559/4503599627370496$, and paper1 uses $h=1562500/3003289$. The Born measure inherits $m_t=173.3$ GeV as the binary64 value $3048725841497293/17592186044416$. Replacing it by $1733/10$ changes every 500 GeV interference below by a relative $1/15243629207486464\approx6.56\times10^{-17}$. [Rank ≤ 2 sheet conventions](../README.md#two-physical-endpoints)

## Validation

The producer validated **every one of the 342 words** with the full suite. The suite uses two exact rational charts per word with random $h$ and $\epsilon$, and paper1 at two values of $\epsilon$, all against the scalar oracle over $\mathbb Q$. Each word is identical as a rational function of $\epsilon$ to the archived exact 500 GeV map, and agrees with the alternate elimination order at 12 points modulo 2147482801. Its expansion to the original variables reproduces the certified per-variable degrees and the $h$ survey. Four mutations are caught. The A–E words also agree with an independent dense reconstruction (6,446 and 310,294 coefficients for A and B). [Producer per-word records](data/producer-validate-158.json.gz) · [Mask 94 records](data/producer-validate-94.json.gz)

This release adds held-out checks in its replay. None of them read producer outputs. The oracle is the tracked native outer reduction, whose inner table and plans the fixed-chart replay regenerates.

| Held-out check (this release) | 158 | 94 |
|---|---:|---:|
| All 171 words, 2 random $(h,x,\epsilon)$ points mod the fresh prime 2147482481, recorded plan | 2,736 / 2,736 | 3,078 / 3,078 |
| All 171 words, 2 points mod the fresh prime 2147482417, alternate elimination order | 2,736 / 2,736 | 3,078 / 3,078 |
| Exact over $\mathbb Q$: random rational chart with random $h$, paper1, $h=-23/41$, $h=0$; 8 stratified words | 4 × 64 | 4 × 72 |
| Mutations caught by the fresh-field oracle: integer +1, kinematic power +1, regulator power −1, other mask's coordinates | 4 / 4 | 4 / 4 |

The stratified words are A–E or their 94 mirrors under slots $6\leftrightarrow7$, $8\leftrightarrow9$. The other strata are the largest word, the word with the largest integer, a word with a structurally zero row and the smallest dotted $h$-independent word. Rows absent from an object must vanish in the oracle. Neither fresh prime was used by the producer or by the independent review. A random rational draw at which the recorded oracle plan fails is redrawn and recorded with any declared factor vanishing there. One 94 draw had $t_{24}=0$, a declared denominator. [Validator](validate3.py) · [Records](data/evidence/validate3.json)

**CRT hardening.** The producer accepted a lift with $n$ fit primes when it agreed with the single next prime. The tightest words reached 98.06 % (158) and 95.75 % (94) of the Wang bound. `crt.py` now requires agreement with **every** remaining stored prime, together with a denominator invertible modulo each. Rerun on the producer's per-prime residues, it reproduces all 342 objects exactly with the same number of fit primes. It also checks every shipped coefficient against every stored prime: 38,069,736 checks for 158 (four primes) and 148,396,956 for 94 (six primes: 2147482877, 2147482921, 2147482937, 2147482943, 2147482949, 2147482951). Two failing mutations confirm the hardening. First, one corrupted residue on the last unused prime of the tightest word is accepted by the old single-prime rule and rejected by the new rule. Second, a synthetic coefficient $1/p$ is rejected as non-invertible modulo $p$. The residues (0.9 GB) are regenerable and not part of the archive. The audit therefore reruns only with `--producer`. [Hardened lift and audit](crt.py) · [Audit record](data/crt-audit.json)

## 500 GeV fixed-chart controls

For each mask, the whole 171-word block is restricted to the archived 500 GeV chart. It equals the archived fixed-chart map **identically in $\epsilon$** for all 1,363 / 1,537 coefficients. Exact Born-first kernels from the objects and from the archived map are identical in both all-spin flavour projections. Folding them with the transported T1 rows from **both** stored boundaries gives these signed finite interferences, in GeV$^{-2}$. The convention is $2\,\mathrm{Re}[-iS/((16\pi^2)^2m_t)]$. The $n_l^1$ column is D0937+D0939 per light flavour and $n_l^0$ is D0496. The exponential form multiplies the Laurent series by $\exp(2\gamma_E\epsilon)$ before taking the finite part.

| 171 rank-3 words (overlap, not increment) | $n_l^1$ raw | $n_l^1$ exponential | $n_l^0$ raw | $n_l^0$ exponential |
|---|---:|---:|---:|---:|
| Mask 158, boundary s4 | −9.7376757081754051e−4 | +2.7524002819665199e−4 | −5.7015441130288318e−3 | +7.8420438615639992e−3 |
| Mask 158, boundary s0 | −9.7376757081754051e−4 | +2.7524002819665199e−4 | −5.7015441130288318e−3 | +7.8420438615639992e−3 |
| Mask 94, boundary s4 | +3.2614006795586859e−3 | +2.9494172517942208e−3 | −2.1583854878029040e−1 | −1.4352377500818563e−1 |
| Mask 94, boundary s0 | +3.2614006795586859e−3 | +2.9494172517942208e−3 | −2.1583854878029040e−1 | −1.4352377500818563e−1 |

At every order from $\epsilon^{-4}$ to $\epsilon^0$, the s4 and s0 values agree within their combined propagated bounds. The largest finite gaps are $1.9\times10^{-24}$ and $1.9\times10^{-23}$ (158), and $6.8\times10^{-25}$ and $3.5\times10^{-23}$ (94). The corresponding bounds are $2.4\times10^{-20}$, $2.9\times10^{-19}$, $4.3\times10^{-21}$ and $1.6\times10^{-19}$. The stored reference holds 35 digits, and the replay requires agreement to $10^{-33}$. [Fold](physical3.py) · [Full record](data/evidence/physical3.json) · [Reference values](data/physical3-reference.json)

**Sheet controls: complex projection versus real Born interference.** Conjugating the stored masters changes the **complex projected finite part** by 95.5 % / 170.6 % (158, $n_l^1$ / $n_l^0$) and 18.5 % / 40.5 % (94). The **real raw Born interference** changes by only $3.7\times10^{-11}$ / $4.1\times10^{-11}$ (158) and $1.3\times10^{-12}$ / $8.0\times10^{-13}$ (94). The real part of each kernel is tiny compared with its imaginary part. Its $L^1$ ratio is $9.7\times10^{-11}$ / $2.4\times10^{-11}$ for 158 and $2.3\times10^{-10}$ / $7.2\times10^{-11}$ for 94. Master conjugation therefore barely moves $2\,\mathrm{Re}$. Flipping the sign of the labelled root does move the physical result: by 890 % / 2,724 % of the real raw Born interference (158) and 7.0 % / 15.7 % (94). The complex-part changes for that flip are 819 % / 1,527 % and 8.8 % / 15.6 %.

**Single words and weight-five cancellation.** For **24 dotted words in each mask**, the kernel of the isolated word has $\epsilon^{-5}$ terms, on row 51 for 158 and row 49 for 94. The isolated finite part of such a word needs the $\epsilon^5$ (weight-five) coefficient of the canonical T1 row. Neither bank contains that coefficient. The 24 single-word finite parts per mask are therefore listed as **incomplete**. Each record includes the exact omitted $\epsilon^{-5}$ kernel coefficients and names the missing input. The other 147 single-word values are complete. The block kernel has no $\epsilon^{-5}$ term. Summed over the 24 words, the exact rational $\epsilon^{-5}$ coefficients vanish for every row, column and real/imaginary part. Removing any one of them leaves 4 nonzero coefficients. By linearity, the truncated single-word finite parts add up to the block value to within $3\times10^{-36}$ at 60 digits. [Per-word values and omitted terms](data/evidence/physical3.json)

Signed graph weights for these projections exist only at the 500 GeV event. The producer also folded the raw word integrals at paper1 with both boundaries, and all 171 words per mask lie within the transport bounds at every order. Adding this block to the 124-word rank ≤ 2 block gives a 295-word partial overlap. Its raw values are $+3.97\times10^{-5}$ / $+6.086\times10^{-2}$ GeV$^{-2}$ for 158 and $-6.530\times10^{-3}$ / $-2.745\times10^{-2}$ for 94 ($n_l^1$ / $n_l^0$). The new amplitude increment is zero. [Producer physical records](producer/out/physical-block158.json) · [Mask 94](producer/out94/physical-block94.json)

## Costs

All times are on the shared 384-core login node at load averages of roughly 150–700. They are wall seconds unless marked CPU. Each row states its scope, and dashes mark costs that were **not measured**. [Machine-readable costs](data/costs3.json)

| Stage | 158 | 94 | Source |
|---|---:|---:|---|
| Matched single word B, dense tensor in original variables, 1 prime: points / wall / CPU / peak RSS | 1,747,200 / 840.7 s / 6,135.6 CPU-s / 732 MB | – | producer |
| Same word B, sparse lower set in adapted variables: points / wall / CPU / peak RSS (identical 310,294 coefficients) | 124,362 (+40) / 86.6 s / 463.6 CPU-s / 231 MB | – | producer |
| Matched word A, dense / sparse: wall, CPU | 15.9 / 6.4 s; 88.5 / 10.1 CPU-s | – | producer |
| Block probe set per prime: sparse union / block-wide dense (dense not run) | 429,136 / 3.6e6 (39.6 GB array) | 878,550 / 7.4e6 (91 GB array) | producer |
| Probes per point | ≈ 4.7 ms, nearly independent of the number of words | same evaluator | producer |
| Reconstruction per prime, 3 groups: CPU / peak RSS | 2,159–3,452 CPU-s / 1.8 GB | 4,593–7,565 CPU-s / 2.4–4.0 GB | producer |
| Primes run; lift of all words; two held-out primes | 4; 225 s; 87–143 s | 6; 923 s; 378 s | producer |
| Producer validation, all 171 words (CPU) | 4,257 CPU-s | 9,927 CPU-s | producer |
| Hardened CRT audit, both masks, 12 processes | 196 s for both | | this release |
| Held-out validation in this release: all words mod $p$ (oracle 6.5–7.8 / 7.4–9.7 s, map 28–32 / 61–69 s per prime), 4 exact charts, mutations, surfaces | 534 s for both masks in the clean-archive replay | | this release |
| **Fresh-point map use**, single thread, at load 450–650: block load / exact $b$ at one point / restriction to $\mathbb Q(\epsilon)$ / one mod-$p$ point | 43 s / 104–127 s / 113–125 s / 16–17 s | 285 s / 267–326 s / 261–316 s / 43–48 s | this release |
| Same, independent review on a quieter node: load / exact $b$ at a fresh point / mod $p$ | 14.5 s / 48.3 s / 9.1 s | 35.7 s / 178.8 s / 27.7 s | review |
| Single word: A / B exact at a fresh point (review) | 0.020 / 1.19 s | 0.046 / 1.67 s (mirrors) | review |
| 500 GeV specialisation of the whole block (dyadic chart), after a 35 / 185 s load | 168 s | 561 s | this release |
| Born kernels, object and archived map, both flavours | 1.9 s | 3.7 s | this release |
| Fold with pre-transported banks, both boundaries and controls; all 171 single words | 0.06 s; 3.7 s | 0.10 s; 5.6 s | this release |
| **T1 master transport** to a new event (both boundaries, DE solve) | – (rank ≤ 2 release measured 84.9 s at 500 GeV and 28.5 s at paper1 for the shared bank) | same bank | not measured here |
| **New numerator inputs** (graph/helicity Born weights) at a new event | – | – | not measured |

Fresh-point use of the map is separate from the other two inputs of a physical prediction at a new event. The table gives the cost of evaluating the map, $b(\epsilon,h,x)$. A signed physical value additionally needs new graph/helicity weights and canonical masters transported to that event with controlled boundaries. This release measures neither of them. The 500 GeV fold uses the archived weights and stored banks. [Benchmark source](benchmark3.py) · [Rank ≤ 2 transport receipt](../data/master-transport.json)

## Method and scope

These scopes are the producer's. **Known denominators**: the per-entry exponents come from the rank ≤ 2 campaign's certified whole-sector denominators, measured on 11 lines. An error there would make $N$ non-polynomial, and the holdouts would expose it. The objects were then built by lower-set (sparse-grid) interpolation in adapted coordinates. Words share probe sets in three groups per mask. Per-entry degrees were measured on 11 lines, and two joint lines agree for every entry. Every coefficient outside an entry's own lower set must vanish and every degree must be attained. Each run also reproduces 40 off-grid holdouts per prime. A CRT/Wang lift over 1–4 fit primes followed, with the hardening above, and the two held-out primes 2147482819 and 2147482817.

The evidence is **probabilistic in the usual finite-field sense**. There is no a-priori degree or height bound. Each coefficient is overdetermined by 4–8 independent primes, plus exact rational agreement at random charts. Lowering any degree bound by one is detected: on word A, the holdout mismatches are 80 (t23), 320 ($a$-total), 80 (joint) and 200 ($\epsilon$). The maps are valid **off** the declared denominator surfaces and regulator poles. They are not reconstructed in a limit, and they are not evidence for any rank ≥ 4 word. The rank ≥ 4 words have measured degrees and exact lower-set counts, up to 948,150 points for one entry. Reconstructing them is estimated at 15–30 CPU-hours and about 41 GB of probe values, and was not started. [Producer README](producer/README.md) · [Rank ≥ 4 count](producer/out/count-rank4plus-158.json)

**Corrections to the producer README.** The standalone A–E objects in `out/obj` are mathematically identical to the grouped ones. Only their provenance metadata and gzip hashes differ, so only the grouped objects are shipped. The sum of the 171 single-word values equals the block value to about $10^{-39}$–$10^{-36}$, not $10^{-21}$. The quoted dotted-word minima of $3.2\times10^{-7}$ (158) and $5.1\times10^{-8}$ (94) are maxima over the two flavours. The smallest single-flavour values are $1.83\times10^{-8}$ and $5.19\times10^{-9}$. Mask 94 used the six primes listed above.

## Independent review and release conditions

An independent review of exactly these 342 objects returned **CONDITIONALLY APPROVED** with zero mathematical mismatches. It checked the frozen hashes, the exact adapted-coordinate bijection, non-spurious denominators and every unused stored prime. It also evaluated exotic exact charts, all words mod a fresh prime under the alternate plan, and a third Laporta ordering at a fresh 61-bit prime. Its other checks were 44 direct two-loop momentum-space IBP identities that use no inner or outer oracle, expansions with singular surfaces, the 500 GeV projections, weight-five cancellation and falsifying corruptions. Its five release conditions are addressed here:

1. The complex projection is separated from the real Born interference in the master-conjugation control, alongside the root flip (500 GeV section).
2. The lift now checks all remaining primes and denominator invertibility, with failing mutations (CRT hardening).
3. The standalone/grouped A–E identity, sum precision, flavour minima and the mask-94 prime list are corrected above.
4. Fresh-point map costs are separated from numerator and transport costs, and the binary64 $m_t$ convention is stated.
5. Only the grouped objects, the source and the manifests are shipped. The regenerable residues are excluded.

The review record is `checks/native-campaign/post-maintenance-20261209T0909Z/milestones/rank3-independent.json` (SHA-256 `1e6f9c2f099e9bd9c12ce80df60be2e05b10b94b650ac88a13e9f7c182436b32`) in the producing workspace. It is not part of this archive. [Review summary](data/review3.json)

## Reproduce

These commands write only to the given destination. The checks need NumPy, mpmath and SymPy. Without `--fixed`, the replay first regenerates the fixed-chart predecessor, about 9 minutes, and verifies its published digests.

```sh
work=$(mktemp -d)
uv run --no-project --with numpy --with mpmath --with sympy python -B \
  reduction/five_invariant_94_158/rank3/replay3.py "$work" --workers 8
```

The replay verifies the SHA-256 of every shipped file (`data/release-manifest.sha256`) and the producer's own campaign manifest. It then checks both documented points against the exact scalar oracle, runs the held-out validation and the 500 GeV fold, compares the fold with the stored reference, and writes `receipt.json`. The release-candidate archive passed this replay in 2,029 s: 516 s for the fixed-chart predecessor, 533 s for validation and 975 s for the fold. `--fixed DIR` reuses a completed fixed-chart replay. [Receipt](data/evidence/replay-receipt.json) `--producer DIR` reruns the CRT audit against the frozen producer residues.

The reconstruction scripts are in `producer/src`, byte-identical to the producer's manifest, together with its plans, surveys, rank ≥ 4 counts and matched dense/sparse timings. The per-word degree records are in `data/producer-degrees-*.json.gz`. These scripts import the private rank ≤ 2 campaign modules and its certified denominator files, which are not in this archive. They document how the objects were made. The portable checks above do not depend on them. [Producer source](producer/src)
