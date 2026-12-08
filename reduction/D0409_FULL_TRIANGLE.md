# D0409/D0410 words with the full light triangle e9,e10,e11 below eight lines

At the archived 500 GeV event, helicity 5 and ordered colour 0, the **1,660 native D0409 words that keep the undotted light triangle e9,e10,e11 below eight lines give $13759.4159314+81408.6075606i$ at finite order**. This was the last open class of the native numerator census. All 1,660 words are integrated, and no word of the 5,309-word census is now open. Conventions follow the two bubble classes: unit couplings, $m_t^2=\mu^2=1$, $D=4-2\epsilon$, two raw $d^Dk/(i\pi^{D/2})$ measures and the stored binary64 numerator, which is the affine spin fit. [Laurent series per stage, lane and order, both transports, Born projection and cumulative check](fixtures/two-loop-gg-d0409-full-triangle-physical.json) · [Checks, costs and hashes](fixtures/two-loop-gg-d0409-full-triangle-checks.json)

| Power of $\epsilon$ | Real | Imaginary | $s_4-s_0$ difference, real / imaginary | Propagated transport bound |
|---:|---:|---:|---:|---:|
| −4 | $7.7\times10^{-12}$ | $6.4\times10^{-12}$ | 0 / 0 | $2.0\times10^{-38}$ |
| −3 | −595.3606401 | −611.3470262 | $8\times10^{-45}$ / $-1.3\times10^{-38}$ | $5.7\times10^{-25}$ |
| −2 | 718.4886042 | −7068.2064868 | $1.5\times10^{-25}$ / $1.5\times10^{-25}$ | $1.9\times10^{-21}$ |
| −1 | 36040.1727440 | −13294.7005631 | $1.2\times10^{-24}$ / $3.1\times10^{-24}$ | $7.0\times10^{-20}$ |
| 0 | 13759.4159314 | 81408.6075606 | $2.0\times10^{-23}$ / $1.1\times10^{-22}$ | $1.4\times10^{-18}$ |

The exact identities divide by $(c-2\epsilon)$ factors. Some canonical coefficients therefore reach $\epsilon^{-4}$, and the convolution needs the published canonical masters through weight four. No master cell is missing. The fourth-order pole is not exactly zero for the binary64 numerator. Its exact dyadic residual is $7.7\times10^{-12}+6.4\times10^{-12}i$, against components of order $10^5$. This is cancellation at the level of the numerator noise, of the same size as the residuals of the two faces.

## The triangle and the identities that remove it

The inner lines are $D_5=l^2$ (e9), $D_6=(l+p_1)^2$ (e10) and $D_7=(k+l+p_1)^2$ (e11). The triangle has the null leg $p_1$ between e9 and e10, so these two lines are null-separated. Its two massive legs are $X=k^2=D_4$ (native e8) and $Y=(k+p_1)^2=D_8$ (native e12). It is therefore the two-scale one-mass-zero triangle $T(0,X,Y)=\frac{2(D-3)}{(D-4)}\frac{B(X)-B(Y)}{X-Y}$. Its denominator $X-Y=D_4-D_8=-2k\cdot p_1$ is an exact difference of two native propagators. It is not itself a propagator, and dividing by it would introduce the spurious threshold $k\cdot p_1=0$. The calculation never divides by it. Two $l$-only identities hold for arbitrary powers and all three ISPs $Z=(2l\cdot p_2,2l\cdot t,2l\cdot\bar t)$:

- Euler, $\partial_l\cdot l$: $(d+r-2n_5-n_6-n_7)I=n_6I[D_5/D_6]+n_7I[D_5/D_7]-n_7I[D_8/D_7]$. It cancels e9, giving the T2 bubble in $X$, or lowers e12.
- Shift, $\partial_l\cdot(l+p_1)$: $(d+r-n_5-2n_6-n_7)I=n_5I[D_6/D_5]+n_7I[D_6/D_7]-n_7I[D_4/D_7]-\sum_iu_iC_iI_{u-e_i}$, with $C=2p_1\cdot(p_2,t,\bar t)=(s,1-t_{13},1-t_{14})$. It cancels e10, giving the T1 bubble in $Y$, or lowers e8. This is the identity of the edge-12 face.

Here $I[D_j/D_i]$ multiplies by $D_j$ and divides by $D_i$, and $r$ is the degree of $Z^u$. Their difference is the propagator-difference identity $(D_4-D_8)T_{e11\,\rm dotted}=$ bubbles. Thus the exact difference yields the existing T1 and T2 representations only through these polynomial identities, never through $1/(X-Y)$. No dimension shift is needed. Every coefficient is a rational constant over products of $(c-2\epsilon)$. All 1,870 identity applications of each order match the native ordinary rows of an independent standard-library derivative at $(p,\epsilon)=(1000000007,3/17)$ and $(1300000003,-5/23)$, 7,480 identities in total. **Falsifying control:** the opposite operator fails all 7,480. [Identity engine and census](cluster/d0409_full_triangle.py)

After the identities every term is of one of the following types:

- A triangle with $n_4,n_8\le0$. These are paper T1 sector 215 and its subsectors, with native e9,e10,e11 mapped to $\rho_7,\rho_8,\rho_5$ and $D_8$ an ISP.
- An e10-cancelled bubble with $n_8\le0$. These are T1 sub-95 sectors, native and unintegrated.
- An e9-cancelled bubble with $n_4\le0$. These are native T2 words.
- A dotted bubble that still carries both e8 and e12. Only these words need an integrated bubble.

## Word accounting and stages

The census reproduces every class count of both earlier bubble classes. All selected words have undotted e9,e10,e11 and outer powers at most one. Their e12 power is $1,0,-1,-2$ in 970, 470, 180 and 40 words, and their ISP degree is at most three. [Census](fixtures/two-loop-gg-d0409-full-triangle-census.json)

| Stage | Words | Sectors | Route | D0409 finite part |
|---|---:|---:|---|---:|
| Generic: not both e8,e12 and not all of e5,e6,e7 | 1,020 | 18 | One identity, then native T1 (sub-95 ∪ sub-215, 25 sectors) and native T2 | $-95423.8292-53661.8036i$ |
| Sector-215 maximal cut, all of e5,e6,e7 | 160 | 2 | Euler on the e12 words, then T1[85,86] on the cut, proper tails in T1, plus T2 | $-28786.1947+102506.3770i$ |
| Both outer gluons e8 and e12 | 480 | 6 | Both orders, with a dotted bubble integrated | $137969.4398+32564.0341i$ |
| **Total** | **1,660** | **26** | | $13759.4159+81408.6076i$ |

The partition of all 5,309 words is now 105 face words in 3 sectors, 1,135 e9-cancelled words in 27, 1,115 e10-cancelled words in 26, 1,660 full-triangle words in 26 and 1,294 scaleless words in 136. The sector sets are pairwise disjoint. The non-scaleless words number 4,015 per orientation.

**Generic subfamily.** The e12-only words use Euler and the e8-only words use the shift. The resulting 1,590 T1 targets reduce in one 25-sector system: 36,681 selected equations and 34 definitions, seed limits up to three dots, numerator degree six and total degree seven. The 840 T2 targets use 19,275 equations. Their 34 T1 raw directions rotate to the published T1 basis with 408 literal `Insertion` checks. The 19 T2 directions use 228 checks and the archived $\mu_{11}/\rho_5$ calibration. In D0409, T1 contributes $127080.5665+220093.0489i$ and T2 $-222504.3957-273754.8525i$.

**Sector 215.** The 160 cut words have at most one dot and ISP degree at most five. A campaign-local copy of the archived maximal-cut tool generalises its fixed 90-target count. It resolved all 160 words with 84,672 rows, rank 36,385, 708 selected sources, two dots and ISP degree five. The canonical T1[85,86] coefficients lift from 128 primes and 3,827 bits. Both held-out fresh primes match. They give $7353.3232-8496.0051i$. The 1,497 exactly lifted proper tails reduce in the same T1 lattice to $-56855.6260-230681.2784i$. The 140 Euler T2 words give $20716.1081+341683.6605i$.

**Both outer gluons.** These words were reduced in both orders:

- Euler first leaves the dotted bubble e10,e11 in $X$ with both e8 and e12. It is projected with its own inner caps (2,1) or (1,2) and re-embedded in T2 with the archived $X^{-c}$ dot transfer. The remaining terms reduce in native T1.
- Shift first leaves the dotted bubble e9,e11 in $Y$. It is projected in the sector-95 chart and embedded in T1 sub-95. The remaining terms reduce in native T2.

Each dotted tensor passes three exact full-$D$ Feynman-parameter comparisons, 2,880 per lane and mode. **Control:** reading the same projection with the exchanged dot placement fails 2,700 of 2,880. The other 180 are tensor-free bubbles, for which $B_{21}=B_{12}$, so no control can separate them. [Dotted bubble integration](examples/d0409_full_triangle_bubble.rs) · [Ordinary driver](examples/d0409_full_triangle.rs) · [Sector-215 tool](examples/d0409_full_triangle_s215.rs)

## Independent tests

- **Two identity orders, two families, two bubble integrations.** Euler-first T1 has 1,440 input words and shift-first T1 has 847. On the T2 side the numbers are 367 and 960. The inputs differ and the bubble routes differ. Even so, all 68 T1 and all 38 T2 exact $\mathbb Q(\epsilon)$ raw-master coefficients are identical in every lane. The physical values therefore agree exactly. The replay requires this equality.
- **Separate standard-library differentiation.** `replay_d0409_deep.py` re-differentiated every selected equation of all eight systems at $(1400000023,7/29)$ and, in reversed source order, at $(1600000009,-5/19)$. Neither prime was used in the fits. All 16 runs reproduced the Rust probe and verified every exact coefficient, 68 for T1 and 38 for T2.
- **Joint colour projection before reduction.** The fourth lane reduces the Born-weighted numerator $B_{0409}N_{0409}+8B_{0410}N_{0410}$ in a single fit per system. Its $2\,\mathrm{Re}$ equals the sum of the separately reduced orientations within $6.8\times10^{-21}$ GeV$^{-2}$ at every order. The class value is $3.85\times10^{-5}$ GeV$^{-2}$.
- **Two boundary transports.** The $s_4$ and $s_0$ paths differ by at most $1.1\times10^{-22}$ at finite order. The propagated master bound is $1.4\times10^{-18}$.
- **Sector-215 held-out primes.** Both fresh primes reproduce the four canonical coefficients in every lane. Every ordinary fit also checks off-training regulators, for example 864 for generic T1.

## Both light-loop orientations

The D0410 numerator was reduced through the whole pipeline. Its class value is $1719.9269914+10176.0759451i$. Eight times it minus the D0409 value is $7.5\times10^{-8}-8.9\times10^{-8}i$ at finite order. The selected D0410 words equal one eighth of the D0409 words within $3.9\times10^{-8}$, for components up to $1.98\times10^4$. The pair uses each orientation's own value, with D0409 colour multipliers $(1,1/8,0)$ and D0410 multipliers $8\cdot(1/8,-1/8,3/16)$. The precursor convention, which uses D0409 weights for both orientations, agrees within $2.6\times10^{-17}$ GeV$^{-2}$. [Assembly and projection](cluster/d0409_full_triangle_value.py)

| $\epsilon$ power | $2\,\mathrm{Re}(M_0^\dagger M_2)$ D0409 [GeV$^{-2}$] | D0410 | Pair |
|---:|---:|---:|---:|
| −4 | $-1.87\times10^{-21}$ | $-4.96\times10^{-22}$ | $-2.37\times10^{-21}$ |
| −3 | $9.000080\times10^{-8}$ | $2.571452\times10^{-8}$ | $1.157153\times10^{-7}$ |
| −2 | $-3.819888\times10^{-6}$ | $-1.091397\times10^{-6}$ | $-4.911285\times10^{-6}$ |
| −1 | $-2.936404\times10^{-5}$ | $-8.389727\times10^{-6}$ | $-3.775377\times10^{-5}$ |
| 0 | $2.990742\times10^{-5}$ | $8.544977\times10^{-6}$ | $3.845240\times10^{-5}$ |

The values are for helicity $(-,+,-,+)$, summed over colours and not averaged. They include the factor $-i/[(16\pi^2)^2m_t]$ and $n_l^1$, and no UV renormalization. With $e^{2\gamma_E\epsilon}$ the finite pair term is $-8.374730\times10^{-6}$ GeV$^{-2}$. The pair transport difference is $5\times10^{-32}$ GeV$^{-2}$, with bound $2.0\times10^{-27}$. By stage, the finite pair is $4.564127\times10^{-5}$ (generic), $8.632385\times10^{-5}$ (sector 215) and $-9.351272\times10^{-5}$ (both gluons).

## Cumulative graph value

All four evaluated classes are now added in ordered colour and contracted with the archived helicity-5 Born vector. The contraction agrees with the sum of the four separate interferences to $4.3\times10^{-11}$ relative or better. The 4,015 non-scaleless words per orientation give:

| $\epsilon$ power | Faces + both bubbles [GeV$^{-2}$] | This class | All 4,015 words |
|---:|---:|---:|---:|
| −4 | $2.392849\times10^{-21}$ | $-2.369040\times10^{-21}$ | $2.38\times10^{-23}$ |
| −3 | $-1.157108\times10^{-7}$ | $1.157153\times10^{-7}$ | $4.531074\times10^{-12}$ |
| −2 | $4.911010\times10^{-6}$ | $-4.911285\times10^{-6}$ | $-2.750086\times10^{-10}$ |
| −1 | $3.775531\times10^{-5}$ | $-3.775377\times10^{-5}$ | $1.542792\times10^{-9}$ |
| 0 | $-3.844960\times10^{-5}$ | $3.845240\times10^{-5}$ | $2.799245\times10^{-9}$ |

With $e^{2\gamma_E\epsilon}$ the finite total is $4.398200\times10^{-9}$ GeV$^{-2}$. The ordered-colour-0 D0409 raw sum is $-3.2899+0.1551i$ at finite order and $-0.0070-0.0020i$ at the third-order pole. This class cancels the 2,355 earlier words to $4\times10^{-5}$–$7\times10^{-5}$ relative at every order from $\epsilon^{-3}$ to $\epsilon^0$, in both orientations. The two calculations share no reduction, so the agreement across all Laurent orders points to a structural cancellation of the complete light-triangle graph. A candidate is a Ward or Furry-type property of the massless triangle with the on-shell gluon $p_1$. It is not derived here. The small remainder is far above the transport bounds and the low-word shifts. It is the size at which numerator precision, the unresolved face quartic pole and the spin-fit uncertainty of the faces are relevant. It should not be read as a precise graph value until that remainder is understood. Run `python -B reduction/cluster/d0409_full_triangle_value.py WORK census.json` after a replay; its `cumulative` block also checks the disjoint census.

## Numerator sensitivity

The low binary64 words of the double-double numerator, reduced as their own lane, shift the finite D0409 value by $1.95\times10^{-11}-1.61\times10^{-10}i$. They shift the pair interference by $-8.9\times10^{-20}$ GeV$^{-2}$. The independent D0410 residual is $10^{-7}$ at finite order, about $10^{-12}$ relative. The spin-fit uncertainty of the stored numerator is not reassessed.

## What remains

- No word of this graph pair is open at this event, helicity and colour component.
- The fourth-order pole of the class, and of the complete sum, is zero only up to numerator noise.
- The near-total cancellation against the earlier classes is observed but not explained. Its $3\times10^{-9}$ GeV$^{-2}$ remainder is not yet a reliable physical number.
- No other kinematic point was run. The identities, the census and the bubble projection are exact in the chart $(m_H^2/m_t^2,s,t_{ij})$. A new point needs new plans and fits, about 2.0 CPU-hours of plans (both stage-3 orders) and 3.3 CPU-hours of fits for the four lanes measured here. It also needs a native numerator at that point and new T1/T2 transports and roots.
- UV renormalization, other helicities and colour structures are outside this calculation.

## Costs

The steps ran single-core on a shared login node with load about 310 on 384 cores. Per-step seconds are in [the campaign times](fixtures/two-loop-gg-d0409-full-triangle-campaign-times.tsv) and the checks fixture.

| Step | Seconds |
|---|---:|
| Census / identity engine and 7,480 derivative checks / emission of four stages | 0.3 / 2.9 / 6 |
| Dotted bubble projection and 2,880 Feynman checks, per lane and mode | 2.8–4.2 |
| Sector-215 plan / canonical fit / exact tails, per lane | 11.8 / 4.4–5.0 / 10.7–16.2 |
| Plans: generic T1, T2 | 176, 115 |
| Plans: sector-215 T1, T2 | 192, 63 |
| Plans: both-gluon T1, T2, Euler first (15M cap; the 3M cap failed after 431 s) | 2,861, 1,081 |
| Plans: both-gluon T1, T2, shift first | 1,942, 927 |
| $\mathbb Q(\epsilon)$ fits per lane, T1: generic, s215, both Euler, both shift | 440–468, 375–470, 846–964, 691–720 |
| $\mathbb Q(\epsilon)$ fits per lane, T2: generic, s215, both Euler, both shift | 95–121, 146–148, 92–105, 309–315 |
| Canonical convolution with both transports, per system and lane | 3.5–13 |
| Python replays, 16 runs | 4.5–263 |

The fits used 176–336 primes, 5,262–10,046 CRT bits and 3,564–9,634 regulator probes. Up to 1,008 probes per fit were off the training set. The plans and fits are archived in the 8.4 MB [ordinary bundle](fixtures/two-loop-gg-d0409-full-triangle-ordinary.json.gz), which is dominated by the selected equations needed for exact replay.

## Replay

Build the five new and archived examples and run from the repository root. `verify` reuses the archived plans and fits. It repeats the census, every identity check, both bubble integrations and embeddings, the sector-215 fits, both canonical rotations and transports, all 16 Python replays and the exact equality of the two orders. It also rebuilds the physical table and requires it to be identical. `regenerate` additionally rebuilds every plan and fit and requires identical selected equations and exact coefficients. A fresh `verify` replay passed end to end in 1,522 s of summed steps and reproduced the physical table exactly. `regenerate` was not run end to end as a single job. Its plans and fits are the campaign runs timed above.

```bash
cargo build --release --locked --offline -j2 --manifest-path reduction/Cargo.toml \
  --example d0409_full_triangle --example d0409_full_triangle_s215 --example d0409_full_triangle_bubble \
  --example d0409_t2_input --example d0409_s95_input --example d0409_e12_value --example d0409_deep_value --example d0409_t2_value
work=$(mktemp -d)
bash reduction/examples/replay_d0409_full_triangle.sh "$work" verify
bash reduction/examples/replay_d0409_full_triangle.sh "$work/full" regenerate
```

The archived tools `d0409_t2_input`, `d0409_s95_input`, `d0409_e12_value`, `d0409_deep_value` and `d0409_t2_value` are used unchanged. The archived `d0409_lower/deep_plan.rs` and `deep_fit.rs` modules are included unchanged by the new driver. [Replay script](examples/replay_d0409_full_triangle.sh)

Primary inputs (SHA-256): D0409 numerator `d36706c8…9363`, D0410 numerator `c4597402…b69b`, charge-conjugation and Born weights `e53d7ce5…951e`, T1 transports `74bd4dfb…7b11` and `22fcf4e3…98ac`, T2 transports `28d30470…b6f2`, roots `53841a40…05bf`, T1 basis `fa716814…06a4`, T2 basis `a281dee5…f903`, weight-zero constants `9d90442e…d819`, scaleless certificate `bef2664d…1974`. The checks fixture records the full hashes.
