# Native 247 → 245 at the 500 GeV Born point

The 549 weighted words that native mask 247 sends to mask 245 contribute **+1.652992123120494e−3 GeV⁻²** per light flavour (D0937+D0939) and **−3.571974672202885e−2 GeV⁻²** (D0496) to the raw finite Born interference on the fixed master rows **T1[85] and T1[86]**. These are two directions of paper T1 sector **215**. Native mask 215 instead maps to paper T1 sector **95** and rows 78 and 79. The proper remainder of native 245, four other native-247 daughters, and three eight-line masters remain open. [Parent 247 release](../sector247_feed/README.md) · [Physical results](feed.json)

| Weighted native-247 source | D0937+D0939 raw | D0937+D0939 exp | D0496 raw | D0496 exp |
|---|---:|---:|---:|---:|
| All 297 words | +1.65299212312049e−3 | +1.14215465852360e−3 | −3.57197467220289e−2 | −2.41541113805781e−2 |
| 222 induced upper-row tails | +1.74027220191594e−3 | +5.65139542120584e−4 | −3.52899623556396e−2 | −5.05983897867492e−3 |
| 75 native-direct words | −8.72800787954422e−5 | +5.77015116403014e−4 | −4.29784366389271e−4 | −1.90942724019032e−2 |

Units are GeV⁻². The table uses boundary s4 and decimal $m_t=\mu=1733/10$ GeV. The raw simple poles of the all-297 source are −4.42501386967764e−4 and +1.00184697373240e−2. The physical record gives s4 and s0 independently, both rows separately, orders −4 through 0, the finite coefficient after multiplying by $\exp(2\gamma_E\epsilon)$, propagated absolute bounds, and all 16 signed helicities for each flavour and source class. Its unprojected complex helicity is the dimensionless master contraction before the Born phase and normalization. [Helicities, spin controls and both boundaries](feed.json)

## Source and canonical convention

The public native D0937, D0939 and D0496 numerator packets fix the graph IDs, signed routings, source weights, complex helicities and ordered colours. Exactly 62 of 81 native-255 pivot words are occupied and send weight to 222 mask-247 labels. These labels are disjoint from the 75 native-247 labels. The 823-row default k-subloop plan sends the 297 sources to 549 mask-245 labels. Multiple parents on the same label contribute their distinct weights. Native-direct 245 numerators, other incoming parents such as 253 and the three surviving 255 masters $(1,1,1,1,1,1,1,1,0,0,j)$ for $j=-2,-1,0$ are outside this source. The replay derives the Born projectors from the tree and colour Gram matrix, verifies the graph and chart identities, and matches all 6,588 signed complex parent probes. [Native source](source245.py) · [Parent identities and probes](../sector247_feed/daughter-checks.json.gz)

The six active lines are D1, D3, D5, D6, D7 and D8. With $k=L+p_1$, $l=-K$ and the outgoing $t\leftrightarrow\bar t$ exchange, native **245 → D0409 sector 119 → paper T1 sector 215**. The doubled native D3 is D0409 E7 and paper $\rho_5$. The transverse numerator is $\mu_{11}=l^2-(l\cdot e)^TG^{-1}(l\cdot e)$ for $e=(p_1,p_2,p_t,p_{\bar t})$. Its expansion on the doubled line has 21 terms, six at maximal cut and 15 proper terms. The fixed raw directions are

$$
\mathrm{UNIT}=\frac{\mathrm{T1}[85]}{\epsilon^4\sqrt{R_3}},\qquad
\mathrm{MU}=\frac{\mathrm{T1}[86]}{\epsilon^3\sqrt{\Delta_5}}.
$$

On the physical sheet $\sqrt{R_3}=+15.3963401446\ldots$ and $\sqrt{\Delta_5}=+0.4626886931\ldots i$. The signed observable is bare, unaveraged $2\operatorname{Re}\sum_h B_h^\dagger G M_h$ with $g_s=|g_{Htt}|=1$. Each loop has measure $d^Dk/(i\pi^{D/2})$ and the native phase is $-i/[(16\pi^2)^2m_t]$. Ordered-colour multipliers are $(-6,-6,1)$ and $(0,0,1)$. The two independent boundary transports use the same dimensionless event. Its archived binary64 ratio is $h=2343056035488559/2^{52}$ and $s=16h$. [Signed family](../sector254_feed/family.py) · [Native routing](../sector247_feed/routing.py) · [Master definitions](paper-tables.json)

## What the reconstruction establishes

The two native 245 plans use all twelve two-loop momentum-space IBPs. The first selects 5,359 of 38,808 equations at rank six with one dot and leaves UNIT and an integral with numerator D2. The second selects 5,486 of 266,112 equations at rank seven with two dots, reverses the integral ordering, and leaves UNIT and an integral with numerator $z=l\cdot p_2$. The portable plans store each seed, generator and pivot word. The replay differentiates the integrands, retains all free directions until the cut projection, and verifies that each target lies in the two supported directions. The two physical coefficients $\alpha,\beta$ multiply UNIT and MU. [Reconstructed IBPs](cut245.py) · [Generator and pivot lists](plans.json.gz)

* For both flavours, two signed source classes and columns 16–19, the 64 real and imaginary $\alpha,\beta$ functions agree by exact cross multiplication over $\mathbb Q(\epsilon)$ between both local plans. The primary, alternate and curvature fits each used 94 CRT primes (5,828 bits), 26 training regulators and four regulator holdouts per prime, followed by two stability primes and four fresh primes. The separate native-215 control used 62 CRT primes. It reproduces all 16 signed functions of the published 247→215 T1[78,79] check exactly. The independent review found reduced degrees (11,10) for $\alpha$ and (11,11) for $\beta$ in the ordinary columns. These are fixed-chart degrees measured by reconstruction and holdouts. [Both native bases and fit records](native-fits.json.gz) · [Production provenance](campaign.json)
* The full 16-helicity source is reconstructed from the native packets. Twelve exact rational samples and four more rational holdouts reconstruct 328 scalar functions with the measured common native denominator. The 64 ordinary functions and the independently fitted D0496 curvature column agree over $\mathbb Q(\epsilon)$. A fresh modular point checks all 1,098 individual word coefficients and all 328 signed spin/control coefficients between the local plans. The independent solver checked every word at exact $\epsilon=23/79$, all 320 ordinary helicity/control functions and 16 curvature-chain functions. [All spins and controls](all-spins.json.gz) · [Independent receipts](review.json)
* Changing the upstream 247 order gives 154 daughter words, six outside the original 549. At $p=1210039931$, $\epsilon=13$, the alternate local 245 plan covers their union and gives identical UNIT/MU coefficients for both real and imaginary parts, both flavours and the total and induced sources. This is a single upstream-ordering holdout. The two local 245 reductions above retain the default 247 source. [Source and ordering checks](evidence245.py)

For each of the 82 complex source records, both real and imaginary parts have $\operatorname{ord}_0(\alpha)=0$ and $\operatorname{ord}_0(\beta)=-1$. Thus both canonical coefficients can begin at $\epsilon^{-4}$. The published functions for **both** T1[85] and T1[86] vanish identically at weights 0, 1 and 2. At weight 3 they are $F[3,68]$ and $-2F[3,18]$. Only weights 3 and 4 can enter the interference through its finite term. The small transported values in nominally zero slots remain available in the physical record. [Literature basis definitions and exact zeros](paper-tables.json) · [Canonical integral family](https://arxiv.org/abs/2312.08131) · [Pentagon-function representation](https://arxiv.org/abs/2611.12661)

## Errors and signed controls

| Source | Light s4−s0 absolute finite gap | Light s4 bound | D0496 s4−s0 absolute finite gap | D0496 s4 bound |
|---|---:|---:|---:|---:|
| Total | 1.49e−31 | 6.08e−27 | 3.31e−30 | 1.19e−25 |
| Induced | 3.27e−31 | 1.05e−26 | 8.09e−30 | 2.56e−25 |
| Direct | 1.79e−31 | 5.28e−27 | 4.78e−30 | 2.07e−25 |

These raw finite bounds in GeV⁻² propagate the signed coefficient of each master and the uncertainty of its own boundary, using the analytic zero weights. Using all transported decimals gives s4 total bounds 6.156e−27 and 1.199e−25 and direct bounds 5.322e−27 and 2.089e−25. The historical bounds 1.669e−26 and 3.780e−25 for the direct source added total and induced bounds before their coefficients were subtracted. Both boundaries use series transport. A native D0409 check on different source weights reproduces its two complex row values within 4.26e−11 and 2.70e−11. The independent audit parsed the published basis, $\mu_{11}$, root expressions, benchmark constants and 152 differential-equation matrices. No independent amplitude benchmark exists for this 247→245 contribution. [Master transport](../../benchmarks/two-loop-D0409-matched-masters.json) · [Second boundary](../../benchmarks/two-loop-D0409-independent-sources.json) · [Independent checks](review.json)

For D0496 the central fit is $L_{68}$. The full change $P-L_{68}$ adds the packed affine column to the separately reconstructed $c'\epsilon^2$, where $c'$ is half the packed constant. The curvature is nonzero. Its finite effect on these two masters is exactly zero because the first physical pole is simple. Before imposing analytic zero weights the transported total gives $1.5354\times10^{-52}$ GeV⁻² for this term. The spin variations are Born-projected all-helicity controls. A systematic bias common to the upstream binary64 numerator fits remains unmeasured. [Source, row and helicity controls](feed.json)

| D0496 fit change at s4 | Total raw / exp | Induced raw / exp | Direct raw / exp |
|---|---:|---:|---:|
| $P-L_{68}$ | −2.85944e−13 / −8.14475e−13 | +8.10475e−14 / −4.31159e−13 | −3.66992e−13 / −3.83316e−13 |
| $L_{67}-L_{68}$ | −1.42576e−14 / −1.46390e−13 | +7.57228e−14 / −5.23288e−14 | −8.99804e−14 / −9.40615e−14 |
| $L_{78}-L_{68}$ | −8.59418e−14 / +1.78324e−13 | −2.62367e−13 / −6.26416e−15 | +1.76426e−13 / +1.84588e−13 |

For the total source, D0939−D0937 gives +1.62816e−14 raw and +1.17488e−14 exp. The D0496 colour-route difference gives +2.72058e−17 and +1.17544e−17. The vanishing-colour control gives +1.31273e−17 and +8.98900e−18. The record includes the variants for each source class and each master. [Signed control comparison](release245.py) · [Raw and exponential results](feed.json)

Changing only the normalization mass from $1733/10$ to the exact binary64 value $3048725841497293/17592186044416$ shifts the s4 total by −1.08438e−19 / −7.49267e−20 raw/exp for the light channel and +2.34326e−18 / +1.58454e−18 for D0496. Each normalization is applied consistently to every term at the same dimensionless chart. Conjugating the raw integrals to the opposite $i0$ sheet changes the two total raw interferences by only +1.45828e−14 and −3.55818e−13. The maximum individual-helicity shifts are 3.61644e−3 and 2.19857e−2. The executable compares every signed helicity against independent numbers and the complex D0409 check detects the conjugation. [Mass and polarized-sheet checks](review245.py) · [Independent signed residues](review.json)

## Corrected proper remainder and lower overlaps

The two 245 orderings leave 8,838 and 9,294 proper words per signed component, with 4,100 shared labels. The corrected field certificates contain every nonzero real/imaginary weight for both flavours and total/induced classes at $p=1210039931$, $\epsilon\in\{13,1234567,98765431\}$. Their schema is `values[epsilon_index*8 + component_index][word_index]`, with explicit component and word arrays. The direct weight is total minus induced for the same plan and point. [Corrected default certificate](lower-default.json.gz) · [Corrected alternate certificate](lower-alternate.json.gz)

The production lower routine omitted nine proper terms of the MU definition that its solver had indexed as spectators. Each needs $-\beta\,\mu(w)$, three words in each native mask 244, 181 and 117. This changes 216 residues per plan and preserves both top coefficients. The old certificates with SHA prefixes `e6f6df60` and `cd4a1e93` are superseded by `3cc36560` and `7f9c83a3`. The independent analytic correction matches all 212,112 and 223,056 current cells across all three points. A separate independently written uncut IBP solver reproduced all eight components of each plan at $\epsilon=13$ and checked the default proper support at a fresh prime. The current portable original-equation replay regenerates both complete certificates. [Nine-word ledger and full SHA-256 digests](proper-correction.json) · [Corrected uncut reduction](remainder245.py) · [Independent audit](review.json)

| Native mask | Paper T1 sector | Master rows | Default / alternate word counts |
|---:|---:|---|---:|
| 244 | 214 | 72, 73 | 2008 / 2099 |
| 229 | 151 | 53, 54 | 1607 / 1506 |
| 213 | 87 | 39, 40 | 1572 / 1305 |
| 181 | 213 | 70, 71 | 1565 / 2048 |
| 117 | 211 | 68, 69 | 1128 / 970 |
| 241 | 199 | 0 in sector | 955 / 1363 |
| 53, 116, 180 | 209, 210, 212 | 0 in sector | 1 / 1 each |

The strict lower tree has these 10 five-line directions and 14 deeper directions (5–10, 17–19, 22–26). Both master banks already contain all 24, along with shifted sunsets 1 and 4 if reached. Native 215 shares rows 5–8, 17–19, 39 and 40. Daughters 231, 246, 183 and 119 share 9, 12, 7 and 7 lower directions each. The public 254 calculation shares six strict lower rows (5–8, 18, 19). The proper weights depend on both parent and daughter ordering. A physical whole-parent sum requires a common reduction of the outstanding sources and correlated transport on their shared masters. This release supplies only the 247→245 coefficients of T1[85,86]. [Mapped intersections and corrected supports](feed.json) · [Other seven-line parent](../sector254_feed/README.md)

## Reproduce

From the repository root, use Python 3.11 or later with mpmath. On the release host the prefix `uv run --offline --no-project --with mpmath` supplies that dependency. The default command recomputes the signed physical tables, checks the independent review, validates corrected proper arrays and replays the native finite-field sources. The two narrower modes run those stages separately.

```sh
src=reduction/sector245_feed
python -B -I "$src/release245.py"
python -B -I "$src/release245.py" --physics-only
python -B -I "$src/release245.py" --field-only
python -B -I "$src/test_release245.py"
```

A fresh directory can hold complete exact coefficients, single-regulator kernels, and bytewise regeneration of every helicity and proper remainder. The exact point exports both coefficients for all 549 words and the 328 signed source values. The rational-function file stores ascending polynomial coefficients and denominator indices for all four UNIT/MU components of each source.

```sh
work=$(mktemp -d)
python -B -I "$src/release245.py" --rational-output "$work/physical-coefficients.json.gz"
python -B -I "$src/release245.py" --exact-at 23/79 --output "$work/rational-point.json"
python -B -I "$src/release245.py" --field-at 23/79 1000000087 --output "$work/field-point.json"
python -B -I "$src/reconstruct245.py" --jobs 3 --output "$work/all-spins.json.gz"
python -B -I "$src/remainder245.py" --output-dir "$work"
cmp "$work/all-spins.json.gz" "$src/all-spins.json.gz"
cmp "$work/lower-default.json.gz" "$src/lower-default.json.gz"
cmp "$work/lower-alternate.json.gz" "$src/lower-alternate.json.gz"
```

The independent preliminary portable check took 3.63 s for physical assembly and 5.51 s for a two-plan field point. Its eight-process rational reconstruction took 25.24 s and both corrected lower remainders took 12.66 s. The public verifier adds the parent-ordering holdout, original-array correction checks, overlapping lower rows, mass and polarized-sheet comparisons. [Review timings and workload](review.json)

Historical fixed-chart generation took 21.17 / 296.69 s for default / alternate local plan discovery and 88.53 / 74.55 s for their fits. Curvature fitting took 36.74 s, and the native-215 control fit took 28.16 s. Historical quick regeneration took 174.9 s, independently repeated in 157.94 s from upstream 247 normal forms and the existing elimination binary. Historical full mode recorded 836.8 s in segments following a timing-dependent byte comparison. It regenerated the default lower certificate only and omitted several standalone controls. The public replay uses tracked seeds, native packets and retained fits. It can reconstruct the helicity functions and both corrected proper certificates without the production pickles or binary. Cross-event and lower-cascade costs have not been measured. [Historical production and replay records](campaign.json) · [Independent clean replay](review.json) · [Release input digests](inputs.json)

To regenerate and time the complete portable calculation directly from a Git archive, use the release commit for `rev`. The verifier writes a JSON receipt containing stage wall times, output hashes and projection counts. It checks all 328 exported physical rational functions against the independently evaluated rational and modular point exports.

```sh
rev=HEAD
work=$(mktemp -d)
mkdir "$work/source"
git archive "$rev" | tar -x -C "$work/source"
python -B -I "$work/source/reduction/sector245_feed/verify_archive245.py" \
  --jobs 3 --output-dir "$work/results"
```

The clean release-candidate archive completed the command in **105.38 s** on the release host with three interpolation workers. Physical reassembly took 4.12 s, the native field and upstream sharing checks 8.89 s, rational-function export 1.64 s, exact/modular two-plan probes 19.89 / 6.05 s, all-helicity rational regeneration 47.32 s, both proper certificates 12.30 s and ten focused positive/negative tests 4.59 s. All four retained outputs regenerated byte for byte. The single-regulator exports and rational-function archive have separate fingerprints. Timings exclude extracting the Git archive. [Clean stage and digest receipt](clean-replay.json)
