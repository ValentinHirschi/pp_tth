# Native mask 247 at the 500 GeV Born point

All 297 occupied words in native mask 247 reduce to daughters. Its contribution through native mask 215 to the two six-line T1 masters is **+1.220050280882273e−3 GeV⁻²** for D0937+D0939 per light flavour and **+2.375974120295525e−2 GeV⁻²** for D0496, in the raw finite Born interference at boundary s4. The native-245 daughter now also has a signed projection on T1[85,86]. Its proper remainder and the other four non-scaleless daughter reductions remain open. The physical value of the full seven-line parent therefore remains open.

| Fixed T1[78]+T1[79] contribution | D0937+D0939 raw | D0937+D0939 exp | D0496 raw | D0496 exp |
|---|---:|---:|---:|---:|
| All 297 words | +1.220050280882273e−3 | +1.227649770790073e−3 | +2.375974120295525e−2 | +3.039568872596708e−2 |
| 75 native-direct words | +3.97368240860508e−5 | −3.59912982546507e−4 | +1.30306129068369e−2 | +5.62997533774150e−3 |
| 222 active upper-row tails | +1.18031345679622e−3 | +1.58756275333658e−3 | +1.07291282961183e−2 | +2.47657133882256e−2 |

The result file gives both boundaries, each master separately, raw Laurent orders −4 through 0, the finite exponential measure, and each of the 16 projected and unprojected helicities for both flavours. The central result uses the archived binary64 numerator fits. [Physical results](feed.json) · [Exact fit and ordering coefficients](coefficients.json.gz)

## Routing, support and open daughters

The integer word is $(n_1,\ldots,n_8,n_x,n_y,n_z)$ with $x=k\cdot t$, $y=k\cdot\bar t$ and $z=l\cdot p_2$. A positive propagator power sets its bit. Mask 247 pinches D4 and leaves a massless D3/D5/D6 triangle with null external leg $p_1$. The affine substitution $k=L+p_1,\ l=-K$ sends D1…D8 to D0409 E3,E4,E7, an irreducible numerator, E5,E6,E1,E2. Under the outgoing top exchange, D0409 E1…E7 map to T1 ρ2,ρ3,ρ1,ρ4,ρ7,ρ8,ρ5. The replay compares the actual routed quadratics, composes the signed momentum map, and checks the daughter master counts against the 111-row T1 basis. [Routing and sector checks](routing.py) · [Published T1 basis and campaign records](campaign.json.gz)

| Native mask | D0409 sector | Paper T1 sector | Grouped words | Fixed-basis rows in sector | State for this parent |
|---:|---:|---:|---:|---|---|
| 247 | 127 | **223** | 297 parent | 0 | Parent eliminated |
| 215 | 95 | **95** | 550 | 78, 79 | Integrated six-line feed |
| 245 | 119 | 215 | 549 | 85, 86 | [Integrated two-master feed; proper remainder open](../sector245_feed/README.md) |
| 231 | 111 | 159 | 440 | 0 | Lower-sector feed open |
| 246 | 123 | 222 | 394 | 0 | Lower-sector feed open |
| 183 | 126 | 221 | 125 | 0 | Lower-sector feed open |
| 119 | 125 | 219 | 91 | 0 | Lower-sector feed open |
| 243 | 63 | 207 | 430 | 0 | Scaleless null bubble, exactly zero |

For each flavour, 62 of the 81 native eight-line pivots carry weight. Their 222 active mask-247 tails are disjoint from the 75 native words. Another 96 of the 318 formal tails have zero weight by reachability. Every one of the 297 words has a nonzero witness for every helicity. The three native mask-255 master directions $(1,1,1,1,1,1,1,1,0,0,j)$, $j=-2,-1,0$, remain outside the reduction.

The two archived k-subloop plans contain only seeds, generator vectors and pivot words. The replay differentiates the signed integrands at $D=4-2\epsilon$. The alternate plan has 305 equations involving exactly 305 parent columns, including all 297 physical targets. Its nonzero minor at a finite-field regulator proves full rank over $\mathbb Q(\epsilon)$ on this chart. Both plans also eliminate every individual target in three field replays. The 823-row default plan transfers the signed Born weights to 2,579 daughter words per flavour and source class. The exact identities permit evaluation at any admissible rational regulator. The daughter fixture stores 40-digit Laurent coefficients (ε⁻²…ε⁴) and three exact field probes. [Portable plans](triangle-plans.json.gz) · [Daughter coefficients and probes](daughter-checks.json.gz) · [Signed reduction](field_checks.py)

## Fixed-basis coefficients and ordering

Only the native-215 daughter can reach paper T1 sector 95 under subsector reduction. The coefficient of each six-line master is an exact rational function in ε divided by its physical root, √C2 for row 78 and √D5 for row 79. At this chart, reversing the final integral-order tie break gives identical real and imaginary coefficients on both rows in **all 42 archived columns**. The comparison covers the 16 helicities, Born and control columns, and the upper-induced Born column for each flavour. The bases and outgoing crossing are fixed throughout.

A proper outer coefficient changes in each of the 42 columns. The alternative plan has 185 grouped native-215 labels. For the full Born column, the whole-word finite diagnostics below include the 17 lower T1 directions together with rows 78 and 79. Those lower directions also receive contributions through the other open daughter remainders. A physical parent total requires the daughters reduced with a common choice of identities.

| Whole-word diagnostic, raw finite s4 | Default k order | Reverse tie break |
|---|---:|---:|
| D0937+D0939 | +3.580664571415468e−3 | +1.40257690629e−4 |
| D0496 | −2.056606069276669e−2 | +8.763626161633e−3 |

The native-direct whole-word diagnostics happen to agree between these two orderings. The induced ones change. The release provides a restricted sum on rows 78 and 79 alone combining the earlier native-215 and native-223 source with this new native-247 source. At s4 its raw/exp finite values are −7.551546695346e−6 / −2.473337420935e−5 for D0937+D0939 and −5.959504908883e−4 / −1.214040597914e−3 for D0496. [Earlier 438-word Born source](../sector215_born/README.md) · [Restricted two-master sum](feed.json)

## The 115 shared labels

The 550 six-line words intersect the earlier 438 labels in 115, leaving 435 new and 873 in the union. On a shared label the weight from native 247 adds to its earlier parent weight. The new cut kernels integrate both subsets independently. Their sums reproduce the full rational coefficients on T1[78] and T1[79] over $\mathbb Q(\epsilon)$, separately in both complex components, flavours and source classes. [Per-word cut kernels](cut-kernels.json.gz) · [Exact subset coefficients](subset-cut.json.gz)

| Native-direct contribution on T1[78]+T1[79], raw finite s4 | 115 shared | 435 new |
|---|---:|---:|
| D0937+D0939 | +4.210044920788780e−4 | −3.812676679928273e−4 |
| D0496 | +2.359735346733101e−2 | −1.056674056049410e−2 |

For the upper-induced and total source classes, each subset has an ε⁻⁵ coefficient on each master. The residues cancel exactly when the subsets are added. The available master tables end at weight four, so the individual raw interferences are determined through ε⁻¹. The result file gives those orders and the two signed complex residues multiplying the missing weight-five masters, before division by their roots. The combined finite interference and both native-direct finite subsets use weights through four.

## Physical convention and precision

The observable is the bare, unaveraged $2\,\mathrm{Re}\sum_h B_h^\dagger G M_h$ at $g_s=|g_{Htt}|=1$, $\mu=m_t$, with one massive top. The two colour vectors are $(-6,-6,1)$ and $(0,0,1)$. Their projectors are $-24(\bar B_1+\bar B_2)$ and $4(\bar B_1+\bar B_2)$. Each loop has measure $d^D k/(i\pi^{D/2})$, with native phase $-i/[(16\pi^2)^2m_t]$. “Exp” is the finite coefficient after multiplying the Laurent series by $\exp(2\gamma_E\epsilon)$. Every normalization here uses decimal $m_t=1733/10$ GeV. The fixed kinematic chart retains the archived binary64 ratio $h=2343056035488559/4503599627370496$ and $s=16h$.

For the **all-297 source**, the s4–s0 absolute gaps in the finite two-master result are 2.18e−32 and 3.29e−31 GeV⁻² for the light and D0496 channels. The corresponding propagated primary bounds are 1.15e−27 and 3.50e−26. Its default whole-word gaps are 1.52e−31 and 1.52e−30, with bounds 2.89e−27 and 1.28e−25. The D0496 whole-word gaps for the upper-induced and native-direct components are 1.91e−29 and 2.06e−29, respectively. Both boundaries use series transport. The earlier 19-direction validation includes 12 independent master checks. Rows 78 and 79 use the two T1 transports and a signed D0409 normalization control. [Master values](../../benchmarks/two-loop-D0409-matched-masters.json) · [Second boundary](../../benchmarks/two-loop-D0409-independent-sources.json)

For the central D0496 fit $L_{68}$, the full variation $P-L_{68}$ includes the packed shift plus the separately fitted $c'\epsilon^2$. Its two-master shift is −1.344566504324e−12 raw and −1.758586936672e−12 exp. The default whole-word shift is −5.49831162971e−12 raw and −6.43324913086e−12 exp. The light orientation control D0939−D0937 gives −6.63e−14 raw on the fixed rows, the D0496 independent colour-projection difference gives −1.11e−17, and its vanishing-colour fit gives −1.26e−17. A common systematic bias in the binary64 numerator fits is unmeasured. [Per-source uncertainty and signed spin fits](REVIEW.md) · [Full-precision controls](feed.json)

## Reproduce the release

From the repository root with Python and mpmath installed, the first command recomputes the physical record, the exact shared/new coefficients, 61,896 signed daughter residues and 864 spin/cut probes, and compares them with the release. The second checks the native source only. The tests also compare an independent rational sample with every complex six-line daughter weight.

```sh
python -B -I reduction/sector247_feed/feed.py
python -B -I reduction/sector247_feed/feed.py --source-only
python -B -I reduction/sector247_feed/test_feed.py
```

Write the full daughter Born weights at ε=29/83, or regenerate the physical results and exact integrated subsets in a temporary directory.

```sh
work=$(mktemp -d)
python -B -I reduction/sector247_feed/feed.py --exact-at 29/83 --output "$work/daughters.json"
python -B -I reduction/sector247_feed/feed.py --output "$work/feed.json" --subset-output "$work/subset-cut.json.gz"
```

The 9 December independent review checked raw and exponential measures at both boundaries, with a fresh-prime four-ordering holdout and a shared-support comparison against native mask 254. These commands compare the independent evidence, exercise its negative controls, and test fresh producer paths with small fixtures. [Review and scope](REVIEW.md) · [Independent reduced evidence](review.json)

```sh
python -B -I reduction/sector247_feed/review_check.py
python -B -I reduction/sector247_feed/test_review.py
python -B -I reduction/sector247_feed/test_campaign_replay.py
```

The per-word kernels rebuild from the tracked S95 bubble fibre, the archived D0409 recurrence and the 550 labels. The calculation retains the two unit-spectator masters and applies the explicit transverse μ insertion. A kernel regeneration took about 5 s after compilation. The signed source replay takes about 5 s, the full archive check about 14 s and the exact single-regulator export about 4 s on the release host.

```sh
src=reduction/sector247_feed
cargo run --release --locked --manifest-path reduction/Cargo.toml --example sector247_cut -- \
  "$src/daughter215-weights.json.gz" "$src/triangle-plans.json.gz" \
  reduction/fixtures/two-loop-d0409-paper95-archived-recurrence.json.gz "$work/cut.json"
python -B -I "$src/pack.py" kernels "$work/cut.json" "$work/cut-kernels.json.gz"
cmp "$work/cut-kernels.json.gz" "$src/cut-kernels.json.gz"
```

On the fixed 500 GeV chart, the production campaign took 51.4 s to form both flavours’ weights, including 39.4 s for input decoding. Default and alternate full two-loop plan discovery took **20.96 s and 17.76 s**. The two k-subloop plans took **2.28 s and 2.74 s**. Reconstruction of 80 grouped rows took 255.4 s at 17 training and four held-out rational regulators, with universal denominator degree 13. Independent field and helicity checks took 279.6 s and included 618,960 coefficients. The default outer stage for 42 columns took approximately 343 s from overlapping production timestamps. Merge, padding and source preparation took 56.2 s. Ten ordinary fits took 419.1 s wall using the earlier S95 plan, with zero rediscovery time. The alternate ordering and spin-curvature chains each took about 10 min.

The original campaign’s quick replay passed in two segments through the normal forms and their fixture. Production ran the physical-feed stages once. Its original full-mode script read several archived intermediates and omitted alternate and curvature regeneration and native/sheet controls. The portable release command above replays both k-subloop sources and contracts the retained fits with both master tables, including the 4,046 ordinary final-field cells. It reuses the available numerator/ordinary fits and master transports. The corrected historical producer driver, its prerequisites and its verification scope are documented with the review. The historical packer re-extracts five packets from the trusted campaign in about 8 s. [Producer replay](REVIEW.md#historical-producer-replay) · [Campaign provenance](campaign.json.gz) · [Release digests](inputs.json)
