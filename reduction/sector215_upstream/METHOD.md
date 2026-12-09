# From native helicity numerators to the signed mask-215 Born result

At the archived 500 GeV event, this replay propagates the 16 helicities of D0937, D0939 and D0496 through the native mask-223 chain and reconstructs 13 columns of mask-215 coefficients in $\mathbb Q(\epsilon)$. They multiply 17 ordinary directions and the two paper T1 masters 78 and 79. Reassembling them gives the published raw finite Born interferences **+5.540530473621346 × 10⁻⁴ GeV⁻²** for D0937+D0939 per light flavour and **−5.373532368453047 × 10⁻² GeV⁻²** for D0496. This supplies the numerator provenance of those existing numbers. [Signed result and conventions](../sector215_born/README.md) · [All 13 columns](fixtures/coefficients.json.gz)

## Replay

Run from the repository root. The full replay needs a Unix-like environment, Python 3.10+ with mpmath, Cargo and the dependencies pinned by the reduction lockfile. The shell wrapper selects an offline uv environment with mpmath. With those dependencies installed, the Python entry can also run directly.

```sh
out=$(mktemp -d)
bash reduction/sector215_upstream/replay.sh "$out/full" tracked 4
```

The signed result is `$out/full/work/sector215-born.json`. Per-stage logs, wall and subprocess CPU times, and per-column fit times are in `$out/full`. Four local workers share independent column groups. Cargo puts final executables in `CARGO_TARGET_DIR` if supplied, otherwise in `$out/full/cargo-target`. The inherited Cargo configuration governs intermediates. Optional `fresh 4` mode rediscovers the plan from the signed source and requires equality of the stored seeds, operators, ranks, definitions and targets after removing wall times. [Replay driver](replay.py) · [Plan](fixtures/plan.json) · [Rediscovery receipt](fixtures/plan-rediscovery.json)

For a short example using the shipped upstream coefficients, this command builds the signed input and passes it to the same normal entry. It requires Python and mpmath.

```sh
out=$(mktemp -d)
uv run --offline --no-project --with mpmath python -B \
  reduction/sector215_upstream/pipeline.py downstream \
  reduction/sector215_upstream/fixtures/coefficients.json.gz "$out/check.json"
cmp "$out/sector215-born.json" reduction/sector215_born/born.json
```

The adapter checks the exact set of columns, directions, real/imaginary components and root divisors. It places the **442 ordinary and 52 six-line recalculated rationals** into the signed schema and carries across the published numerical references for validation. All 442 ordinary values agree at $p=1400000023$, $\epsilon=23/71$. The signed entry authenticates the reference, consumes the recalculated packet, loads the existing s4 and s0 master transports and checks 520 real amplitude components through the finite term. Its full JSON, including both mass conventions, spin-fit variations and restricted cumulatives, agrees with the published record. [Adapter](pipeline.py) · [Signed entry](../sector215_born/replay.py) · [Column and signed checks](fixtures/checks-downstream.json)

The upstream archive includes reconstruction metadata. One descriptive field clarifies the packed Cartesian slope. All remaining fields and all 494 rational components match the producer handoff. [Producer comparison](fixtures/producer-comparison.json)

The signed archive includes amplitude and held-out field controls. The canonical JSON of the adapted signed packet has SHA-256 `5e9e58d9fa0a2be420fa2686944bb910d0227dfa13f6a424ebc15cadd0471a26`. The replay writes the temporary signed input at gzip level 1. Its compressed bytes differ from the signed archive, while the decoded packet and the resulting signed JSON agree. [Digests](fixtures/manifest.json)

The standalone manifest verifier authenticates every declared input and fixture before reading the regenerated outputs. For logical output comparisons it omits only the member named `seconds`. It keeps diagnostic messages and the scientific count of words equal to three times the rounded native curvature. [Manifest verifier](manifest.py)

## What the numerator packets contain

The starting files contain the real and imaginary coefficients of $N_0+\epsilon N_1$ for each signed 11-integer native word. They store dyadic integers from binary64 HEPKit Cartesian fits after conversion to scalar routing. The D0937+D0939 sum and D0939−D0937 difference each have 9,870 words and four components per helicity. Their half-sum and half-difference recover the two graph orientations. D0496 has 10,318 words, 16 reference-colour helicities, a projection of all 48 spin–colour components made at Cartesian level, a vanishing-colour control and a projected spin-curvature shift. The packets carry fit digests, event, spin ordering and model fingerprint. [Pair](../../benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz) · [Difference](../../benchmarks/two-loop-D0939-minus-D0937-all-helicity-numerator.json.gz) · [D0496](../../benchmarks/two-loop-D0496-all-helicity-numerator.json.gz) · [Primitive provenance](fixtures/provenance.json)

The separate historical D0937 H11 conversion uses its archived model-metadata sidecar to activate the correct native spin-degree certificate. The all-spin dyadic input has its own fit and model identity. The H11 scalar anchors store two binary64 parts for each component. Converting each part to an exact rational and adding them reproduces the packed H11 coefficients of all three graphs exactly. D0937's H11 anchor has a different Cartesian fit digest from its packed all-spin run. D0939 and D0496 use the same source fit for their respective anchors. The separately stored H11 mask-223 reductions of D0937 and D0496 agree within $1.87\times10^{-16}$ and $2.11\times10^{-16}$ scaled over 7,596 comparisons per graph. Those comparisons use rounded ledger values. [Numerator checks](fixtures/weights-receipt.json) · [H11 reductions](fixtures/checks-anchor.json)

The four source digests identify original Cartesian fit files. A scan of all 1,642 tracked blobs and all 178 decompressed gzip files at base `296436b` found no matching file. The four original files and a fifth, independent D0496 fit are now published in the companion Cartesian archive. The original and source-compiled converters reproduced all three numerator packets, including their compressed bytes. The measured clean conversions took 177.08 s with the archived executable and 212.65 s with the source-built executable. Those timings include the companion controls. [Cartesian sources and converter](../../benchmarks/oracle/raw_cartesian_500/README.md) · [Build and packet comparisons](../../benchmarks/oracle/raw_cartesian_500/build-verification.json)

This replay starts at those converted numerator packets. The earlier D0496 conversion receipt records comparisons between fits for all 16 helicities and two separate conversions of the quadratic term. Its generator accepts graph and Cartesian files. The paired light-box driver can also start from native graph generation. Those conversions precede the timings below. [Source-digest audit](fixtures/cartesian-index-audit.json) · [D0496 conversion receipt](../fixtures/two-loop-gg-d0496-all-helicity-checks.json) · [D0496 converter](../../benchmarks/oracle/reproduce_d0496_helicities.py) · [Paired light-box converter](../../benchmarks/oracle/reproduce_light_box_helicities.py)

## Fixed-chart reduction

1. The weight stage applies 81 eight-line identities and 312 triangular mask-223 equations. Per flavour, 62 upper rows fire and 1,434 daughter labels occur in the triangle chain. For mask 215, 51 native labels and 422 induced labels share 35 words. The union has 438 labels (16 native-only, 387 induced-only and 35 shared). Removing native mask-215 words before the chain produces the induced class. Subtraction from the total gives the native-direct class. Projection before or after elimination agrees on 14,520 integer coefficients per flavour. [Weights](weights.py) · [Flavour and graph support](fixtures/checks-support.json)
2. The sector-95 bubble fibre is rebuilt over $\mathbb Q(\epsilon)$ at the packet's event. Its 236 Cayley recurrence cells equal the archived D0409 recurrence. A transverse projector and independent beta moments give 42,548 comparisons at two rational dimensions. Promotion onto the top-crossed physical T1 rows divides row 78 by $\sqrt{C_2}$ and 79 by $\sqrt{D_5}$. The union across **45** projected, control and individual-helicity columns has **610** structural proper labels, **564** carrying a nonzero weight and **46** vanishing in every column at this chart. At identical kinematics, deterministic complex integer weights populate 610/610 labels and activate all 46. The 46 zeros arise from the physical weights at this point. Weighting only the 79 words with $(n_3,n_5)=(1,3)$ also activates all 46. Weighting only the 51 $(1,1)$ words activates none. [Same-chart reweighting](fixtures/checks-zero-support.json) [Outer program](../examples/sector215_outer.rs) · [Label census](fixtures/outer-labels.json) · [Outer controls](fixtures/checks-outer.json)
3. Both e9-dotted and e11-dotted embeddings are generated for all 45 columns. The checked ordinary plan at $p=1000000007$, $\epsilon=3/17$ covers 685 non-scaleless targets plus 158 scaleless source terms. It stores 18,110 selected equations and 17 definitions in 12 sectors. The shared `d0409_deep` planner has an optional `s95-extended-plan` mode with two additional seed bounds $(3,6,9)$ and $(4,7,9)$. Sectors 86, 82 and 84 require the first additional bound. An earlier full rediscovery produced the same plan apart from timing. [Shared planner](../examples/d0409_lower/deep_plan.rs) · [Plan and source digests](fixtures/provenance.json)
4. The ordinary fitter reconstructs 34 components per column, using 384 lifting primes per column (11,481 CRT bits), 11,922 training and 1,152 off-training regulator evaluations per column. Two final independent fields supply six more points and one cross-prime point. The supplied expressions are exact rational functions of $\epsilon$ for the fitted inputs. Finite samples test their reconstruction. A uniform degree theorem for arbitrary inputs or kinematics remains open. The six-line coefficients follow from the rational fibre and change of basis. [Shared fitter](../examples/d0409_lower/deep_fit.rs) · [Fit digests](fixtures/manifest.json)
5. Independent standard-library code differentiates the selected original two-loop identities with the e11 embedding ($l\to-l-k-p_1$), while the Rust solver uses e9. Each of the 13 columns is checked by both implementations at $p=1700000009$, $\epsilon=29/83$, and $p=1800000011$, $\epsilon=37/101$, with reversed equation order at the latter. This gives 884 fresh component comparisons per implementation. They share the archived kinematics, physical source coefficients, selected equation plan and ordinary basis. Independent differentiation tests row generation and solving. [Differentiating replay](../cluster/replay_d0409_deep.py) · [Fresh comparisons](fixtures/checks-fresh.json)

An independent review recreated both weight exports, 45 merged columns, 90 dotted sources and a complete 384-prime reconstruction of the D0496 curvature column `n_l0-total-20`. That review took 1,094.341 s with warm dependencies, including 242.027 s for the single fit. It checked all 13 supplied fits at $p=1900000043$, $\epsilon=41/107$, and $p=2000000011$, $\epsilon=-53/127$. All 884 ordinary components agreed. All 26 e11 reductions passed, including reversed equation order at the second point. Four further reductions used independently shuffled row orders. The signed calculation agreed at all 35 printed digits using 80-digit arithmetic. [Independent review receipt](fixtures/independent-review.json)

To repeat the two additional fields after a full run, point the second argument to your Cargo release examples. A default build stores them under the full replay's output directory.

```sh
uv run --offline --no-project --with mpmath python -B \
  reduction/sector215_upstream/review_fields.py "$out/full/work" \
  "$out/full/cargo-target/release/examples" "$out/review-fields" --jobs 4
```

The separate two-field replay took 69.399 s elapsed and 239.173 s child CPU with four workers. [Per-column results](fixtures/review-fields.json)

## Thirteen released columns

| Upstream columns | Physical or control content |
|---|---|
| `n_l1-total-16`, `n_l1-induced-16` | D0937+D0939, colour $(-6,-6,1)$, Born projection $-24\,\overline{(B_1+B_2)}$ before reduction |
| `n_l1-total-17`, `n_l1-total-18` | Unprojected H11, D0937 and D0939 separately |
| `n_l1-total-19` | Born-projected D0939−D0937 orientation control |
| `n_l0-total-16`, `n_l0-induced-16` | D0496, colour $(0,0,1)$, Born projection $4\,\overline{(B_1+B_2)}$ |
| `n_l0-total-17`, `n_l0-total-18` | D0496 Cartesian projection of all spin–colour components, and its vanishing-colour noise control |
| `n_l0-total-19`, `n_l0-induced-19` | D0496 packed shift with exact intercept $2c'$ and separately converted Cartesian slope |
| `n_l0-total-20`, `n_l0-induced-20` | $c'$ from exactly half of the packed intercept |

The 17 ordinary directions map to T1[5–8, 17–21, 39–46]. The signed packet uses `cprime-total`, `cprime-induced` and `col18-induced` for upstream `n_l0-total-20`, `n_l0-induced-20` and `n_l0-induced-19`. The archive retains every root divisor, direction order and real/imaginary component. [Handoff checks](fixtures/checks-downstream.json)

For $D_s=4-2\epsilon$, the central affine spin model uses $D_s=6,8$. The implemented full shift adds column 19 to $\epsilon^2$ times column 20 exactly on the supplied native coefficients. The ideal quadratic interpolation gives $(1+\epsilon)c'/2$ and $-(1+\epsilon/2)c'$ for the $(6,7)$ and $(7,8)$ alternative affine shifts. The signed entry applies these multipliers exactly to the transported column 20. These estimates inherit the native binary64 extraction of $c'$. The slope is converted separately from the original Cartesian $(2c,3c)$ components. Across 10,318 complex native words, zero slopes equal exact $3c'$ and zero equal a binary64 multiplication of the rounded $c'$ by three. Against exact $3c'$ the maximum absolute complex one-norm difference is $1.654795\times10^{-21}$ in packet units. The maximum discrepancy divided by that word's $|\Re c'|+|\Im c'|$ is $2.483458\times10^{-14}$. A common bias of the underlying fits survives comparisons between those choices. [Spin-fit packet check](fixtures/weights-receipt.json) · [Published signed shifts](../sector215_born/README.md#d0496-spin-fit-variation)

Across the 19 T1 weights, the largest relative residual of $\mathrm{col}_{19}-(2+3\epsilon)\mathrm{col}_{20}$ is $3.390\times10^{-16}$ for native plus induced and $9.479\times10^{-16}$ for induced only. Here the denominator is the one-norm of each nonzero packed-shift coefficient for Laurent powers $-4$ through 0. After applying the published s4 master bank and binary64 mass normalization, the corresponding finite residuals are $3.069212\times10^{-28}$ and $3.050794\times10^{-28}$ GeV$^{-2}$. These measurements quantify the specific packing difference. [Signed residual and normalizations](fixtures/independent-review.json)

## Mass, signs and coverage

The event uses the evaluated binary64 ratio $h=m_H^2/m_t^2=2343056035488559/4503599627370496$, with $s=16h$ and $m_H=125$ GeV. Exact decimal $m_t=1733/10$ would give $h=1562500/3003289$, differing relatively by $1.605\times10^{-16}$. Substituting it in the fibre fails the independent projector check. The downstream phase is $-i/[(16\pi^2)^2m_t]$. The physical entry reports both the binary64 top mass $3048725841497293/17592186044416$ GeV and the exact decimal normalization. Both use the archived binary64 event. [Mass and chart](fixtures/provenance.json) · [Signed conventions](../sector215_born/README.md)

Dropping each of the 16 helicities or conjugating the projector changes the modular projected result in both flavours and both fields. Mutations of the mass, spectator order, event, e11 sign, rational fit, plan hash, target list, fresh prime and curvature scale all trigger their designated check. Halving $c'$ at the 438-word source propagates as an exact factor of two through the outer stage and all 34 ordinary components. The e11 original-row check rejects it. Removing the final selected equation of sector 84 leaves the chosen projected Rust combination unchanged for both dot placements. The independent unweighted e11 replay detects the unresolved individual source, and the authenticated plan also detects the alteration. Six further adapter tests change a column, direction, divisor or coefficient. These controls have specific rejection reasons. Common errors before packet packing, jointly biased numerators, shared master transport and higher-degree regulator dependence vanishing at sampled points require other evidence. The physical fold has direct checks of 12 of the 19 master rows. Rows 18, 19, 21, 45, 46, 78 and 79 rely on the shared transported T1 input. [Upstream mutations](fixtures/checks-negative.json) · [Handoff mutations](fixtures/checks-handoff.json) · [Physical checks](../sector215_born/README.md#reproduction-and-evidence)

This selection contains native mask 215 and feed from 223. A separate calculation subsequently reduced the 297 active mask-247 words and integrated their feed to T1[78,79] through mask 215. Its parent inputs comprise 75 native words and 222 tails of fired upper rows, with 96 additional formal tails from unfired rows. The original mask-247 result left five other non-scaleless daughter reductions open. The later native-245 projection reaches T1[85,86]. Its proper remainder and the other four daughter reductions are tracked in the mask-247 ledger. Its 550 mask-215 daughter words share 115 words with this 438-word selection. The weights originate in different parent source classes. There are 435 words only in that feed and 323 only here. Its physical contribution is recorded separately. [Exact word comparison](fixtures/checks-support.json) The three native mask-255 periods $(1,1,1,1,1,1,1,1,0,0,j)$, $j=-2,-1,0$, still carry nonzero weights and remain open. [247 feed and routing](../sector247_feed/README.md) · [Parent census](fixtures/weights-receipt.json)

One earlier sector-95 inner fibre can be evaluated at generic invariants with a fixed rationalized Higgs mass. The reviewer evaluated its 117,747-node circuit at $(D,s,t_{13},t_{14},t_{23},t_{24})=(29/7,13/2,-7/5,-11/7,-17/9,-23/11)$ and $h=1562500/3003289$. All 21,274 cells across 545 outer columns were nonzero. The fixed-event pipeline rebuilds its own fibre at the binary64 event mass, then uses its matching 500 GeV Cayley recurrence and selected plan. [Generic circuit](../fixtures/two-loop-gg-s95-all-five-outer-reduction.json.gz) · [Evaluation receipt](fixtures/independent-review.json)

At a new event one needs matching native numerators, Born projectors and upper reductions, a compatible sector-95 recurrence and ordinary rank/fit checks, plus matched master data for a signed contraction. The timings here cover contraction with stored s4 and s0 tables. Integrating a new differential-equation path from a boundary has a separate cost. The archived recurrence and plan reject a different event. The 46 cancellations and reconstruction costs are chart-specific. The signed result is a selected fixed-event contribution.

## Measured costs

Four local workers were used for the producer's final tracked-plan rerun at base `0447764`. It took **1,873.345 s wall** with compiled binaries. It regenerated weights in 74.293 s, outer groups in 466.816 s, sources in 134.075 s and 13 ordinary fits in 1,054.341 s. Its 0.440 s downstream stage compared coefficient packets. The producer's cold run took **4,636.999 s wall**, including 2,436.783 s of compilation. A separate plan rediscovery took **2,181.990 s wall**. Authenticating the tracked plan took 0.150 s on the final producer run. These earlier timings record elapsed time only. The original fresh run initially compared timing fields in the plan. Its complete regenerated plan and handoff were subsequently checked after removing those timing fields. [Producer stage and per-column timings](fixtures/timings.json) · [Plan comparison](fixtures/plan-rediscovery.json)

The release validation used four local workers, compiled binaries and the tracked fixed-event plan. It regenerated all 13 ordinary fits and all 45 outer columns from the three native helicity packets. It passed the newly generated coefficients to the normal signed assembly. Child CPU adds user and system time for all reaped worker processes and their descendants. The machine was shared. [Full timing, tool versions and individual column times](fixtures/validation.json)

| Measured stage | Elapsed s | Child CPU s |
|---|---:|---:|
| Authenticate inputs and verify provenance, warm Cargo check | 1.625 | 1.602 |
| Form exact native and induced weights | 51.528 | 50.839 |
| Apply the fixed-chart fibre and Cayley recurrence | 446.691 | 1,514.956 |
| Merge all columns and generate both dotted embeddings | 137.936 | 505.780 |
| Authenticate the stored plan and test the shared planner modes | 5.181 | 4.953 |
| Reconstruct all 13 ordinary columns at 384 primes each | 1,064.181 | 3,395.622 |
| Serialize the 13-column handoff | 1.489 | 1.417 |
| Check the outer algebra, synthetic support and H11 anchors | 33.078 | 32.560 |
| Check unused fields, both routings and all-spin projections | 71.553 | 245.603 |
| Check support, source perturbations, altered equations and handoff faults | 91.366 | 89.108 |
| Adapt the new coefficients and run the signed entry with support | 4.880 | 4.795 |
| Verify the complete output manifest | 2.156 | 2.113 |
| **Complete clean replay** | **1,911.903** | **5,849.347** |

The individual ordinary fits took 253.2–289.1 s apiece and totalled 3,535.9 s when their concurrent elapsed times are summed. The full replay used 5,814.009 user and 35.339 system CPU seconds. The packaged weight receipt comes from this run. Its internal timer reads 49.687 s within the 51.528 s weight process. [Native weight detail](fixtures/weights-receipt.json)

A first cold Cargo preparation of the preliminary source took 2,130.094 s elapsed and 6,513.467 s child CPU. Relinking the four final scoped examples, including the shared D0409 compatibility example, took 84.346 s elapsed and 264.061 s CPU before the timed replay. The legacy D0409 E10 census, original ordinary fit and independent e11 reduction also reproduced. [Build and compatibility data](fixtures/validation.json)

With the same event and stored master banks, the original normal signed entry from published coefficients took 1.285 s elapsed and 1.267 s CPU. Adding its full support check took 3.871 s elapsed and 3.820 s CPU in total. Starting from the shipped upstream rational coefficients, adapting them and running that signed entry with support took 4.733 s elapsed and 4.670 s CPU. These comparisons reuse the coefficient reconstruction and master tables. A new native graph fit or a new master integration precedes these operations. [Short example and measured timings](fixtures/validation.json)
