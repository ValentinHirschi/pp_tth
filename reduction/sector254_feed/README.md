# Gluon channel at 500 GeV, native mask 254 feeding mask 222

The bare, spin- and colour-summed Born interference of the mask-254 feed on the two top canonical masters of mask 222 is **−0.001789490296667916** GeV⁻² for the $n_l^1$ coefficient and **+0.017405010083285816** GeV⁻² for $n_l^0$. These are raw finite parts at one fixed event in the parent basis specified below. Four seven-line periods and several other daughters remain open. The 28-row whole-word diagnostic contains shared lower sectors and cannot be added to a physical subtotal. [Machine-readable results](fixed-event.json)

## Born projection

Each row below uses the principal physical sheet from the `s4` transport. Direct means the original mask-254 numerator. Induced means the eight-line ordinary equations first produce a mask-254 word. Both sets then pass through the same parent reduction.

| Flavour | Canonical row | Direct finite | Induced finite | Total finite | Total ε⁻¹ | Finite with exp(2γ_E ε) |
|---|---|---:|---:|---:|---:|---:|
| $n_l^1$ | T1[80] | −1.0575080160e−3 | −7.2060816721e−4 | −1.7781161832e−3 | +8.3910510158e−4 | −8.0942696493e−4 |
| | T1[81] | −5.8826635639e−6 | −5.4914499196e−6 | −1.1374113484e−5 | +1.9259746516e−6 | −9.1507080053e−6 |
| | **80 + 81** | **−1.0633906795e−3** | **−7.2609961713e−4** | **−1.7894902967e−3** | **+8.4103107623e−4** | **−8.1857767293e−4** |
| $n_l^0$ | T1[80] | +1.9153316304e−2 | −2.1026283927e−3 | +1.7050687911e−2 | −1.6841776567e−2 | −2.3919866075e−3 |
| | T1[81] | +4.5828358537e−4 | −1.0396141319e−4 | +3.5432217217e−4 | +7.0434536849e−5 | +4.3563400821e−4 |
| | **80 + 81** | **+1.9611599889e−2** | **−2.2065898059e−3** | **+1.7405010083e−2** | **−1.6771342030e−2** | **−1.9563525992e−3** |

The reference table includes all Laurent orders ε⁻⁵ through ε⁰, both independently transported source boundaries `s4` and `s0`, both top rows, their sum, all 28 default-order rows together, and each direct/induced split. The $\epsilon^{-3}$ and $\epsilon^{-2}$ top-row totals are consistent with zero within the canonical transport errors. It also gives separate transport errors for each raw order and the converted finite coefficient. Convolving every raw pole with $(2\gamma_E)^k/k!$ implements the exponential convention. [Fixed-event table](fixed-event.json)

The event has $\sqrt{s}=500$ GeV, $m_H=125$ GeV, one massive top with $m_t=\mu=1733/10$ GeV, and $g_s=|g_{Htt}|=1$. The exact chart $(h,s,t_{13},t_{14},t_{23},t_{24})$ stores the six archived binary64 coordinates in units of $m_t^2$ as exact rationals. The spin sum covers all 16 helicities. The colour vectors are $(-6,-6,1)$ for D0937+D0939 at $n_l^1$ and $(0,0,1)$ for D0496 at $n_l^0$. In $D=4-2\epsilon$, the raw two-loop measure is $d^Dk/(i\pi^{D/2})$ per loop. For dimensionless projected integral $Z$, the native phase and interference give $2\operatorname{Re}[-iZ/((16\pi^2)^2m_t)]=2\operatorname{Im}Z/((16\pi^2)^2m_t)$ in GeV⁻², without initial-state averaging. Using binary64 `173.3` in this **last normalization factor** rescales the result by $(1733/10)/(3048725841497293/17592186044416)$ at the same chart. [Tracked chart, physical sheets and canonical values](../../benchmarks/two-loop-D0937-planar-daughters.json)

The finite raw top-row totals at $m_t=1733/10$ are −0.00178949029666791618145 and +0.01740501008328581560624 GeV⁻². At the exact binary64 mass they are −0.00178949029666791606406 and +0.01740501008328581446445. The verifier recomputes the last factor for both masses, including bounds, both sheets, both rows and each source class. The earlier campaign's multi-sector incremental table combined a binary64 sector-149 baseline with decimal S126 and 254 normalizations. Its earlier baseline changes by $9.76\times10^{-20}$ GeV⁻² under that convention switch. This release reports the two coherent fixed-chart conventions for the isolated 254 feed. [Both mass normalizations](mass-conventions.json)

## Parent basis and source words

In native edge order the denominators are $D_1=(l-p_1-p_2)^2, D_2=l^2, D_3=(k-l)^2, D_4=(k-l+p_2)^2, D_5=(k-p_1)^2, D_6=k^2, D_7=(l-p_1-p_2+p_{\bar t})^2-m_t^2, D_8=(l-p_t)^2-m_t^2$. The remaining index slots encode $x=k\cdot p_t, y=k\cdot p_{\bar t}, z=l\cdot p_2$. The convention is $\prod_j X_j^{-n_j}$. Mask 254 pinches $D_1$ and mask 222 additionally pinches $D_6$. The independent orderings produce four ordinary sector masters. In the default basis, the finite **complex coefficients of the still unevaluated parent periods** are as follows. Their native basis labels, exact real and imaginary Laurent coefficients from ε⁻¹ through ε⁴, and direct/induced split are stored in the package. Each ε⁻¹ parent coefficient vanishes exactly.

| Default parent word | Native numerator | $n_l^1$ coefficient at ε⁰ | $n_l^0$ coefficient at ε⁰ |
|---|---|---:|---:|
| `(0,1,1,1,1,1,1,1,0,0,0)` | $1$ | −5.13238e−8 + 1970.17 i | −1.02807e−6 + 29164.5 i |
| `(-1,1,1,1,1,1,1,1,0,0,0)` | $D_1$ | −1.05416e−9 − 581.550 i | +1.25715e−7 − 4431.69 i |
| `(0,1,1,1,1,1,1,1,-1,0,0)` | $x$ | −1.16655e−8 + 99.0355 i | −1.70207e−7 + 2040.66 i |
| `(-2,1,1,1,1,1,1,1,0,0,0)` | $D_1^2$ | +5.26907e−10 + 42.6912 i | −4.19910e−9 + 215.868 i |

For the daughter, **published T1 sector 126 is native mask 222**. T1[80] uses the unit sector integral times $\epsilon^4\sqrt{R_2}$, with a positive real root. T1[81] uses $\epsilon^3\sqrt{D_5}\mu_{11}/\rho_5$ on the same sector, giving a squared $\rho_5$ and a positive imaginary root. The native ordinary basis uses $I_{222},D_1 I_{222}$. The X/Y solve effects the change of basis including subsectors. Native mask 126 in the open inventory below denotes a different sector. [Pinned literal master insertions](../fixtures/two-loop-gg-sector126-pinned-inputs.json.gz)

| Born input | Parent labels | Direct native | From 81 eight-line equations | Both | Nonzero after grouping |
|---|---:|---:|---:|---:|---:|
| D0937+D0939 | 390 | 115 | 325 | 50 | 327 |
| D0496 | 394 | 119 | 325 | 50 | 331 |

The previous all-spin calculation integrates direct-native daughters and those fed by mask 223. These and the new source 254 are distinguished by their full native path. The two seven-line parents of 222 are 223 and 254. The companion native-247 calculation targets native 215 and T1[78]/[79]. Of the 693 new **grouped** daughter words, 150 share the same eleven-component word label with the earlier 532 or 533 words in each flavour. Their weights have different origins. The structural extension covers 1,196 mask-222 labels, of which 159 occur in each previous inventory. The release checked all 4,452 old/new common word–row Laurent vectors exactly through ε² (31,164 rational coefficients). The portable regression independently reevaluates the same 159 words through both X/Y plans at a finite-field point. Independently, the producer checked its generalized X/Y evaluator on all 533 old words against the old evaluator at one modular point, including old words outside that structural extension. [Previous native-222 all-spin calculation](../NONPLANAR_SECTOR126_ALLSPIN.md) [Native-247 feed](../sector247_feed/README.md)

### The 150 common and 543 additional daughter labels

The verifier contracts both sets independently and checks exact addition for both complex components, six Laurent coefficients, both flavours, both top rows and all three source classes. The standalone T1[81] finite raw values on the 150 common labels are +0.0172304874394 and +0.0605923126467 GeV⁻² for $n_l^1,n_l^0$. The additional 543 yield −0.0172418615529 and −0.0602379904746. Their sums give the small signed T1[81] contributions in the first table.

Each subset also carries a nonzero weight-five coefficient on T1[80] in every source class. For the total on the 150 common words, the coefficients before dividing by $\sqrt{R_2}$ are approximately $2.64223\times10^{-8}+28.2078i$ and $2.01903\times10^{-7}-6.35318i$. The 543-word coefficients are their exact negatives. The subset interferences on row 80 and on 80+81 are therefore separately determined only through ε⁻¹ with the available T1 bank. The combined finite results use the exact cancellation. [Exact obstruction coefficients, known orders and both boundary transports](source-subsets.json.gz)

### Distinct seven-line parents and common lower sectors

Native 247 and 254 have different positive-propagator sets. Their primary daughters 215 and 222 have disjoint fixed top rows, T1[78]/[79] versus T1[80]/[81]. Their lower canonical bases intersect in **nine rows**, T1[5, 6, 7, 8, 18, 19, 21, 45, 46]. Their common open six-line daughter is native mask 246. The companion's 394 eleven-slot words and this release's 347 share **62** word labels, giving 679 in the union, independently verified for each flavour from the two public word ledgers. A future mask-246 integration needs one weight from each source on those 62 shared labels. The two primary daughters also share five-line native mask 214. Both whole-word diagnostics contain shared lower directions and correlated master errors. A physical sum requires a common basis and the open contributions. [Companion daughter words](../sector247_feed/daughter-checks.json.gz) [Independent source check](independent-review.json)

## Reduction, dependence on ordering and open integrals

Twelve ordinary operators $\partial_q\cdot v$, for two loop momenta and six derivative vectors, generate the parent system at this chart. The default rank-eight, at-most-one-dot seeds supply 47,520 equations, with 24,438 parent pivots. The portable tool regenerates every retained equation from its seed and operator and solves the 3,094 default and 2,203 alternate equations. The alternative order uses reversed index ties and masters $\{1,z,y,z^2\}$. Reducing these four words in the first basis transports the alternate coefficients and its lower-sector remainder to the common basis.

At two distinct prime fields and at the fresh **exact rational point** $\epsilon=-11/47$, the four parent coefficients and the two top-row coefficients agree between the two orderings in every tested real and imaginary Born column, for the total and eight-line-induced classes of both flavours. Linearity gives the direct class. All 26 shared lower canonical rows differ for each of these eight real columns. This ordering check has finite regulator coverage. The full regulator dependence of the default-basis coefficients is separately constrained by the reconstruction checks. [Regulator witnesses](ordering.json.gz) [Exact rational witness](rational-point.json.xz)

The grouped ledger contains 4,307 words per flavour. The canonical reduction of each of the 693 mask-222 words gives $I_w=\sum_r b_{wr}T1[r]/\mathrm{root}_r$. Exact Born coefficients $C_r^{(a)}=\sum_{w,p}G_w^{(p)}b_{wr}^{(a-p)}$ contract against the physical bank. Before grouping there were 7,044 possible six-line daughter words. The default whole-word result over all 28 rows has finite raw values +3.18168798459 and +6.63504508111 GeV⁻² for $n_l^1,n_l^0$. Those numbers describe this reduction procedure. Contributions on the shared lower rows, including rows 47–52, require the other daughters to fix a physical allocation.

| Native sector | Grouped words | Top masters at seed ranks 2 and 3 | Remaining input |
|---|---:|---:|---|
| 254 | 4 | 4 | Nonplanar seven-line kinematic periods |
| 222 | 693 | 2 | Top rows 80 and 81 integrated here |
| 238 | 657 | 0 | Unevaluated five-line descendants |
| 246 | 347 | 0 | Unevaluated five-line descendants |
| 250 | 590 | 2 | Planar sector with a different two-mass triangle, requiring a separate map |
| 252 | 834 | 4 | Nonplanar six-line periods and descendants |
| 190 | 569 | 0 | Five-line sectors shared with 252 and 126 |
| 126 | 613 | 2 | Nonplanar six-line periods and descendants |

The master counts describe the tested sector reductions. The fixed-chart four-master coefficients alone do not determine an integrated seven-line amplitude. [Exact native words, chart and parent projections](native-words.json.xz) [Native rank and source receipts](provenance.json)

## Numerical evidence and accuracy

The exact grouped parent fit used 12 rational regulator values and four held-out values, with a measured degree-eight denominator and numerator degree at most nine. The X/Y daughter map used 29 rational fit points and four further exact values, with measured numerator and denominator degrees at most 21 and 23. All holdouts passed. The functional forms are inferred from these tests and two modular denominator scans. The numerator spin fits remain binary64-native inputs.

For a finite Born observable, $G_w$ starts at ε⁻¹ and $b_{wr}$ at ε⁻⁴. The would-be ε⁻⁵ coefficient of every projected row cancels. In the total for either flavour 132 individual words contribute to this cancellation on row 80 and 98 on row 81. The complete leading map is included for all 28 rows. Changing one ε⁻¹ weight by $2^{-60}$, dropping one contributing word, or changing a single daughter weight in the alternate ordering exposes the error. The portable all-spin test also runs the transposed ordinary equations for 20 columns per flavour over a prime field and checks all 6,720 real leading coefficients across the three source classes and 28 rows. The producer recorded the full all-column check in exact rational arithmetic. Canonical weights zero through four suffice for the quoted finite observable.

The two transported canonical banks share the published master definitions. For a given sheet and output order $n$, the verifier sums $|C_r^{(a)}/\mathrm{root}_r|\,\delta T1_r^{(n-a)}$ and applies the Born normalization. It propagates the raw-order bounds separately into the exponential convention. For the top-row finite **total**, the `s4` raw bounds are $2.02275\times10^{-26}$ and $4.12473\times10^{-25}$ GeV⁻² for $n_l^1,n_l^0$. The corresponding `s0` bounds are $1.81855\times10^{-27}$ and $3.65436\times10^{-26}$. The measured inter-boundary differences are $1.912\times10^{-31}$ and $3.161\times10^{-30}$ GeV⁻². Those conditional bounds include the tabulated canonical transport errors. Upstream numerator fits, common transport biases and missing periods have separate, unquantified systematic effects. The two endpoint transports and the ordinary-IBP comparisons do not provide an external physical amplitude for this selected feed. [Canonical bank and error inputs](../../benchmarks/two-loop-D0937-planar-daughters.json)

For $n_l^1$, the measured orientation variation D0939−D0937 on rows 80+81 is −2.82637e−15 raw and +5.98982e−15 with the exponential. A common orientation bias remains unmeasured. For $n_l^0$, Cartesian-level projection minus Born route A gives −1.51e−17 raw on the two top rows. The producer's D0496 affine diagnostic was the packed linear $2c'+3\epsilon c'$ response. The corrected quadratic fit variation adds the projected $\epsilon^2c'$ response obtained independently from the tracked Cartesian packet. These are signed fit variations. [Historical spin and orientation evidence](historical-values.json)

The fresh exact-rational response gives the following signed finite shifts on the $\mathrm{s4}$ boundary, in GeV⁻². The central amplitude uses the native affine prescription. Both alternative fits measure sensitivity within the same finite spin sample. The nominal transport bound does not cover those shifts. [Fit variations and both transported boundaries](fit-variations.json)

| D0496 variation | T1[80]+T1[81] raw | T1[80]+T1[81] exp | Whole-word diagnostic raw | Whole-word diagnostic exp |
|---|---:|---:|---:|---:|
| Packed linear response | −1.1253624e−12 | −1.0203490e−12 | +3.5236633e−5 | +3.6313752e−5 |
| Additional $\epsilon^2c'$ term | +1.3953e−53 | +1.3953e−53 | −6.0235386e−7 | −6.4777773e−7 |
| Full quadratic minus native affine fit | −1.1253624e−12 | −1.0203490e−12 | +3.4634279e−5 | +3.5665974e−5 |
| $L(6,7)-L(6,8)$ | −2.9271128e−13 | −2.6645794e−13 | +8.3690229e−6 | +8.8187015e−6 |
| $L(7,8)-L(6,8)$ | +6.0816393e−13 | +5.5565725e−13 | −1.5857775e−5 | −1.7117930e−5 |

The additional top-row term is consistent with zero at the precision of the bank. Its finite boundary error is given in the fit table. The whole-word variation remains sensitive to the ordering selected for the shared sectors.

### Independent numerical review

The independent Neon audit reproduced the physical interference at both source boundaries and found a nonplanar $K_{3,3}$ minor for the parent. Its third ordinary ordering at $p=1000000087$, $\epsilon=19/61$ gives the same four parent coefficients and two child top directions after explicit basis conversion. Skipping the conversion changes the top projection. Its native regulator test at $\epsilon=10^{-5}$ checked 34,456 grouped components, with maximum scaled truncation residual $1.60\times10^{-26}$. Its daughter map evaluated 33,488 word–row entries at that point. The portable verifier compares the audit's signed Laurent/exp values, the independently estimated spin-fit shifts and mass changes, and the new full word-level overlaps. These tests compare native reductions with one another and with the published integral basis. An independently computed full physical amplitude for this source selection remains unavailable. [Numerical audit and pinned evidence hashes](independent-review.json)

## Replaying the fixed event

Run from the repository root with Python 3.11 or newer. The default command performs rational word-level top-row and weight-five contractions, re-derives the native projected input from 16 helicities, checks the ordinary generators and both parent orders, reconstructs the assigned Laurent coefficients in a prime field and re-evaluates the physical boundaries. All inputs are tracked. It needs no Cargo build, package install, network, cluster or campaign pickle.

~~~sh
python -B reduction/sector254_feed/verify.py --json /tmp/mask254-result.json
~~~

For a complete regeneration of the 35 stored arbitrary-regulator evaluations, both elimination orderings at the rational holdout point, and the Cartesian quadratic response, use the corresponding public options.

~~~sh
python -B reduction/sector254_feed/verify.py --regenerate-field --rational-point --regenerate-quadratic
~~~

The portable kernel contains exact grouped $G_w$ for 693 mask-222 words through ε⁴, the complete word-level top-two $b_{wr}$ through ε¹, and the leading $b_{wr}^{(-4)}$ for the remaining rows. Exact projected $C_r$ are available for all 28 rows through ε⁰. For the lower 26 rows the verifier checks their Laurent coefficients against 35 independent regulator evaluations from the physical numerator, the ordinary parent equations, the analytic tensor triangle, the X/Y reduction and the literal arXiv:2312.08131v2 canonical basis. It also compares the independently archived Born interference at every order and both boundaries. The original multi-gigabyte all-helicity normal-form pickle and the full per-word lower-row matrix stay in the research archive. [Canonical coefficients](projections.json.xz) [Public ordinary and canonical reduction code](canonical.py)

### Historical and portable replay costs

The sum of the archived physics-stage wall times is **4,822.17 s (80.4 min)**, including the 426.94 s canonical-denominator scan. Omitting that stage gives 73.3 min. The native grouped normal forms took 1,762.46 s. The full contraction took **1,820.60 s** with 143.48 s spent loading inputs and 814.89/819.18 s forming the three exact classes for the two flavours. These stage sums exclude extra validation. The original approximate 70-minute headline and 757–783 s per-flavour contraction range are superseded by the stored receipts. [Audited stage sum](independent-review.json) [Underlying timing records and archived artifact hashes](provenance.json)

The historical quick replay took about 25 min. The full replay took about 2 h over a stop and resume in the same work directory after a comparator treated an elapsed time as physics data. Later historical stages sometimes read stored inputs from the campaign directory despite an equal freshly regenerated artifact being available. The old comparator also stripped the scientific summary field named <code>exact_vs_modular_engine</code> through its broad <code>engine</code> pattern. The independent <code>crosscheck254.json</code> was compared separately. The timing reports do not measure a continuously fresh-artifact full pipeline or an aggregate CPU cost.

The public verifier compares every declared scientific result directly. It checks the archived engine-control counts for all 394 targets at each prime, and deliberately lowers one count to demonstrate rejection. Regenerated field samples flow into Laurent reconstruction through the **new work directory**. The optional exact-ordering and spin-fit stages also read their regenerated files from that directory. The default uses a fresh temporary directory; <code>--workdir /tmp/mask254-fresh</code> preserves the stage files and requires a new path. [Replay implementation](verify.py) [Independent control and cross-parent tests](review_evidence.py)

During release preparation, regenerating 35 full Born regulator samples took 667.7 s wall and 558.8 s process CPU after native source preparation. The two independent orderings at the single rational holdout took 157.1 s wall and 150.4 s process CPU, with 270 MiB peak RSS. Reconstructing the additional D0496 spin-fit column through 16 rational regulator points and projecting all rows took 848.2 s wall and 829.9 s CPU. It used 446 MiB peak RSS and the archived full lower-row map. The full nominal multi-gigabyte all-spin solve was not repeated.

The default clean-archive replay took **184.93 s wall and 181.31 s process CPU**, with 277.4 MiB peak RSS. Timing the whole command, including interpreter startup and JSON export, gave 185.11 s wall. [Measured public replay costs](replay-costs.json)
