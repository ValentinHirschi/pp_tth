# All helicities of the zero-light nonplanar graph D0496 at 500 GeV

For the zero-light nonplanar graph D0496 (native id `0506b4a19e9837e954e4db7920bb4796`, flavour coefficient $n_l^0$), the selected finite contribution to the unaveraged Born interference $2\operatorname{Re}\sum_h B_h^\dagger G M_h$ is **$+0.30987681597248$ GeV$^{-2}$** with the raw measure $d^Dk/(i\pi^{D/2})$ per loop. Including the measure factor $e^{2\gamma_E\epsilon}$ gives **$+0.19037920173489$ GeV$^{-2}$** at finite order. The result is bare, with one massive top, $g_s=|g_{Htt}|=1$, $m_t=\mu=173.3$ GeV and the archived 500 GeV event. The native coefficient is in top-mass units, so the physical factor $-i/[(16\pi^2)^2m_t]$ is applied, as for D0937/D0939. All 16 physical HV helicities and all SU(3) colours are summed without averaging. [Signed series for every piece, helicity and control column](fixtures/two-loop-gg-d0496-all-helicity-born.json)

| Laurent order | raw measure, GeV$^{-2}$ |
|---:|---:|
| $\epsilon^{-4}$ | $+7.7291044294581\times10^{-4}$ |
| $\epsilon^{-3}$ | $-6.7789947693149\times10^{-3}$ |
| $\epsilon^{-2}$ | $-1.1378797705471\times10^{-2}$ |
| $\epsilon^{-1}$ | $-9.5487888923313\times10^{-2}$ |
| $\epsilon^{0}$ | $+0.30987681597248$ |
| finite with $e^{2\gamma_E\epsilon}$ | $+0.19037920173489$ |

The integral coverage is the completed D0937/D0939 selection: every direct three- and four-line word, the twelve five-line T1 words, and the complete five-to-four chain, which is sector 31 plus all 2,364 four-line daughters (751 massless, 111 scaleless, 1,502 massive, so 2,253 integrated). This $n_l^0$ result is separate from the $n_l^1$ D0937+D0939 pair. The two share scalar integrals but no weights. It contains the earlier helicity-11 singlet D0496 amplitude as one column, so only this Born-projected result should be used, not both. Other $n_l^0$ graphs are not included. [Light-box pair](NONPLANAR_LIGHT_BOX_HELICITIES.md) · [Five-to-four chain](NONPLANAR_SECTOR149_DAUGHTERS.md)

| Piece | raw finite | with $e^{2\gamma_E\epsilon}$ |
|---|---:|---:|
| direct three-line (90 integrated words) | $-7.650928682\times10^{-7}$ | $-4.633158004\times10^{-6}$ |
| direct four-line (1,296 integrated words) | $+8.022110515\times10^{-3}$ | $+7.997523259\times10^{-3}$ |
| twelve five-line T1 | $+2.227204181\times10^{-1}$ | $+2.609682960\times10^{-1}$ |
| sector 31 | $-5.281231968\times10^{-3}$ | $-8.423443747\times10^{-3}$ |
| fourteen massive daughters | $-2.457147947\times10^{-1}$ | $-2.885891484\times10^{-1}$ |
| 110 undotted massive | $-1.979858666\times10^{-2}$ | $-2.706792380\times10^{-2}$ |
| 366 sector 85 | $+1.008401574\times10^{-2}$ | $+1.850805124\times10^{-2}$ |
| 646 sectors 92 + 156 | $+3.495362183\times10^{-1}$ | $+2.472554234\times10^{-1}$ |
| 366 sector 149 | $-9.690568230\times10^{-3}$ | $-2.026494301\times10^{-2}$ |
| complete induced five-to-four chain | $+7.913505247\times10^{-2}$ | $-7.858198439\times10^{-2}$ |
| all selected terms | $+0.30987681597$ | $+0.19037920173$ |

## Colour

The colour is contracted from the native graph's vertices, with one $f$ per cubic gluon vertex and $T$ along each fermion line. It is not taken from the light-box ratio. In the ordered basis $(T^aT^b,T^bT^a,\delta^{ab}\mathbf 1)$, D0496 is purely $\tfrac34\delta^{ab}\delta_{ij}$, with multipliers **(0, 0, 1)**. The same code reproduces (−6, −6, 1) for the D0937 control graph. The D0496 tensor does not fit the light-box direction: the relative residual is 1.09. All 584,928 complex Cartesian components of each of the two raw D0496 fits satisfy $N_c=m_cN_2$ after the affine spin bound. The largest deviation is $1.66\times10^{-12}$ absolute, or $1.6\times10^{-15}$ relative to the helicity scale. [Colour algebra and Cartesian check](cluster/d0496_colour.py)

The projector on the colour-2 numerator is $\overline{B}\,G\,m=4\,\overline{(B_1+B_2)}$, checked exactly against the Born fixture. It is exactly $-1/6$ of the light-box projector $-24\,\overline{(B_1+B_2)}$. The general projector reproduces the light-box projector for $m=(-6,-6,1)$. Using the light-box colour would have given $-1.859$ GeV$^{-2}$ instead of $+0.310$. The tree phase and the MadLoop colour-summed Born controls agree within $2.2\times10^{-15}$. [Born phase and normalization](cluster/light_box_born.py)

## Inputs, packet and the two reproduction paths

The raw inputs are two existing D0496 native Cartesian fits. No native solve was run for this release.

- The archived fit is the source of the archived H11 numerator: Cartesian sha256 `c1dbe954…`, graph report `6d9ae8cb…`.
- The fresh fit was made by [the native replay script](../benchmarks/reproduce-two-loop-nonplanar-numerators.sh): Cartesian `e0b95b01…`, graph report `0106f9a2…`.

Both fits give byte-identical scalar numerators for all 16 helicities. H11 is byte-identical to the [archived single-helicity numerator](../benchmarks/two-loop-D0496-uncut-scalar-numerator.json.gz). Every helicity has the same 10,318-word support.

The [packed numerator](../benchmarks/two-loop-D0496-all-helicity-numerator.json.gz) (12.6 MB, 10,318 words) contains:
- the 16 helicity columns, as exact double-double values from the native scalar substitution
- three Cartesian-level control columns
- the Born component projectors
- the D0496 and D0937 graph records used for the colour derivation

Each row and column stores one power of two and four integers. The earlier campaign packet used one power per row, which padded the small control columns to the largest denominator in the row and took 19.3 MB. Both encodings decode to identical rationals for all 784,168 values. The large raw Cartesian files, about 34 MB each, are not copied.

- **Reload the packed input**, the portable path: [project_d0496_helicities.py](cluster/project_d0496_helicities.py) decodes the packet and re-derives the colour from its graph records. It then reduces 21 columns through the same exact ordinary-IBP chain as D0937/D0939: the 16 helicities, route A, the three control columns and the quadratic fit column described under "Value, fit sensitivity and unknown bias". The chain loads 81 eight-line equations, of which 62 fire, then mask 223, sectors 95/159/221 and 31/93/157, with 101,136 nonzero divisions. Finally it integrates against the existing scalar tables and writes the signed fixture. It needs only tracked repository files.
- **Start from raw HEPKit Cartesian fits**: [reproduce_d0496_helicities.py](../benchmarks/oracle/reproduce_d0496_helicities.py) takes `--cartesian GRAPH_JSONL CARTESIAN_JSONL` for the fit to pack. It also accepts any number of `--compare-cartesian` fits that must agree row for row, and the D0937 report through `--control-graph`. It derives and checks the colour, runs 16 conversions per fit with `contract_graph two-loop-scalar-requests`, and then makes the three Cartesian-level control conversions that are packed. Two further raw controls of the quadratic order are converted and compared, but not packed. The output is the packet. With `--physical-output`, it also runs the projection. The raw fits are not in the repository. The replay script above regenerates them under `OUTPUT/D0496/{graph.jsonl,weights/0506b4a19e9837e954e4db7920bb4796.jsonl}`. The fresh graph report records the native graph generation at 6.08 s and the Cartesian interpolation at 20.66 s.

## Checks

The projection script fails on any of the following:
- **Explicit helicity sum.** Route A projects before reduction. It agrees with reducing and integrating each helicity and then contracting (route B), for every piece and order, within $4.3\times10^{-38}$ scaled by the sum of the absolute helicity terms.
- **Commutation.** Projection and IBP commute as exact polynomial identities on all 2,376 output labels.
- **Cartesian-level route C.** Applying the Born projector to all 48 helicity×colour components before scalar conversion agrees within $7.0\times10^{-16}$ GeV$^{-2}$ at every order, or $2.3\times10^{-15}$ relative on the finite part.
- **Fit-sensitivity column.** $(2+3\epsilon)c'$, from the quadratic column, reproduces the separately converted $(2c,3c)$ column within $4.5\times10^{-16}$ of its finite part, after reduction and integration.
- **H11 against the archived D0496 records.** Every five-to-four, T1 and sector-31 piece agrees within $1.0\times10^{-37}$ scaled. The direct three- and four-line sums agree within $4.8\times10^{-17}$ and $5.6\times10^{-16}$, because the archived sums were accumulated in binary64. Laurent orders missing from an archived record must vanish, so none are silently dropped.

The raw driver also checks the quadratic order against the native converter. The projected $c$ placed at $\epsilon^0$ of a raw Cartesian file converts exactly to half the $\epsilon^0$ part of the packed $(2c,3c)$ column, for all 10,318 words. Placed at $\epsilon^2$, the native spin bound returns exactly $-2c$ at $\epsilon^0$ and $-3c$ at $\epsilon^1$ within $4.9\times10^{-17}$ relative. This fixes the sign of the omitted term from the native code.

[check_d0496_helicities.py](cluster/check_d0496_helicities.py) adds fast independent and negative checks:
- **Sign and phase.** The phase $-i/[(16\pi^2)^2m_t]$, the projector and the $e^{2\gamma_E\epsilon}$ expansion are recomputed here without the release code, from the 16 stored singlet series. They reproduce both totals within $4\times10^{-36}$. Three wrong conventions move the raw finite value by −2.169 (light-box colour), −0.186 ($B$ instead of $\overline B$) and −0.620 (phase $+i$) GeV$^{-2}$.
- **204 overlaps.** Recounting gives 204 direct four-line words that are also five-to-four daughters. 168 are integrated, 28 in each of masks 23, 30, 85, 92, 149 and 156. The other 36 are in the scaleless mask 29 and vanish on both sides. With the 1,296 direct and 2,253 induced integrated four-line words, that makes 3,381 distinct integrated four-line words.
  - None is an IBP seed or carries a starting weight, so the induced weight on each comes only from the substitutions. All 204 have a nonzero induced weight.
  - The 168 integrated overlap words contribute $+2.084\times10^{-2}$ GeV$^{-2}$ raw finite, or $+2.814\times10^{-2}$ with $e^{2\gamma_E\epsilon}$. This is the shift that dropping or double counting them would cause.
  - The overlap and remaining direct terms add up to the stored direct four-line series within $5\times10^{-33}$.
- **Coverage.** With route A alone, the pivots that are eliminated with a nonzero weight are recorded again. Their rows are recounted. Fired equations, generated open words, open native words, the union and the 168 integrated overlaps all equal the stored coverage. Two mutations are detected: counting every loaded row gives 1,984 seven-line words instead of 1,410, and keeping the scaleless overlap words gives 204 instead of 168. The light pair is counted with the same code and definitions, from its all-helicity packet.
- **Fit sensitivity.** The full shift is rebuilt from the stored series of the two fit columns and must match within $10^{-30}$. Three mutations each move it by $4\times10^{-13}$ to $1.1\times10^{-12}$ GeV$^{-2}$ and are rejected: dropping $c\epsilon^2$ (the earlier probe), flipping its sign, and moving it by one order.
- **Deeper poles.** Route A is reduced again by itself. In sectors 85, 92, 149 and 156, single terms below $\epsilon^{-4}$ are at most $7\times10^{-65}$, and their sums are at most $2\times10^{-64}$. That is scalar-table roundoff at 82 digits, not a cancellation of real poles. The undotted 110 have no such terms. All stored series have depth $\epsilon^{-4}$, or $\epsilon^{-2}$ for the direct terms.
- **Symmetry.** Both colour tensors are symmetric under exchange of the beams within $5.4\times10^{-16}$. The Gram matrix is exactly symmetric. All 16 helicities share one support.

[Recorded check output, input hashes and timings](fixtures/two-loop-gg-d0496-all-helicity-checks.json)

## Value, fit sensitivity and unknown bias

**Signed value.** The central value is the one above: $+0.30987681597248$ GeV$^{-2}$ raw, $+0.19037920173489$ GeV$^{-2}$ with $e^{2\gamma_E\epsilon}$. It is computed exactly from the native fit after its affine spin bound. Nothing below is added to it.

**Empirical fit sensitivity.** These are signed shifts of the central value under other choices or checks, measured on the cumulative selected terms.

| Measured shift, cumulative finite | raw, GeV$^{-2}$ | with $e^{2\gamma_E\epsilon}$ | relative (raw) |
|---|---:|---:|---:|
| Unconstrained quadratic minus bound fit, $c(\epsilon+1)(\epsilon+2)$ | $+2.1118\times10^{-11}$ | $+2.5420\times10^{-11}$ | $6.8\times10^{-11}$ |
| of which $2c+3c\epsilon$ | $+2.0764\times10^{-11}$ | $+2.5019\times10^{-11}$ | |
| of which $c\epsilon^2$ | $+3.5434\times10^{-13}$ | $+4.0104\times10^{-13}$ | |
| Linear fit through $D_s=6,7$ instead of $6,8$: $\tfrac12c(1+\epsilon)$ | $+4.9255\times10^{-12}$ | $+5.8801\times10^{-12}$ | $1.6\times10^{-11}$ |
| Linear fit through $D_s=7,8$ instead of $6,8$: $-c(1+\tfrac12\epsilon)$ | $-9.3199\times10^{-12}$ | $-1.1011\times10^{-11}$ | $3.0\times10^{-11}$ |
| Two colour components that vanish exactly, propagated | $-1.4\times10^{-16}$ | | $4.5\times10^{-16}$ |
| Route C − route A (binary64 Cartesian-level projection) | $7.0\times10^{-16}$ | | $2.3\times10^{-15}$ |
| T1 boundary s4 − s0 | $1.7\times10^{-29}$ | | $5.5\times10^{-29}$ |

The native converter fits the structurally affine spin dependence through $D_s=6$ and 8, which are $\epsilon=-1$ and $-2$. It replaces the raw quadratic $P=a+b\epsilon+c\epsilon^2$ through $D_s=6,7,8$ by $L=(a-2c)+(b-3c)\epsilon$ ([`constrained_epsilon`](../src/contraction/two_loop/spin_degree.rs)). The full difference is $P-L=c(\epsilon+1)(\epsilon+2)$. The earlier probe propagated only $2c+3c\epsilon$, which is 1.7 % low. The $c\epsilon^2$ term multiplies the $\epsilon^{-4}$ to $\epsilon^{-2}$ poles into the finite order. The conversion maps each $\epsilon$ order with the same $\epsilon$-independent linear map. So the $c\epsilon^2$ term is the converted $c$ times $\epsilon^2$. The converted $c$ is exactly half the $\epsilon^0$ part of the packed $(2c,3c)$ column, and the raw control above confirms this. The raw quadratic order is at most $1.9\times10^{-10}$ in the archived fit, and exactly zero in the fresh fit, which applies the bound itself. The native fit's held-out $D=9$ check has a maximum scaled error of $9.6\times10^{-15}$.

**Unknown common bias.** None of these shifts bounds an error shared by every fit. D0496 has no second orientation that could be fitted independently. The two Cartesian runs are the same deterministic fit after the affine bound. A fit bias common to both runs is therefore unmeasured. The scalar-integral errors are bounded by their own fixtures, at about $10^{-25}$ or less per coefficient.

## Coverage

| lines | scaleless sector | integrated directly | reduced by the selected substitutions | T1 | open |
|---:|---:|---:|---:|---:|---:|
| 2 | 28 | – | – | – | 0 |
| 3 | 390 | 90 | – | – | 0 |
| 4 | 941 | 1,296 | – | – | 0 |
| 5 | 588 | – | 252 | 6 | 3,078 |
| 6 | 102 | – | 333 | – | 2,373 |
| 7 | 0 | – | 75 | – | 701 |
| 8 | 0 | – | 62 | – | 3 |

Higher-sector words with five or more lines are open when they are neither an IBP pivot of the selected chain nor an integrated label. Scaleless-sector words vanish and are kept apart. Of the 81 loaded eight-line equations, 62 fire, meaning their pivot gets a nonzero weight. The other 19 are never reached. Their rows would add 574 seven-line words, 96 of them in the reduced sector 223, but none of these is generated. The light pair D0937+D0939 is counted with the same code, the same definitions and the same chain, from its all-helicity packet.

| open higher-sector words, by lines 5 / 6 / 7 / 8 | D0496 | light pair |
|---|---:|---:|
| native, excluding scaleless | 6,155 = 3,078 / 2,373 / 701 / 3 | 5,850 = 2,898 / 2,264 / 685 / 3 |
| native, scaleless sectors | 690 = 588 / 102 / 0 / 0 | 690 = 588 / 102 / 0 / 0 |
| native, including scaleless | 6,845 | 6,540 |
| generated by fired rows (none scaleless) | 5,565 = 3,273 / 879 / 1,410 / 3 | 5,565 = 3,273 / 879 / 1,410 / 3 |
| in both | 503 = 270 / 70 / 160 / 3 | 500 = 267 / 70 / 160 / 3 |
| **union, open integrals left** | **11,217 = 6,081 / 3,182 / 1,951 / 3** | **10,915 = 5,904 / 3,073 / 1,935 / 3** |
| rows possible from all 81 loaded equations | 6,139 (1,984 seven-line) | 6,139 (1,984 seven-line) |
| direct four-line words that are also daughters | 204 = 168 integrated + 36 scaleless | 189 = 159 integrated + 30 scaleless |

On the same definition D0496 has 305 more open native words than the pair. The earlier comparison of 6,155 with 6,540 mixed the two definitions. The earlier figure of 1,984 seven-line generated words counted rows that never fire.

## Measured cost

All times were measured locally on one thread, in a clean `git archive` tree, on a shared 384-core node with load average 380–420. They exclude the one-time inputs that were reused: the native fits, the scalar tables, the shared IBP chain construction and the T1 transports. One native fit costs 6.1 s for graph generation plus 20.7 s for Cartesian interpolation, according to its graph report.

| Stage | seconds |
|---|---:|
| Colour algebra and 2 × 584,928-component Cartesian checks | 2.33 |
| 32 helicity conversions, 16 per Cartesian fit | 43.13 |
| Three packed Cartesian-level projections and two quadratic-order controls, in exact rationals, with their five conversions | 53.87 |
| Pack and write | 4.84 |
| **Raw fits → packet, driver** | **104.70** |
| Read packet, kernels and scalar tables | 6.70 |
| Chain equations and route-A numerator | 5.32 |
| Exact IBP of 21 columns (101,136 divisions) | 12.26 |
| Commutation check and pack | 5.27 |
| Integrate 21 columns | 42.50 |
| **Packet → signed result, in process** | **72.34** (74.8 command wall) |
| **Raw fits → signed result, command wall** | **181.1** |
| Independent checks, including the light-pair coverage | 23.9 in process (25.0 command wall) |

The 16 conversions of one fit take about half of the conversion time, because the second fit is only a comparison. Integration dominates the packed path. The 16 helicity columns, route A, the three control columns and the quadratic column are integrated together. A separate packet-only replay in the same clean tree took 73.4 s in process (75.0 s command wall).

## Reproduction

From the `pp_tth` root. The first block uses only tracked files. The second needs the release binary and two existing raw fits.

~~~sh
work=$(mktemp -d)
uv run --no-project --offline --with numpy --with mpmath python -B \
  reduction/cluster/project_d0496_helicities.py \
  benchmarks/two-loop-D0496-all-helicity-numerator.json.gz "$work/born.json"
cmp "$work/born.json" reduction/fixtures/two-loop-gg-d0496-all-helicity-born.json
uv run --no-project --offline --with numpy --with mpmath python -B \
  reduction/cluster/check_d0496_helicities.py \
  benchmarks/two-loop-D0496-all-helicity-numerator.json.gz "$work/born.json"

# From raw Cartesian fits; regenerate them with benchmarks/reproduce-two-loop-nonplanar-numerators.sh.
D0496_GRAPH=...; D0496_CARTESIAN=...; D0937_GRAPH=...
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --offline --with numpy --with mpmath \
  python -B benchmarks/oracle/reproduce_d0496_helicities.py "$work/raw" "$work/numerator.json.gz" \
  --cartesian "$D0496_GRAPH" "$D0496_CARTESIAN" --control-graph "$D0937_GRAPH" \
  --physical-output "$work/raw-born.json" > "$work/receipt.json"
cmp "$work/numerator.json.gz" benchmarks/two-loop-D0496-all-helicity-numerator.json.gz
~~~

The packet is identical byte for byte when the archived fit is packed. A fit with different raw bytes, such as the fresh replay, must still give the same scalar rows. Pass it as `--compare-cartesian`, or as `--cartesian`. In that case the packet's recorded input hashes change, and so does the packet hash in the result. The numerical content is unchanged.
