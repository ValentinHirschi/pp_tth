# Native sector 213 (paper T1 sector 87) at 500 GeV, both flavours

All 553 daughters of the six-line triangle chains 95, 159 and 221 that land in native five-line sector 213 now have signed results through finite order, together with the 18 native sector-213 words that are not daughters. 551 of the daughters were open. The other two are T1 corner words that both previous cumulatives already contain, so they are not added again. Adding the 569 new words changes the unaveraged Born interference $2\,\mathrm{Re}\sum_h B_h^\dagger G M_h$ at finite order by **$-1.02418812029\times10^{-2}$ GeV$^{-2}$** for D0496 ($n_l^0$) and by **$-1.16261044298\times10^{-3}$ GeV$^{-2}$** for D0937+D0939 ($n_l^1$, per light flavour), both in the raw loop measure. The new partial cumulatives are $+2.99634934770\times10^{-1}$ and $+3.24470681044\times10^{-4}$ GeV$^{-2}$. The amplitudes are bare, with unit couplings, one massive top, $m_t^2=\mu^2=1$ inside the integrals, $m_t=173.3$ GeV in the physical factor $-i/[(16\pi^2)^2m_t]$, and $d^Dk/(i\pi^{D/2})$ per loop with $D=4-2\epsilon$. All 16 helicities and all colours are summed without averaging. [Signed series for 36 columns, both boundaries](fixtures/two-loop-gg-sector213-release.json.gz) · [Both cumulatives](fixtures/two-loop-gg-sector213-cumulative.json)

| Finite Born interference, GeV$^{-2}$, s4 | D0496 $n_l^0$ raw | D0496 $n_l^0$ with $e^{2\gamma_E\epsilon}$ | D0937+D0939 $n_l^1$ raw | D0937+D0939 $n_l^1$ with $e^{2\gamma_E\epsilon}$ |
|---|---:|---:|---:|---:|
| 551 new daughters | $-9.98515043587\times10^{-3}$ | $-1.04765186789\times10^{-2}$ | $-1.12065295609\times10^{-3}$ | $-6.27103454289\times10^{-4}$ |
| 18 direct-only words | $-2.56730766990\times10^{-4}$ | $-1.78162713093\times10^{-4}$ | $-4.19574868964\times10^{-5}$ | $-2.46033732826\times10^{-5}$ |
| **569 new words (increment)** | $\mathbf{-1.02418812029\times10^{-2}}$ | $\mathbf{-1.06546813920\times10^{-2}}$ | $\mathbf{-1.16261044298\times10^{-3}}$ | $\mathbf{-6.51706827572\times10^{-4}}$ |
| of which direct native terms | $-2.01026144088\times10^{-2}$ | $-2.26194127399\times10^{-2}$ | $+7.60163534272\times10^{-5}$ | $+4.28327647862\times10^{-5}$ |
| of which induced | $+9.86073320599\times10^{-3}$ | $+1.19647313479\times10^{-2}$ | $-1.23862679641\times10^{-3}$ | $-6.94539592358\times10^{-4}$ |
| 2 T1 corners (already counted, not added) | $+2.93473839966\times10^{-3}$ | $+3.59764980341\times10^{-4}$ | $+1.02222693833\times10^{-4}$ | $+9.64441475071\times10^{-5}$ |
| Previous cumulative | $+3.09876815972\times10^{-1}$ | $+1.90379201735\times10^{-1}$ | $+1.48708112403\times10^{-3}$ | $+4.75219944379\times10^{-3}$ |
| **New cumulative** | $\mathbf{+2.99634934770\times10^{-1}}$ | $\mathbf{+1.79724520343\times10^{-1}}$ | $\mathbf{+3.24470681044\times10^{-4}}$ | $\mathbf{+4.10049261622\times10^{-3}}$ |

The raw increment by order $\epsilon^{-4..0}$ is $5.76\times10^{-4}$, $-5.62\times10^{-3}$, $-7.39\times10^{-3}$, $5.12\times10^{-3}$, $-1.02\times10^{-2}$ for D0496 and $-2.30\times10^{-6}$, $5.98\times10^{-5}$, $1.74\times10^{-4}$, $3.29\times10^{-4}$, $-1.16\times10^{-3}$ for $n_l^1$. At finite order the two T1 boundary transports s4 and s0 differ by $4.5\times10^{-29}$ (D0496) and $-8.1\times10^{-31}$ ($n_l^1$) in the increment, and by $6.2\times10^{-29}$ and $-1.0\times10^{-30}$ in the cumulatives. The H11 colour singlets of the 569 new words are $298708.016889+316639.799895i$ (D0496) and $-3928.881783+852.071756i$ (D0937) in native units.

The previous D0496 cumulative is route A of the published [D0496 release](NONPLANAR_D0496_HELICITIES.md), fixture SHA-256 `af26351f…`. This release was first computed against an earlier copy of that fixture (`c2fc0302…`). Before adopting the new digest, the previous and cumulative route-A series of `af26351f` were compared with the values recorded by that computation: they are equal at every order for s4 and s0, and the recomputed D0496 increment and cumulative are equal to the earlier ones at every order. Only the recorded digest changed. The previous $n_l^1$ cumulative is [the sector-149 result](NONPLANAR_SECTOR149_DAUGHTERS.md). Both previous cumulatives cover the direct three- and four-line words, the twelve T1 words, sector 31 and all 2,364 five-to-four daughters.

## Word sets and the open-daughter ledger

| Set | Words | Treatment |
|---|---:|---|
| new daughters of the six-line chains | 551 | added |
| direct-only native words (no induced terms in any column; 1,296 components checked) | 18 | added |
| T1 corners `[1,0,1,0,1,0,1,1,0,0,0]` and `[1,0,1,0,2,0,1,1,0,0,0]` (rows 39/40) | 2 | already counted; not added |

There are 64 native sector-213 words in each flavour. 46 of them are also daughters, so each is counted once, as a daughter, and its recombined weight keeps the direct native term. One of the 46 is a T1 corner. The other 18 are direct-only. In total the release integrates 571 distinct words and adds 569. No new word is one of the twelve archived T1 words, no daughter cancels identically in either flavour, and every word has a nonzero Born weight.

The ledger tracks only the five-line daughters of the triangle chains. It changes only sector 213 and states the open labels of the other masks so that they can be checked. [Ledger with all 2,722 open labels by mask](fixtures/two-loop-gg-sector213-ledger.json) · [Ledger code](cluster/sector213_support.py)

| Five-line daughters of 95/159/221 | Labels |
|---|---:|
| all, in nine native masks | 4,044 |
| previously integrated via five-to-four (masks 31, 93, 157) | 759 |
| previously integrated T1 corner words (two in each of masks 87, 94, 151, 158, 213, 220) | 12 |
| open before this release | 3,273 |
| integrated now (mask 213) | 551 |
| **open after this release** | **2,722** |

The 2,722 open labels lie in **five** masks: 87 (551), 151 (551), 220 (540), 94 (540) and 158 (540). The replay recomputes the label sets from the chain and requires these per-mask counts, their sum, that no mask-213 label remains open, that the 551 integrated labels were open before, and that the 46 direct overlaps are counted once. The SHA-256 of the sorted open-label list is `215586fe…`.

## Method: one raw reduction route

1. **Weights.** The unchanged ordinary chain of [shared_triangle_chain.py](cluster/shared_triangle_chain.py) (eight-line equations, sector 223, six-line sectors 95, 159 and 221) reduces 36 columns together, with exact rational functions of $\epsilon$. Columns 0–15 are the D0937+D0939 helicity singlets, and column 16 is the $n_l^1$ Born projection $\bar B\,G\,m$, applied to the native numerators *before* the chain. Columns 17–32 are the D0496 colour-2 singlets: only the 16 central columns of the [D0496 packet](../benchmarks/two-loop-D0496-all-helicity-numerator.json.gz) are read, not its three sensitivity columns. Column 33 is the D0496 Born projection, also applied before the chain, and columns 34–35 are the archived H11 singlets. [Weights](cluster/sector213_release_weights.py)
2. **Generic symbolic map.** In sector 213 the $k$ subloop is a massless bubble. Wick pairings and a Beta function turn every word into $G_0\sum c(\epsilon)J$ over a one-loop family $J[a_A,a_B,a_C,f,a_N]$ with Gamma ratios rational in $\epsilon$. This map, and the one-loop IBP system on $l,p_1,p_2,p_t,p_{\bar t}$, are symbolic in the five invariants and $h$: they take any rational chart. [Bubble map](cluster/sector213_family.py) · [Laporta](cluster/sector213_laporta.py)
3. **Fixed-kinematics reconstruction.** At one rational chart, exact Laporta eliminations at rational $\epsilon$ samples reduce 247 targets with 1,233 seeds and 3,386 pivots to nine masters. Thiele interpolation over 16 samples then reconstructs all 865 coefficients $c_{J,m}(\epsilon)$, each accepted after three further samples, with maximum degree 4. The result is exact in $\epsilon$ but valid only at that chart. It is redone, not transported, for each endpoint (500 GeV and fixed-mass paper1, one table each). This is the only reduction route: the release, the scalar files, the regulator contour and the black-box comparison all read these two tables. [Tables](cluster/sector213_tables.py)
4. **Masters and transports.** The nine masters are the published T1 rows 5–8, 17–19, 39 and 40, from the published scalar transports at weights 0–4, in both boundaries. The line map is rho1,2,3,5,7 → native lines 0,6,7,4,2 with outgoing-top exchange. The $9\times9$ matrix is inverted over exact truncated Laurent series. Every word has valuation at least $-3$ on the canonical rows, and the contracted series start at $\epsilon^{-4}$ or later, so weights 0–4 suffice through $\epsilon^0$. [Masters](cluster/sector213_masters.py) · [Evaluation](cluster/sector213_evaluate.py)
5. **Contraction.** Exact weights are contracted with the exact word series first: the column-independent pivot denominator is divided out once per word, the series are truncated at $\epsilon^0$, and the sum is accumulated over one integer denominator. This runs on the three disjoint word sets; "new" and "all" are exact sums. [Contraction](cluster/sector213_fast.py) · [Release driver](cluster/sector213_release.py)

The signed result exists only at the archived 500 GeV event, because both numerator packets are given only there. The fixed-mass paper1 endpoint is used for the scalar black-box comparison.

## Checks (all hard failures; all passed in the clean replay)

| Check | Result |
|---|---|
| Rebuilt tables and 571-word scalar files vs the original campaign files | table, targets and every word's series identical at both endpoints |
| Boundary provenance: published transports pinned by SHA-256. Sources must be the ancillary T1 benchmark point s4 (`T1/benchmarks/s4.m`) and boundary s0 (`T1/boundaries.m`) at their recorded coordinates, with all physical sheets checked, rank 38, and rows 5–8, 17–19, 39, 40 present at weights 0–4 | both endpoints |
| s4 vs s0 for 571 words × 6 orders, against the combined L1 estimate | 3,426 per endpoint; at most 1.9% (500 GeV) and 1.4% (paper1) of the allowance |
| T1 corners vs the published kernels | $4.3\times10^{-38}$ (scalars), $1.3\times10^{-37}$ (all 36 signed columns) |
| D0496 helicity 11 colour 2 vs archived H11 numerator; reduced weights vs H11 column | exact; 1,142 components exact; identical signed strings |
| H11 weights vs archived shared chain | 2,212 components exact |
| Born projection before the chain vs projection of the 16 reduced helicity weights after it | exact on all 571 words, both flavours |
| Born projectors: D0496 graph projector with $(-6,-6,1)$ vs light-box projector, and with $(0,0,1)$ vs stored | exact |
| Explicit 16-helicity sum vs the Born-first column, all subsets and both boundaries | $3.1\times10^{-61}$ ($n_l^1$), $7.1\times10^{-61}$ ($n_l^0$) |
| Per-word route: scalar series first, then weights (`weighted_jets`), every column, each disjoint subset, both boundaries | $4.8\times10^{-38}$ scaled |
| Regulator contour, numeric complex $\epsilon$ (24 nodes, $r=3\times10^{-4}$), both Born and both H11 columns | $1.8\times10^{-48}$ |
| Previous cumulatives: physical values from the stored complex series; D0496 cumulative = previous + five-to-four groups; D0496 explicit helicity sum | 0, 0, $1.1\times10^{-38}$ |
| $n_l^1$ increment and cumulative vs the first sector-213 run | identical |

### Independent black box, mask 213: 200 strict comparisons

The reference was produced by separate code: a separate one-loop IBP, direct Feynman-parameter controls and its own T1 map. Its mask-213 entries for both endpoints and both boundaries are pinned, with per-entry tolerances and the SHA-256 of the original reference files and checker. The checker's comparison function is carried unchanged. [Pinned reference](fixtures/two-loop-gg-sector213-pinned-inputs.json.gz) · [Checker](cluster/sector213_blackbox_reference.py) · [Driver](cluster/sector213_blackbox.py)

All 10 reference words are part of the 571. Each is produced through its deepest reference order, $\epsilon^1$, or $\epsilon^2$ for the weight-two slot-4 double dot `[1,0,1,0,3,0,1,1,0,0,0]`; the canonical depth allows this. Produced and reference orders coincide exactly: $\epsilon^{-3..1}$ for nine words, and $\epsilon^{-2..2}$ for the double dot, whose $\epsilon^2$ entry is compared at both endpoints. The scalar files equal these deeper series on all 98 shared entries per endpoint, to $3.9\times10^{-40}$. All comparisons use `--rel 0`, so only the reference tolerance applies:

| Endpoint | s4 vs `value` | s0 vs `s0_value` | s0 vs `value` |
|---|---|---|---|
| 500 GeV | 50/50, max $5.8\times10^{-5}$ of allowance | 50/50, $5.8\times10^{-5}$ | 50/50, $2.0\times10^{-3}$ |
| fixed-mass paper1 | 50/50, max $1.1\times10^{-4}$ | 50/50, $1.1\times10^{-4}$ | 50/50, $2.0\times10^{-3}$ |

That is 2 endpoints × 2 boundaries × 50 entries = 200 strict comparisons. The checker CLI also exits 0 on each of the four producer files. Seven mutations must each fail at `--rel 0`. Their failed-entry counts are identical at both endpoints:

| Mutation | Failed entries of 50 |
|---|---:|
| conjugated threshold | 36 |
| extra $e^{2\gamma_E\epsilon}$ | 33 |
| slot 2↔4 dot with $l_n\cdot\bar p_t$ swapped | 10 |
| values from the other endpoint | 42 |
| one word ×$(1+10^{-15})$ | 3 |
| orders shifted by one | 37 |
| odd-ISP sign flipped | 21 |

[All check receipts and the four producer files](fixtures/two-loop-gg-sector213-checks.json)

## Limitations

- **Partial cumulatives.** These are not physical amplitudes. 2,722 five-line daughters in masks 87, 151, 220, 94 and 158 remain open, as do the open six-, seven- and eight-line words, the other labelled graphs and the other flavour projections.
- **No fit error bound.** Neither numerator packet carries a fit error bound. The D0496 sensitivity columns were deliberately not read, so this release gives no sensitivity estimate for the D0496 increment.
- **Physical normalization of rows 39/40.** The reduction and its black-box comparison share the transported T1 values. A subsequent calculation evaluated rows 39/40 directly from the Minkowski propagators, using the causal prescription to continue the parameter integral through its threshold. It checked the normalization and the square-root sheet through canonical weight four at both endpoints. The largest weight-four difference for row 39 at 500 GeV is about $10^{-14}$. [Direct results, numerical errors and sheet controls](https://lvwerra-physics-board.hf.space/v1/storage/codex-msgboard/pp-tth/2026-12-08/physical-amplitudes/direct-box-check.json)
- **Fixed kinematics.** The bubble map and the IBP system are generic, but the $\epsilon$ reconstruction is redone chart by chart. Both endpoints are fixed rational charts.

## Reproduction and measured cost

```sh
reduction/cluster/replay_sector213.sh "$(mktemp -d)" 12
```

The replay needs only tracked files, `uv` with an offline `mpmath` and the standard library. It uses no Cargo build, no cluster and no Symbolica lock, and every Python call runs with `-B`. It builds the two reduction tables and the two scalar files, then runs the boundary and provenance check, the ledger, the release, the black box, the cumulatives, the strict checker CLI and its self-test. Finally it compares the release, cumulative, checks and ledger byte for byte with the fixtures, and checks the four intermediates, the fixtures and the nine tracked inputs against the [manifest](fixtures/two-loop-gg-sector213-manifest.json). A different D0496 fixture stops the cumulative step until its previous physics has been verified again.

Measured on the shared login node with 12 workers, from a fresh `git archive` of the base commit plus only the files of this release:

| Stage | Wall s |
|---|---:|
| reduction tables, 500 GeV / paper1 (16 exact Laporta solves each + Thiele) | 21.7 / 17.4 |
| 571-word scalar series, 500 GeV / paper1 | 27.1 / 18.9 |
| boundary provenance and s4/s0 check | 1.0 |
| ledger (chain rerun) | 5.8 |
| release: weights, 36-column elimination, contraction, per-word route, contour, controls | 123.0 |
| black box, cumulatives, compare | 1.6 |
| **full replay** | **218** (7m40s CPU) |

[Pinned-reference builder](cluster/sector213_pinned.py) regenerates the pinned file from the original black-box directory and first-run receipt and checks byte equality (`verify`). Normal replay does not need those sources.
