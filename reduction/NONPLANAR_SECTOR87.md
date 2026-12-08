# Native sector 87 (paper T1 sector 91) at 500 GeV, both flavours

All 553 daughters of the six-line triangle chains 95, 159 and 221 that land in native five-line sector 87 have signed results through finite order, together with the 18 native sector-87 words that are not daughters. 551 of the daughters were open. The other two are the T1 corner words of rows 41/42, which both previous cumulatives already contain, so they are not added again. Adding the 569 new words changes the unaveraged Born interference $2\,\mathrm{Re}\sum_h B_h^\dagger G M_h$ at finite order by **$+8.41179240513\times10^{-3}$ GeV$^{-2}$** for D0496 ($n_l^0$) and by **$-2.98214297886\times10^{-4}$ GeV$^{-2}$** for D0937+D0939 ($n_l^1$, per light flavour), in the raw loop measure. These are **standalone sector-87 values**: no other sector is added here. Conventions are those of the [sector-213 release](NONPLANAR_SECTOR213.md): bare amplitudes, unit couplings, one massive top, $m_t^2=\mu^2=1$ inside the integrals, $m_t=173.3$ GeV in the physical factor $-i/[(16\pi^2)^2m_t]$, $d^Dk/(i\pi^{D/2})$ per loop with $D=4-2\epsilon$, all 16 helicities and all colours summed without averaging. [Signed series, 37 columns, both boundaries](fixtures/two-loop-gg-sector87-release.json.gz) · [Raw signed input: 571 labels and exact weights](fixtures/two-loop-gg-sector87-signed-input.json.gz) · [571 per-word scalar series, 500 GeV](fixtures/two-loop-gg-sector87-scalars-500.json.gz) · [Increments and prior + 87](fixtures/two-loop-gg-sector87-cumulative.json)

| Finite Born interference, GeV$^{-2}$, s4 | D0496 $n_l^0$ raw | D0496 $n_l^0$ with $e^{2\gamma_E\epsilon}$ | D0937+D0939 $n_l^1$ raw | D0937+D0939 $n_l^1$ with $e^{2\gamma_E\epsilon}$ |
|---|---:|---:|---:|---:|
| 551 new daughters | $+8.27468169886\times10^{-3}$ | $-4.52032897746\times10^{-3}$ | $-3.45238026868\times10^{-4}$ | $-2.02650406151\times10^{-4}$ |
| 18 direct-only words | $+1.37110706273\times10^{-4}$ | $+2.33615865830\times10^{-4}$ | $+4.70237289821\times10^{-5}$ | $+6.94381036657\times10^{-5}$ |
| **569 new words (increment)** | $\mathbf{+8.41179240513\times10^{-3}}$ | $\mathbf{-4.28671311163\times10^{-3}}$ | $\mathbf{-2.98214297886\times10^{-4}}$ | $\mathbf{-1.33212302486\times10^{-4}}$ |
| of which direct native terms | $-1.20511438\times10^{-3}$ | $-2.36374766\times10^{-3}$ | $-1.08572323\times10^{-4}$ | $-1.55430908\times10^{-4}$ |
| of which induced | $+9.61690678\times10^{-3}$ | $-1.92296545\times10^{-3}$ | $-1.89641975\times10^{-4}$ | $+2.22186054\times10^{-5}$ |
| 2 T1 corners, rows 41/42 (already counted, not added) | $+6.21806185\times10^{-4}$ | $-1.01344056\times10^{-3}$ | $-1.33552716\times10^{-4}$ | $-1.50344084\times10^{-4}$ |
| Previous cumulative (unchanged prior) | $+3.09876815972\times10^{-1}$ | $+1.90379201735\times10^{-1}$ | $+1.48708112403\times10^{-3}$ | $+4.75219944379\times10^{-3}$ |
| Prior + sector 87 only | $+3.18288608378\times10^{-1}$ | $+1.86092488623\times10^{-1}$ | $+1.18886682614\times10^{-3}$ | $+4.61898714130\times10^{-3}$ |

The raw increment by order $\epsilon^{-4..0}$ is $-1.30084\times10^{-4}$, $+1.80848\times10^{-4}$, $-6.69148\times10^{-3}$, $-7.16920\times10^{-3}$, $+8.41179\times10^{-3}$ for D0496 and $+7.5385\times10^{-6}$, $+9.9761\times10^{-6}$, $-1.16529\times10^{-4}$, $+2.07492\times10^{-4}$, $-2.98214\times10^{-4}$ for $n_l^1$. The H11 colour singlets of the 569 new words are $17497.800614+590099.684334i$ (D0496) and $-1359.565089-6598.357165i$ (D0937) in native units. The D0496 Cartesian-level route C (Born projector applied to all 48 helicity × colour components before scalar conversion) gives the same D0496 values to $1.7\times10^{-14}$ relative, the binary64 level of the packet.

**Sector 213 is not included, and its D0496 value now exists.** The sector-87 campaign note said that no sector-213 $n_l^0$ Born increment exists, because the first sector-213 run carried D0496 only as its H11 column. That note is superseded: both sector-213 physical increments are released and tracked in commit `bad5b74` ([two-loop-gg-sector213-cumulative.json](fixtures/two-loop-gg-sector213-cumulative.json)). They are $-1.02418812029\times10^{-2}$ GeV$^{-2}$ raw finite for D0496 (zero light flavours) and $-1.16261044298\times10^{-3}$ GeV$^{-2}$ for $n_l^1$ (s4). The cumulative step here only quotes them for reference and does not add them. It also checks that that release starts from the same two previous records (same SHA-256, identical previous values at s4 and s0) and pins its digest (`48d9c85a…`), so prior + 213 + 87 can be formed elsewhere from the two increments. The word sets are disjoint: all 571 words here have mask 87, all 571 there have mask 213.

**Boundary dependence (measured; the two transports differ).** The campaign note that the s4 and s0 transports of the six rows coincide was wrong: it came from a binary64 subtraction. Measured at 60 digits, |s4 − s0| of rows 5, 6, 20, 21, 41 and 42 is $\le3.3\times10^{-45}$ at weight 0 at 500 GeV ($3.3\times10^{-33}$ at paper1, row 42) and reaches $8.8\times10^{-27}$ at weights 1–4 at 500 GeV (row 20, weight 4) and $5.9\times10^{-27}$ at fixed-mass paper1 (row 42, weight 4). Per-row, per-weight values are in the boundary receipt. Propagated to the finite raw increment at 500 GeV, s4 − s0 is $+1.44\times10^{-29}$ GeV$^{-2}$ for D0496 ($+1.68\times10^{-29}$ with $e^{2\gamma_E\epsilon}$; by order $\epsilon^{-4..0}$: 0, $2.9\times10^{-32}$, $1.9\times10^{-31}$, $2.0\times10^{-30}$, $1.44\times10^{-29}$) and $-1.2\times10^{-32}$ GeV$^{-2}$ for $n_l^1$ ($-7.7\times10^{-32}$ with $e^{2\gamma_E\epsilon}$). The finite H11 singlets of the new words differ by $3.2\times10^{-23}$ (D0496) and $5.5\times10^{-25}$ (D0937) in native units. Over the 571 per-word scalar series (orders $\epsilon^{-4..1}$) the largest |s4 − s0| is $2.1\times10^{-24}$ at 500 GeV and $7.9\times10^{-23}$ at paper1, at most 2.0% and 1.6% of the combined L1 estimate. Signed values exist only at 500 GeV. The propagated L1 transport bounds of the finite increment are $1.3\times10^{-19}$ (D0496) and $5.3\times10^{-21}$ ($n_l^1$) in native units, below $10^{-25}$ GeV$^{-2}$. The fitted numerators carry no error bound, and the D0496 sensitivity columns are not propagated. [s4 − s0 by subset and order](fixtures/two-loop-gg-sector87-cumulative.json)

## Word sets, overcounting and the open-daughter ledger

| Set | Words | Treatment |
|---|---:|---|
| new daughters of the six-line chains | 551 | added |
| direct-only native words (no induced terms in any column; 1,332 components checked) | 18 | added |
| T1 corners `[1,1,1,0,1,0,1,0,0,0,0]` and `[1,1,1,0,2,0,1,0,0,0,0]` (rows 41/42) | 2 | already counted; not added |

There are 64 native sector-87 words. 46 of them are also daughters, so each is counted once, as a daughter, and its recombined weight keeps the direct native term. One of the 46 is a T1 corner. The other 18 are direct-only. No sector-87 word is an IBP pivot. The three sets are checked to be disjoint and complete. None of the 569 new words is among the twelve published T1 words, and both corners are. [Ledger with all 571 labels and the 2,171 remaining open labels](fixtures/two-loop-gg-sector87-ledger.json) · [Ledger code](cluster/sector87_support.py)

The ledger starts from the tracked [sector-213 ledger](fixtures/two-loop-gg-sector213-ledger.json) (2,722 open labels) and reuses its chain code. The replay requires that the 551 new sector-87 daughters are *exactly* the 551 mask-87 labels that ledger lists as open, that they are disjoint from the sector-213 daughters, and that after this release **2,171** labels remain open in masks 151 (551), 220 (540), 94 (540) and 158 (540). The SHA-256 of the sorted open-label list is `d79da246…`.

## Method

1. **Weights** ([sector87_weights.py](cluster/sector87_weights.py)). The unchanged ordinary chain of [shared_triangle_chain.py](cluster/shared_triangle_chain.py) (eight-line equations, sector 223, six-line sectors 95, 159 and 221) reduces 37 columns together, exactly in $\epsilon$ (115,588 nonzero divisions, 10 pivot roots). Columns 0–15 are the D0937+D0939 helicity singlets and column 16 is their Born projection, taken *before* the chain. Columns 17–32 are the 16 D0496 helicities of the colour-projected packet and column 33 is the D0496 Born projection (graph colour (0,0,1)), also taken before the chain. Column 34 is the D0496 route-C control, and columns 35–36 are the archived H11 singlets.
2. **Closed-form bubble** ([sector87_family.py](cluster/sector87_family.py)). Sector 87 is the massless $k$-bubble $K=(k-p_1)^2$, $L=(k-l)^2$ inside the outer box $N=l^2$, $A=(l-P)^2$, $B=(l-P+\bar p_t)^2-1$. Every word becomes $G_0\sum c(\epsilon)J$ over the one-loop family $J[a_A,a_N,a_B,a_C,f]$, $\tilde F=-(l-p_1)^2-i0$. The five slots are a complete basis, so the map is generic and contains sector 213 as well.
3. **Fixed-kinematics reconstruction** ([sector87_laporta.py](cluster/sector87_laporta.py), [sector87_tables.py](cluster/sector87_tables.py)). At one rational chart, exact Laporta eliminations at 16 rational $\epsilon$ samples reduce 191 targets (1,176 seeds, 3,245 pivots) to **six masters**. Thiele interpolation reconstructs all 481 coefficients (max degree 6), and each coefficient is accepted after three further samples. The reconstruction is redone per chart (500 GeV, fixed-mass paper1). It is the only reduction route.
4. **Masters** ([sector87_masters.py](cluster/sector87_masters.py), [sector87_evaluate.py](cluster/sector87_evaluate.py)). The six masters are the published T1 rows 5, 6, 20, 21, 41 and 42 at weights 0–4, in both boundaries. The only root is sqrtG3 (radicand $+3.351$ at 500 GeV, principal sheet). The 6×6 matrix is inverted over exact truncated Laurent series. Word series have valuation ≥ −3, and the contracted series start at $\epsilon^{-4}$ or later, so weights 0–4 suffice through $\epsilon^0$. The literal row texts, the completeness of the row set inside paper sector 91 and the sqrtG3 definition are checked by `verify_basis` ([sector87_masters.py](cluster/sector87_masters.py)) against `anc/T1/basis.m` and `anc/roots.m` of arXiv:2312.08131v2. A clean checkout has no ancillary directory, so the check runs on a verbatim [pinned copy](fixtures/two-loop-gg-sector87-pinned-basis.json) whose SHA-256 must equal the recorded ancillary digests. When the ancillary files are present, they must be byte-identical to that copy. In the master map, row 41 alone gives the box with $f=0$ and row 42 alone gives the box with $f=1$ (both diagonal); rows 5/6 give the two bubbles, row 20 gives triangle {A,N,F̃}, and rows 5, 6, 21 give triangle {N,B,F̃}.
5. **Contraction** ([sector87_release.py](cluster/sector87_release.py)). Exact weights are contracted with exact word series using the generic integer contraction of [sector213_fast.py](cluster/sector213_fast.py), on the three disjoint word sets; "new" and "all" are exact sums. This replaces the campaign's Fraction-Laurent loop (112 s → 10 s for 37 columns).

Reused sector-213 release modules (unchanged): [sector213_rational.py](cluster/sector213_rational.py) (all rational/Laurent/Thiele arithmetic), [sector213_fast.py](cluster/sector213_fast.py) (contraction), [sector213_support.py](cluster/sector213_support.py) (chain and ledger bookkeeping), [sector213_release.py](cluster/sector213_release.py) (output helpers), [sector213_release_cumulative.py](cluster/sector213_release_cumulative.py) (prior confirmation helpers), and the provenance check of [sector213_check_boundaries.py](cluster/sector213_check_boundaries.py) applied to the six sector-87 rows.

## Validations

**New in this release** (run by the clean replay; hard failures):

| Check | Result |
|---|---|
| Fast contraction vs the pinned campaign run (Fraction-Laurent loop; [pin](fixtures/two-loop-gg-sector87-first-run.json), campaign file SHA-256 `28dd5b2f…`), 350 Born/H11/route-C series entries, all subsets, both boundaries | $6.1\times10^{-38}$ scaled; physical Born values identical |
| Rebuilt tables and 571-word scalar files (both endpoints) vs the campaign files | table, targets and every word's series identical |
| **`verify_basis`** (replay stage `basis`, and inside the boundary check and the release): literal T1 rows 5, 6, 20, 21, 41, 42 (topology and insertion text), completeness inside paper sector 91, sqrtG3 = root[(qsq+v23−v45)²−4 mTsq v45] | pass; basis.m SHA-256 `fa716814…` |
| Boundary provenance (sector-213 check): pinned transport SHA, ancillary s4 (`T1/benchmarks/s4.m`) and s0 (`T1/boundaries.m`) sources at their recorded coordinates, all sheets checked, rank 38, rows 5/6/20/21/41/42 at weights 0–4 | both endpoints |
| Measured s4 − s0 of the six T1 rows per weight, both endpoints; Born s4 − s0 per subset and order | recorded (see above); not zero |
| Ledger: 551 new daughters = mask-87 open labels of the sector-213 ledger; disjoint from sector-213 daughters; 2,171 open after | exact |
| Ledger labels = labels of the raw signed input | exact |
| Sector-213 release uses the same previous records as this one | same SHA-256 and values, both flavours |
| Increments vs pinned campaign cumulative | 0 GeV$^{-2}$ |

**Carried over from the campaign** (rerun unchanged by the replay):

| Check | Result |
|---|---|
| Two-loop $k$-IBPs (own 11-scalar-product family) mapped through the bubble, ε = 5/17 and −2/13 | 3,997 identities per ε vanish term by term, exactly |
| Two-loop $l$-IBPs, reduced by a fresh Laporta solve | 3,426 per ε, all nonzero before reduction and exactly zero after |
| Negative controls: one bubble coefficient ×(1+10⁻⁶); one table cell ×(1+10⁻⁶) | 2,685 $k$-identities fail; holdout rejects the cell |
| Tables vs fresh eliminations at ε = 7/23, −3/19, 11/7 | 3×481 exact |
| 394 archived sector-85 words (independent Euler/Appell/Schwinger), both endpoints and boundaries | 9,456 comparisons, max scaled $6.8\times10^{-26}$, ≤4.3% of allowance |
| Independent four-line kernels, masks 23→row 20, 86→row 21, 85 | $2.5\times10^{-28}$, $5.0\times10^{-21}$, $6.3\times10^{-21}$ |
| T1-row negative controls (sqrtG3 other sheet; row 20 factor; row 21 factor; row 6 sign) | each caught |
| **Physical, independent of IBP and T1**: direct Feynman/Schwinger-parameter evaluation of five of the six masters: bubbles f=0,1 (closed form; rows 5/6), triangle {A,N,F̃} (closed form; row 20), triangle {N,B,F̃} (above threshold, 2F1 on the +i0 side of its cut, 1-D quadrature; rows 5/6/21), box f=0 (Cheng–Wu, analytic $x_A$, 2-D quadrature with −i0 phases; **row 41 only**). Compared as full functions at ε = 1/50, 1/100, 1/200, both boundaries | rel. diff at ε=1/200: $3.2\times10^{-11}$, $3.9\times10^{-10}$, $2.5\times10^{-10}$, $1.0\times10^{-9}$, $2.0\times10^{-6}$. Scaling exponents 5.00–5.13 (sub-topologies) and 3.00 (box) mean pure truncation after weight four |
| **Root 3 (sqrtG3, row 41)**: box f=0 with sqrtG3 on the other sheet | relative mismatch 2.0, caught |
| **What the direct boxes cover.** No order-by-order pole/finite extraction was done: the masters are compared as values at finite ε. Row 41 starts at canonical weight 2 (weight 0 is 0, weight 1 is $5\times10^{-59}$), so pure truncation after weight 4 gives the observed ε³ relative scaling. In canonical row-41 units, $D/\epsilon^5$ = 23.6, 23.7, 23.8 (+4.0i…4.1i) at the three ε. A replay fit $D/\epsilon^4=\Delta w_4+w_5\epsilon+w_6\epsilon^2$ gives $|\Delta w_4|/|w_4|=1.5\times10^{-5}$ for both boundaries (hard limit $10^{-3}$). Row 41 weights 2 and 3 (the poles that row 41 feeds) and weight 4 (its finite-order input) therefore agree, the last at the $10^{-5}$ level set by the quadrature, not to the T1 digits. This replay integrates the box with f=0 (row 41) | row 41: weights 2–4; row 42: none |
| s4 vs s0 within the combined L1 estimate, 571 words × 6 orders | 3,426 per endpoint; max 2.0% (500 GeV), 1.6% (paper1) of the allowance; max abs $2.1\times10^{-24}$, $7.9\times10^{-23}$ |
| T1 corners vs published kernels | $3.4\times10^{-38}$ (scalars), $2.7\times10^{-37}$ (all 37 signed columns) |
| Per-word route (`weighted_jets`) vs contract-first, all columns and subsets | $4.4\times10^{-38}$ |
| Regulator contour (24 nodes, $r=3\times10^{-4}$), both Born and both H11 columns | $1.1\times10^{-47}$ |
| Explicit 16-helicity sums vs Born-first columns | $1.3\times10^{-60}$ ($n_l^1$), $1.1\times10^{-60}$ ($n_l^0$) |
| H11 weights vs archived shared chain; D0496 h11 vs H11 | 2,212 components exact; identical on 571 rows and in every result |
| Priors: physical from complex, D0496 previous + groups, helicity sum | 0, 0, $1.1\times10^{-38}$ |

[All check receipts](fixtures/two-loop-gg-sector87-checks.json) (wall-clock fields removed) · [Physical receipt](fixtures/two-loop-gg-sector87-physical-checks.json). The direct quadratures reproduce only to about $10^{-16}$ between runs, so the replay compares this receipt with a tolerance (relative $10^{-12}$ on values, $2\times10^{-3}$ on 3–6-digit summaries) instead of byte for byte.

## Limitations

- **Reference corner (row 42) in this replay.** In the master map, row 42 feeds only the box with $f=1$ (diagonal), so the direct box $f=0$ check exercises row 41 alone, including its sqrtG3 sheet. It says nothing about row 42 or a 41/42 mixing; the campaign wording that it covered the 41/42 inversion was wrong. The box $f=1$ was not evaluated directly. After the analytic $x_A$ integration, its parameter integrand behaves like $|G|^{-1-2\epsilon}$ across an interior zero line, so the undeformed real contour diverges, and this replay uses the real contour. Its checks of row 42 are `verify_basis` (literal insertion text), by the comparison with the published kernels of the two corner words (same transport, not independent) and by the exact IBP checks (which test the reduction, not the T1 value). This carries over to the corner word with the 1/z5 insertion and to every new word with a box-$f=1$ component. A subsequent direct integration with contour rotation and endpoint subtraction evaluates row 42 through canonical weight four at both points. The weight-four differences from the transports are $1.3\times10^{-13}$ and $2\times10^{-12}$. Varying the rotation angle at the second point gives a larger spread of up to $2\times10^{-6}$. [Independent integral, sheet tests and numerical errors](https://lvwerra-physics-board.hf.space/v1/storage/codex-msgboard/pp-tth/2026-12-08/physical-amplitudes/direct-box-check.json)
- **s4 − s0 is small but not zero** (measured above). It is a boundary-dependence measure, not a bound; the L1 transport estimates are the stated uncertainty.
- **Partial values.** These are increments and prior + 87 only, not physical amplitudes. The 2,171 open five-line daughters, the open six-, seven- and eight-line words and the other graphs remain.
- **Fixed kinematics.** The bubble map and IBP system are generic, but the $\epsilon$ reconstruction is redone chart by chart. The signed result exists only at the archived 500 GeV event, because both numerator packets are given only there.

## Reproduction and measured cost

```sh
reduction/cluster/replay_sector87.sh "$(mktemp -d)" 12
```

The replay needs only tracked files at or after commit `bad5b74`, which tracks the sector-213 release modules and fixtures this release reuses, plus the sector-87 files. It also needs `uv` with offline `mpmath` and `numpy` (numpy only for the D0496 colour re-derivation) and the standard library. It uses no Cargo build, no cluster and no Symbolica lock, and every Python call runs with `-B`. It starts with `verify_basis`, rebuilds both tables and both scalar files, and runs the provenance/boundary check (which calls `verify_basis` again), the ledger, the release (which calls `verify_basis` and writes the raw signed input), the cumulative, and the IBP, lower-sector and physical verifiers. Finally it compares the release, raw signed input, 500 GeV scalars, cumulative, check bundle and ledger byte for byte with the fixtures, and the physical receipt within quadrature tolerance. It also requires the `verify_basis` receipts of the stage and of the release to be equal, and checks the five intermediates, the nine fixtures and the twelve pinned inputs against the [manifest](fixtures/two-loop-gg-sector87-manifest.json). [Pin builder](cluster/sector87_pinned.py) (`verify` regenerates the first-run pin from the campaign file; `sector87_masters.py --pin` regenerated the basis pin from the ancillary files). Normal replay needs neither source.

Measured on the shared login node (load average about 260 on 384 cores) with 12 workers. The run started from a fresh `git archive` of HEAD `4efe646` (which tracks the sector-213 release of `bad5b74`) plus only the 28 sector-87 files, with no `checks/` directory, so `verify_basis` read the pinned copy. All outputs were byte-identical to the fixtures, the physical receipt agreed within tolerance, and no `__pycache__` was written.

| Scope | What is timed | Wall s |
|---|---|---:|
| **Build** | no compilation; each stage resolves the offline `uv` environment (`mpmath`, `numpy`), included in the stage times below | — |
| **Probe** | one exact Laporta elimination at one rational ε sample of one chart (1,176 seeds, 3,245 pivots), on a single worker | 1.9–2.3 (500 GeV), 1.3–1.6 (paper1) |
| **Reconstruction** | 16 probes on 12 workers + Thiele + 3 acceptance samples for all 481 coefficients | 4.3 (500 GeV), 2.9 (paper1) |
| table command | reconstruction + decoding both packets and the chain for the word support (about 10 s) | 14.2 / 12.2 |
| **Per point** (new rational chart, given T1 rows 5, 6, 20, 21, 41, 42 transported there) | reconstruction + 571-word series ε$^{-4..1}$ (7.0 s / 4.9 s) | ≈ 11 (500 GeV), ≈ 8 (paper1), plus about 10 s support per command |
| scalar command | 571-word series from the table, both boundaries, with L1 bounds | 14.9 / 13.6 |
| **Signed release** (500 GeV only) | weights 15.3 (decode 7.5, chain on 37 columns 7.4), word series 5.4, contraction of 37 columns × 3 sets 7.7, signed series 1.1; checks: per-word route 27.6, contour 5.8 | 67.1 |
| verify_basis; boundaries; ledger; cumulative | | 0.6; 1.4; 5.0; 0.6 |
| IBP verifier (two-loop k/l-IBPs, holdouts, negative controls) | | 99.5 |
| lower sectors + four-line + T1 negative controls | | 14.1 |
| physical direct masters (15 jobs; box f=0 about 40 s each) | | 38.5 |
| compare (bundle, labels, box fit, byte and manifest checks) | | 0.5 |
| **End-to-end replay** | everything above, sequential stages | **283** (8m29s user CPU) |

Compared with the campaign driver, the signed stage went from 247 s to 67 s (contraction 112 s → 7.7 s via `sector213_fast`, contour parallel over nodes).
