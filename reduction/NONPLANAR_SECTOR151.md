# Native sector 151 (paper T1 sector 93) at 500 GeV, both flavours, with the D0496 fit sensitivity

All 553 daughters of the six-line triangle chains 95, 159 and 221 that land in native five-line mask 151 have signed results through finite order, together with the 18 native mask-151 words that are not daughters. 551 daughters were open. The other two are the T1 corner words of rows 43/44, which the prior cumulatives already contain, so they are not added. Adding the 569 new words changes the unaveraged Born interference $2\,\mathrm{Re}\sum_h B_h^\dagger G M_h$ at finite order by **$-7.25841322362\times10^{-2}$ GeV$^{-2}$** for D0496 ($n_l^0$) and by **$-1.68596825627\times10^{-3}$ GeV$^{-2}$** for D0937+D0939 ($n_l^1$, per light flavour), in the raw loop measure. Conventions are those of the [sector-87](NONPLANAR_SECTOR87.md) and [sector-213](NONPLANAR_SECTOR213.md) releases: bare amplitudes, unit couplings, one massive top, $m_t^2=\mu^2=1$ inside the integrals, $m_t=173.3$ GeV in the physical factor $-i/[(16\pi^2)^2m_t]$, $d^Dk/(i\pi^{D/2})$ per loop with $D=4-2\epsilon$, all 16 helicities and all colours summed without averaging. It reproduces the local campaign `checks/native-campaign/sector151-Zrv00Xk6` from tracked sources, and fixes two findings of the independent audit of that campaign: the D0496 spin-fit sensitivity is now carried through every contribution, and the cumulative is built from the tracked sector-87 and sector-213 fixtures for both flavours, including the D0496 sector-213 increment.

[Signed series, 39 columns, both boundaries, fit sensitivity by set](fixtures/two-loop-gg-sector151-release.json.gz) · [Cumulative prior + 87 + 213 + 151](fixtures/two-loop-gg-sector151-cumulative.json) · [Ledger and support disjointness](fixtures/two-loop-gg-sector151-ledger.json) · [Check receipts](fixtures/two-loop-gg-sector151-checks.json) · [Physical receipt](fixtures/two-loop-gg-sector151-physical-checks.json) · [Manifest](fixtures/two-loop-gg-sector151-manifest.json) · [Timings](fixtures/two-loop-gg-sector151-timings.json)

## Result: increment to the Born interference, GeV$^{-2}$, boundary s4

| Finite Born interference | D0496 $n_l^0$ raw | D0496 $n_l^0$ with $e^{2\gamma_E\epsilon}$ | D0937+D0939 $n_l^1$ raw | D0937+D0939 $n_l^1$ with $e^{2\gamma_E\epsilon}$ |
|---|---:|---:|---:|---:|
| 551 new daughters | $-7.30520001141\times10^{-2}$ | $-4.35836878106\times10^{-2}$ | $-1.81154636140\times10^{-3}$ | $-3.09088612838\times10^{-3}$ |
| 18 direct-only words | $+4.67867877936\times10^{-4}$ | $+5.99111145759\times10^{-4}$ | $+1.25578105122\times10^{-4}$ | $+1.56044906745\times10^{-4}$ |
| **569 new words (increment)** | $\mathbf{-7.25841322362\times10^{-2}}$ | $\mathbf{-4.29845766649\times10^{-2}}$ | $\mathbf{-1.68596825627\times10^{-3}}$ | $\mathbf{-2.93484122164\times10^{-3}}$ |
| of which direct native terms | $+6.96543191076\times10^{-4}$ | $-2.13716677729\times10^{-4}$ | $-1.04070303315\times10^{-4}$ | $-1.34392038809\times10^{-4}$ |
| of which induced | $-7.32806754273\times10^{-2}$ | $-4.27708599872\times10^{-2}$ | $-1.58189795296\times10^{-3}$ | $-2.80044918283\times10^{-3}$ |
| 2 T1 corners, rows 43/44 (already counted, **not added**) | $-2.55751741055\times10^{-3}$ | $-4.69461070993\times10^{-3}$ | $+1.43622470414\times10^{-6}$ | $+1.81548152178\times10^{-6}$ |

Raw increment by order $\epsilon^{-4..0}$: $+7.39809\times10^{-4}$, $-6.20449\times10^{-4}$, $+2.48482\times10^{-3}$, $+2.42961\times10^{-2}$, $-7.25841\times10^{-2}$ (D0496); $-2.21945\times10^{-5}$, $-5.35148\times10^{-5}$, $-2.49953\times10^{-4}$, $-9.24222\times10^{-4}$, $-1.68597\times10^{-3}$ ($n_l^1$). H11 colour singlets of the 569 new words at finite order, native units, reported separately (the Born sums already contain helicity 11): $-641073.605839+199224.385610i$ (D0496), $3452.587841-1608.582103i$ (D0937). The D0496 Cartesian-level route C equals route A to $2.1\times10^{-15}$ relative (binary64 level of the packet). These values equal the campaign's to all printed digits; the pinned first-run comparison is exact (below).

### D0496 spin-fit sensitivity, carried through every contribution

The native converter fits the structurally affine spin dependence through $D_s=6,8$ ($\epsilon=-1,-2$), replacing the raw quadratic $P=a+b\epsilon+c\epsilon^2$ through $D_s=6,7,8$ by $L(6,8)=(a-2c)+(b-3c)\epsilon$, so $P-L(6,8)=c(\epsilon+1)(\epsilon+2)$. The packet stores the Born-projected $(2c',\mathrm{fl}(3c'))$ (column 18). Two columns now go through **the same exact chain pass** as the 37 central columns: column 37 = $(2c'+\mathrm{fl}(3c')\epsilon)$ as packed, column 38 = $c'$ (exactly half its $\epsilon^0$ part). Every word set (new daughters, direct-only, corners, new, all, direct, induced) and both boundaries carries the full shift $c(\epsilon+1)(\epsilon+2)$ = col37 + $\epsilon^2$ col38, its linear and quadratic parts, and the alternative linear fits $L(6,7)-L(6,8)=c(1+\epsilon)/2$ and $L(7,8)-L(6,8)=-c(1+\epsilon/2)$, as Laurent series and Born interferences. These are signed shifts of the central value: an empirical sensitivity to one fit choice, **not** a bound on a bias common to all fits.

| Finite raw (with $e^{2\gamma_E\epsilon}$), GeV$^{-2}$, s4 | full $c(\epsilon+1)(\epsilon+2)$ | $L(6,7)-L(6,8)$ | $L(7,8)-L(6,8)$ |
|---|---:|---:|---:|
| 551 new daughters | $-4.622\times10^{-12}$ ($-4.122\times10^{-12}$) | $-1.241\times10^{-12}$ | $+2.718\times10^{-12}$ |
| 18 direct-only | $+4.002\times10^{-14}$ ($+4.037\times10^{-14}$) | $+1.0\times10^{-14}$ | $-2.045\times10^{-14}$ |
| **569 new words** | $\mathbf{-4.582\times10^{-12}}$ ($-4.082\times10^{-12}$) | $-1.230\times10^{-12}$ | $+2.697\times10^{-12}$ |
| of which direct / induced | $-5.05\times10^{-14}$ / $-4.532\times10^{-12}$ | | |
| 2 corners (not added) | $+8.63\times10^{-13}$ | | |

Relative to the D0496 increment the full shift is $6.3\times10^{-11}$. Checks: $(2+3\epsilon)$col38 reproduces col37 to $5.0\times10^{-22}$ (the binary64 $\mathrm{fl}(3c')$); new = daughters + direct-only, new = direct + induced and all = new + corners hold for every fit series to $10^{-43}$; the regulator contour includes both fit columns. The exact numbers per set, boundary and order are in the release fixture (`fit_sensitivity_D0496`).

## Cumulative from the tracked fixtures (both flavours)

| Finite Born, GeV$^{-2}$, s4 | D0496 $n_l^0$ raw | D0496 with $e^{2\gamma_E\epsilon}$ | $n_l^1$ raw | $n_l^1$ with $e^{2\gamma_E\epsilon}$ |
|---|---:|---:|---:|---:|
| prior (D0496 all-helicity release / sector-149 dotted record) | $+3.09876815972\times10^{-1}$ | $+1.90379201735\times10^{-1}$ | $+1.48708112403\times10^{-3}$ | $+4.75219944379\times10^{-3}$ |
| sector 87, [tracked](fixtures/two-loop-gg-sector87-cumulative.json) | $+8.41179240513\times10^{-3}$ | $-4.28671311163\times10^{-3}$ | $-2.98214297886\times10^{-4}$ | $-1.33212302486\times10^{-4}$ |
| sector 213, [tracked](fixtures/two-loop-gg-sector213-cumulative.json) (incl. the D0496 increment) | $-1.02418812029\times10^{-2}$ | $-1.06546813920\times10^{-2}$ | $-1.16261044298\times10^{-3}$ | $-6.51706827572\times10^{-4}$ |
| sector 151 (this release) | $-7.25841322362\times10^{-2}$ | $-4.29845766649\times10^{-2}$ | $-1.68596825627\times10^{-3}$ | $-2.93484122164\times10^{-3}$ |
| **prior + 87 + 213 + 151** | $\mathbf{+2.35462594939\times10^{-1}}$ | $\mathbf{+1.32453230566\times10^{-1}}$ | $\mathbf{-1.65971187312\times10^{-3}}$ | $\mathbf{+1.03243909209\times10^{-3}}$ |
| *informational:* + masks 94/158 ([tracked summary](fixtures/two-loop-gg-sector94-158-summary.json), 12 digits, s4) | $+1.10293171477\times10^{-1}$ | $+9.52059157461\times10^{-2}$ | $-1.23922134361\times10^{-3}$ | $-9.77213411395\times10^{-4}$ |

The campaign's own cumulative lacked the D0496 sector-213 increment (it read untracked campaign outputs and believed none existed); with it the D0496 value is $+2.3546\times10^{-1}$ raw rather than the campaign's prior + 87 + 151 = $+2.4570\times10^{-1}$. Both tracked cumulatives are checked to start from the same prior records (same SHA-256, identical previous values at s4 and s0), and the D0496 prior equals the route-A cumulative of its record. The informational row adds the 94/158 increment as that release instructs (its corners, rows 49–52, are in the prior); it has only 12 digits at s4, so it is not part of the primary cumulative.

**Cumulative D0496 fit sensitivity.** The tracked sector-87/213 releases carry no fit columns. Their fit increments are computed here from the same exact chain pass (columns 16, 33, 37, 38 on the mask-87/213 supports), contracted per word with their **tracked** per-word scalar files. The same contraction of the two central Born columns reproduces the tracked sector-87/213 Born increments of both flavours exactly (all orders, both boundaries, $|\Delta|=0$ at 35 digits), which validates the route. Finite raw, s4: prior $+2.112\times10^{-11}$, 87 $+7.861\times10^{-12}$, 213 $-4.14\times10^{-13}$, 151 $-4.582\times10^{-12}$, **cumulative $+2.398\times10^{-11}$** GeV$^{-2}$ (full $c(\epsilon+1)(\epsilon+2)$), i.e. $1.0\times10^{-10}$ of the cumulative; the alternatives give $+5.56\times10^{-12}$ ($L67$) and $-1.034\times10^{-11}$ ($L78$).

## Word sets and exact disjoint supports

| Set | Words | Treatment |
|---|---:|---|
| new daughters of the six-line chains | 551 | added |
| direct-only native words (no induced terms in any of the 39 columns) | 18 | added |
| T1 corners `[1,1,1,0,1,0,0,1,0,0,0]`, `[1,1,1,0,2,0,0,1,0,0,0]` (rows 43/44) | 2 | already counted; not added |

There are 64 native mask-151 words; 46 are also daughters and are counted once, with the direct term kept in the recombined weight (one of the 46 is a corner). No mask-151 word is an IBP pivot. [Ledger code](cluster/sector151_support.py) (hard checks, all on 11-slot exponents):

- the 551 new daughters are **exactly** the mask-151 labels the tracked [sector-87 ledger](fixtures/two-loop-gg-sector87-ledger.json) lists as open (2,171 open before, 1,620 after in masks 220/94/158);
- all 571 words have mask 151; the ledger labels equal the labels of the signed input;
- disjoint, label by label, from the 571 sector-87 and 571 sector-213 words, from the released masks **94 and 158** (supports recomputed from the same chain: 542 daughters + 38 direct-only per mask and 46 native daughters, exactly as pinned in the 94/158 summary; their 540 new daughters are exactly the open mask-94/158 labels), from mask **220** (540 open labels and its native words), and from **T1 sector 126 = native mask 222** (six lines; no sector-151 word has mask 222, and 151 ⊄ 222 so nothing there feeds down);
- after 213, 87, 151, 94 and 158, exactly the 540 mask-220 labels remain open. *(Update, 10 December 2026: all 540 have since been reduced, 480 in [sector220_rank5](sector220_rank5/README.md) and the 60 rank-six labels in [sector220_rank6](sector220_rank6/README.md), so the chain-daughter ledger is 3,273 of 3,273 by count for this source chain.)*

## Method: reuse of the committed sector-87/213 machinery

The sector-87 release modules are generic in the five-slot one-loop family; what makes them sector-87 code is only which constants they import. [`sector151_rebind.py`](cluster/sector151_rebind.py) therefore executes the committed `sector87_{tables,evaluate,scalars,weights,verify_ibp,check_boundaries,release}.py` **unchanged** (SHA-256 pinned; any edit is a hard failure) inside thin `sector151_*` stubs, with `sector87_*` imports resolved to the sector-151 modules. `sector87_family`, `sector87_laporta`, `sector87_twoloop_ibp`, `sector213_{rational,fast,release,support}`, `shared_triangle_chain` and the packet decoders are imported as they are. There is no copied solver. Sector-151 code exists only where the physics differs:

| File | Role |
|---|---|
| `sector151_family.py` | `SECTOR=151` over the committed family (assignments are forwarded, so the reused bubble negative control really perturbs the formula) |
| `sector151_masters.py` | T1 rows 7, 8, 17, 20, 43, 44, `sqrtG4`, corner words; exact crossing derivation (run inside `row_terms`, before any crossed use); literal `verify_basis` on the published files or the pinned copy |
| `sector151_tables.py`, `_evaluate.py`, `_scalars.py`, `_verify_ibp.py`, `_check_boundaries.py` | stubs (masters list, relabelled schema) |
| `sector151_weights.py` | the reused 37-column chain + the two D0496 fit columns appended to the reduced sources (same equations, pivots, packing, direct/induced split); fit algebra |
| `sector151_release.py` | the reused release (all its checks on 39 columns, contour also on the fit columns) + fit sensitivity by set |
| `sector151_release_cumulative.py` | prior + 87 + 213 + 151 from tracked fixtures; 87/213 fit increments from tracked scalars |
| `sector151_support.py` | ledger and exact disjointness |
| `sector151_verify_subsectors.py`, `sector151_verify_physical.py` | independent lower-sector kernels; direct parameter masters incl. the new row-44 test |
| `sector151_mutations.py`, `sector151_costs.py`, `sector151_pinned.py`, `replay_sector151.sh` | signed recomputation and mutations; costs; first-run pin; replay |

Reduction: at one rational chart, exact Laporta at rational $\epsilon$ samples (191 targets, 1,176 seeds, 3,245 pivots) and Thiele reconstruction of 460 coefficients (max degree 7), each accepted after three further samples, give **six masters** = T1 rows 7, 8 (bubble $\{C,\tilde F\}$, $f=0,1$), 17 (triangle $\{A,C,\tilde F\}$), 20 (triangle $\{A,N,\tilde F\}$), 43 (box $f=0$), 44 (box $f=1$). Tables, targets and the 571 per-word scalar series are identical to the campaign's.

## Validations (all hard failures; all passed)

| Check | Result |
|---|---|
| Pinned campaign run (`two-loop-gg-sector151-first-run.json`, campaign file SHA-256 recorded), 350 Born/H11/route-C series entries and the physical Born values, all sets, both boundaries | identical ($0$) |
| Per-word route (571 scalar series, `weighted_jets`) vs contract-first, all 39 columns, all sets, both boundaries | $4.5\times10^{-38}$ |
| Regulator contour (24 nodes) on both Born, both H11 and both fit columns | $6.5\times10^{-48}$ |
| Explicit 16-helicity sums vs Born-first columns | $6.1\times10^{-60}$ ($n_l^1$), $3.1\times10^{-60}$ ($n_l^0$) |
| D0496 helicity 11 = H11 column; H11 vs archived shared chain; 18 direct-only words acquire no induced terms (all 39 columns) | exact |
| Corners vs published kernels (all columns) | $2.1\times10^{-37}$ |
| **Signed recomputation** of both Born increments and the fit series from the raw signed input (labels + exact weights) and the per-word scalars, per set, both boundaries | exact at 35 digits |
| **Mutations** (each rejected): one direct-only D0496 weight negated; one daughter dropped; a corner moved into the new set; a new daughter dropped from the ledger; $c'$ halved; a fit series of one set shifted; one digit of the tracked sector-87 cumulative edited; the tracked D0496 sector-213 increment changed by $10^{-9}$ | 8/8 rejected |
| `verify_basis`: literal rows 7, 8, 17, 20, 43, 44, completeness in paper sector 93, `sqrtG4`; crossing derived exactly at both charts | pass (basis.m `fa716814…`) |
| Two-loop $k$-IBPs through the bubble at $\epsilon=5/17,-2/13$; $l$-IBPs by a fresh Laporta; **exact $\epsilon$ holdouts** of all 460 table cells at $\epsilon=7/23,-3/19,11/7$; negative controls (bubble coefficient, table cell $\times(1+10^{-6})$) | 3,997 / 3,426 per $\epsilon$; 3×460 exact; 2,685 identities fail, cell rejected |
| 394 sector-149 words (independent Euler/Appell), both charts and boundaries; mask 23 → row 20, 149 → row 17, 150/148 → rows 7/8; row negative controls | max $3.5\times10^{-26}$ scaled (≤2.7 % of allowance); controls caught |
| s4 vs s0, 571 words × 6 orders, both charts; transport provenance of rows 7–44 | ≤2.1 % (500 GeV), ≤1.6 % (paper1) of the combined L1 estimate; rows differ by ≤$8.8\times10^{-27}$ / $1.8\times10^{-26}$ |
| Direct parameter masters at $\epsilon=1/50,1/100,1/200$ (bubbles, both triangles, box $f=0$ = row 43) | rel. $7.4\times10^{-11}$…$2.1\times10^{-6}$ at $1/200$, exponents 5.0 and 3.0 (pure truncation); `sqrtG4` other sheet off by 2.0 |
| **Row 44 (box $f=1$), new** — see below | pass at both charts and boundaries |

### Row 44: independent physical evidence

**Replayed here (tracked, [`sector151_verify_physical.py`](cluster/sector151_verify_physical.py)).** For $-\tfrac12<\epsilon<0$ the box $f=1$ is an ordinary convergent parameter integral: the $|G|^{-1-2\epsilon}$ line singularity that blocks $\epsilon>0$ is integrable. The same Cheng–Wu form as the box $f=0$ is evaluated with the Feynman $-i0$ carried by the explicit phases of $G<0$ and by the $+i0$ side of the ${}_2F_1$ cut. Every integrable singularity ($x_N=0$, the zero line of $G$, $x_N=1-x_F$, the exit point $x_{F0}$, $x_F=0,1$) is a subinterval end, each subinterval is mapped by $u^k/(u^k+(1-u)^k)$ with Gauss–Legendre nodes and both end distances carried separately, and near $z=1$ the ${}_2F_1$ is evaluated by its exact $1-z$ connection formula (with a fixed $+i\,10^{-16}$ offset the campaign-style evaluation drifted to 2.5 % at $\epsilon=-1/40$; this was found and removed). No IBP table enters the direct side; the T1 route for the $f=1$ box uses row 44 alone (its master-matrix row is diagonal), so this is a test of the analytic function row 44$(\epsilon)$ at finite $\epsilon$, **not an order-by-order (finite-coefficient) test**.

| Chart | $\epsilon$ | direct | T1 route (row 44, weights 0–4) | rel. diff | quadrature scope |
|---|---:|---|---|---:|---:|
| 500 GeV | $-1/10$ | $2.92846061870-0.21303392320i$ | $2.92872542051-0.21250895930i$ | $2.0\times10^{-4}$ | $1.8\times10^{-9}$ |
| 500 GeV | $-3/40$ | | | $5.2\times10^{-5}$ | $1.4\times10^{-8}$ |
| 500 GeV | $-1/20$ | $9.25169551976-0.18190454299i$ | $9.25172560994-0.18184272077i$ | $7.4\times10^{-6}$ | $3.6\times10^{-6}$ |
| paper1 | $-1/10$, $-3/40$, $-1/20$ | | | $2.8\times10^{-3}$, $8.4\times10^{-4}$, $1.4\times10^{-4}$ | $\le3\times10^{-6}$ |

The differences fall like $\epsilon^{4.7\text{–}5}$, i.e. they are the weight-5 truncation of the T1 series. A fit $(D/T-1)\,\mathrm{row44}_{\le4}/\epsilon^4=\Delta w_4+w_5\epsilon+w_6\epsilon^2$ over the three $\epsilon$ gives $|\Delta w_4|/|w_4|=4.5\times10^{-4}$ (500 GeV) and $1.4\times10^{-3}$ (paper1), identical for s4 and s0 (limit $10^{-2}$). Weight 4 contributes $2.0\times10^{-4}$ (500 GeV) and $1.7\times10^{-3}$ (paper1) of row 44 at $\epsilon=-1/20$, so the measured agreement tests weight 4 at the 0.5 % (500 GeV) and 8 % (paper1) level and weights 0–3 far better. Controls, each re-fitted, must give $|\Delta w_4|/|w_4|\ge0.1$: conjugated row 44 (anti-causal) 605 / 164; row 44 without weight 4 1.0; opposite sign $4.6\times10^4$ / $4.8\times10^3$; direct value with $+i0$ 605 / 164 — all rejected. (The earlier coarse estimate of “about 0.5 % at $\epsilon=-1/20$” is superseded by these numbers.)

**Stronger, order-by-order evidence (referenced, not replayed from a clean archive).** The direct-master campaign `reduction/t1_box_direct/` (untracked here, maintained by the direct-master release; read only, never modified) computes T1 rows 39–44 from their momentum-space definitions with no T1 input, by sector decomposition with a contour rotation and a discrete Cauchy transform on $|\epsilon|=0.15$, **order by order** through canonical weight 4 at both charts. For rows 43 and 44 its receipt (`receipts/compare.json`, SHA-256 `aa9bdbac…`; direct receipt `633c38cd…`; checker `d0d29419…`) gives, against both transports:

| Row 44 (row 43) | weight 4 \|direct − T1\| | Cauchy truncation | contour ($\theta$ variants) | quadrature | roundoff |
|---|---:|---:|---:|---:|---:|
| 500 GeV | $1.4\times10^{-13}$ ($4.9\times10^{-15}$) | $2.1\times10^{-12}$ | $2.8\times10^{-9}$ | $3.4\times10^{-14}$ | $4.8\times10^{-14}$ |
| paper1 | $8.5\times10^{-12}$ ($6.5\times10^{-12}$) | $3.1\times10^{-12}$ | $2.7\times10^{-5}$ | $8.8\times10^{-12}$ | $1.1\times10^{-13}$ |

Weights 0–3 agree at least as well. The contour scope is the spread of the less accurate $\theta$ variants and is a loose bound; the observed differences are the figures to quote. Its controls on rows 43/44 (other $i0$ lip, other `sqrtG4` sheet, Euclidean-sign dot, extra $e^{2\gamma_E\epsilon}$, 42↔44 and 40↔44 interchange, $v_{12}\times(1+10^{-6})$) are each rejected by factors $5\times10^5$–$7\times10^{14}$, and its native sector-151 box words agree with row/insertion to ratio $\le3.8\times10^{-3}$ of tolerance. The replay runs that checker read-only into its output directory when the directory is present and records the three digests; from a clean `git archive` it is absent and recorded as such. The same direct integration is published as [direct-box-check.json](https://lvwerra-physics-board.hf.space/v1/storage/codex-msgboard/pp-tth/2026-12-08/physical-amplitudes/direct-box-check.json), the receipt the sector-87/213 notes cite for rows 39–42.

## Errors

- **Transport.** Propagated L1 transport bounds of the finite increment: $4.8\times10^{-19}$ (D0496) and $3.2\times10^{-20}$ ($n_l^1$) native units, $\approx2\times10^{-25}$ and $1.5\times10^{-26}$ GeV$^{-2}$. Measured s4 − s0 of the finite raw increment: $-2.0\times10^{-29}$ (D0496), $+1.8\times10^{-30}$ ($n_l^1$) GeV$^{-2}$; of the cumulative: $5.6\times10^{-29}$ and $7.3\times10^{-31}$. s4 − s0 is a boundary-dependence measure, not a bound.
- **Exactness.** Weights, tables, word series and contractions are exact rationals; the numeric checks agree at the mp.dps=60 conversion level.
- **Fit sensitivity** (D0496 only, signed, above): $6\times10^{-11}$ of the increment, $1.0\times10^{-10}$ of the cumulative. The D0937+D0939 packet carries no corresponding column.
- **Unknown errors (no bound):** the binary64-fitted native numerators themselves (the fit-sensitivity columns measure one fit choice, not the fit error); route C vs A only tests binary64 conversion; the event mass ratio is binary64 (a physical rational mass needs regenerated packets).

## Limitations

- **Five invariants / fixed kinematics.** The bubble map and IBP system are generic, but the $\epsilon$ reconstruction is exact only chart by chart; there is no symbolic dependence on the five invariants. A new rational chart costs one reconstruction (measured below at four charts, including a generic five-invariant chart), but numeric values there need rows 7, 8, 17, 20, 43, 44 transported to it, and signed values need native numerator packets, which exist only at the 500 GeV event.
- **Row 44** is tested here at finite negative $\epsilon$ (full function, weight 4 to 0.5 %/8 %), and order by order only by the untracked direct-master campaign referenced above.
- **Partial values.** Increments and cumulatives only: the 540 open mask-220 daughters, the open six-, seven- and eight-line words and the other graphs remain. *(Update, 10 December 2026: the 540 mask-220 daughters are now reduced in [sector220_rank5](sector220_rank5/README.md) and [sector220_rank6](sector220_rank6/README.md); the other items remain.)*

## Reproduction and measured cost

```sh
reduction/cluster/replay_sector151.sh "$(mktemp -d)" 12
```

Needs only tracked files at or after `9331fa6` plus the sector-151 files, `uv` with offline `mpmath` and `numpy`, and the standard library; no Cargo build, cluster or Symbolica lock, every Python call with `-B`, and `CARGO_BUILD_BUILD_DIR` untouched. Stages: pin check of the reused modules, `verify_basis`, tables and scalars at both charts, boundaries, ledger, release (writes the raw signed input), cumulative, signed recomputation + mutations, IBP, lower sectors, physical (incl. row 44), costs, the optional read-only t1_box_direct checker, then the comparison: release, cumulative, ledger and check bundle byte for byte with the fixtures, the physical receipt within quadrature tolerance, and the five regenerated intermediates (tables and scalars at both charts, signed input; 5.6 MB in all, not tracked), the 18 tracked inputs, the sources and the 25 reused modules against the [manifest](fixtures/two-loop-gg-sector151-manifest.json). `WRITE_FIXTURES=1` is the maintainer bootstrap; `CAMPAIGN=…` re-verifies the first-run pin byte for byte against the campaign file.

Measured with the clean-archive verification run: `git archive` of HEAD `1aaa969` (after `9331fa6`) plus only the sector-151 files, no `checks/` and no `t1_box_direct`. The run used 12 workers on the shared login node (384 cores, load average 552 → 413). All four fixtures came out byte-identical, the physical receipt agreed within tolerance, and the 5 intermediates, 18 inputs, 18 sources and 25 reused modules matched the manifest. No bytecode was written, and nothing was written into the tree. [Timings fixture](fixtures/two-loop-gg-sector151-timings.json).

| Scope | What is timed | Wall s |
|---|---|---:|
| **Normal entry** | Interpreter start and offline `uv` environment resolution are in every command wall. Import of the sector-151 stack: 0.72 s. Packet decode, Born projectors and chain for the support: 8.1 s | — |
| **Cold setup** | Kinematics, targets and seed envelope of one elimination worker, per chart | 0.21–0.25 |
| **Probe** | One exact Laporta elimination at one rational ε (1,176 seeds, 3,245 pivots), single process | 1.6–1.9 |
| **Per point** (new rational chart, 12 workers) | Crossing + 32-point reconstruction (8.0 s wall, 64 s CPU) + master inversion + 571 word series: 500 GeV 13.5, rational-mass 500 GeV 15.4, paper1 11.9, generic five-invariant 12.8. Numeric scalars on both boundaries, where a T1 bank exists: 1.5–1.7 | ≈12–16 |
| tables 500 / paper1; scalars 500 / paper1 (command walls) | | 20.5 / 18.2; 20.0 / 18.2 |
| **Signed release** (500 GeV) | Weights 19.7 (decode 9.4, chain on 39 columns 9.7), word series 6.5, integer contraction of 39 columns × 3 sets 8.7, signed series 1.2. Checks: per-word route 36.5, contour on 6 columns 8.4 | 88.4 |
| cumulative (incl. the 87/213 fit chain pass and contraction with the tracked scalars) | | 22.7 |
| signed recomputation 4.6 s + 8 mutations | | 46.9 |
| IBP verifier; lower sectors; ledger; boundaries; basis | | 105.1; 20.4; 10.5; 1.4; 0.6 |
| physical: five masters at ε>0 (52.0, 15 jobs) + row-44 test (23.0; 12 jobs of 11–22 s at both charts) | | 76.3 |
| costs (four charts) | | 74.1 |
| **End-to-end replay** | All of the above, sequential stages | **525** (8 m 45 s wall, 21 m user CPU) |

The maintainer bootstrap (`WRITE_FIXTURES=1 CAMPAIGN=…`) took 618 s. It ran the t1_box_direct checker (pass, 0.4 s) and re-verified the first-run pin byte for byte against the campaign file. The T1 transports that are a prerequisite are reused, not recomputed: 1.8 + 24.1 s (s4) and 3.2 + 28.4 s (s0) at 500 GeV, and 1.4 + 10.4 s and 2.8 + 6.2 s at paper1 (`NONPLANAR_FIVE_LINE_T1.md`).
