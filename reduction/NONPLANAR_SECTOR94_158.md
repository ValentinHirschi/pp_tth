# Native masks 94 and 158 (T1 sectors 122 and 124): reproducible all-spin release

This note covers native masks 94 and 158 at the archived 500 GeV event, in both all-spin flavour projections: D0937+D0939 ($n_l^1$, per light flavour) and D0496 ($n_l^0$). The two masks are mirror images under slot 6 ↔ 7, and their T1 corners are rows 49/50 and 51/52. Per mask, the words are the 540 open daughters of the six-line chains 95/159/221 plus 38 direct-only native words. The release reproduces the local campaign `checks/native-campaign/sector94-158-yS42G3Bk` from tracked sources alone. The weights, inner tables, all four Laporta plans, both lossless rational maps and `physical.json.gz` are regenerated **byte for byte**. The two-loop IBP receipts are equal once their timings are removed.

A later five-invariant release reconstructs the 124 numerator-rank ≤ 2 words per mask with symbolic $h=m_H^2/m_t^2$. It reproduces their archived functions identically in ε, and gives raw integrals at paper1. The nested 38-word rank-one block and the rank-two block both include the old corners. Their 500 GeV values are partial checks of the all-word result below. [Five-invariant coefficients, exact point example and two-boundary checks](five_invariant_94_158/README.md)

Sources (all under `reduction/cluster/`):

| File | Role |
|---|---|
| `sector94_158_weights.py` | 36-column ordinary chain (16 helicities + Born-first per flavour, 2 H11) from the native all-helicity packets |
| `sector94_158_map.py` | inner triangle, X/Y outer IBP, literal T1 rows, ε-structure survey, exact map $b_{w,r}(\epsilon)$, holdouts |
| `sector94_158_physical.py` | exact kernels $K=\sum_w W_w b_w$ over $\mathbb Q$, signed series on the transported rows, checks |
| `sector94_158_checks.py` | independent two-loop momentum-space IBP (self-contained generator) and inner tensor checks |
| `sector94_158_native.py` | **bank-independent** native phase-carrying rows and the per-sector H11 probe |
| `sector94_158_release.py` | pinned summary (hard checks) and manifest |
| `replay_sector94_158.py` | timed end-to-end replay |

The shared machinery is imported read-only from the committed sector-126 and sector-213 releases (`sector126_{map,family,ibp,rows,pinned}`, `reduce/verify_s126_tensor_triangle`, `sector213_{fast,rational,release_weights}`), and the manifest pins their SHA-256. Identical helpers from `sector126_map` (plan discovery/replay, Newton, charts) are reused instead of copied. The two-loop identity generator is a self-contained copy, so nothing depends on an untracked file.

## Result: increment to the Born interference, finite order, GeV⁻², boundary s4

Physical factor $-i/[(16\pi^2)^2 m_t]$, $m_t=173.3$ GeV. The interference is $2\,\mathrm{Re}\sum_h B_h^\dagger G M_h$ over all 16 helicities and colours, with no averaging. "raw" has no $e^{2\gamma_E\epsilon}$; "exp" multiplies by $e^{2\gamma_E\epsilon}$ before taking the finite part.

| | D0496 $n_l^0$ raw | D0496 exp | $n_l^1$ raw | $n_l^1$ exp |
|---|---:|---:|---:|---:|
| 94: 540 new daughters | −1.67826659077e−1 | −8.89772712224e−2 | +1.59349489243e−4 | −2.55364534248e−3 |
| 94: 38 direct-only | +1.45534532325e−5 | +5.41245681038e−5 | +5.79632752432e−6 | +7.36039495180e−6 |
| **94: 578 new words** | **−1.67812105624e−1** | **−8.89231466543e−2** | **+1.65145816767e−4** | **−2.54628494753e−3** |
| of which direct native | −3.36737963067e−3 | −4.96567460122e−3 | +3.44615110527e−6 | −2.20088597864e−5 |
| of which induced | −1.64444725993e−1 | −8.39574720531e−2 | +1.61699665662e−4 | −2.52427608774e−3 |
| 158: 540 new daughters | +4.24967804408e−2 | +5.15400711651e−2 | +2.97956040243e−4 | +5.84636352410e−4 |
| 158: 38 direct-only | +1.45901720815e−4 | +1.35760668834e−4 | −4.26113275071e−5 | −4.80039083715e−5 |
| **158: 578 new words** | **+4.26426821616e−2** | **+5.16758318340e−2** | **+2.55344712736e−4** | **+5.36632444039e−4** |
| of which direct native | −1.10182268983e−2 | −1.25387960185e−2 | −2.27672246405e−5 | −3.68880243093e−5 |
| of which induced | +5.36609090599e−2 | +6.42146278525e−2 | +2.78111937377e−4 | +5.73520468348e−4 |
| **94+158 increment** | **−1.25169423462e−1** | **−3.72473148203e−2** | **+4.20490529504e−4** | **−2.00965250349e−3** |
| 4 prior T1 corners (94: 49/50, 158: 51/52), already counted in `NONPLANAR_FIVE_LINE_T1.md`, **not added** | 94: +8.89209712334e−2, 158: +2.25550519877e−2 | 94: +1.03752609066e−1, 158: +2.30829054139e−2 | 94: +2.52823566659e−4, 158: +6.11137277064e−5 | 94: +3.06279216719e−4, 158: +7.67976441998e−5 |

H11 colour singlets of the new words at finite order, in native units (dimensionless, raw Γ normalisation). They are reported **separately** and must not be added on top of the Born sums, which already contain helicity 11:

| | D0496 H11 | D0937 H11 |
|---|---:|---:|
| 94 | −677816.151609 − 1494524.53722 i | −563.937346847 + 4398.97301610 i |
| 158 | 500267.772518 + 43065.2769708 i | −5342.80774528 − 3507.12349928 i |

No cumulative is formed: to fold these in, add the increment row to whichever cumulative already holds the 12 T1 corner words. Every column (all 36), word set (`new_daughters`, `direct_only`, `known_corners`, `new`, `new_direct_native_part`, `new_induced_part`, `all`) and order is pinned in [two-loop-gg-sector94-158-summary.json](fixtures/two-loop-gg-sector94-158-summary.json). Full precision is in the regenerated `physical.json.gz`, whose SHA-256 is pinned in [the manifest](fixtures/two-loop-gg-sector94-158-manifest.json).

## Pinned literals (summary fixture; every entry is also a hard check)

* **Top-pair crossing.** Literal paper chart (v12, v23, v34, v45, v15, mTsq, qsq) from $v_{12}=s+t_{13}+t_{23}-2-h$, $v_{23}=s+t_{14}+t_{24}-2-h$, $v_{34}=t_{13}-1$, $v_{45}=s$, $v_{15}=t_{24}-1$. It must equal the bank's `top_crossed_paper_chart`. Slot → ρ routing 0,1,2,3,4,6,7 → 1,4,7,6,5,2,3, with outgoing-top exchange and no beam exchange.
* **Branches.** Rows 14 (94) and 16 (158) carry `sqrtG3`/`sqrtG4`. The exact radicands (equal to the independently computed native Gram radicand), principal-sheet values to 30 digits, and the stored physical sheet are all pinned. Flipping the root sign changes the new-word Born interference by 151 %/42 % (94, $n_l^1$/D0496) and 1,273 %/233 % (158).
* **All 36 columns.** Finite s4 value per word set, with no column needing weight 5. s4 vs s0 is at most 1.8 % (94) and 1.9 % (158) of the combined L1 transport bound. The explicit 16-helicity sum equals the Born-first column to below $10^{-34}$. D0496 helicity 11 is identical to the H11 column. The complex regulator contour on columns 16/33/34/35 agrees to below $10^{-30}$.
* **Signed weights / direct-only vs induced.** The partition is 540 + 38 + 2 per mask, and 83 new words carry direct native terms. Direct + induced = new is checked per flavour.
* **Canonical depth.** 118 (94) and 116 (158) words individually reach $\epsilon^{-5}$, but every exact kernel has valuation ≥ −4. There are 0 $\epsilon^{-5}$ entries in every set and column. In the Born columns, 236 (94) and 232 (158) nonzero single-word $\epsilon^{-5}$ terms sum to exactly 0, so weights 0–4 suffice through $\epsilon^0$.
* **Prior T1 corners.** Each corner reduces to its own literal row only (mod $p$ at 500 GeV, paper1 and a random chart). Each agrees with the published kernels to $3.4\times10^{-38}$ and is reported, not added. No new word is an archived T1 word.

## Phase-sensitive physics check, independent of the T1 bank

The Born interference is nearly blind to the $i0$ sheet. The Born kernels are almost purely imaginary ($\|K_{\rm re}\|_1/\|K_{\rm im}\|_1\le1.1\times10^{-10}$), so conjugated masters move the interference by only $\sim10^{-12}$ relative. `sector94_158_native.py` therefore integrates the phase-carrying rows from their definitions alone. Its inputs are the pinned basis entry (checked verbatim), the chart and the Feynman $i0$. It reads no transported value. The convention is $z=q^2-m^2+i0$ per line, $d^Dk/(i\pi^{D/2})$, raw Γ.

| Row | Sector | Native method | Weights | Native − transported bank |
|---|---|---|---|---|
| 1 | 122 | massless k-bubble × on-shell massive bubble, Γ functions | 0–4 | ≤ 2.6e−26 (real) |
| 4 | 122, 124 | massless sunset, Γ functions × $(-s-i0)^{-2\epsilon}$ | 0–4 | ≤ 1e−25 |
| **14** (`sqrtG3`) | 122 | dotted k-bubble → outer triangle $\int_{\rm simplex}x_P^\epsilon(F-i0)^{-1-2\epsilon}$ | 2 (closed-form inner + 1-D mpmath), 3 (deformed contour, binary64) | w2 2.3e−21, w3 2.3e−7 |
| **16** (`sqrtG4`) | 124 | same, with $x_P$ on the other massless line | 2, 3 | w2 3.4e−21, w3 3.0e−7 |

Rows 14 and 16 are the upper-threshold rows: $F=x_3^2+(1-R^2)x_1x_3-s\,x_1x_2$, with $R^2=(t+h)^2>m_t^2$ resp. $(\bar t+h)^2$ and $s>4m_t^2$. Their weight-2 and weight-3 values have O(1) imaginary parts: −1.0748507713 + 1.0966183288 i and −3.223424 − 5.824574 i for row 14; −0.5041410305 + 0.5034064977 i and −1.477266 − 3.671792 i for row 16. Hard controls that must fail **do** fail. A conjugated bank, the native rows with $F+i0$, and a flipped root sign miss the agreement band by factors of $4\times10^{26}$, $4\times10^{26}$ and $5\times10^{13}$.

**Per-sector H11 probe.** For each mask and column $c$, the finite-order contribution carried by the natively known coefficients is $\sum_{r}\sum_j K_{c,r}[\epsilon^{-j}]\,T1_r[\epsilon^j]/\text{root}_r$, with $r\in\{1,4,14\}$ (94) or $\{4,16\}$ (158). It is evaluated with the native rows, the bank, and the conjugated bank, over the 578 new words:

| | 94 D0496 H11 | 94 D0937 H11 | 158 D0496 H11 | 158 D0937 H11 |
|---|---:|---:|---:|---:|
| native part | −91480.034 − 917591.15 i | −4951.5352 + 2600.5688 i | −39696.893 − 132934.36 i | −1551.5174 + 241.60858 i |
| native vs bank (relative) | 1.9e−9 | 5.0e−9 | 2.2e−8 | 1.7e−7 |
| change under conjugated bank | 28 % | 37 % | 119 % | 175 % |
| \|native part\| / \|full new-word H11\| | 0.56 | 1.26 | 0.28 | 0.25 |
| full new-word H11 change under conjugated bank | 11 % | 24 % | 81 % | 66 % |

In the Born columns, the same native parts move the interference by only 1e−8 to 1e−7 when conjugated. The hard checks require native vs bank ≤ 1e−4 and a conjugation change ≥ 10 % in both H11 columns of each sector.

**What was independent, exactly.** The native values of rows 1 and 4 (weights 0–4) and of rows 14/16 (weights 2–3) use no transport. They check the bank's sheet, phase, crossing to the native chart, root branch and normalisation on precisely those coefficients. The kernels $K$ (weights and rational map), the other rows of these sectors (5, 6, 15, 21, 49, 50 and 2, 3, 7, 8, 51, 52) and weight 4 of rows 14/16 are **not** independently checked by this probe. The map is tested separately by the IBP and holdout checks below. Row 4's analytic form also appears in the bank as one of its own self-checks; rows 1/4 are re-derived here in code.

## Reduction checks (all hard failures; all passed)

| Check | 94 | 158 |
|---|---|---|
| Exact integrand comparisons vs the tracked inner evaluator | 2,320 | 2,320 |
| Plan (paper1, $p=2^{61}-1$): seeds / equations / kept X,Y / masters X+Y | 10,806 / 54,030 / 3,069, 3,394 / 5+6 | 10,806 / 54,030 / 2,164, 2,202 / 4+6 |
| Pairing residuals + corners mod $p$ at 500 GeV, paper1, random chart | 0 failures | 0 failures |
| Universal denominator (44-point mod-$p$ Thiele), valuations | degree 15, −4…−2 | degree 14, −4…−2 |
| Exact map: Newton points + 7 verification points; nonzero entries; max deg | 27+7; 5,184; 13 | 25+7; 4,582; 12 |
| Alternate Laporta ordering (random chart, $p=10^9+7$), evaluated at ε = 37/211, $p=2^{60}-107$ | 5,220/5,220 | 4,640/4,640 |
| Independent two-loop IBP, 96 identities × 2 points, fresh Laporta | 0 failures, 96/96 mutations caught | same |
| Independent inner tensor reduction, 3 points | 164/164 coefficients, wrong metric rejected by 59 rules | same |

## Limitations

* **Fixed kinematics in this release.** The inner triangle is symbolic, but the outer reduction and the map are exact only at the 500 GeV rational chart. Paper1 and the random chart enter only the modular pairing/corner checks and plan discovery. No paper1 physical scalar and no exact five-invariant probe were produced in this release.
* The weight-3 native values are binary64 quadrature (≈1e−7). Their quoted allowance is 10× the difference between two quadrature levels.
* No fit-error bound is given on the binary64-fitted native numerators, as in the earlier releases. Rows 1, 4–8, 14–16 and 21 use the literal pinned basis (`sector126_rows`). Rows 1, 4, 14 and 16 are now also integrated natively at the weights listed above.

## Reproduction and cost

```sh
uv run --offline --with mpmath python -B reduction/cluster/replay_sector94_158.py "$(mktemp -d)" --workers 12 \
    [--campaign checks/native-campaign/sector94-158-yS42G3Bk/release]
```

The driver first verifies the tracked inputs and fixtures against the manifest. It then runs every stage in its own `python -B` process, checks the 10 regenerated outputs against the manifest digests and the summary against the tracked fixture, and writes `stage-seconds.json` and `replay-receipt.json`. Stage timings are in [two-loop-gg-sector94-158-timings.json](fixtures/two-loop-gg-sector94-158-timings.json).

Measured on the shared login node (384 cores, load average 325–381, 12 workers, Python 3.14.8):

| Stage | 94 | 158 |
|---|---:|---:|
| Weights (both masks, one chain: read 7.8 s, chain + 36-column elimination 8.1 s, checks 6.0 s) | 24.0 s | (shared) |
| Inner table / integrand check | 0.6 / 1.5 s | 0.7 / 1.5 s |
| Plan discovery (paper1) / alternate ordering (random chart) | 18.2 / 18.1 s | 15.9 / 19.3 s |
| Modular checks at 3 charts | 5.5 s | 3.2 s |
| ε-structure survey (44 modular probes + Thiele) | 28.9 s | 26.7 s |
| Exact map (34 / 32 exact probes + reconstruction) | 18.7 s (9.4 + 4.4 s inside) | 12.6 s (7.2 + 3.2 s inside) |
| Alternate-ordering holdout | 2.2 s | 3.0 s |
| Physical assembly, both masks (kernels 25.5 / 17.5 s, signed series 3.2 / 3.1 s, contour 2.9 / 2.2 s) | 53.6 s | (shared) |
| Two-loop IBP (2 points) | 74.1 s | 79.7 s |
| Native rows (rows 14/16 weight 3: 16.0 / 17.6 s), concurrent with the IBP | 79.7 s | (shared) |
| Native H11 probe / inner tensor / summary | 12.1 / 0.9 / 3.5 s | (shared) |
| **End to end, all checks** | **350.8 s wall (5 m 51 s, 14 m CPU)** | |

The maintainer bootstrap run (`--write-fixtures --campaign …`) took 370.5 s. It matched the campaign release byte for byte on all 10 deterministic outputs and on both IBP receipts without their timings. The verification run above then matched the manifest digests (10/10) and the tracked summary. The evidence directories are kept locally in `checks/native-campaign/sector94-158-port-fpbC/` (untracked). The prerequisite 38-row T1 transports at 500 GeV are reused, not recomputed: 1.8 + 24.1 s (s4) and 3.2 + 28.4 s (s0), per `NONPLANAR_FIVE_LINE_T1.md`.
