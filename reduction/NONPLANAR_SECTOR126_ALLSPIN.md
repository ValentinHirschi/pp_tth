# Native mask 222 (T1 sector 126) in all helicities: Born interference for n_l^1 and n_l^0

This note releases the complete two-flavour, all-helicity sector-126 contribution projected on the Born. It reproduces the local campaign `checks/native-campaign/s126-allspin-h68a8Tu3` from tracked inputs only. Three changes come out of an independent audit of that campaign:

* The full fit-sensitivity term $c(\epsilon+1)(\epsilon+2)$ is propagated.
* The weight-5 statement now separates the direct and induced classes.
* The portability, degree-evidence and mass-normalisation statements are corrected.

The H11-only predecessor is [NONPLANAR_SECTOR126.md](NONPLANAR_SECTOR126.md), which supplies the lossless regulator map. The all-helicity packets are described in [NONPLANAR_D0496_HELICITIES.md](NONPLANAR_D0496_HELICITIES.md).

> [!IMPORTANT]
> **Mask-254 feed-down is still pending.** Mask 254 is the second seven-line parent of mask 222, and it is reduced neither here nor in any earlier total. These are selected partial sums, not physical predictions.

**Scope.**

* $n_l^1$: the D0937+D0939 pair (532 mask-222 words) with colour vector (−6,−6,1).
* $n_l^0$: D0496 (533 words) with graph colour (0,0,1).
* The weight of each word is its direct native weight after the 81 eight-line rows plus its mask-223 induced weight. No other feed-down is included.
* Everything is evaluated at the archived 500 GeV event.

**Conventions.**

* The quantity is $2\,\mathrm{Re}\sum_h B_h^\dagger G M_h$ in GeV⁻², bare and unaveraged.
* One massive top, $g_s=|g_{Htt}|=1$, $\mu=m_t$.
* The loop measure is $d^Dk/(i\pi^{D/2})$ per loop, and the native phase is $-i/[(16\pi^2)^2 m_t]$.
* "exp" means the finite part after multiplying by $e^{2\gamma_E\epsilon}$.
* $m_t$ enters only through that phase. See [Top-mass normalisation](#top-mass-normalisation) for the two values used.

## Result

The table gives route A (Born projector applied before IBP) at the T1 boundary s4, with $m_t=1733/10$ GeV.

| Order | $n_l^1$ (D0937+D0939) | $n_l^0$ (D0496) |
|---:|---:|---:|
| ε⁻⁵ | 0 (exact) | 0 (exact) |
| ε⁻⁴ | +7.2377134177863e−7 | −3.7190269677466e−4 |
| ε⁻³ | +5.0250268602063e−5 | −3.1399608764500e−3 |
| ε⁻² | −4.9968567625610e−5 | +9.7388734822121e−3 |
| ε⁻¹ | −6.5116889595862e−4 | +7.8622229395010e−2 |
| ε⁰ raw | **+2.1436404721233e−3** | **−0.26986808870976** |
| ε⁰ exp | +1.3715526216154e−3 | −0.17344724218105 |

These values agree with the campaign to all printed digits. All 35 digits of every order, both boundaries, both mass normalisations and the per-helicity values are in [two-loop-gg-sector126-allspin-born.json](fixtures/two-loop-gg-sector126-allspin-born.json).

**Class split (finite raw, s4).**

| Class | $n_l^1$ | $n_l^0$ |
|---|---:|---:|
| Induced | +2.2626522918e−3 | −0.27692441351 |
| Direct | −1.1901181966e−4 | +7.0563247982e−3 |

The direct and induced parts add exactly, at the level of the exact coefficients.

## Adding to existing totals

The S126 label set is disjoint from every earlier label set; see [Independent checks](#independent-checks). The earlier totals are therefore added as complex Born series and converted once, at both T1 boundaries.

Each earlier physical value stored in the repository is first reproduced from its complex series with the binary64 $m_t$. The reproduction agrees to ≤ 4.6e−36.

| Earlier total (tracked) | Flavour | Earlier, finite raw / exp | + S126 all-spin, finite raw | + S126 all-spin, finite exp |
|---|---|---:|---:|---:|
| Selection: direct 3/4-line, twelve five-line T1, complete five-to-four chain (`sector149-dotted-born`, `d0496-all-helicity-born`) | $n_l^1$ | +1.48708112403e−3 / +4.75219944379e−3 | **+3.63072159615e−3** | **+6.12375206540e−3** |
| | $n_l^0$ | +0.309876815972 / +0.190379201735 | **+4.00087272627e−2** | **+1.69319595538e−2** |
| Five-line cumulative including sector 213 (`sector213-cumulative`) | $n_l^1$ | +3.24470681044e−4 / +4.10049261622e−3 | **+2.46811115317e−3** | **+5.47204523783e−3** |
| | $n_l^0$ | +0.299634934770 / +0.179724520343 | **+2.97668460599e−2** | **+6.27727816186e−3** |

* **Boundaries.** The s4 and s0 paths agree to all printed digits; their differences are in the fixture.
* **Normalisation.** The values above use the binary64 $m_t$, the same one the tracked earlier totals use.
* The table uses the two priors named in its first column. A separate sum also includes five-line sectors 87, 94, 151 and 158 and checks their integrals for overlap. [Five-sector cumulative and ledger](https://lvwerra-physics-board.hf.space/#msg/187)

### Top-mass normalisation

The phase is evaluated with one of two masses:

* **decimal** $m_t = 1733/10$ GeV, used by the campaign.
* **binary64** $m_t = 3048725841497293/17592186044416 = 173.3000000000000113687$ GeV, the nearest double, used by every tracked cumulative fixture (`mt = 173.3` as a Python float).

The two differ by a relative 6.56e−17. Every result scales exactly as $1/m_t$, and the check holds to 3e−35 in `checks.json`.

| Finite raw, s4 | $n_l^1$ | $n_l^0$ |
|---|---:|---:|
| S126 alone, decimal | +2.143640472123317015e−3 | −0.2698680887097595194420 |
| S126 alone, binary64 | +2.143640472123316874e−3 | −0.2698680887097595017383 |
| Five-line cumulative + S126, both binary64 | +2.468111153167406930e−3 | +2.976684605985893192e−2 |
| Same, earlier binary64 + S126 decimal (campaign-style mix) | +2.468111153167407070e−3 | +2.976684605985891422e−2 |

The born fixture lists every total under both normalisations and also in the mixed form, at s4 and s0. The mixed form shifts the $n_l^0$ total by 1.8e−17. That is far below every other uncertainty, but the fixtures keep the labels explicit.

## Error budget (finite part, GeV⁻², s4, $m_t = 1733/10$)

### Fit: upstream numerator fits

These terms measure how sensitive the result is to the upstream fit. They are signed shifts of the central value, not bounds.

| Column | $n_l^0$ raw | $n_l^0$ exp |
|---|---:|---:|
| **Full $P-L(6,8)=c(\epsilon+1)(\epsilon+2)$** | **−8.71244e−13** | **+7.59858e−12** |
| Linear part only, $2c+3c\epsilon$ (the packed column; earlier campaign probe) | −1.45364e−12 | +7.18158e−12 |
| Quadratic part $c\epsilon^2$ | +5.82394e−13 | +4.16997e−13 |
| Alternative fit $L(6,7)-L(6,8)=c(1+\epsilon)/2$ | −1.03463e−12 | +9.79785e−13 |
| Alternative fit $L(7,8)-L(6,8)=-c(1+\epsilon/2)$ | +3.41169e−12 | −3.28349e−13 |
| Route C (Cartesian-level projection) − route A | +6.23579e−16 | +3.21784e−16 |
| Projected colour components that vanish exactly (fit noise) | +1.12939e−16 | +7.12486e−17 |

* **The full term and the alternatives.** The full term and the alternatives reproduce the independent audit values (−8.71244445e−13 raw, +7.598575769e−12 exp) to 5e−11 relative. The central value is unchanged, because it uses the native affine fit $L(6,8)$.
* **The earlier campaign figure.** The campaign quoted only the linear part, 1.45e−12 raw. That overstates the raw sensitivity by 67% and understates the exp sensitivity by 6%. The largest single alternative is $L(7,8)$ at the raw level (3.4e−12).
* **$n_l^1$.** The pair packet carries no quadratic-order column, so no $c$-type sensitivity can be formed for $n_l^1$. The one measurement is the orientation fit: pair − 2·D0937 gives −1.096e−13 raw and −7.19e−14 exp. An error common to both orientation fits remains unmeasured.

### Transport: T1 canonical rows

| | $n_l^1$ | $n_l^0$ |
|---|---:|---:|
| Propagated canonical bound | 5.0e−26 | 9.2e−25 |
| \|s4 − s0\| raw | 3.5e−31 | 7.7e−30 (7.726e−30) |

Both transports share the published differential equation, the boundary constants and the alphabet. Their agreement therefore tests the transport and the sheet bookkeeping, not T1 itself.

### Arithmetic and normalisation

* **Exact pieces.** The weights $W(\epsilon)$ (exact ordinary IBP, no fit), the map $b(\epsilon)$, every $C_{c,r}(\epsilon)$ and the weight-5 test.
* **Numerical pieces.** The contraction with T1 runs with 80 digits.
* **Mass label.** The decimal/binary64 difference of the mass is a relative 6.6e−17.
* **The tracked H11 release.** [NONPLANAR_SECTOR126.md](NONPLANAR_SECTOR126.md) used binary64 ledger weights. Its finite H11 values differ from the exact weights by 3.9e−12 (D0937) and 1.8e−10 (D0496), in top-mass units. The exact rounding shift accounts for this difference to 3e−65 and 8e−63.

## Method

1. **Weights.** `sector126_allspin.py weights` reduces the three tracked all-helicity packets through the identical exact chain used for the H11 ledgers: the 81 eight-line rows, then the mask-223 triangle IBP. Mask-222 labels are retained; mask 254 and the other open sectors are dropped. The induced-only weights repeat the chain with the native mask-222 entries removed. The weights are written as exact Laurent series through ε⁶ (`weights.json.gz`, 42.6 MB, pinned by digest).
2. **Map.** $b_{w,r}(\epsilon)=N/(d\,D)$ comes from the tracked, regenerable 500 GeV map of the sector-126 release. It is regenerated byte-identically, or digest-checked when it is passed in.
3. **Coefficients and Born.** `born` forms $C_{c,r}(\epsilon)=\sum_w W_{c,w}b_{w,r}$ exactly. It then contracts with the transported T1 rows (weights 0–4) and applies the projectors and phase.

## Independent checks

The release checks are in [two-loop-gg-sector126-allspin-checks.json](fixtures/two-loop-gg-sector126-allspin-checks.json), and the remaining checks are inside the born fixture.

**Packets and anchors**

* D0937 H11 = (pair − difference)/2 and D0496 H11 are **exactly equal** to the archived native numerators.
* The D0496 projector equals −1/6 times the pair projector at every helicity.
* The exact H11 weights round to the tracked binary64 ledgers. The maximum scaled difference is 2.2e−16, and 6,590/9,276 and 6,609/9,290 components give the identical double.

**Explicit 16-helicity vs projection first**

* At the weight level, 17,614 and 17,650 exact integer coefficient identities hold on the mask-222 weights.
* At the coefficient level, $\sum_h P_h C_{h,r}^{(a)} = C_{A,r}^{(a)}$ holds exactly for all 28 rows × 8 orders per flavour.
* After integration, route A and route B (the explicit helicity sum) agree to 6.0e−81 and 5.0e−81 scaled.
* An independent word-by-word assembly agrees to 1.0e−79 and 7.2e−80.
* Pair H11 = D0937 H11 + D0939 H11 exactly in C.

**Raw Cartesian definition vs the c² confusion**

* The interpolation algebra is verified in exact rationals at $D_s=4-2\epsilon=6,7,8$: $P-L(6,8)=c(\epsilon+1)(\epsilon+2)$, the native bound $(a,b,c)\to(a-2c,\,b-3c)$, and both alternatives.
* In the packet, the ε⁰ part of the shift column is exactly $2c'$, and the ε¹ part is $\mathrm{fl}(3c')$, within at most 1.4e−21 absolute. $(2+3\epsilon)c'$ reproduces the packed column to 5e−17.
* The tracked raw-Cartesian controls of the D0496 release hold:
  * $c$ placed at ε⁰ converts to exactly half the $2c$ column.
  * $c$ placed at ε² comes back from the native bound as exactly $-(2c,3c)$.
* Five mutations change the finite value by between 4e−13 and 2.9e−12, and all are detected:
  * dropping $c\epsilon^2$ (the campaign's linear-only probe)
  * $c\epsilon$ instead of $c\epsilon^2$
  * $-c\epsilon^2$
  * $2c\epsilon^2$ (the ε⁰ coefficient $2c$ read as $c$)
  * $c\epsilon^3$

**Disjointness from earlier totals, including mask 254**

* All labels have mask 222.
* There is zero overlap with the earlier chain pivots, the 2,364 five-to-four daughters, the twelve five-line T1 words, the direct three- and four-line words and sector 213 (mask 213).
* The 457 mask-222 daughters that the earlier chain drops are exactly the induced daughters supplied here.
* The seven-line parents of 222 are exactly {223, 254}.
* No label has mask 254, and no mask-254 word is a pivot of the earlier chain. 390 ($n_l^1$) and 394 ($n_l^0$) mask-254 words stay open, so their later feed-down cannot double count.

The subsequent parent reduction gives the mask-254 contribution to T1[80] and T1[81] at this event. Its 693 grouped daughter words include 150 labels in each earlier flavour inventory. The two source paths carry distinct weights. Within the new feed, the 150 shared-label words and 543 additional labels cancel a T1[80] weight-five obstruction. [Native mask 254 feeding mask 222](sector254_feed/README.md)

**Weight 5: direct trivial, induced non-trivial**

* **No weight-5 coefficient anywhere.** No coefficient $C^{(a\le-5)}$ is nonzero in any column, for the total, the direct class or the induced class.
* **Direct class: trivial.** Every direct weight starts at ε⁰, and $b$ starts at ε⁻⁴. The direct class therefore cannot produce ε⁻⁵ at all, so its vanishing is a valuation statement, not a cancellation. Also $W^{(-1)}_{\text{total}}=W^{(-1)}_{\text{induced}}$ for every word and column.
* **Induced class: a real cancellation.** In every column (20 for $n_l^1$, 21 for $n_l^0$), exactly 90 words have nonzero $W^{(-1)}b^{(-4)}$, and all 90 are induced-only daughters. In route A, 40 to 90 such terms enter each of rows 37, 45, 47, 49, 51, 80 and 81. The individual terms reach 870 ($n_l^1$) and 3.7e4 ($n_l^0$), and they cancel exactly.
* **The 30 triples.** The 90 words split into the same 30 triples $\{p+e_3, p+e_4, p+e_5\}$ in every column. The parents are (1,1,1)×12 and (1,1,2)×18. In each triple $W^{(-1)}[p+e_i]=p_i\,\omega_p$ exactly, and $\sum_i p_i b^{(-4)}[p+e_i,r]=0$ for every row. 390 triple-row ε⁻³ sums do not vanish.
* **Exhaustive search.** The search in route A finds no vanishing single word, no vanishing pair and exactly these 30 triples.

**Roots and charts.** Flipping each of the nine square-root sheets, including the negative-radicand sheets √C1 and √D5, changes the finite result by between 0.29% and 1300%, and every flip is detected. A paper1 T1 bank on the 500 GeV map is refused.

**Negative controls (all detected)**

* A 2⁻⁶⁰ change of one ε⁻¹ weight, or dropping one open word, leaves weight-5 coefficients. Dropping that word's whole triple still cancels.
* An ε⁻² weight is refused.
* An injected mask-254 word has no map entry and is refused.
* The pair colour on D0496 multiplies the projector by exactly −6.
* Reversed helicity projectors miss route A by 1.38 ($n_l^1$) and 0.045 ($n_l^0$), relative.
* D0939 H11 used against the D0937 ledger fails at 2.7e−7.

### Degree evidence and its scope

The map's ε-reconstruction is exact interpolation (16 Newton points) checked exactly at 7 further rational points. No a-priori degree bound for the numerator or for the universal denominator has been derived.

`degree` replays the recorded Laporta plan at 4 uniformly random ε in $\mathbb F_p$ for two fresh primes, $2^{63}-25$ and $2^{61}-31$. It compares all 533 × 28 entries of the stored map with the replay: 119,392 comparisons, 0 mismatches and 0 pairing failures. A unit change of one top numerator coefficient is caught at every point. Earlier primes ($2^{62}-57$, $2^{60}-93$ in the campaign; $2^{59}-55$, $2^{58}-27$ in the audit, which also covered paper1) gave the same result.

This is evidence, not a proof:

* Without a degree bound, no failure probability is quoted. The campaign's "≈ 1e−16 per point" assumed such a bound and is withdrawn.
* The test covers the 500 GeV chart only, the only chart that enters this result.
* It does not test the plan itself.
* Nothing is claimed for generic kinematics.
* The 30-triple identity is verified exactly at 500 GeV here, and at 500 GeV and paper1 in the H11 release. It is not proven in general.

## Reproduction

```sh
reduction/cluster/replay_sector126_allspin.sh OUTDIR [WORKERS=16] [MAP_500]
```

The end-user command reads only tracked inputs. Those are pinned by SHA-256 in [two-loop-gg-sector126-allspin-manifest.json](fixtures/two-loop-gg-sector126-allspin-manifest.json): 22 data files, the 500 GeV map digest and the regenerated weights digest.

The command uses no pickle, campaign directory, native solve, Cargo build, cluster or network. Every deterministic output is compared byte for byte with its fixture.

The replay took 375 s in the working tree and 398 s in a clean `git archive HEAD` tree with the release files added, at load average 470–770 for the clean run. Both regenerated the map with its pinned digest and reproduced all four fixtures byte for byte.

**Requirements.**

* Python ≥ 3.10.
* `uv` with an mpmath wheel in its offline cache (`uv run --no-project --offline --with mpmath`). The underlying sector-126 map stage is standard library only.
* Tested on CPython 3.14.10 with mpmath 1.4.1 on one Linux host. Byte identity of the 35-digit decimal strings across other mpmath versions is not guaranteed; the exact parts (weights, map, C) do not depend on it.
* About 95 MB in OUTDIR: map 55 MB and weights 43 MB.
* Peak memory was not measured.

**Measured cost.** The measurements come from a full replay with 16 workers on a 384-core host at load average 390–530. Wall times are therefore inflated; they are in [two-loop-gg-sector126-allspin-timings.json](fixtures/two-loop-gg-sector126-allspin-timings.json).

| Stage | Wall (s) | Detail |
|---|---:|---|
| inputs | 0.6 | 22 digests |
| map | 64.2 | Exact fixed-chart reconstruction: 23 rational probe points in 37.2 s wall (16 workers), plus 11.6 s Newton reconstruction |
| weights | 66.2 | Packet decode 20.2, column build 13.2. Exact chain + elimination (all columns + induced-only rerun): 2.8 / 2.9 per flavour. Exact Laurent expansion: 5.8 / 6.3 |
| born | 195.1 | Exact C for all columns: 79.6 ($n_l^1$), 84.8 ($n_l^0$). Class split and exact identities: 5.0–5.2. T1 contraction of all columns: 0.5–0.6. Route B, word route and H11 anchor: 4.3–4.5. Nine root flips: 0.2 |
| checks | 28.1 | Supports and chains, triples, fit algebra, controls |
| degree | 18.0 | 2 primes × 4 random points |
| **end to end** | **375.3** | |

**Cost of one point.**

| Kind of point | Median (s) | Integrands | Plan replay | Span solve |
|---|---:|---:|---:|---:|
| Rational fixed point (exact $\mathbb Q$ at the 500 GeV chart, one rational ε, one core) | 18.4 | 2.2 | 13.8 | 2.4 |
| Generic point (modular, random ε in $\mathbb F_p$) | 5.0–5.8 | 1.0–1.2 | 3.3–3.8 | 0.64–0.67 |

**Where the time goes.**

* Fit: the native numerator fits are archived upstream and are not rerun. Their cost is in the D0496 release.
* Transport: the T1 transport is a tracked input. Contracting with it costs 0.5 s.
* Errors: all error columns come out of the same exact C pass at no extra reduction.

## Files

| File | Role |
|---|---|
| `reduction/cluster/sector126_allspin.py` | `weights`, `born`, `checks`, `degree`, `inputs`, `manifest` |
| `reduction/cluster/replay_sector126_allspin.sh` | End-to-end replay with per-stage timings |
| `reduction/fixtures/two-loop-gg-sector126-allspin-weights-receipt.json` | Supports, counts, anchors and projector checks of the weights stage |
| `reduction/fixtures/two-loop-gg-sector126-allspin-born.json` | Laurent series, class split, fit family, route C and noise, orientation, per helicity, cumulative sums (both $m_t$, both boundaries) |
| `reduction/fixtures/two-loop-gg-sector126-allspin-checks.json` | Disjointness, weight-5 structure, fit algebra, ledger anchors, negative controls |
| `reduction/fixtures/two-loop-gg-sector126-allspin-degree.json` | Modular identity test |
| `reduction/fixtures/two-loop-gg-sector126-allspin-manifest.json` | Compact SHA-256 manifest |
| `reduction/fixtures/two-loop-gg-sector126-allspin-timings.json` | Measured timings (not compared) |

## Limitations

* Mask-254 feed-down is pending. The other mask-223 daughters are not part of this result: masks 95, 159 and 221 are already in the earlier chain, and mask 215 is open. $n_l^2$ and other graphs are not included.
* The fit sensitivities are empirical shifts of single fits, not bounds on a bias common to all fits. For $n_l^1$ no quadratic-order column exists.
* T1 is a shared input. The s4/s0 agreement is not an independent check of it.
* The ε-reconstruction of the map has no proven degree bound, and the denominator was fitted at 500 GeV only.
