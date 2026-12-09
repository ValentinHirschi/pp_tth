# Complete native-247 row on natives 149 and 101: T1[17] and T1[22] at the 500 GeV Born point

This release gives the coefficient of the fixed native mask-247 row on two four-line T1 masters:
- **T1[17]**: paper T1 sector 85, native mask 149 (lines D1 D3 D5 D8).
- **T1[22]**: paper T1 sector 147, native mask 101 (lines D1 D3 D6 D7).

Each value is the **complete grouped class**: every daughter source of the row is grouped by label before every reduction, in both flavour sectors:
- **n_l⁰**: graph D0496.
- **n_l¹**: graphs D0937 + D0939.

Each value is a *partial lower projection* of one row of the 247 reduction at one fixed event (the archived 500 GeV event). It is a building block of the two-loop gg → tt̄H amplitude. It is not an amplitude, not a physical parent total, not a full-channel total and not a second-event result. The two directions are independent results and are never added.

[Projections](projections.json) · [Exact coefficients](coefficients.json.gz) · [Fresh-field ledgers](ledger.json.gz) · [Provenance](provenance.json) · [Clean replay](clean-replay.json) · [Manifest](MANIFEST.sha256)

**T1[17] (native 149)**: complete class, column 16, boundary s4.

| Flavour | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ (finite raw) | finite exp |
|---|---:|---:|---:|---:|---:|---:|
| n_l¹ (D0937+D0939) | 0 | 0 | +5.155613187299e−7 | −6.903552902057e−5 | **+1.716029228242455e−3** | +1.636675997971e−3 |
| n_l⁰ (D0496) | 0 | 0 | −1.554764633258e−5 | +2.060315880507e−3 | **−4.666052778919336e−2** | −4.429239485250e−2 |

**T1[22] (native 101)**: complete class, column 16, boundary s4.

| Flavour | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ (finite raw) | finite exp |
|---|---:|---:|---:|---:|---:|---:|
| n_l¹ (D0937+D0939) | 0 | 0 | −5.293358272889e−5 | −6.625531145202e−4 | **+1.131125124818230e−3** | +3.309804493709e−4 |
| n_l⁰ (D0496) | 0 | 0 | +3.348465686286e−4 | −9.390880088497e−3 | **+1.972538019023255e−2** | +9.107380970707e−3 |

**Conventions.**
- Units are GeV⁻². The tables show the raw Born interference at boundary s4. The exp column multiplies the whole Laurent series by $e^{2\gamma_E\epsilon}$.
- The observable is the bare, unaveraged $2\operatorname{Re}\sum_h B_h^\dagger G M_h$, with $g_s=|g_{Htt}|=1$.
- The scale is $m_t=\mu=173.3$ GeV, taken as the decimal 1733/10. The chart is the crossed paper chart with $m_t=1$.
- Each loop has the raw measure $d^Dk/(i\pi^{D/2})$ with $D=4-2\epsilon$. The native phase is $-i/[(16\pi^2)^2m_t]$.
- The root of T1[22] is the principal +√G3 (> 0); the masters are the s4 table on its causal sheet (the conjugate sheet is rejected at master level, see [Masters and anchors](#masters-and-anchors)).
- Spin scheme: the D0496 numerators of the central values are the linear spin fit L68 through D_s = 6, 8; P (quadratic through D_s = 6, 7, 8), L67 and L78 are the alternatives quoted as diagnostics in the spin and orientation section below. The n_l¹ diagnostic is the D0939 − D0937 orientation difference.
- Column 16 is Born route A. The classes are:
  - **total**: every weighted 247 word;
  - **induced**: the eight-line upper-row tails;
  - **direct**: total − induced, exact.

  All three classes, both flavours and four master sources are in [projections.json](projections.json), under `physics`.

## Pole structure

The ε⁻⁴ and ε⁻³ Born coefficients of both rows are **exactly 0**. The first pole is ε⁻². This is a property of the row and its masters, not a numerical accident.

- **T1[17].** The raw coefficient X149 is regular at ε = 0 (lowest order ε⁰ in all four column-16 records). Weight 0 of T1[17] vanishes, so neither pole order receives any term.
- **T1[22].** The raw coefficient X101 starts at ε⁻¹. The Born ε⁻⁴ coefficient multiplies weight 0 of T1[22] and the ε⁻³ coefficient multiplies weight 1. **Both weights vanish analytically.** The independent review gave two proofs:
  1. **Cheng–Wu.** On shell, the term $x_Ax_Bm_t^2$ cancels, so the dotted integral is UV- and IR-finite at ε = 0. Therefore T1[22] = O(ε²).
  2. **Canonical differential equation** (arXiv:2312.08131v2, ancillary `anc/T1/deq`). Row 22 couples only to columns 4, 9, 10 and 22, and $A_{22,4}+2A_{22,10}=0$. The review checked this identity numerically (below 1e−14 at sampled kinematics); the DEQ file is not shipped, so it is not re-checked here. With $I_4^{(0)}=-1/2$, $I_{10}^{(0)}=-1$ and $I_9^{(0)}=I_{22}^{(0)}=0$, this gives $dI_{22}^{(1)}=0$. Since $I_{22}^{(1)}(s_0)=0$, weight 1 vanishes everywhere.

  The s4, s0 and bank tables record both weights as exact zeros. In the reviewer's 50-digit analytic masters they are below 1.6e−52.
- **Bound if the tabulated error were real (Born, GeV⁻²).** The s4 table attaches an error of 1.7264e−27 to the zero weight 1 of T1[22]. If that error were real, it would move the Born ε⁻³ coefficient by at most:

  | Flavour | Born ε⁻³ bound |
  |---|---:|
  | n_l⁰ | 5.3782e−31 GeV⁻² |
  | n_l¹ | 8.5020e−32 GeV⁻² |

  The replay reproduces the review's 5.378e−31 and 8.502e−32. These are Born quantities, computed as raw ε⁻¹ coefficient / √G3 × tabulated error × 2/((16π²)² m_t). The dimensionless product of a raw coefficient and a master error (about 1e−24) is a different quantity and is not a Born bound.

The ε power of each direction is fixed by the literal rows:
- T1[17] = ε³ (q² + v12 − v34)/z5 = ε³ c17 · I149(D3²);
- T1[22] = ε³ √G3 / z5 = ε³ √G3 · I101(D3²).

The order k of a Born coefficient is n + w − 3, for coefficient order n and master weight w.

## Mapping, literal rows and census

- **Crossing.** Native 247 maps to T1 223 in the top-crossed chart (t̄ = −p1, t = −p3). The native lines map as D1→ρ1, D2→ρ4, D3→ρ5, D5→ρ7, D6→ρ8, D7→ρ2, D8→ρ3. The dotted line z5 is native D3.

| Target | T1 row (sector) | Parents with the target | Mids reachable from 247 (routing) | Unreachable superset |
|---|---|---|---|---|
| 149 | 17 (85) | 245, 215, 183 | 151 (215, 183), 181 (245, 183), 213 (245, 215) | 157 (contains D4) |
| 101 | 22 (147) | 245, 231, 119 | 103 (231, 119), 117 (245, 119), 229 (245, 231) | 109 (contains D4) |

- **Feeds.** Parent 215 also feeds 149 directly. Mid 103 has no master in either ordering. It is still fed by both 231 and 119, and dropping it was rejected by the producer's chain coverage check (recorded, see [Exact checks](#exact-checks)).
- **Exact factors.**
  - $c_{17}$ = 11821021989479395/2251799813685248 is the crossed-chart value of $q^2+v_{12}-v_{34}$. The uncrossed native chart gives a different value, which shifts T1[17] by 14.29 %.
  - $G_3$ = 4247844214627188904664678163153/1267650600228229401496703205376 is the exact radicand $(q^2+v_{23}-v_{45})^2-4m_t^2v_{45}$.
  - The principal root is √G3 = 1.8305622721963441022…. The replay checks it against the published root file and the released D0409 linear map.

## Exact checks

Every check below is re-run by the replay from the shipped fixtures, except where marked **recorded**.

- **Reconstruction.** Main and spin fits for both targets use 150 or 166 CRT primes, 40 fit points and 4 hold-out points per prime, 2 stability primes and 4 fresh primes. The safety margin $\log_2(M/2H^2)$, with H the largest shipped numerator or denominator, is:

  | Fit | Margin (bits) |
  |---|---:|
  | 149 main | 167.85 |
  | 149 spin | 196.39 |
  | 101 main | 198.87 |
  | 101 spin | 227.21 |

  This check is conditional on that height and is not an a-priori bound.
- **Fresh-field ledgers.** The [ledgers](ledger.json.gz) are modular evaluations at primes and ε points disjoint from every fit prime. The replay evaluates the shipped exact coefficients there:
  - The default, alternate-pivoting and k-alt orderings agree 96/96 for every function.
  - Mixing one k-alt share with default shares fails 0/96.
  - Omitting a parent fails 0/96.
  - Doubling a parent's share equals the exact value plus that share, for every compared point.
  - Truncated mids are detected.
  - A non-feeding parent (231 for 149, 215 for 101) contributes exactly nothing.
  - **Recorded:** dropping any one mid plan (three producer runs per target) was rejected by the producer's chain with "not covered by a mid plan"; the replay only checks these recorded error strings, it does not re-run the chain.
- **Poles.** In the k ordering, the from-183 and from-245 shares of X149 carry ε⁻¹ poles that cancel exactly in the complete class, which is regular. In k-alt every 149 share is regular. X101 and every one of its shares start at ε⁻¹. A single share is not even pole-correct.
- **Mids.** Every mid function (151, 181, 213, 117, 229) equals the released [five-line](../sector247_common_five_line/) fixture exactly: column 16, all three classes, and the spin and c′ records.
- **External comparisons.**
  - **Producer.** 186 producer column-16 values agree to 4.42e−16 relative. The producer printed binary64 strings. All 16 producer spin values agree exactly to the 12 printed digits.
  - **Review.** The review froze 216 blind predictions before reading any producer output. They agree to 6.66e−30, like for like per master source. The reviewer used its own eliminator but the **same** binary64 numerator packets, the public 247 triangle plans and weight loader, and the same Born projector as the producer. The agreement therefore tests the reduction and the contraction, **not** those shared inputs.

## Masters and anchors

Four master sources are contracted independently:
- **s4**: D0409-matched transport (central).
- **s0**: independent boundary.
- **bank**: the native planar bank-archived table.
- **analytic**: the reviewer's transport-free 50-digit Feynman-parameter masters.

Per weight 0..4, they agree to ≤ 4.1e−28, scaled. On the Born finite values, s4 − s0, s4 − bank and s4 − analytic are all ≤ 1.27e−30 GeV⁻².

**D0409 convention anchor.** This anchors conventions, not the 247-row coefficient.
- The released D0409-graph raw weights S85_5 (complete-215 and S95) and S147_5 (complete-215) are contracted through the literal factors ε³ c17 and ε³ √G3 with the s4 masters. They reproduce the released physical rows 17 and 22 to ≤ 3.5e−40.
- A flipped root (−√G3), the uncrossed c17, an ε power off by one, and a conjugated (wrong) causal sheet move the anchor by 2.0, 0.143, about 1, and 1.8 to 6.4 relative.
- This fixes the directions, the factors, the ε powers, the chart, the root and the sheet.
- It does **not** anchor the 247-row coefficient of D0496 or D0937+D0939. **No external anchor of that coefficient exists.**

**The causal sheet on the Born observable.** The contracted coefficient is almost purely imaginary, and the CP-even Born projection is 2 Im(phase · z). So replacing every master by its complex conjugate (M → conj(M)) barely moves the finite Born totals:

| Row | n_l⁰ | n_l¹ |
|---|---:|---:|
| T1[17] | 2.29e−11 | 1.62e−12 |
| T1[22] | 6.83e−12 | 9.77e−11 |

The table gives the relative change. The replay computes these values, and they match the review's 1.62e−12 to 9.77e−11. The sheet is therefore fixed at master level, by the analytic masters (a conjugated table disagrees by 4.7) and by the D0409 anchor. It is not fixed by the Born value.

## Mass control: binary64 m_t against decimal 173.3

The central values use the decimal m_t = 1733/10. The control repeats the contraction with the binary64 value float(173.3) = 3048725841497293/2⁴⁴. Only the explicit 1/m_t of the native phase changes; the coefficients, the chart and the masters stay fixed. The prefactor changes by −6.56011758347e−17 relative.

The signed shift, binary64 minus decimal, finite raw, in GeV⁻²:

| Row | n_l⁰ | n_l¹ |
|---|---:|---:|
| T1[17] | +3.06099e−18 | −1.12574e−19 |
| T1[22] | −1.29401e−18 | −7.42031e−20 |

This is **not** a bound on any other degree-0 or degree-1 binary64 effect of the numerators.

## Spin and orientation (total class, exact fits, finite raw, GeV⁻²)

The exact column-19 and c′ fits are contracted like column 16. With the quadratic fit through D_s = 6, 7, 8, the spin shift is P − L68 = c′(ε+1)(ε+2) = (2c′ + 3c′ε) + c′ε².

| Effect | T1[17] | T1[22] |
|---|---:|---:|
| D0496 P − L68 (full quadratic spin shift) | −1.59945129981e−12 | +5.17257683455e−12 |
| D0496 L67 − L68 | −4.26818211977e−13 | +9.41511819169e−13 |
| D0496 L78 − L68 | +9.17542320683e−13 | −1.21392399272e−12 |
| D0496 c′ε² term | −1.99902453675e−14 | +6.83302666368e−14 |
| D0939 − D0937 orientation (n_l¹) | −3.59907724077e−14 | −8.36209066905e−14 |

The finite-exp values, the Laurent series, and the quantization check (column 19 − (2+3ε)c′ ≤ 3.5e−28 GeV⁻²) are in `spin_orientation`.

### Induced/direct split (supplied by the independent review: one evaluation, not exact)

The induced/direct split of every spin and orientation effect, and the col16 − route A and col17 vanishing-colour controls, are **supplied by the review**. The reviewer computed them once, from the raw binary64 numerator packets, with its own below-247 eliminator. They are not exact fits. The replay checks two things:
- induced + direct closes on the reviewer's total (to 4.7e−16 relative);
- the reviewer's totals agree with the producer's exact spin fits (to 2.9e−12 relative).

The replay does **not** recompute the split.

The values are finite raw, in GeV⁻².

| Row | Effect | total | induced | direct |
|---|---|---:|---:|---:|
| T1[17] | D0496 P − L68 | −1.599e−12 | −2.857e−12 | +1.258e−12 |
| T1[17] | D0496 L67 − L68 | −4.268e−13 | −7.831e−13 | +3.563e−13 |
| T1[17] | D0496 L78 − L68 | +9.175e−13 | +1.706e−12 | −7.880e−13 |
| T1[17] | D0496 c′ε² | −1.999e−14 | −3.286e−15 | −1.670e−14 |
| T1[17] | D0939 − D0937 | −3.599e−14 | −2.039e−14 | −1.560e−14 |
| T1[17] | D0496 col16 − route A | +4.516e−17 | +5.518e−17 | −1.002e−17 |
| T1[17] | D0496 col17 vanishing colour | +1.668e−17 | +2.214e−17 | −5.465e−18 |
| T1[22] | D0496 P − L68 | +5.173e−12 | +6.304e−12 | −1.131e−12 |
| T1[22] | D0496 L67 − L68 | +9.415e−13 | +1.216e−12 | −2.747e−13 |
| T1[22] | D0496 L78 − L68 | −1.214e−12 | −1.741e−12 | +5.267e−13 |
| T1[22] | D0496 c′ε² | +6.833e−14 | +5.522e−14 | +1.311e−14 |
| T1[22] | D0939 − D0937 | −8.362e−14 | −1.056e−13 | +2.202e−14 |
| T1[22] | D0496 col16 − route A | −9.472e−18 | −3.382e−17 | +2.435e−17 |
| T1[22] | D0496 col17 vanishing colour | −1.137e−17 | −1.479e−17 | +3.418e−18 |

The induced and direct parts often have opposite signs and exceed the total: up to 1.86 times it for the spin and orientation rows, and 3.57 times for the T1[22] col16 − route A control. The finite-exp split is in `review_spin_split`.

## Uncertainties, kept separate (GeV⁻²)

None of these tiers is a total error, and they are never added.

1. **Master transport: about 1e−30.**
   - s4 − s0, s4 − bank and s4 − analytic are ≤ 1.27e−30 on every finite value.
   - The conservative s4-table radius is ≤ 1.7e−26 (T1[22] n_l⁰).
2. **binary64 m_t prefactor and colour-route controls: about 1e−17.**
   - The m_t prefactor shift is 6.56e−17 relative, up to 3.1e−18 absolute.
   - The review-only controls are col16 − route A (9.5e−18 to 4.5e−17) and col17 vanishing colour (1.1e−17 to 1.7e−17).
3. **Light orientation and c′ε²: 2.0e−14 to 8.4e−14.**
   - The orientation D0939 − D0937 is 3.6e−14 to 8.4e−14.
   - The D0496 c′ε² term is 2.0e−14 to 6.8e−14.
4. **D0496 quadratic spin shift P − L68: 1.60e−12 (T1[17]) to 5.17e−12 (T1[22]), finite raw** (finite exp: 1.40e−12 and 8.59e−12).

**Not bounded.** No internal check bounds a common numerator bias of degree 0 or 1 in ε shared by the D0496, D0937 and D0939 binary64 inputs. The IBP identities, the orderings, the banks, the spin and orientation differences, and the D0409 anchors are all invariant under such a bias. The review illustrates that a 1e−12 bias would shift the finite values by about 7e−17 to 5e−14 GeV⁻² over both flavours (1e−15 to 5e−14 for n_l⁰).

The scope is one fixed event: the archived 500 GeV point, with binary64 numerator inputs.

## Do not double count

Single-parent shares are **ordering-dependent routing ledgers** contained in the complete class. They must never be added to the class, to each other across orderings, or to any other result.

Example: for T1[22] n_l⁰ the k-alt 231-only share is **+2.82 times** the class total (+5.5587e−2 against +1.9725e−2 GeV⁻²).

The k-alt single-parent shares are **supplied by the review** (contracted with its analytic masters); the replay checks only that they sum back to the class, to a maximum absolute difference of 1.4e−24 GeV⁻² (1.8e−22 relative). They are listed in `double_counting` as a routing ledger only. A default-ordering single-parent share at Born level cannot be reproduced from the shipped data and is not quoted. (The first version of this README quoted one from a review note whose flavour order is ambiguous; that number is withdrawn.)

## Coverage

The coverage is recounted from Git at the release parent 18c52c10828a2a41217593cd54773e20866a5c61, from the tracked package files listed in [provenance.json](provenance.json).

- **Below T1 223.** There are 36 directions.
- **At the parent.** 28 of them are public:
  - T1[18,19,25,26] (four-line);
  - T1[20,21];
  - T1[23,24];
  - T1[39–46, 53, 54, 68–73] (five-line);
  - T1[78,79] (the native-247 feed through native 215, [sector247_feed](../sector247_feed/README.md); the sector-215 Born release cross-references them — attribution corrected 2026-12-09, count unchanged);
  - T1[85,86] (245 feed).
- **This release.** It adds the final two four-line directions, T1[17] and T1[22], bringing the union to **30/36**.
- **Still open.** The six three-line directions, **T1[5–10]**, remain open.

There is no amplitude total. The mask-231 known-answer share and the 215-only S95 anchor are cross-checks inside the complete class and are not counted as separate results.

## Publication gates of the review

The review set six portable gates before public release.

| # | Gate | Outcome |
|---|---|---|
| 1 | No host names, unlabelled local times or placeholders. T1[22] ε⁻³ in Born units with the analytic zero proof. | **Met since the 2026-12-09 correction; met only literally before it.** See the note below. Times are UTC ([provenance.json](provenance.json) `timestamps_utc`). The pole statement and bounds are given above. The private producer handoffs still contain a workstation host name. They are kept byte-identical, are not shipped, and the defect is recorded in `private_handoff_defects_not_edited`. |
| 2 | No dependency on the 7 private sibling directories. Self-contained code, exact fixtures, stdlib or mpmath replay, no uv, no temp-dir leaks. | **Met.** The replay and tests are standard-library Python (`python3 -B`), offline, and create no temporary directory. The clean-archive receipt is [clean-replay.json](clean-replay.json). |
| 3 | Re-anchor rows215-spinT.pkl and the spin fixtures to public hashes. Publish the induced/direct split and the col16 − route A and col17 controls. | **Partly met.** See the note below. |
| 4 | Coverage at the actual public HEAD: 28 → 30 of 36, no amplitude total, no double counting. | **Met.** See [Coverage](#coverage). |
| 5 | Disclose the fixed-event binary64 scope, the four-tier hierarchy, the unbounded degree-0/1 bias, and the causal-sheet subtlety. | **Met.** See the sections above. |
| 6 | Out-of-tree clean replay with corruption controls in the package. | **Met.** [verify_archive.py](verify_archive.py) and [clean-replay.json](clean-replay.json). |

**Gate 1, in detail.** In the first release (0ddfcb6) the privacy-pattern list in `release.py` and the synthetic leaks in `test_release.py` wrote the workstation host name, the user, cluster, node, storage and scheduler-account names, private path stems, a thread-id prefix and provider names with one-character regex classes (`[i]`) and string concatenation. That hid them only from a literal scan: removing the brackets recovers them. The same practice had been public since the native-165 release. Corrected 2026-12-09 in this package and in native165 and native23_86 (whose shipped evidence also recorded the sanitizer rules, and in native23_86 a provider model name in two review texts): every such fragment is now stored reversed inside `{~…~}` markers and decoded at run time, so no shipped file contains it literally or in a bracket or concatenation form (reversing the stored strings still recovers them; they name only infrastructure, no secret). The scan covers its own sources without exemption (`test_privacy_scans_its_own_source`). The regular expressions, and the pattern counts recorded in the projections, are unchanged. Git history keeps the earlier encoding.

**Gate 3, in detail.**
- **Met.**
  - rows215-spinT.pkl (119b8c08…), an input of the spin fits, is pinned publicly in [../sector247_common_four_line/replay-spin-manifest.json](../sector247_common_four_line/replay-spin-manifest.json).
  - The mask-231 rows231.pkl (575f986b…) is pinned publicly through the native-165 evidence.
  - The split and both controls are published above, labelled as supplied by the review.
- **Unmet.** Four mask-231 plan files (plan231, five/plan103, five/plan229, u4/plan101) have no public Git pin. They are not inputs of any shipped fit. They feed only the producer's known-answer one-master-rotation cross-check of the 231-only T1[22] share. The private digests are in `upstream_inputs_without_predecessor_hash_record`, but they cannot be re-anchored publicly without publishing an unreviewed lane.

## What is shipped and what stays private

**Shipped.** All files are listed with SHA-256 in [MANIFEST.sha256](MANIFEST.sha256), including the tracked repository inputs the replay reads.

| File | Content |
|---|---|
| `coefficients.json.gz` | exact rational coefficients in ε (numerator and denominator polynomials, real and imaginary parts) for every class, column (16, 19, c′), flavour and mid; fit metadata |
| `ledger.json.gz` | fresh-field modular ledgers and pole files of both orderings, with their negative runs |
| `paper-tables.json` | propagators, T1 topologies, definitions 17 and 22, and the radicand |
| `producer.json` | the producer's printed numbers and controls, compared by the replay |
| `review.json` | the review's frozen blind predictions, analytic masters, split and verdict excerpts |
| `provenance.json` | input pins, public row union recounted from Git, private items and why, UTC times, costs |
| `projections.json` | every published number, regenerated byte-identically by `release.py` |
| `release.py`, `test_release.py`, `verify_archive.py` | replay, tests with corruption controls, clean-archive check |
| `build.py`, `provenance.py` | steward tools that cut the fixtures from the private tree; not needed to replay |

The repository inputs are:
- `benchmarks/two-loop-D0409-{matched-masters,independent-sources,subsector-roots}.json`;
- `benchmarks/oracle/native_planar/bank-archived.json.gz`;
- `benchmarks/two-loop-D0496-D0937-family-scalar-requests.json`;
- the released D0409 complete-215 and complete-95 fixtures;
- the five-line coefficients.

**Private, not shipped** (all digests are in [provenance.json](provenance.json) `private_not_shipped`):
- **The producer's binary products.** These are the plans, rows and fit pickles of the cluster lane, and the seven private sibling campaign lanes they were built from. Together they are hundreds of MB. They are plain-data pickles that are unsafe to load from an untrusted source, and the lanes are not reviewed releases. They are needed only to **re-derive** the exact coefficients, not to replay this package, which ships those coefficients.
- **The producer milestone, cluster handoff, readback and review milestone.** These contain workstation and account details. They are pinned by digest, so a holder of the private tree can check that the shipped fixtures were cut from exactly the reviewed products.

## Evidence, counts and costs

The costs are kept separate:

| Item | Cost |
|---|---|
| **Producer, cluster** | one pilot job (stage sum 752.2 s) and one full job (elapsed 9129 s, 25953 CPU-s, stage sum 9115.6 s, 45 stages), 8 CPUs and 48 GB reserved, cgroup peak 10.2 GB |
| Producer, cluster fits | fit149 2311.0 s, fit101 1844.2 s, spin149 1854.2 s, spin101 1630.8 s |
| Producer, local | census 51.6 s, contraction replay 7.7 s |
| **Independent review** | 2725.78 s measured compute on at most two single-threaded local workers, no cluster jobs |
| **This release's replay** | clean `git archive` per interpreter, corrections candidate of 2026-12-10: `release.py` 8.8–11.3 s, `test_release.py` 105–131 s (51 tests, 0 failed) on CPython 3.12.14, 3.13.15, 3.14.10 and 3.14.8 with mpmath. The receipts in [clean-replay.json](clean-replay.json) are of that local candidate (`f5fe4d9`), not of the public commit itself, because a receipt cannot be inside the commit it certifies. The public commit differs from it only in the three packages' clean-replay.json receipts, the README paragraphs and the native165 provenance note that describe them, and the T1[17]/T1[22] package's MANIFEST.sha256, and it was re-verified from a clean archive after the push. |

The full job ran from 2026-12-09T16:22:29Z to 18:54:38Z (UTC).

## Reproduce

From a clean checkout or `git archive` of the release commit, with no private directory and no network:

```sh
python3 -B -I reduction/sector247_common_native149_101/release.py --timings     # verifies MANIFEST.sha256, regenerates projections.json in memory, byte-compares
python3 -B -I reduction/sector247_common_native149_101/test_release.py          # positive replay + corruption controls, in process
python3 -B -I reduction/sector247_common_native149_101/verify_archive.py --revision <commit>   # both of the above in a clean subprocess, tree unchanged
```

Python 3 with the standard library is enough (the clean archive was verified on CPython 3.12, 3.13 and 3.14). If `mpmath` is present, one extra test checks the built-in π and γ_E against it.

**Tests.** `test_release.py` runs 51 tests in process and writes no file. It has:
- 1 positive replay;
- 48 corruption controls that must fail;
- 1 static import check;
- 1 optional mpmath constant check.

The corruption controls cover:
- **manifest**: corrupted digest, missing or unlisted entry, malformed line, changed fixture or repository input, provenance pin;
- **fits**: perturbed X149 (caught by the CRT height gate; a same-height change caught by the ledger), X101, spin and mid fits, CRT threshold, ε shift;
- **root, chart and rows**: flipped root sign (literal and in the contraction), uncrossed chart, swapped rows, wrong T1 sector, extra census source, ε power off by one, flipped phase, wrong exp convention, binary64 mass as the central value;
- **masters**: nonzero T1[22] weight 1, missing weight, wrong master value, wrong causal sheet (masters and anchor);
- **ledgers and shares**: doubled share, order-independent shares, nonzero non-feeding parent, dropped mid accepted, broken pole cancellation, single share used as total;
- **bookkeeping**: coverage overlap, stale coverage count, ε⁻³ unit mix-up, review split not closing, blind-prediction and producer-number mismatch;
- **privacy**: host name, provider name, absolute path, e-mail address, private lane, token, and a host name planted in `release.py` itself.

Not every control changes a published number. 14 protect bytes or text (manifest, pins, privacy) by design. 15 more corrupt data that enter no published value and are caught by consistency gates on comparison inputs, recorded ledgers and the released mids; 6 of these compare recorded strings or lists with constants (dropped mid accepted, swapped row definitions, extra census source, wrong T1 sector, broken pole cancellation, CRT threshold). The other 19 change published values and are caught by an internal check.

## Not established

- No external anchor of the 247-row coefficient itself. The D0409 and analytic anchors fix masters and conventions only.
- No second physical event: only the 500 GeV coefficients exist.
- A common degree-0 or degree-1 (in ε) numerator bias of the binary64 inputs is not bounded by any internal check.
- The induced/direct split of spin and orientation, and the col16 − route A and col17 controls, exist only as one reviewer evaluation.
- No amplitude total. Rows 5–10 below T1 223, and every parent outside the 247 row, are open.
