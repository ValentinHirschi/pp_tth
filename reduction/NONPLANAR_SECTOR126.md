# Native mask 222 (T1 sector 126): reproducible H11 release

This note covers every signed mask-222 word in the D0937 ($n_l^1$, 532 words) and D0496 ($n_l^0$, 533 words) H11 singlet ledgers at the archived 500 GeV event. It reproduces the completed result of the local campaign `checks/native-campaign/s126-outer-next-xy` from tracked sources alone. The weights are the direct native weight plus the mask-223 induced weight.

> [!IMPORTANT]
> **Mask-254 feeddown is still pending.** Mask-254 descendants that land in sector 126 are not included. The numbers below are therefore the current sector-126 contribution, not its final value. All-helicity and Born projections are out of scope; they are handled separately.

## Result

The table gives the complete current sector-126 contribution for H11, ordered colour component 2 (singlet). Values use the s4 transport.

| Order | D0937 ($n_l^1$) | D0496 ($n_l^0$) |
|---|---:|---:|
| ε⁻⁴ | −4.89898939654 + 26.9682073646 i | 885.350113838 − 3312.38100907 i |
| ε⁻³ | −167.395637835 + 253.965548615 i | 34774.2813469 − 1457.03825227 i |
| ε⁻² | −721.43121511 + 352.844582218 i | −39188.4329211 + 44647.0503204 i |
| ε⁻¹ | −617.144403928 − 8247.30607063 i | −280338.957204 + 543181.422318 i |
| ε⁰ | 27714.7584657 + 7450.17075312 i | −2064257.21465 − 1898549.5409 i |

The words fall into three disjoint classes per graph:

| Class | D0937 | D0496 | How it is integrated | Finite part (D0937) | Finite part (D0496) |
|---|---:|---:|---|---:|---:|
| Two-word corner (unit, Z) | 2 | 2 | As before | 2125.70390091 + 5160.2138232 i | −306121.78109 − 776155.794419 i |
| New individual words | 440 | 441 | One word at a time | 34919.2551527 + 17797.9050433 i | −1847610.20052 − 2585167.27695 i |
| Open group | 90 | 90 | As a sum only | −9330.20058787 − 15507.9481134 i | 89474.766965 + 1462773.53047 i |

The full Laurent series are in [two-loop-gg-sector126-summary.json](fixtures/two-loop-gg-sector126-summary.json). The class lists are in [two-loop-gg-sector126-rows.json](fixtures/two-loop-gg-sector126-rows.json).

Error estimates at finite order:

| Quantity | D0937 | D0496 |
|---|---:|---:|
| s4 vs s0 boundary difference | 3.7e−24 | 1.8e−22 |
| Propagated canonical-scalar bound | 1.05e−17 | 6.71e−16 |
| Shift from re-adding the 35 overlapping direct and induced binary64 weights at 70 digits | 1.40e−13 | 6.83e−11 |

The scalar bound is conditional on the stored binary64 weights. Recombining the stored weights gives the largest measured shift in this comparison. A bias shared by the numerator fits remains unmeasured.

**Units.** The measure is $d^Dk/(i\pi^{D/2})$ per loop, with $D=4-2\epsilon$. Masses and scales are set to $m_t^2=\mu^2=1$, so invariants are in units of $m_t^2$. The Γ normalisation is raw, with no $e^{\epsilon\gamma_E}$. These are dimensionless coefficients of the H11 singlet. No physical prefactor such as $-i/[(16\pi^2)^2 m_t]$, no GeV conversion and no helicity sum is applied.

## Method

The method is unchanged from the campaign; the campaign README has the full details.

1. The analytic inner triangle table (`two-loop-gg-s126-complete-inner.json.gz`) turns each word into an X part and a Y part. Each part is a one-loop family on $l^2,d_7,d_8$ with a linear line $\Lambda$ and $x^{-\epsilon}$ or $y^{-\epsilon}$.
2. The 28 literal published T1 rows of the sector-126 tree are decomposed the same way: rows 1–8, 12–16, 18, 19, 21, 37, 38, 45–52, 80 and 81.
3. Ordinary IBP with a recorded Laporta pivot plan gives 17 X masters and 19 Y masters. Each word is solved as $\sum_r b_r\,T1[r]/\text{root}_r$. The 8 surplus directions give exact pairing conditions.
4. At each fixed rational chart, $b_r(\epsilon)$ is reconstructed exactly over $\mathbb Q$ (details below).
5. Physical assembly multiplies by the weights $W_w(\epsilon)$ and the transported canonical T1 values.

## Lossless rational maps

Each map stores $b_{w,r}(\epsilon)=N(\epsilon)/(d\,D(\epsilon))$:

* $N$: integer coefficients, ascending in ε, stored as decimal strings.
* $d$: a positive integer scale, with $\gcd(d,N)=1$.
* $D(\epsilon)$: a universal integer denominator, $\epsilon^4(1-3\epsilon)(1-2\epsilon)^2(2-3\epsilon)(1-\epsilon)^2(3-2\epsilon)(4-3\epsilon)(1+\epsilon)(1+4\epsilon)(1+2\epsilon)(1+3\epsilon)$.

Every map has 533 words and 14,705 nonzero (word, row) entries. The maximum numerator degree is 14. The format is a deterministic gzip JSON file (level 6, mtime 0) with no pickle.

| Chart | File | Bytes | SHA-256 |
|---|---|---:|---|
| 500 GeV | `map-500GeV.json.gz` | 54,715,286 | `e9c9deb0…2deff1` |
| fixed-mass paper1 | `map-paper1.json.gz` | 23,024,601 | `8326890a…a2f0` |

The maps are about 78 MB in total, because the numbers are near-incompressible: 48 M decimal digits at paper1 alone. xz −9 saves only 7% and is 20× slower. For that reason the maps are not tracked. The manifest pins them by digest, the replay regenerates them byte-identically, and a copy is kept in the named output `checks/native-campaign/sector126-release/clean-replay/`.

### Conversion from the trusted campaign

`sector126_checks.py convert` performs the conversion. Its result is in [two-loop-gg-sector126-conversion.json](fixtures/two-loop-gg-sector126-conversion.json).

1. **Authenticate the campaign pickles before loading them.** The SHA-256 of each pickle must match the trusted digest: `ace28968…` (500 GeV) and `7529a1a0…` (paper1). Two independent campaign replays reproduced both digests byte-identically. The unpickler then admits only `fractions.Fraction`.
2. **Compare every Laurent coefficient.** All 14,705 entries per chart are compared, covering 102,935 exact Laurent coefficients from ε⁻⁴ to ε², plus the valuations, root labels and chart. All match exactly.
3. **Regenerate the campaign summaries.** The 60-digit campaign summaries are regenerated from the portable maps bit for bit. They match the SHA-256 values recorded in the campaign's `replay-receipts.json` (`d456141f…` and `31ed5ecb…`).
4. **Round-trip the portable file.** Parsing and re-serialising each map gives identical JSON and gzip bytes.

The campaign pickles hold only ε⁻⁴…ε², so they authenticate that part of $N/(dD)$. The higher orders in the portable maps are protected by deterministic regeneration and the manifest digest. A mutation of the top numerator coefficient is invisible to the Laurent comparison and is caught by the digest; this is a deliberate control in the mutation test.

## The seven weight-five rows and the 30 three-word groups

Each of the 90 open-group words has an ε⁻¹ weight, and $b^{(-4)}_{w,r}\neq0$ for rows in {37, 45, 47, 49, 51, 80, 81}. On its own, the finite part of such a word would need canonical weight 5 of those seven rows. The release checks the following in exact rational arithmetic, using the binary64 weights converted exactly. Details are in [two-loop-gg-sector126-checks.json](fixtures/two-loop-gg-sector126-checks.json).

* **The group sums vanish.** $\sum_{w\in\text{open}}W^{(-1)}_w\,b^{(-4)}_{w,r}=0$ for all seven rows in both graphs.
* **The 90 words split into 30 disjoint triples.** The triples are built without reference to the cancellation: group the words by their powers outside word positions 2–4 (lines 3, 4, 5) and by the total power on those lines. Each group is exactly $\{p+e_3,\,p+e_4,\,p+e_5\}$ for a single parent $p$ with all powers ≥ 1. The parents are $(1,1,1)$ in 12 triples and $(1,1,2)$ in 18. The same triples come out for both graphs.
* **The triple identity holds.** $W^{(-1)}[p+e_i]=p_i\,\omega_p$ exactly in binary64, so the weight ratios are 1:1:1 or 2:1:1. Also, $\sum_i p_i\,b^{(-4)}[p+e_i,r]=0$ for every row at **both** the 500 GeV and paper1 charts. Each triple therefore cancels on its own. The ε⁻³ coefficients of $\sum_i p_i b[p+e_i]$ do **not** vanish, so the cancellation is specific to the weight-5 terms.
* **The triples are unique.** An exhaustive search over the 90 words finds no vanishing single word, no vanishing pair, and exactly 30 vanishing triples. Those 30 triples are identical to the construction above.

The finite part of the open group therefore needs canonical weights up to 4 only. The identity holds exactly at two charts, but it is not proven for generic kinematics.

## Native and root choices

`check_roots` covers both charts. It derives the top-crossed paper chart $(v_{12},v_{23},v_{34},v_{45},v_{15},m_t^2,q^2)$ from the native chart $(h,s,t_{13},t_{14},t_{23},t_{24})$. At both charts this equals the bank's `top_crossed_paper_chart` exactly. On the uncrossed `native_paper_chart`, six of the nine radicands differ (G1–G5 and R2), so the crossing choice matters. All roots are principal: positive real for a positive radicand, $+i|\cdot|$ for a negative one.

| Root (rows) | 500 GeV radicand | 500 GeV validation | paper1 validation |
|---|---|---|---|
| sqrtG1 (12), G2 (37, 45), G3 (14), G4 (16), G5 (18) | + | Radicand exact and principal sheet, against `two-loop-D0409-subsector-roots.json`; value to 1e−60 | None. Principal by convention. |
| sqrtC1 (13, 19) | − | Same as above | None. Principal by convention. |
| sqrtC2 (38) | + | Six-line target master 78: independent native radicand exact, value to 1e−40 | Same check at paper1 |
| sqrtR2 (80) | + | Six-line target master 80 | Same |
| sqrtD5 (81) | − | Six-line targets masters 79 and 81 | Same |

The paper1 roots enter only the paper1 scalar controls (the two-word fixture and the s4/s0 comparison), never the 500 GeV physical result. Flipping the sheet of R2, D5, G2 or C1 is detected at 500 GeV in the mutation test.

## Shared input vs external validation

**Shared transported T1 input.** The tracked banks `two-loop-D0937-planar-daughters.json` (500 GeV) and `…-fixed-mass-paper1-T1.json` provide the canonical T1 rows at weights 0–4. These are transported by the published T1 differential equation from the published benchmark points s4 (primary) and s0 (alternate). The result and every T1-based check use these values. Agreement between s4 and s0 is good: the maximum of difference/bound is 0.0024 at 500 GeV and 0.011 at paper1. This validates only the transport and sheet bookkeeping. Both transports share the published DE, the boundary constants and the alphabet, so the agreement is not an independent check of T1.

**External validations** (independent of the reduction chain):

* Exact X/Y integrands agree with the tracked inner evaluator `reduce_s126_tensor_triangle.evaluate`, in 2,132 comparisons.
* Pairing conditions and the unit/Z identities hold mod p at paper1, at 500 GeV and at a random unphysical chart.
* The two-word fixture `two-loop-gg-s126-two-word-physical.json` agrees to max difference 9.4e−46. It reduces the unit and Z words independently, but it shares T1 rows 37, 45 and 80, so it tests the reduction and assembly, not T1.
* The root radicands agree with the D0409 roots record and with the six-line targets.
* Further controls ran only in the campaign and are not replayed by the release: the alternate Laporta ordering (14,924/14,924 coefficients equal), the 50-digit decimal control, and the modular regulator-structure fits that produced $D(\epsilon)$.

## Regulator reconstruction: what is and is not proved

The reconstruction is univariate in ε at **fixed rational charts**:

1. Exact replays at 20 + 3 rational ε give values of $b(\epsilon)$.
2. Those values are multiplied by $D(\epsilon)$.
3. A Newton fit uses the first 16 points.
4. The fit is checked exactly at the remaining 4 + 3 points.

The universal denominator $D$ comes from modular Thiele fits at 500 GeV only, and is reused at paper1. No a-priori bound on the degree of the numerator or the denominator has been derived. The result is therefore exact interpolation verified at 7 extra points, not a proof, even at these two charts. No interpolation in the kinematics is used, and nothing is claimed for generic kinematics.

## Reproduction

Prerequisites:

* Python ≥ 3.9, standard library only. The replay was run with CPython 3.14.10.
* 16 worker processes by default (`WORKERS`). Peak memory was not measured.
* About 80 MB of disk space for the output directory (76 MB measured).

No Cargo, mpmath, Symbolica, cluster or network access is needed. The pinned extract [two-loop-gg-sector126-pinned-inputs.json.gz](fixtures/two-loop-gg-sector126-pinned-inputs.json.gz) replaces the untracked arXiv:2312.08131v2 ancillary files `T1/basis.m`, `T1/muijs.m` and `roots.m`. It records their SHA-256 values, and `sector126_pinned.py verify --anc DIR` rebuilds it byte for byte.

```sh
reduction/cluster/replay_sector126.sh OUTDIR [WORKERS=16] [CAMPAIGN_DIR]
```

Every stage is checked against the tracked fixtures or the manifest digests [two-loop-gg-sector126-manifest.json](fixtures/two-loop-gg-sector126-manifest.json). Passing `CAMPAIGN_DIR` adds the authenticated conversion stage.

**Timings.** These come from the clean replay from `git archive` plus the overlay, with 16 workers on a 384-core host at load average ≈ 450, so wall times are inflated.

| Stage | Wall (s) | What it does |
|---|---:|---|
| inputs | 0.1 | SHA-256 of 11 tracked inputs and 7 fixtures against the manifest |
| integrand | 4.4 | 2,132 exact integrand comparisons |
| discovery | 120.5 | Laporta plan at paper1 mod $2^{61}-1$; byte-identical to the fixture |
| modular | 18.3 | Pairing conditions and unit/Z identities at three charts |
| map_500 | 64.0 | Probes 35.8 (23 exact replays, 16 workers) + reconstruction 12.4 + gzip/IO |
| map_paper1 | 37.3 | Probes 23.6 + reconstruction 7.0 + gzip/IO |
| physical | 33.1 | Physical assembly of both graphs and both charts' scalars, plus the summary |
| checks | 9.5 | Weight-5 sums, triples, exhaustive search, roots |
| mutations | 58.0 | 15 mutations |
| conversion | 42.8 | Authenticated campaign comparison (optional stage) |
| **end to end** | **388.6** | All stages, including conversion |

A second replay with 12 workers took 354.79 s without the optional conversion stage. The 23 probes took 49.26 s at 500 GeV and 25.18 s at paper1. Reconstructing their regulator coefficients took 14.11 s and 8.20 s, respectively. The physical assembly took 37.39 s and the regenerated outputs matched the manifest. The reduction proper consists of the probes, reconstruction and physical assembly: about 59 s of probing, 19 s of reconstruction and 33 s of assembly. Discovery is a one-off step and is skipped if the plan fixture is trusted, but the replay still byte-checks it. The measured values are in [two-loop-gg-sector126-timings.json](fixtures/two-loop-gg-sector126-timings.json). For comparison, the campaign's default replay took 315 s under similar load.

The per-point probe split (integrands / plan replay / span solve) is in `map-*.timing.json` in the replay directory.

## Files

Sources (`reduction/cluster/`):

| File | Role |
|---|---|
| `sector126_family.py` | Outer X/Y families. Verbatim copy of the campaign `xy_family.py`. |
| `sector126_ibp.py` | IBP and Laporta elimination. Copy of `xy_ibp.py` with only the import renamed. |
| `sector126_rows.py` | T1 row parser that reads the pinned extract. |
| `sector126_pinned.py` | Builds and verifies the pinned ancillary extract. |
| `sector126_map.py` | Plan discovery, integrand and modular checks, and the exact lossless map. |
| `sector126_physical.py` | Physical assembly and summary, reading the portable maps. |
| `sector126_checks.py` | Conversion, weight-5 and triple checks, roots, input ledger, mutations. |
| `sector126_manifest.py` | Writes and verifies the manifest. |
| `replay_sector126.sh` | End-to-end replay with per-stage timings. |

Fixtures (`reduction/fixtures/two-loop-gg-sector126-*`):

| Fixture | Contents |
|---|---|
| `pinned-inputs.json.gz` | Pinned extract of the ancillary files |
| `plan.json.gz` | Byte-identical to the campaign's `plan-default.json.gz` |
| `rows.json` | Class lists, byte-identical to the campaign |
| `summary.json` | Laurent series, byte-identical to the campaign |
| `checks.json` | Release checks |
| `mutations.json` | Mutation test results |
| `conversion.json` | Conversion proof |
| `manifest.json` | Digests of inputs, fixtures and regenerated outputs |
| `timings.json` | Measured timings of the clean replay (not compared) |

The regenerated `physical.json` (3.1 MB) and the scalars payload are byte-identical to the campaign outputs and pinned in the manifest.

## Limitations

* Mask-254 feeddown is pending.
* No helicity sum, Born projection or physical normalisation is applied.
* The weights are binary64. The 35 overlapping direct and induced weights carry a recombination shift of up to 6.8e−11 at finite order (D0496).
* The ε reconstruction has no proven degree bound. The universal denominator was fitted at 500 GeV only.
* The 30-triple identity is verified exactly at two charts, not proven in general.
* Six paper1 square-root sheets have no external record. They affect only the paper1 controls.
* T1 is a shared input. s4/s0 agreement is not an independent check of T1.
* The alternate ordering, decimal control and ε-structure fits are campaign-only and not replayed here.
* The large lossless maps are regenerated and pinned by digest, not tracked.
