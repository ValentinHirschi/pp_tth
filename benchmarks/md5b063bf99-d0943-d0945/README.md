# Md5b063bf99 gg n_l^1: D0943 and D0945, errata v2 (physical 1/((16 pi^2)^2 m_t^2) normalisation, archived 500 GeV point only)

Two gg -> t tbar H two-loop graphs of the non-planar integral family **Md5b063bf99** (dashboard family
`light-box-both-beams-top-line`, cell `gg-two_loop_born-1`, n_l^1). This is **version 2** of the package: an exact unit
erratum of the v1 tables. Both graphs stay **release-with-label**; 0 plain release, 0 withheld.

| display name [cell] | stable_id | decision |
|---|---|---|
| D0943 [gg-two_loop_born-1] | `e718a490bd0577776e247bc5fbbbf000` | release-with-label |
| D0945 [gg-two_loop_born-1] | `fd4cd0f5e010d5c5172f97a495f6451a` | release-with-label |

## Erratum (v1 -> v2)

**v1 is superseded; do not use the v1 tables.** v1 divided 2 Im S_n and -2 Re S_n by (16 pi^2)^2 m_t, one power of m_t
too few. v2 divides every v1 value, uncertainty and bound once more by the exact rational

    m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV,

so that these two graphs carry the same physical normalisation 1/((16 pi^2)^2 m_t^2) (GeV^-2) as every other public
gg n_l^1 graph. The mismatch was discovered by the full-amplitude 443/443 blind Catani pole closure of gg n_l^1 at the
archived 500 GeV point, which sums all 443 graphs in one normalisation, and the correction was certified independently
twice (GPT 6.3 Astra: CERTIFIED-READY; Gemini 4 Neon: PASS-WITH-FINDINGS, release-with-label, 0 discrepancies and
0 outward-rounding / zero-floor / chart-transport shortfalls).

Superseded v1 files (commit history of this directory):

- v1 `results.json` sha256: `361e30e663eb062a1c912b0640793b5d180038485530bebbe0a9f43821390890`
- v1 `MANIFEST.sha256` sha256: `49b6e376114a1f42f449eea94ed4b684547c75a0724b04dc9886f4ede0f710a4`
- v1 `README.md` sha256: `967b05c15dccc3362ebbfa1bf88646aff67c1e5f47a5239139cb33a065f344a6`; v1 `verify.py` sha256: `40eb84adc4cf472daa4d1d4e47dd6e7a013e7a7148ee41ba0571b42d0b4e9bae`
- v1 `MANIFEST.sha256` content:

```
967b05c15dccc3362ebbfa1bf88646aff67c1e5f47a5239139cb33a065f344a6  README.md
361e30e663eb062a1c912b0640793b5d180038485530bebbe0a9f43821390890  results.json
40eb84adc4cf472daa4d1d4e47dd6e7a013e7a7148ee41ba0571b42d0b4e9bae  verify.py
```

`results.json` records the same digests under `erratum.superseded_v1` and embeds the v1 value table verbatim
(`erratum.superseded_v1_values_GeV-2_verbatim`), so `verify.py` re-derives v2 = v1 / m_t without the v1 files.

Required release labels (verbatim, binding; sha256 pinned in `verify.py`):

> archived500 only; physically normalised 1/((16 pi^2)^2 m_t^2) (GeV^-2, 't Hooft-Veltman / exp and raw charts); exact v2 unit-fix erratum dividing public v1 by exact rational m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV, superseding the 1/m_t-normalised v1 tables discovered by full-amplitude 443/443 blind Catani closure.

> archived500 kinematic point only; physically normalised 1/((16 pi^2)^2 m_t^2) (GeV^-2, 't Hooft-Veltman / exp and raw charts); exact errata v2 dividing public v1 values and uncertainties by exact rational binary64(173.3) = 3048725841497293/17592186044416 GeV, superseding the 1/m_t-normalised public v1 tables (0 discrepancies, 0 outward-rounding/zero-floor/chart-transport shortfalls across all 160 cells).

## Values (`results.json`)

`graphs[i].values_GeV-2[convention][component][order]` holds, for orders eps^-4..eps^0, the 4 charts `raw|mu=m_t`,
`exp|mu=m_t`, `raw|mu^2=1GeV^2`, `exp|mu^2=1GeV^2` ('t Hooft-Veltman scheme) and both signed components:

- `value_2ImS_GeV-2` = 2 Im S_n / [(16 pi^2)^2 m_t^2] GeV^-2 and `second_component_minus2ReS_GeV-2` = -2 Re S_n /
  [(16 pi^2)^2 m_t^2] GeV^-2, where S(eps) is the Born-projected interference of the single bare Feynman-gauge graph,
  summed over helicities and colours, g_s = y_t = 1, no averaging; masters in raw normalisation d^Dk/(i pi^(D/2)) per
  loop, D = 4 - 2 eps, m_t = mu = 1.
- Charts: exp = exp(2 gamma_E eps) x raw; mu^2 = 1 GeV^2 = exp(L eps) x (mu = m_t), L = 2 ln(1 GeV^2/m_t^2).
- **Nonzero orders** eps^-1, eps^0: `value` (46 significant digits), `u_total` = u_v1 / m_t + rounding, `u_abs_35d` =
  ceil35(u_total), `u_abs` = the 18-digit ceiling of the smallest binary64 >= `u_abs_35d` (use `u_abs`);
  `public_value` = the superseded v1 value of the cell.
- **Zero orders** eps^-4..eps^-2: shipped as `0 +- bound` (classes VERIFIED-ZERO, unchanged from v1); `bound_total` = v1 bound /
  m_t rounded up, outward-rounded as above.
- The table of D0945 equals that of D0943 in every chart, component and order (as in v1).

**Zero numerical regeneration.** The tables are the certified errata v2 table (file sha256
`5fe36405fa36d81a9e30208a5bb2bcb45fe4f5c05eb14acdaa4602585dea6b69`), copied verbatim;
`verify.py` pins the sha256 of their canonical JSON.

Example, D0943 = D0945, `raw|mu=m_t` (GeV^-2):

| order | value_2ImS | second_component_minus2ReS |
|---|---|---|
| eps^-4 | 0 +- 5.52567801500288545e-35 (VERIFIED-ZERO) | 0 +- 2.31679169070975189e-35 (VERIFIED-ZERO) |
| eps^-3 | 0 +- 8.26312752452394648e-35 (VERIFIED-ZERO) | 0 +- 6.91863819965377988e-35 (VERIFIED-ZERO) |
| eps^-2 | 0 +- 2.64916330063473760e-33 (VERIFIED-ZERO) | 0 +- 1.18234275822273512e-33 (VERIFIED-ZERO) |
| eps^-1 | 4.887903023252770419125445389307976699530173020e-10 +- 1.18003462204270053e-32 | -1.568454440913225298654107749050827486425677228e-9 +- 9.13444893248701725e-33 |
| eps^0 | -1.436852993710908713486090618666513385754181277e-7 +- 6.87247547605308759e-32 | 1.369259555672770647202600064395906544430670991e-7 +- 5.28216964800923275e-32 |

**What these numbers are.** Each entry is a bare single Feynman-gauge graph at one kinematic point (the archived event,
sqrt(s) = 500 GeV, m_t = binary64(173.3) GeV). A single graph is not gauge invariant and not a physical observable on
its own. No other phase-space point is included.

**Key every graph by (stable_id, cell), never by display name.** The names D0943 and D0945 also belong to two different
graphs of the n_l^0 cell `gg-two_loop_born-0`:

- D0943 [gg-two_loop_born-0] = `474651553e0512157178075437977864`, not in this package;
- D0945 [gg-two_loop_born-0] = `ec1f0e0f3aed6dc5e766eb5406d638b4`, not in this package;

## Coverage

The erratum changes units only and moves no count. Together with the new package `benchmarks/md5b063bf99-d0937-d0939`
released in the same commit, public gg n_l^1 coverage is **443/443 (100.0%)** and all n_l^1 (gg + q qbar) **530/530
(100.0%)**; nothing in `dashboard/` is changed here.

## How v1 was obtained, and what carries over

The v1 production and review record (`v1_review_summary`, `v1_inputs`, `findings_carried`) is kept unchanged. Its
relative statements (review agreements, relative uncertainties, zero classes, the D0945 = D0943 identity) carry over to v2;
its absolute GeV^-2 numbers are in the superseded v1 units. The v1 labels stay binding (`labels_verbatim_v1`):

> archived 500 GeV point only (P_arch)

> bare single Feynman-gauge graph (not a gauge-invariant subset)

> zero orders eps^-4..eps^-2 VERIFIED-ZERO (shipped as 0 +- bound)

> D0945 = D0943 by direct computation

> <= 1e-20 review agreement on eps^-1, eps^0 (all 4 conventions; max 5.29e-23)

> certified AMFlow E-boundaries

> native124 eps^-4 reference cells adjudicated as reference transport noise (supplement Item 1: ADJUDICATED-ZERO-OLD-REF-NOISE)

> T1 bank cross-check by an independently derived canonical-to-native map (supplement Item 2): 15 of 19 embeddable native masters verified, 0 mismatches, 10 of them t14/t24-dependent

## Certification of v2

- Unit erratum, independent algebra check (GPT 6.3 Astra, certifying Claude Opus 5.5): CERTIFIED-READY. The tree amplitudes
  scale as 1/m_t with unit couplings, the T1 coefficient rule divides the Born projection by binary64(173.3) before the
  final 1/m_t, and the four earlier Md5b063bf99 graphs needed this extra division.
- Final serialised tables (Gemini 4 Neon, clean-room, certifying Claude Opus 5.5): PASS-WITH-FINDINGS, release-with-label;
  80 cells, 80 uncertainty chains and 60 chart transports per package with 0 discrepancies; |v2 x m_t - v1| / |v1| <= 3e-46.
- Credits: Producer of the 1/m_t^2 tables and of Phase 4C: Claude Opus 5.5. Stage 3 exact reduction: GPT 6.3 Astra. Independent certifications: Claude Opus 5.5 (Stage 3), Gemini 4 Neon (Phase 4C and the final tables), GPT 6.3 Astra (basis bridge, D0937 = D0939, unit erratum). Release steward: Claude Opus 5.5.

## Verify

```
python3 -B verify.py
python3 -B verify.py --negative-controls
```

Standard library only, no network, writes nothing. It checks the manifest; the inventory; the certified-table digests
(every value, uncertainty and bound bit for bit); D0945 == D0943; outward rounding and zero floors; chart transport between
all 12 ordered chart pairs; v2 = v1 / m_t exactly (to half-ULP), u_v2 >= u_v1 / m_t + rounding, bound_v2 >= bound_v1 / m_t;
the superseded-v1 record; the required labels; clean prose; disjointness from sibling packages; a sha256-based privacy
scan; and this README. `--negative-controls` then runs 13 tampered copies in memory (central-value shift, 1-ULP u_abs
drop, zero-floor breach, chart corruption, pair break, manifest tamper, bare scheme abbreviation, dropped label, privacy
canary, simulated overlap, missing 1/m_t factor, superseded-v1 hash tamper, v1 table tamper); each must fail loudly.
Exit status 0 means PASS.

## Inputs (pinned by sha256, not shipped)

- certified errata v2 table: `5fe36405fa36d81a9e30208a5bb2bcb45fe4f5c05eb14acdaa4602585dea6b69`
- unit-erratum certification record (GPT 6.3 Astra): `9711b54dd523df8f16bdf39589e3cf9bde9eb39b4b2b5b9afdd95b0e7a678e30`
- final-table certification record (Gemini 4 Neon): `2492e92b9b8d73ecc7022884d68569e4401df231e19012c41eb9ed54d362856a`
- v1 inputs: as listed in `v1_inputs`.

The records, their preregistrations, code, run outputs and logs are not shipped; all text here is newly written.
