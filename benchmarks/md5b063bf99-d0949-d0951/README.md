# Md5b063bf99 gg n_l^1: D0949 and D0951, errata v2 (physical 1/((16 pi^2)^2 m_t^2) normalisation, archived 500 GeV point only)

Two gg -> t tbar H two-loop graphs of the non-planar integral family **Md5b063bf99** (dashboard family
`light-box-both-beams-top-line`, cell `gg-two_loop_born-1`, n_l^1). This is **version 2** of the package: an exact unit
erratum of the v1 tables. Both graphs stay **release-with-label**; 0 plain release, 0 withheld.

| display name [cell] | stable_id | decision |
|---|---|---|
| D0949 [gg-two_loop_born-1] | `64062692809c7d4f781d9583356b8b08` | release-with-label |
| D0951 [gg-two_loop_born-1] | `bff6d6ea973c3fd55748a9f99fb351d2` | release-with-label |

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

- v1 `results.json` sha256: `a599f9f7a475374fe387744accf917a92f24f7fd9826108385e2c7933112ab75`
- v1 `MANIFEST.sha256` sha256: `7f0a5cf0fc3be8618e02ed3f6e3fd6b84ca6c46c43d3e84cb045d974f8af54ed`
- v1 `README.md` sha256: `0cfb03ad9793e0c97454726f18e352dcace72695e9519687cc0c8a076e5349e3`; v1 `verify.py` sha256: `369bc54d5f73e438bc04c43aa20e8630cf233fb5d461b0a06bff14b960644ee4`
- v1 `MANIFEST.sha256` content:

```
0cfb03ad9793e0c97454726f18e352dcace72695e9519687cc0c8a076e5349e3  README.md
a599f9f7a475374fe387744accf917a92f24f7fd9826108385e2c7933112ab75  results.json
369bc54d5f73e438bc04c43aa20e8630cf233fb5d461b0a06bff14b960644ee4  verify.py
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
- **Zero orders** eps^-4..eps^-2: shipped as `0 +- bound` (classes CONSISTENT-WITH-ZERO, VERIFIED-ZERO, unchanged from v1); `bound_total` = v1 bound /
  m_t rounded up, outward-rounded as above.
- The table of D0951 equals that of D0949 in every chart, component and order (as in v1).

**Zero numerical regeneration.** The tables are the certified errata v2 table (file sha256
`e9efe936115e1ef79d915f4337731405f248596f147e4ce391048edbe43c8d15`), copied verbatim;
`verify.py` pins the sha256 of their canonical JSON.

Example, D0949 = D0951, `raw|mu=m_t` (GeV^-2):

| order | value_2ImS | second_component_minus2ReS |
|---|---|---|
| eps^-4 | 0 +- 5.65493364108482416e-33 (VERIFIED-ZERO) | 0 +- 5.65493364108482416e-33 (VERIFIED-ZERO) |
| eps^-3 | 0 +- 1.62031159838430463e-31 (CONSISTENT-WITH-ZERO) | 0 +- 1.62031159838430463e-31 (CONSISTENT-WITH-ZERO) |
| eps^-2 | 0 +- 1.63185227928447774e-30 (CONSISTENT-WITH-ZERO) | 0 +- 1.63185227928447774e-30 (CONSISTENT-WITH-ZERO) |
| eps^-1 | -8.308580040084133891278890137274704396209252463e-10 +- 9.44027697634160516e-22 | 5.438720489514629284345248312065346179718213305e-10 +- 9.44027697634160516e-22 |
| eps^0 | -1.378208430850943770179167850887875521913884194e-7 +- 4.99653779572994788e-21 | 1.175276339123760815252418154334123303110168777e-7 +- 4.99653779572994788e-21 |

**What these numbers are.** Each entry is a bare single Feynman-gauge graph at one kinematic point (the archived event,
sqrt(s) = 500 GeV, m_t = binary64(173.3) GeV). A single graph is not gauge invariant and not a physical observable on
its own. No other phase-space point is included.

**Key every graph by (stable_id, cell), never by display name.** The names D0949 and D0951 also belong to two different
graphs of the n_l^0 cell `gg-two_loop_born-0`:

- D0949 [gg-two_loop_born-0] = `eadfe098933172cbf458b8b4f5928652`, not in this package;
- D0951 [gg-two_loop_born-0] = `60fa286ed502d40f2f35abbb2b342db6`, not in this package;

## Coverage

The erratum changes units only and moves no count. Together with the new package `benchmarks/md5b063bf99-d0937-d0939`
released in the same commit, public gg n_l^1 coverage is **443/443 (100.0%)** and all n_l^1 (gg + q qbar) **530/530
(100.0%)**; nothing in `dashboard/` is changed here.

## How v1 was obtained, and what carries over

The v1 production and review record (`v1_review_summary`, `v1_inputs`, `findings_carried`) is kept unchanged. Its
relative statements (review agreements, relative uncertainties, zero classes, the D0951 = D0949 identity) carry over to v2;
its absolute GeV^-2 numbers are in the superseded v1 units. The v1 labels stay binding (`labels_verbatim_v1`):

> archived 500 GeV phase-space point only

> single bare Feynman-gauge graph (not gauge invariant alone)

> zero orders eps^-4..eps^-2 with the prior review classes and bounds (eps^-4 VERIFIED-ZERO; eps^-3, eps^-2 CONSISTENT-WITH-ZERO)

> eps^-1, eps^0 independent agreement as in the prior review (<= 3.289e-22 relative, 4 conventions)

> coefficient rows independently regenerated from clean P origin/main (this supplement): 34 observable cells (32 c_j + sums c20+c21, c27+c28) x 6 probes, 0 mismatches, kappa = 1

> per-cell pull classification from Check C: c22 eps^0, c24 eps^0, c33 eps^-4 AMF-CONFIRMED-BY-DIRECT-INTEGRATION (v15 / followup SD references off by 3.1-3.6 sigma_SD)

> NON-PRODUCTION history and its resolution: pulls resolved in favour of AMF by own direct integration; coefficient rows regenerated; zero orders by prior own bounds

> public package: fresh authoring + 0-hit privacy scan (binding, Check D)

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
(every value, uncertainty and bound bit for bit); D0951 == D0949; outward rounding and zero floors; chart transport between
all 12 ordered chart pairs; v2 = v1 / m_t exactly (to half-ULP), u_v2 >= u_v1 / m_t + rounding, bound_v2 >= bound_v1 / m_t;
the superseded-v1 record; the required labels; clean prose; disjointness from sibling packages; a sha256-based privacy
scan; and this README. `--negative-controls` then runs 13 tampered copies in memory (central-value shift, 1-ULP u_abs
drop, zero-floor breach, chart corruption, pair break, manifest tamper, bare scheme abbreviation, dropped label, privacy
canary, simulated overlap, missing 1/m_t factor, superseded-v1 hash tamper, v1 table tamper); each must fail loudly.
Exit status 0 means PASS.

## Inputs (pinned by sha256, not shipped)

- certified errata v2 table: `e9efe936115e1ef79d915f4337731405f248596f147e4ce391048edbe43c8d15`
- unit-erratum certification record (GPT 6.3 Astra): `9711b54dd523df8f16bdf39589e3cf9bde9eb39b4b2b5b9afdd95b0e7a678e30`
- final-table certification record (Gemini 4 Neon): `2492e92b9b8d73ecc7022884d68569e4401df231e19012c41eb9ed54d362856a`
- v1 inputs: as listed in `v1_inputs`.

The records, their preregistrations, code, run outputs and logs are not shipped; all text here is newly written.
