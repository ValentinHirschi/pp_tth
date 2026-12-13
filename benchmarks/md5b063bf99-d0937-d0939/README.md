# Md5b063bf99 gg n_l^1: D0937 = D0939 released with label (archived 500 GeV point only)

The final two gg -> t tbar H two-loop n_l^1 graphs: D0937 and D0939 of the non-planar integral family **Md5b063bf99**
(dashboard family `light-box-both-beams-top-line`, cell `gg-two_loop_born-1`), a closed light-quark loop attached to both
incoming gluons and to the top line, with the 8-line non-planar top sector. Both are new and both are
**release-with-label**; 0 plain release, 0 withheld.

| display name [cell] | stable_id | decision |
|---|---|---|
| D0937 [gg-two_loop_born-1] | `9c3ea7907140e0a1bf78134d2919657a` | release-with-label |
| D0939 [gg-two_loop_born-1] | `93d3e33e72a58a17083dcf44f8afdd64` | release-with-label |

**Coverage.** With this pair public gg n_l^1 coverage goes from 441/443 to **443/443 (100.0%)**, all n_l^1 (gg + q qbar)
from 528/530 to **530/530 (100.0%)**, the six Md5b063bf99 graphs of the dashboard family `light-box-both-beams-top-line`
(D0937, D0939, D0943, D0945, D0949, D0951) from 4/6 to **6/6**, all 12 Md5b063bf99 graphs of `gg-two_loop_born-1` from
10/12 to 12/12, and public two-loop graphs
from 2,322 to **2,324 / 4,482 (51.9%)** (dashboard snapshot of the base commit plus this package; nothing in
`dashboard/` is changed here). The four earlier Md5b063bf99 graphs (D0943, D0945, D0949, D0951) receive an exact unit
erratum v2 in the same commit, so all six share one normalisation.

**D0939 = D0937** identically to all orders in eps: one table serves both, and `verify.py` checks the two tables are equal.

**Key every graph by (stable_id, cell), never by display name.** The names D0937 and D0939 also belong to two different
graphs of the n_l^0 cell `gg-two_loop_born-0`:

- D0937 [gg-two_loop_born-0] = `143bbcb9f2ad0e53fb245c9052af7f12` (planar two-loop boxes), not in this package;
- D0939 [gg-two_loop_born-0] = `b1c05dec4cdd5f0b496bae8a1b28bed2` (planar two-loop boxes), not in this package;

**What these numbers are.** Each entry is a bare single Feynman-gauge graph at one kinematic point (the archived event,
sqrt(s) = 500 GeV, m_t = binary64(173.3) GeV). A single graph is not gauge invariant and not a physical observable on
its own. No other phase-space point is included.

## Required labels (verbatim, binding)

Carried verbatim in `results.json` (`required_labels_verbatim`, top level and per graph; sha256 pinned in `verify.py`):

> archived500 only; physically normalised 1/((16 pi^2)^2 m_t^2) (m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV, 't Hooft-Veltman / exp and raw charts, GeV^-2)

> D0939 = D0937 identically to all orders in eps (independently verified from raw diagrams & colour/Dirac traces)

> Uncertainties (25.71 digits at eps^-1, 27.62 digits at eps^0) use a conservative 10x Cauchy-aliasing geometric-growth model on the r = 1/512, N = 16 contour (not a formal analytic remainder proof; 2e17x wider than the 43.0-49.9 digit 4-route integration spread)

> Three-model certification chain explicitly credited (Claude Opus 5.5, GPT 6.3 Astra, Gemini 4 Neon)

> archived500 kinematic point only; physically normalised 1/((16 pi^2)^2 m_t^2) (GeV^-2, m_t = binary64(173.3) GeV); D0939 = D0937 identically (certified Stage 3 + basis-bridge exact equality); published uncertainties (25.71 digits at eps^-1, 27.62 digits at eps^0, outward-rounded to u_abs) use a conservative 10x geometric-growth Cauchy-aliasing model from the r = 1/512, N = 16 circle (not a formal analytic remainder proof; 2e17x wider than 4-route integration agreement of 43.0-49.9 digits). Clean redundant '2' in conventions.value_2ImF and second_minus2ReF prose strings upon packaging.

## Values (`results.json`)

`graphs[i].values_GeV-2[convention][component][order]` holds the science orders eps^-4..eps^0 in the 4 charts
`raw|mu=m_t`, `exp|mu=m_t`, `raw|mu^2=1GeV^2`, `exp|mu^2=1GeV^2` ('t Hooft-Veltman scheme) and both signed components:

- `value_2ImF` = Im(S_n) * NORM_phys = 2 Im(S_n) / ((16 pi^2)^2 m_t^2) GeV^-2 and `second_minus2ReF` = -Re(S_n) *
  NORM_phys = -2 Re(S_n) / ((16 pi^2)^2 m_t^2) GeV^-2, with NORM_phys = 2/((16 pi^2)^2 m_t^2) =
  2.670505115049579249364137027991941471348066092e-9 GeV^-2 and m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV
  exactly. S(eps) is the bare Born-projected interference of the single Feynman-gauge graph, summed over helicities and
  colours, g_s = y_t = 1, no averaging; masters in raw normalisation d^Dk/(i pi^(D/2)) per loop, D = 4 - 2 eps,
  m_t = mu = 1.
- Charts: exp = exp(2 gamma_E eps) x raw; mu^2 = 1 GeV^2 = exp(L eps) x (mu = m_t), L = 2 ln(1 GeV^2/m_t^2).
- **Nonzero orders** eps^-1, eps^0: `value` (46 significant digits, the central "lower" route), `u_total`, `u_abs_35d` =
  ceil35(u_total) and `u_abs` = the 18-digit ceiling of the smallest binary64 >= `u_abs_35d` (use `u_abs`).
- **Zero orders** eps^-4..eps^-2: STRUCTURAL-ZERO, shipped as `0 +- bound`, with the `computed_residual` kept;
  `bound_total` = |computed residual| + propagated uncertainty + half-ULP, outward-rounded as above.
- `diagnostic_orders` adds eps^-8..eps^-5 (structural zeros with bounds) and eps^1 (not a science order), same layout.
- `routes_GeV-2_both` holds both integration routes ("lower", central; "quadlow"), `bare_uncertainty_components` and
  `aliasing` the full uncertainty budget, all verbatim from the certified table.

**Zero numerical regeneration.** Every value, `u_total`, `u_abs_35d`, `u_abs` and bound is copied verbatim from the
certified table (file sha256 `f984e13ab7409e8c5ddb07e386996f73558c68716b283cc39e2716cd50b5faff`); `verify.py` pins the sha256 of the canonical
JSON of every table. Only the conventions prose is cleaned: it now states Im(S_n) * NORM_phys, where NORM_phys already
contains the factor 2.

D0937 = D0939, `raw|mu=m_t` (GeV^-2):

| order | value_2ImF | second_minus2ReF |
|---|---|---|
| eps^-4 | 0 +- 1.55767288279745180e-38 (STRUCTURAL-ZERO (computed residual kept)) | 0 +- 1.55767306875721952e-38 (STRUCTURAL-ZERO (computed residual kept)) |
| eps^-3 | 0 +- 1.69031507048193687e-37 (STRUCTURAL-ZERO (computed residual kept)) | 0 +- 1.69031514278624289e-37 (STRUCTURAL-ZERO (computed residual kept)) |
| eps^-2 | 0 +- 1.20328161487035868e-36 (STRUCTURAL-ZERO (computed residual kept)) | 0 +- 1.20328164320787010e-36 (STRUCTURAL-ZERO (computed residual kept)) |
| eps^-1 | 3.745429455950199812879020211963827110142041738e-10 +- 7.32337339622911830e-36 | -1.429428867935993909905390850260487869478121780e-9 +- 7.32337339622911830e-36 |
| eps^0 | 1.684677240474376102978666374024817074217883466e-7 +- 4.06420760554707717e-35 | 1.574141665729649763007860494281428478582654757e-7 +- 4.06420760554705953e-35 |

D0937 = D0939, `exp|mu^2=1GeV^2` (GeV^-2):

| order | value_2ImF | second_minus2ReF |
|---|---|---|
| eps^-4 | 0 +- 2.09640827231569434e-38 (STRUCTURAL-ZERO (computed residual kept)) | 0 +- 2.09641116843201053e-38 (STRUCTURAL-ZERO (computed residual kept)) |
| eps^-3 | 0 +- 5.14741941920872556e-37 (STRUCTURAL-ZERO (computed residual kept)) | 0 +- 5.14742044220998631e-37 (STRUCTURAL-ZERO (computed residual kept)) |
| eps^-2 | 0 +- 7.69424516231228219e-36 (STRUCTURAL-ZERO (computed residual kept)) | 0 +- 7.69424546787621859e-36 (STRUCTURAL-ZERO (computed residual kept)) |
| eps^-1 | 3.745429455950199812879020211963826178008343862e-10 +- 8.30669598476093838e-35 | -1.429428867935993909905390850260486875744740073e-9 +- 8.30669598476093838e-35 |
| eps^0 | 1.611769963691744465060774655941813350971053502e-7 +- 7.16457289640174086e-34 | 1.852389507109041621937925871397357082565522591e-7 +- 7.16457289640173915e-34 |

## Uncertainty model

The published uncertainties (25.71 digits at eps^-1, 27.62 digits at eps^0) are a
conservative model, not a formal analytic remainder proof: 10 x the sum of the route difference, the path A / path B2
difference, the Decimal / mpmath difference and two Cauchy-aliasing estimates of the 16-point Laurent extraction on the
|eps| = 1/512 circle (alias_B from the nearest singularity R_sing = 0.206009 of master 123, propagated linearly through the
master coefficients |c_j|). It is about 2e17 times wider at eps^-1 than the spread of the four independent integration
routes, which agree to 43.0188-49.8822 digits.

## How the values were obtained and certified

A three-model chain, each link certified by a different model from the one that produced it:

1. **Stage 3 exact reduction** (GPT 6.3 Astra): all 4,775 Born-projected numerator words of D0937 = D0939 reduced exactly
   to 122 masters. Independent own-IBP certification on fresh primes (Claude Opus 5.5): PASS-WITH-FINDINGS.
2. **Phase 4C** (Claude Opus 5.5): exact bivariate differential equation of the non-planar 8-line top sector and a
   126-master two-route contour solve at the archived point. Clean-room certification (Gemini 4 Neon):
   PASS-WITH-FINDINGS; all 126 masters above 30 true Laurent digits.
3. **Basis bridge, identity and units** (Claude Opus 5.5): the 57-row 122 -> 126 basis change T(eps), verified on two fresh
   62-bit primes with 0 mismatches; D0937 = D0939 to all orders in eps from the raw diagrams (loop-momentum reflection,
   charge-conjugation transpose of the Dirac trace, SU(3) completeness -1/3 in either orientation, valid in arbitrary
   dimension); and the physical 1/binary64(173.3) normalisation. Independent certification (GPT 6.3 Astra):
   CERTIFIED-READY on all four items.
4. **Final serialised tables** (Claude Opus 5.5): contraction of all 126 masters with the exact coefficients, two routes.
   Clean-room certification (Gemini 4 Neon): PASS-WITH-FINDINGS, release-with-label; NORM_phys to
   1.7881e-46 relative; 80 main and
   80 diagnostic cells, 160 uncertainty chains and
   60 chart transports with 0 value,
   0 zero-floor, 0 rounding and
   0 chart shortfalls. With this pair the 443-graph gg n_l^1 amplitude closes the blind
   Catani and Becher-Neubert pole predictions at the archived 500 GeV point.

Credits: Producer of the 1/m_t^2 tables and of Phase 4C: Claude Opus 5.5. Stage 3 exact reduction: GPT 6.3 Astra. Independent certifications: Claude Opus 5.5 (Stage 3), Gemini 4 Neon (Phase 4C and the final tables), GPT 6.3 Astra (basis bridge, D0937 = D0939, unit erratum). Release steward: Claude Opus 5.5.

## Findings carried

`results.json` `findings_carried` lists them: the uncertainty model is a conservative estimate rather than a proof (label
carried); the redundant factor 2 of the certified table's conventions prose is cleaned here, numbers unchanged; Phase 4C
inherits 34 boundary values from the certified earlier stage; finite-field checks are sampled and route agreement does
not bound common aliasing (covered by the 10x model); the Stage 3 certification is cut-based; the private records are not
shipped and this package passes a 0-hit privacy scan.

## Verify

```
python3 -B verify.py
python3 -B verify.py --negative-controls
```

Standard library only, no network, writes nothing. It checks the manifest; the inventory; the certified-table digests
(every value, uncertainty and bound bit for bit, including the diagnostic orders, routes and uncertainty budget);
D0939 == D0937; outward rounding and zero floors; chart transport between all 12 ordered chart pairs; the exact NORM_phys,
the 10x uncertainty rule, central value = lower route and |lower - quadlow| <= u; the required labels; clean prose (no
redundant 2, no bare scheme abbreviation); disjointness from sibling packages; a sha256-based privacy scan; and this
README. `--negative-controls` then runs 14 tampered copies in memory (central-value shift, 1-ULP u_abs drop, zero-floor
breach, chart corruption, D0939 != D0937 at eps^-1 and at eps^1, manifest tamper, bare scheme abbreviation, dropped label,
privacy canary, simulated overlap, missing 1/173.3 factor, redundant-2 prose, digit-label mismatch); each must fail loudly.
Exit status 0 means PASS.

## Inputs (pinned by sha256, not shipped)

- certified 1/m_t^2 table: `f984e13ab7409e8c5ddb07e386996f73558c68716b283cc39e2716cd50b5faff`
- Stage 3 certification record (Claude Opus 5.5): `6c87cafe7e3af7be674fae9091d6794333f7a2a6572bd9407cc1c0a1672ed1ca`
- Phase 4C certification record (Gemini 4 Neon): `14cb810f886184ce5c4515cd8deaf34a8ee2b3aaef40b2cd1508dd8ee484ca81`
- basis bridge / identity / unit certification record (GPT 6.3 Astra): `9711b54dd523df8f16bdf39589e3cf9bde9eb39b4b2b5b9afdd95b0e7a678e30`
- final-table certification record (Gemini 4 Neon): `2492e92b9b8d73ecc7022884d68569e4401df231e19012c41eb9ed54d362856a`

The records, their preregistrations, code, run outputs and logs are not shipped; all text here is newly written.
