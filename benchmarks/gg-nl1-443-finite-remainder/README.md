# g g -> t tbar H, n_l^1: 443/443 IR pole closure and finite remainder H^(2,gg,n_l^1) (archived500)

Package type `channel_closure_and_finite_remainder`. **new_graphs = 0**: all 443 graphs of cell `gg-two_loop_born-1`
are already public (the last two, D0937 = D0939, since the base commit). This package re-assembles the complete
443-graph n_l^1 two-loop sum **directly from the live public `benchmarks/` packages**, closes its four pole orders
against first-principles Catani and Becher-Neubert predictions, checks the 4D RGE, and publishes M^(2)(eps^0) and the
finite remainder **H^(2,gg,n_l^1)** at both scales with two side-by-side one-loop uncertainty budgets.

- channel: `g g -> t tbar H (n_l^1, 443/443 graphs)`; cell `gg-two_loop_born-1`; every graph keyed by `(stable_id, cell)`
- event: `archived500` (sqrt(s) = 500 GeV, m_t = 173.3 GeV, m_H = 125 GeV); no other event
- decision: **release-with-label**
- quantity: 2 Re<M0|M2> per light flavour (bare), helicities and colours summed (unaveraged), g_s = y_t = 1,
  (16 pi^2)^-2 included, GeV^-2, 't Hooft-Veltman scheme, exp measure (exp(2 gamma_E eps)); charts `exp|mu2=1`
  (mu^2 = 1 GeV^2) and `exp|mu=mt` (mu = m_t)
- UV: MSbar alpha_s with n_l = 5 light flavours and the top quark decoupled; on-shell top mass, Yukawa and wave function
  (exact in eps). IR: Catani and Becher-Neubert (massive) operators.
- gate_B = 1e-6 x |B|^2 / (16 pi^2)^2 = 1.1008155092304e-13 GeV^-2 (Born recomputed from Dirac traces)
- credits: **Claude Opus 5.5** (producer opJJ-v1 and opJJ-v2, packaging), **Gemini 4 Neon** (independent review
  neon-v38 of the closure and H^(2): PASS-WITH-FINDINGS, release-with-label), **GPT 6.3 Astra** (independent review
  astra-v33 of the 58-digit one-loop M1(eps^1): PASS-WITH-FINDINGS, eligible for archived500 projected-packet substitution)

Verify (standard library only, writes nothing; exit 0 = PASS):

```
python3 -B verify.py                      # standalone; adds the live 443-graph re-assembly when the repository is present
python3 -B verify.py --with-repo          # require the live re-assembly
python3 -B verify.py --negative-controls  # also run the 15 negative controls (each must fail loudly)
python3 -B verify.py --inject NAME        # one control applied: the checks must fail (exit 1)
python3 -B verify.py --json               # machine-readable report
```

## Headline

H^(2,gg,n_l^1) (per light flavour, exp measure, GeV^-2), central values with the **upgraded certified M1(eps^1)**
packet (budget A) and with the **legacy** `inputs.json` packet (budget B):

| scale | scheme | H^(2) upgraded M1(eps^1) | H^(2) legacy inputs.json | shift / gate_B |
|---|---|---|---|---|
| mu^2 = 1 GeV^2 | Becher-Neubert | -1.0570881547103220668e-4 | -1.0570881547103310921e-4 | 8.20e-6 |
| mu^2 = 1 GeV^2 | Catani | -1.0254736313103583104e-4 | -1.0254736313103679487e-4 | 8.76e-6 |
| mu = m_t | Becher-Neubert | -8.9868186469425883430e-6 | -8.9868186469427449287e-6 | 1.42e-6 |
| mu = m_t | Catani | -9.5591893715227302474e-6 | -9.5591893715229196325e-6 | 1.72e-6 |

Full 40-digit values: `results.json` `closure.scales.*.H2_finite_remainder` (and `headline`).

Uncertainty of H^(2,gg,n_l^1), linear, in units of gate_B:

| budget | mu^2 = 1 GeV^2 | mu = m_t |
|---|---|---|
| (A) upgraded M1(eps^1), baseline (master + packet rounding) | **0.42770** (0.4276989) | **0.427604** |
| (A) upgraded M1(eps^1), including the binary64 one-loop coefficient floor | **0.4816** (0.4816215) | **0.4299** (0.4298820) |
| (B) legacy inputs.json M1(eps^1) | **109.20** (109.1975) | **109.20** (109.1960) |

Both budget-A totals are **below 0.50 x gate_B at both scales**. Budget A: two-loop 443-graph u_lin 0.4276989 / 0.4276040
(dominated by the 31-graph D0955 subtotal stability diagnostic, booked once, 0.4275 x gate_B) + one-loop 2.1e-36 / 4.3e-38
(baseline) or 0.0539 / 0.00228 (with the binary64 floor: 5.94e-14 GeV^-2 at mu = m_t, transported from the published
rounded absolute errors). Budget B: 0.428 two-loop + 108.77 (99.61%) from the legacy master_abs_error[eps^1] =
2.836144581433942e-9. The certified two-loop figures book the larger pre-erratum (v1) uncertainties of
D0943/D0945/D0949/D0951; the live errata-v2 ledger gives 0.4276979 / 0.4275846 (baseline) and 0.4816204 / 0.4298626 (with
floor), also shown in `results.json`.

## Not met, failed or disclosed (read first)

- The eps^-1 pole residual at mu^2 = 1 GeV^2 is 1.422e-4 x gate_B (Becher-Neubert; Catani 1.4219e-4): below the
  1.5e-4 gate, but 1.83 x the linear sum u_lin(eps^-1) of the public per-graph uncertainties. It is set by the public
  inputs; the UV/IR operators agree with the independent review to < 1e-38 GeV^-2.
- The certified two-loop budget uses the pre-erratum (v1) uncertainties of the four errata-v2 Md5b063bf99 graphs
  (conservative); the live ledger carries the smaller v2 ones. Both are reported; the headline uses the larger one.
- Budget A is limited by **binary64 one-loop coefficient weights** (5.94e-14 GeV^-2 at mu = m_t); only the one-loop masters
  are 58-digit. No claim of high-precision numerator weights.
- Budget B is the legacy packet, unchanged on disk; it is reported side by side, not replaced.
- Central H^(2) shift from the upgraded packet: 8.20e-6 / 1.42e-6 x gate_B here (legacy packet read as its JSON decimal
  text, as in the closure engine) vs 8.135e-6 / 1.422e-6 in the upgrade review (legacy packet read as binary64). The
  difference, 7.0e-21 GeV^-2 (6.4e-8 x gate_B) at mu^2 = 1 GeV^2, is the representation of the legacy numbers; `verify.py`
  reproduces both. The upgraded packet moves the pole predictions by <= 4.1e-19 GeV^-2 (3.7e-6 x gate_B).
- The producer record (opJJ-v1) differs from the live assembly by 2.34e-20 GeV^-2 (2.13e-7 x gate_B) at eps^0: its base
  read 16-digit binary64 values of `gg-wp6-14hosts-amflow-upgrade`, the live assembly their 30-digit `value_30d`
  (neon-v38 FINDING-6). The producer's eps^-4 and eps^-3 came from a stale 57aeeab5 snapshot; here all five orders are
  live (neon-v38 FINDING-3 closed: eps^-4 residual 2.21e-10 / 2.68e-11 x gate_B, eps^-3 3.96e-7 / 3.98e-7 x gate_B,
  u_lin(eps^-3) 5.96e-5 / 6.71e-7 x gate_B instead of 12.54 / 0.287).
- The producer's diagnostic `harness_value` strings had lost their e-11 exponent (neon-v38 FINDING-1); this package writes
  1.19735452010e-11 / 1.19733969155e-11 GeV^-2 with exponents, and every exact zero as "0" (FINDING-5a).
- 26 graphs are released twice at equal priority (`gg-light-massless72` with `t1-family-born-values` or
  `gg-exact-colour-zero-graphs`); the record with the smaller u(eps^0, mu^2 = 1 GeV^2) is used and the two agree within
  their combined uncertainty on every order and scale (checked).
- Five older packages carry no MANIFEST.sha256; every file read from them is pinned by sha256 in `results.json`.
- At the base commit the dashboard item list still marks D0937 and D0939 as partial; the dashboard recount is a
  separate commit. Both graphs are public in `benchmarks/md5b063bf99-d0937-d0939` and are in the ledger.

## Required labels (verbatim)

From the independent review **neon-v38** (Gemini 4 Neon):

> archived500 kinematic point only; gg n_l^1 channel only (not an all-flavour or complete double-virtual result); MUST display explicit H^(2,gg,n_l^1) uncertainty budget split: 0.42770 x gate_B (exp|mu^2=1) / 0.42760 x gate_B (exp|mu=m_t) (0.428 x gate_B < 0.43 x gate_B) from the complete 443-graph two-loop amplitude (dominated by the 31-graph D0955 subtotal stability diagnostic booked once at 0.4275 x gate_B) vs 108.77 x gate_B (1.197355e-11 / 1.197340e-11 GeV^-2, 99.61% of total) from legacy public one-loop M^(1)(eps^1) master_abs_error[eps^1] = 2.836144581433942e-9, total u_lin = 109.20 x gate_B (1.202063e-11 / 1.202047e-11 GeV^-2). Pre-packaging hygiene fixes required: (1) repair string-slice truncation dropping 'e-11' in G4_M1_eps1_audit.reconstruction.*.harness_value, (2) format exact-zero strings as '0' instead of '0.000...e+40', (3) refresh orders eps^-4 and eps^-3 from 83494de0 so u_lin(eps^-3, mu^2=1) drops from 12.54 x gate_B to 5.96e-5 x gate_B.

> archived500 kinematic point only; physically normalised 1/((16 pi^2)^2 m_t^2) (GeV^-2, m_t = binary64(173.3) GeV); D0939 = D0937 identically (certified Stage 3 + basis-bridge exact equality); published uncertainties (25.71 digits at eps^-1, 27.62 digits at eps^0, outward-rounded to u_abs) use a conservative 10x geometric-growth Cauchy-aliasing model from the r = 1/512, N = 16 circle (not a formal analytic remainder proof; 2e17x wider than 4-route integration agreement of 43.0-49.9 digits). Clean redundant '2' in conventions.value_2ImF and second_minus2ReF prose strings upon packaging.

> archived500 kinematic point only; physically normalised 1/((16 pi^2)^2 m_t^2) (GeV^-2, 't Hooft-Veltman / exp and raw charts); exact errata v2 dividing public v1 values and uncertainties by exact rational binary64(173.3) = 3048725841497293/17592186044416 GeV, superseding the 1/m_t-normalised public v1 tables (0 discrepancies, 0 outward-rounding/zero-floor/chart-transport shortfalls across all 160 cells).

All three hygiene fixes of the first label are applied in this package. The 0.42760 of that label is the rounded
0.427604 (astra-v33).

From the independent review **astra-v33** (GPT 6.3 Astra), all five R5 disclosures:

> Born-projected gluon interference through epsilon order one, archived500 only, unaveraged, GeV^-2, decoupled top, five light flavours, 't Hooft-Veltman, binary64 weights.

> Baseline master and packet rounding convention at most 0.4277 x gate_B. One-loop contribution below 1e-35 x gate_B.

> Including binary64 coefficient sensitivity of 5.94e-14 GeV^-2 at the top scale, use 0.4816 / 0.4299 x gate_B for exp at unit squared scale / top scale. Both below 0.50.

> Transport the published rounded absolute errors from the top scale. Transporting only unrounded numerator sensitivity gives 0.48151 at unit squared scale.

> Use the projected packet with its rounding allowance or add table rounding to internal scalar errors. No claim of high-precision numerator weights.

Package labels:

> archived500 only (sqrt(s) = 500 GeV, m_t = 173.3 GeV, m_H = 125 GeV); gg n_l^1 channel only (cell gg-two_loop_born-1, 443/443 graphs; not an all-flavour or complete double-virtual result).

> Quantity: 2 Re<M0|M2> bare and H^(2,gg,n_l^1), per light flavour, helicities and colours summed (unaveraged), g_s = y_t = 1, (16 pi^2)^-2 included, GeV^-2, 't Hooft-Veltman scheme, exp measure (exp(2 gamma_E eps)); UV: MSbar alpha_s with n_l = 5 light flavours and the top quark decoupled, on-shell top mass, Yukawa and wave function.

> H^(2,gg,n_l^1) uncertainty, (A) certified 58-digit one-loop M1(eps^1) packet: baseline master + packet rounding 0.42770 x gate_B (exp|mu^2=1) / 0.427604 x gate_B (exp|mu=m_t) (one-loop master part < 1e-35 x gate_B); including the binary64 one-loop coefficient roundoff (5.94e-14 GeV^-2 at mu = m_t, transported from the published rounded absolute errors) 0.4816 / 0.4299 x gate_B, both < 0.50 x gate_B. Binary64 one-loop weights: no claim of high-precision numerator weights.

> H^(2,gg,n_l^1) uncertainty, (B) legacy benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json packet (unchanged on disk): 109.20 x gate_B total = 0.428 x gate_B two-loop + 108.77 x gate_B (99.61%) from master_abs_error[eps^1] = 2.836144581433942e-9.

> The two-loop 443-graph u_lin at eps^0 is dominated by the 31-graph D0955 subtotal stability diagnostic, booked once (0.4275 x gate_B). The certified budget books the larger pre-erratum (v1) uncertainties of D0943/D0945/D0949/D0951; the live errata-v2 ledger sum is smaller (both shown).

> Certification chain: Claude Opus 5.5 (producer opJJ-v1, opJJ-v2; packaging), Gemini 4 Neon (independent review neon-v38: PASS-WITH-FINDINGS, release-with-label), GPT 6.3 Astra (independent review astra-v33: PASS-WITH-FINDINGS, eligible for archived500 projected-packet substitution).

## Pole closure (443/443, live assembly)

Prediction = UV counterterms + IR operator acting on the lower-order amplitudes; residual = 443-graph sum - prediction.
Gate: |residual| < 1.5e-4 x gate_B for every order, both scales, both IR schemes: **16/16 pass**.

| scale | order | 443-graph sum (GeV^-2) | Catani residual / gate_B | Becher-Neubert residual / gate_B | u_lin / gate_B |
|---|---|---|---|---|---|
| mu^2 = 1 GeV^2 | eps^-4 | -2.4324e-23 (prediction 0) | 2.21e-10 | 2.21e-10 | 6.06e-11 |
| mu^2 = 1 GeV^2 | eps^-3 | +2.2016310184604e-7 | 3.96e-7 | 3.96e-7 | 5.96e-5 |
| mu^2 = 1 GeV^2 | eps^-2 | -5.8111330798662e-6 | 1.18e-5 | 1.18e-5 | 6.10e-5 |
| mu^2 = 1 GeV^2 | eps^-1 | +6.4369594537952e-5 | 1.4219e-4 | 1.4220e-4 | 7.77e-5 |
| mu = m_t | eps^-4 | +2.9533e-24 (prediction 0) | 2.68e-11 | 2.68e-11 | 6.06e-11 |
| mu = m_t | eps^-3 | +2.2016310184604e-7 | 3.98e-7 | 3.98e-7 | 6.71e-7 |
| mu = m_t | eps^-2 | -1.2713486108997e-6 | 3.43e-6 | 3.43e-6 | 1.19e-6 |
| mu = m_t | eps^-1 | -8.6511344395189e-6 | 1.782e-5 | 1.781e-5 | 7.24e-6 |

M^(2)(eps^0), the bare 443-graph sum: -4.4575147860176700938e-4 (mu^2 = 1 GeV^2) and -3.2146763255376194851e-5 (mu = m_t),
u_lin 0.4276979 / 0.4275846 x gate_B (live), 0.4276989 / 0.4276040 (certified envelope), u_quad 0.4274669 / 0.4274516.

**4D RGE**: integrating dH^(2,BN)/dln(mu) from mu^2 = 1 GeV^2 to mu = m_t (20-node Gauss-Legendre) reproduces the direct
H^(2,BN)(m_t) - H^(2,BN)(1 GeV) to a relative 1.119e-12 (legacy packet; 1.135e-12 upgraded; 9.8e-4 x gate_B), gate 1e-11;
the mismatch (-1.08e-16 GeV^-2) is of the size of the transported pole residuals (-1.11e-16 GeV^-2).

## Ledger (443/443)

Built live from the public packages at the base commit: 443 unique `(stable_id, cell)` keys, 0 duplicates, 0 missing,
0 imputed; 184 earlier records superseded by later precision upgrades. Roles: 376 single graphs, the 50-graph n_l n_h
group (one published sum on its anchor, 49 members), the 101 factorised top-current graphs with the D0955 31-graph
pooled stability diagnostic booked once, 6 Md5b063bf99 graphs (D0937 = D0939, D0943/D0945, D0949/D0951, exact
1/binary64(173.3)^2), 4 scaleless and 6 exact colour zeros. Every value and its booked uncertainty (eps^-4..eps^0, both
scales, 34 digits) is in `results.json` `ledger.graphs`, with the source package and superseded sources of each graph.
33 package MANIFEST.sha256 files are verified on every live read and every file read is sha256-pinned.

## What verify.py checks

manifest; pins (file and content sha256 of the producer and review records, base commit); metadata (new_graphs = 0,
443 graphs, archived500 only); ledger (443 unique keys, pinned key digest, 0
duplicates / missing / imputed, D0955 booked once, the six Md5b063bf99 graphs); formatting (exact zeros "0", no
exponent-less long GeV^-2 values); required labels verbatim (sha256-pinned and present in this README); physics (Born and
m dB/dm from Dirac traces, SU(3) colour correlators, Ward identity, two-loop on-shell mass n_l term vs closed form,
light-loop packet vs analytic, golden one-loop gauge M1, one-loop pole closure); closure (sums, UV, Catani and
Becher-Neubert IR, 16 pole components, M^(2)(eps^0), H^(2) with both packets, both budgets, RGE: all recomputed and equal to
`results.json`); cross-checks (independent review neon-v38 to < 1e-15 x gate_B, producer to 2.13e-7 x gate_B, upgrade review
central shift in both representations); live (repository present: all 443 graphs re-read, every MANIFEST.sha256, every
read file's sha256, the one-loop snapshot, the dashboard key list; exact reproduction of the ledger); privacy (0 hits).

Negative controls (each must fail loudly): manifest tamper, drop one graph (442/443), duplicate graph, revert the
1/m_t^2 normalisation of the six Md5b063bf99 graphs (eps^-1 residual ~1e6 x gate_B), D0937 eps^-1 x 1.001, corrupt RGE
scale transport, double-book D0955, break the u_lin budget, inject an exponent-less e-11 string, inject a "0.000e+40" zero,
inject the bare scheme abbreviation, remove an astra-v33 label, remove a neon-v38 label, tamper with the upgraded M1
packet, privacy canary.

## Files

- `results.json`: `failed_or_unmet_first`, metadata, required labels, certified inputs, the 443-graph ledger, public
  source pins, one-loop input snapshot, upgraded M1(eps^1) packet, budgets, physics, closure, cross-check references,
  headline
- `verify.py`: the verifier (standard library only)
- `MANIFEST.sha256`: sha256 of every file
