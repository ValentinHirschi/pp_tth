# gg, q q̄ → t t̄ H: gluon-loop and ghost-loop bubble insertions on massive two- and three-point hosts (n_l⁰)

This package gives the bare two-loop interference 2⟨B|M_G⟩ of **108 directed native graphs**. In each graph, a gluon loop or a ghost loop dresses a gluon inside a one-loop subgraph ("host") that has a massive top line: a top self energy, a vertex correction on the top line, or a top–gluon–gluon three-point function. The values cover two events, two scales and two loop measures, from ε⁻³ to ε⁰, with separate uncertainties for Re and Im.

**These are gauge-dependent building blocks.** Every individual gluon-loop or ghost-loop graph is a Feynman-gauge piece with no physical meaning on its own. The only sum formed here is the gluon-loop + ghost-loop pair on one host: its bubble is transverse, but the pair is still not gauge invariant and is **not a channel or amplitude total**. No combination of these graphs with each other or with any other class may be read as a cancellation; which classes combine gauge invariantly is an expectation, not something this package checks. No counterterm of any kind is included. The package adds no new directed ID to any published class, and nothing here may be added on top of a published class.

## What is computed and how

On a fixed host, inserting a massless bubble into the dressed gluon gives
i X G(ε) [c_g^X g_{μν}/(−k²)^{1+ε} + c_L^X k_μk_ν/(−k²)^{2+ε}]/(16π²), with G = Γ(ε)Γ(1−ε)²/Γ(2−2ε) and D = 4 − 2ε. The coefficients (Feynman gauge; symmetry factor ½ of the gluon loop and the closed-loop signs included) are:

| bubble | colour X | c_g | c_L |
|---|---|---|---|
| one light quark | T_F | −2(D−2)/(D−1) | −2(D−2)/(D−1) |
| gluon loop | C_A | (6D−5)/(4(D−1)) | (7D−6)/(4(D−1)) |
| ghost loop | −C_A | −1/(4(D−1)) | (D−2)/(4(D−1)) |

Each n_l⁰ graph therefore equals the light-quark graph on the same host (the "partner", one flavour, full colour), split into its metric (g_{μν}) and longitudinal (k_μk_ν) parts:

- gluon loop = (C_A/T_F) [a_g · partner_metric + b_g · partner_long], with a_g = −(19−12ε)/(16(1−ε)) and b_g = −(11−7ε)/(8(1−ε));
- ghost loop = (C_A/T_F) [a_h · partner_metric + b_h · partner_long], with a_h = −1/(16(1−ε)) and b_h = 1/8;
- pair = (C_A/T_F) r(ε) · partner, with r = −(5−3ε)/(4(1−ε)) = −(3D−2)/(4(D−2)), the same for both parts (transverse).

The products are Laurent series in ε with exact rational Taylor coefficients (`laurent.py`).

### Where the partners come from

| part | graphs | hosts | partner metric / longitudinal parts |
|---|---|---|---|
| `results.json` R-public | 12 q q̄ | 6 | public split, `../qqbar-topline-eight-bubble` (both events) |
| `results.json` S+L | 28 gg | 14 top self energies, 6 host families | two code-disjoint evaluations (below); checked against the public partner totals `../two-loop-gg-short-light-union.json.gz` (2Re, 500 GeV, μ = m_t) |
| `results-pilot.json` | 52 gg | 26 three-point (22 Abelian, 4 four-gluon vertex) | gg light-bubble three-point pilot at 500 GeV (independent review: release after fixes; the 26 triangles validated at metric 5e-11, longitudinal 4e-8 relative); **no 1 TeV in that pilot**, so at 1 TeV the partner is this package's own evaluation (status per event below) |
| `results-pilot.json` | 8 q q̄ + 8 gg | 8 three-gluon-vertex hosts | three-gluon top-side pilot, both events (independent review: release after fixes, all values confirmed; triangles supported at 2e-8 relative through ε¹) |

**Pilot status is given per event** (`graphs[...].status`, one entry per event):

| graphs | 500 GeV (`archived500`) | 1 TeV (`authors1tev`) |
|---|---|---|
| 16 on the three-gluon top-side pilot | reviewed | reviewed |
| 12 on the gg light-bubble pilot that this package's independent review evaluated itself (D0336, D0732, D0456, D1602 and the eight four-gluon graphs D0395–D0398, D0946, D0947, D0950, D0951) | reviewed | independently checked by review `review/independent-review.json` |
| the other 40 on the gg light-bubble pilot | reviewed | own evaluation (engine 2, cross-checked by engine B), not reviewed |

Pilot partners are used no more precisely than their reviews support (see δ below). Precision levels confirmed by those independent reviews are quoted separately from this package's internal agreement levels (checks table).

### Two independent evaluations of every host family (`native/`)

- **Engine B** (`native/engine`): Feynman parameters, primary sectors with a Duffy split, tanh–sinh nodes, and a global projective contour deformation z_i = x_i − iλ x_i(∂_iF − 2F). The deformation keeps Σz = 1 and Im F ≤ 0 analytically. Numerically, the largest positive Im F/|F| over all sampled points is reported per λ in check `L2_deformation_scan`; any positive value is at the 1e-15 round-off level. The deformation strength is not fixed from one event: λ ∈ {0.25, 0.5, 0.7, 1, 2, 4} is scanned on every Abelian partner at both events and compared with the contour-free engine 2 (`L2_deformation_scan`). HV Dirac algebra uses an exact 4 + (D−4) split. ε is expanded under the integral. Abelian hosts only.
- **Engine 2** (`native/engine2`, no shared code): its own route reader; symbolic numerator tokens with D-dimensional index-pair reduction; helicity amplitudes in the chiral representation; and the joining parameter y between the two non-dressed lines. The dressed-line parameter is integrated in closed form, Q₁^C B(n+b+C, ν) ₂F₁(−C, n+b+C; n+b+C+ν; −P_y²/Q₁), with the −i0 carried analytically, so **no contour** is involved. The y-integral is split at the zeros of Q₁ and of Q₁ + P_y². Laurent coefficients come from a Cauchy circle in ε at 30 digits. On-shell lines are identified by the momentum identity (equal to ±p_t, ±p_t̄), not by a tolerance. It covers all 24 host families, including the three-gluon and four-gluon hosts.
- For the six self-energy families there is a third, hand-derived closed ₂F₁ form (`native/engine2/se_closed.py`).
- **Integer-power controls per family** (`native/controls/intpower.py`): the scalar host integral with the dressed line at power exactly 1, from engine B, engine 2 and **oneloopmaster** (Rust; B0/C0 through ε⁰). The libraries do not reach the actual integrals: the dressed power is 1 + ε or 2 + ε, and triangles beyond ε⁰ are not available. They serve as geometry controls of both integrators only. TIRust and ninjars were not needed; COLLIER was not used.

### Direct check of the relation

The gluon-loop and ghost-loop graphs D178/D077 (top self-energy host) and D182/D081 (q q̄ spanning-vertex host) are evaluated directly from their own native routes by engine 2. These evaluations use the bubble tensors from the Feynman rules and the route weights AutG(2) and the ghost-loop sign; they do not use the relation. They are compared with this package's values, and their sums with (C_A/T_F) r(ε) × the public partner total (check `R1_direct_pair`).

## Conventions

- **Quantity:** signed Re and Im of 2 Σ_{spins, colours} B\* M_G, in GeV⁻², unaveraged.
  - 16 helicity configurations; explicit SU(3).
  - g_s = |y_t| = 1; bare.
  - HV scheme (four-dimensional external states), Feynman gauge.
  - gg: physical polarisation sums with the **opposite beam as reference vector** (p₂ for the gluon of p₁ and vice versa), as in every partner input. Single-graph gg values depend on this reference: compare them only with values in the same reference. Every gg graph carries the field `gluon_polarisation_reference`.
- **Measures, per loop:** raw = (μ²)^ε/(16π²) d^Dk/(iπ^{D/2}); exp = raw × e^{γ_E ε}. Charts: `raw_mu2=1`, `raw_mu=mt`, `exp_mu2=1`, `exp_mu=mt`. The two-loop transport is (μ²)^{2ε} e^{2γ_E ε}.
- **Events:**
  - `archived500`: `../two-loop-complete-mixed-gg.json`, point "archived", m_t = 173.3 GeV, m_H = 125 GeV.
  - `authors1tev`: `../qqbar-bridge-partners/fixtures/authors1tev-point.json`, m_t = 175 GeV.
- **Format:** `results[event][chart][graph][component][order] = [Re, Im, δRe, δIm]`, orders ε⁻³ … ε⁰.
- **Analytic zeros:** ε⁻³ of every graph and ε⁻² of the four-gluon-vertex hosts are zero analytically. They are printed as exact zeros with zero δ, with the reason in `graphs[...].analytic_zeros`. The numerical noise of the inputs at those orders is measured in checks `Z1_eps_minus3` and `Z3_four_gluon_zero`.
- **Components:** `metric` and `long` (full colour), plus colour structures:
  - `CA_CF_*` (C_A C_F T_F) and `CA_mCA2_*` (−C_A² T_F/2) on Abelian hosts. Spanning-gluon hosts carry exact fractions −8 and 9 of the full colour; side hosts are pure `CA_CF`.
  - `CA_CA_*` on three-gluon-vertex hosts (a single structure).
  - Four-gluon-vertex hosts are given in **full colour only**: their colour factor contains a δ^{ab} piece and is not a single Casimir structure.
- **Pairs:** `pair_results[...][gluon+ghost]` with `pair_metric`, `pair_long` and `pair_total`.
- **Uncertainties δ:**
  - Public partners carry their published δ.
  - Pilot partners: max(pilot δ, 2 × |pilot − engine 2|, 2 × |pilot − engine B|, review level × graph scale). The review level is metric 5e-11 and longitudinal 4e-8 (gg light-bubble pilot), or 2e-8 (three-gluon top-side pilot). The graph scale is max |value| over ε⁻²…ε⁰.
  - Engine partners: the value is the engine-2 variant run (more nodes, larger t range, other ε circle), which is the better converged one; δ = 2 × max(|run − central run|, |engine 2 − engine B|, engine-B grid and λ spreads).
  - Four-gluon hosts at 1 TeV (D0395–D0398, D0946, D0947, D0950, D0951) have no second code in this package (engine B has no four-gluon vertex, the pilot no 1 TeV): δ = max(2 × the engine-2 run spread, the floor below). Their second evaluation is this package's independent review (`review/independent-review.json`), which evaluated all four four-gluon partners at both events and agrees with engine 2 to ≤ 1e-12 of the graph scale; this is cited per graph in `single_evaluation_events`. At 500 GeV the same hosts are checked against the reviewed pilot.
  - **Floor:** every non-zero entry has δ ≥ 1e-12 × the graph scale, the graph scale being max |value| over ε⁻²…ε⁰ of that part (metric or longitudinal) in the raw μ² = 1 chart. The floor is set on the raw μ² = 1 values and propagated linearly into the other charts and into the pairs. Analytic zeros stay exact zeros with zero δ. It is the level the independent review found sufficient: with it, the published δ alone covers every deviation of the review's own evaluations from the released values (0 of 1856 sampled entries outside δ). No value changed when the floor was introduced; only δ did.
  - δ propagates linearly through the exact coefficients.

## Checks (`results.json → checks`)

<!-- checks-table: generated by assemble/fill_readme.py -->

| file | check | type | measured | threshold | n | pass | what |
|---|---|---|---|---|---|---|---|
| results | `K_counts` | internal | 0.00e+00 | 0e+00 | 108 | yes | 108 graphs = 12 R-public + 28 S+L + 68 R-pilot; 54 hosts with one gluon-loop and one ghost-loop graph each; every graph on its partner's host family |
| results | `H_host_legs` | internal | 0.00e+00 | 0e+00 | 116 | yes | engine-2 route reader: loop propagators equal the study host strings |
| results | `R1_direct_pair` | direct | 1.40e-13 | 1e-11 | 60 | yes | gluon-loop and ghost-loop graphs evaluated directly from their own routes (D178/D077 on the top self-energy host, D182/D081 on the q qbar spanning-vertex host; bubble tensors from the Feynman rules, route weights AutG(2) and the ghost-loop sign) vs this package's values; and their sum vs (C_A/T_F) r(eps) x the public partner total |
| results | `R2_pair_transverse` | internal | 7.56e-16 | 1e-13 | 648 | yes | gluon + ghost graph = (C_A/T_F) r(eps) x partner, metric and longitudinal separately, every pair and event (r recomputed from -(3D-2)/(4(D-2))) |
| results | `P1_public_split_vs_engine2` | public input | 1.78e-13 | 1e-12 | 72 | yes | R-public partners: public metric/longitudinal split vs engine 2 |
| results | `P2_public_totals_SL` | public input | 1.56e-13 | 1e-11 | 84 | yes | S+L partners at 500 GeV: 2Re(metric + long), raw, mu = m_t, vs the public totals (benchmarks/two-loop-gg-short-light-union.json.gz); measured = package values, engine B alone in "engine_B" |
| results | `I1_independent_per_family` | second code | 9.92e-11 | 2e-10 | 100 | yes | per fixed-label host family: engine 2 (analytic t-integral, no contour) vs every other evaluation of the same partners (engine B, public split, pilots; closed-form 2F1 for the self energies); no accuracy carried between families |
| results | `S1_internal_spreads` | internal | 3.86e-11 | 1e-10 | 216 | yes | engine 2: central run (N=24) vs the variant run used as the value (more nodes, larger t range, other eps circle), i.e. a bound on the error of the poorer run; per event in "engine2_by_event"; engine B (grid, contour scale) in "engine_B" |
| results | `L2_deformation_scan` | second code | 3.12e-10 | 2e-10 | 168 | **NO** | engine B contour-deformation strength lambda in {0.25, 0.5, 0.7, 1, 2, 4} (N = 500) vs the contour-free engine-2 value, per event and lambda in "by_event"; worst Im F//F/ on the contour per lambda in "worst_imF_over_absF" (must be <= 0 up to round-off) |
| results | `Z1_eps_minus3` | prediction | 3.84e-18 | 1e-12 | 216 | yes | eps^-3 of every partner (hence of every graph) vanishes: /eps^-3/ / max/eps^-2..0/ |
| results | `Z2_leading_pole` | prediction | 3.00e-14 | 1e-10 | 216 | yes | eps^-2 of every partner = (1/2) c(4) x eps^-1 of the same graph with the dressed line at integer power (one-loop graph, engine 2): the dressed power 1+eps halves the residue of the single host pole; the integer-power graph has no eps^-2 ("integer_eps-2") |
| results | `Z3_four_gluon_zero` | prediction | 4.24e-16 | 1e-12 | 16 | yes | four-gluon-vertex hosts: eps^-2 of the partner vanishes (/eps^-2//max/eps^-1, eps^0/); the integer-power host has no pole ("integer_eps-1") |
| results | `L1_integer_power_library` | library | 4.43e-12 | 1e-11 | 144 | yes | per family: scalar host integral with the dressed line at power 1, engine B (contour) and engine 2 (no contour) vs oneloopmaster B0/C0 (raw = r_Gamma x OneLOop), eps^-2..eps^0; invariants by momentum identity |
| results | `C1_charts` | internal | 9.07e-14 | 1e-12 | 108 | yes | scale and measure transport (mu^2)^(2eps), exp(2 gamma_E eps) reproduces the public charts of the R-public partners |

**Reported failure, `L2_deformation_scan`:** threshold 2e-10 was set before the scan; exceeded by one partner (gg D1057, 1 TeV, metric part): engine B deviates from the lambda-free engine-2 value by 5.6e-11 at lambda = 0.25 and grows linearly with lambda (9.9e-11 at 1, 1.7e-10 at 2, 3.1e-10 at 4; about 3e-11 extrapolated to lambda = 0); reruns at N = 800 and 1200 nodes do not reduce it. It is a systematic of engine B on this host, whose dressed corner is on shell (ptb^2 = m_t^2, no threshold), present already at weak deformation. The released values come from engine 2 (no contour), whose two runs agree to < 1e-12 there, and were confirmed independently by the review (review/independent-review.json) to 9.4e-13 of the graph scale; the partner uncertainty covers the full lambda range (2 x max over all lambda of |engine 2 - engine B|).
- archived500: worst deviation from engine 2 by lambda: 0.25: 1.8e-11, 0.5: 3.2e-12, 0.7: 3.6e-12, 1: 4.3e-12, 2: 6.9e-12, 4: 1.2e-11
- authors1tev: worst deviation from engine 2 by lambda: 0.25: 5.6e-11, 0.5: 6.7e-11, 0.7: 7.9e-11, 1: 9.9e-11, 2: 1.7e-10, 4: 3.1e-10
- largest positive Im F/|F| on the contour by lambda (round-off; the deformation keeps Im F <= 0 analytically): 0.25: 2.2e-16, 0.5: 4.4e-16, 0.7: 8.8e-16, 1: 8.8e-16, 2: 1.8e-15, 4: 3.5e-15
- node follow-up: gg:D1057 authors1tev long/N1200_lam1 5.2e-12; gg:D1057 authors1tev long/N1200_lam4 1.7e-11; gg:D1057 authors1tev long/N800_lam1 5.0e-12; gg:D1057 authors1tev long/N800_lam4 1.7e-11; gg:D1057 authors1tev metric/N1200_lam1 1.1e-10; gg:D1057 authors1tev metric/N1200_lam4 3.5e-10; gg:D1057 authors1tev metric/N800_lam1 1.1e-10; gg:D1057 authors1tev metric/N800_lam4 3.3e-10

Type "internal" means agreement within this package (same code or same inputs). "second code", "library", "public input", "direct" and "prediction" are this package's own independent checks. Neither is an external review; the externally reviewed levels of the pilot partners are listed in "Where the partners come from".

<!-- end checks-table -->

## Verification

```sh
python -B verify.py               # standard library only
python -B verify.py --self-test   # plus in-memory corruptions that must be rejected
```

The verifier checks:

- the sha256 of every package file and pinned public input;
- that `build.py` regenerates both results files byte for byte;
- every named check;
- the counts (40 + 68) and the pilot status per event (500 GeV: 68 reviewed; 1 TeV: 16 reviewed, 12 independently checked by this package's review, 40 own evaluation, not reviewed);
- the uncertainty floor (δ ≥ 1e-12 × graph scale on every non-zero entry) and its transport into the other charts;
- the relation, recomputed with exact fractions from the public split, and the pair consistency (both members imply the same partner);
- every chart transport;
- that the colour structures add up;
- that analytic zeros are printed as exact zeros, and that ε⁻³ of the pairs vanishes;
- the gauge-dependence labels, and that no aggregate other than pairs is present;
- that no absolute path, e-mail address, compute-node name, scheduler option or token appears in any package file, whatever its suffix, this verifier included;
- that every negative control (`controls.json`) fails its named checks.

`results.json` and `results-pilot.json` were written with Python 3.14, which rebuilds them byte for byte. Python 3.11 to 3.13 rebuild every value, δ and label identically; only one check diagnostic (`R1_direct_pair` → `by_pair`) differs in its last bits (7e-18 absolute). On those versions `verify.py` therefore compares the values, δ and labels exactly and the check figures (themselves relative deviations) to 1e-12 relative + 1e-15 absolute, and prints which comparison it used. The published values and δ do not depend on the Python version.

To reproduce the evaluations (numpy, mpmath, sympy; one thread per process): see `native/README-native.md`.

## Independent review

Claude Opus 5.5, fresh context, separate account, single-model review. The full record is `review/independent-review.json`. Verdict: release after the listed fixes; nothing withheld. It evaluated 22 graphs (11 partners) with its own code at both events, in all four charts, metric and longitudinal, ε⁻³…ε⁰: 2816/2816 comparisons agree (largest deviation 1.3e-12 of the graph scale). Its five conditions and how this package meets them:

| | condition | how met |
|---|---|---|
| C1 | pilot status per event | `graphs[...].status` per event (table above); `verify.py` counts it per event |
| C2 | δ floor 1e-12 × graph scale | applied to every non-zero entry of all 108 graphs (δ section); the review's `delta_floor.py` with F = 0 finds 0 of 1856 sampled entries outside the published δ alone; `verify.py` section `floor` |
| C3 | four-gluon hosts at 1 TeV | δ = max(2 × engine-2 run spread, floor) instead of 10 × the spread; the review is cited as their second evaluation; the review's `compare.py`: all 512 non-zero entries of these 8 graphs agree within the published δ alone |
| C4 | wording of the deformation-scan failure | the reported failure above |
| C5 | provenance and controls regenerated | `verify.py --write-controls`, `--write-provenance`; `verify.py` and `--self-test` pass in place and from a copy outside the repository (10/10 corruptions rejected) |

The review's observation on the dashboard (the eight four-gluon graphs are listed under planar two-loop boxes although their host is a one-loop three-point function) concerns the dashboard, not this package.
