# Published quark double-heavy component and pole tables

Agarwal et al. give **C_hh** in the conventional dimensional regularization (CDR) spin sum for quark annihilation. Their coefficient multiplies `n_h² T_F²` inside the colour-decomposed Born–two-loop interference. The overall factor is `C_F N_c T_F`. With SU(3), `C_F N_c T_F³ = 1/2`. The factor 2 in the native interference cancels this half. Converting the native loop normalization to their `α_s/(2π)` expansion gives `(8π²)²`. For the bare coefficients the native measure contributes an additional factor `exp{2ε[ln(4π)−γ_E−ln(μ²/m_t²)]}` in this conversion. The projection includes the ε-dependent Born and Born–triangle metric overlap before taking ε⁰. [Agarwal et al., Eqs. 12–20 and regularization scheme](https://arxiv.org/html/2402.03301v3#S2.SS4)

The three paper points have `m_t²=1`, `m_H²/m_t²=12/23` and `μ²=s₁₂/4`. Their rational coordinates are given in Eqs. 66, 68 and 70. The finite five-flavour UV values come from Table 1 and the bare powers from Table 2. They test this quark interference at three *other* points. The 500 GeV and 1 TeV HV spectra, the separate square and their signed sums are assembled in this release. The quoted errors in parentheses apply to the last digits of the printed central values. [Paper tables and exact kinematics](https://arxiv.org/html/2402.03301v3#A1.SS6) · [Transcribed coefficient table](../benchmarks/oracle/two_loop/agarwal_components.csv)

| Point | Scheme | ε power | Reconstructed | Published | Calculated − published | Quoted σ | Signed Δ/σ |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | bare | -2 | +2.682593167445271 | +2.682593167445276 | -5.3290705e-15 | — | — |
| 1 | bare | -1 | +0.408706537917273 | +0.4087065 | +3.7917273e-08 | 2e-07 | +0.1896 |
| 1 | bare | 0 | -45.35682451513919 | -45.35684 | +1.5484861e-05 | 2e-05 | +0.7742 |
| 1 | UV | 0 | -19.97467281206066 | -19.97468 | +7.1879393e-06 | 2e-05 | +0.3594 |
| 2 | bare | -2 | +2.331250837327959 | +2.3312508373279632 | -3.9968029e-15 | — | — |
| 2 | bare | -1 | +3.481220654102398 | +3.4812207 | -4.5897603e-08 | 5e-07 | -0.0918 |
| 2 | bare | 0 | -35.2900353626897 | -35.29000 | -3.5362690e-05 | 3e-05 | -1.1788 |
| 2 | UV | 0 | -19.18051502122962 | -19.18048 | -3.5021230e-05 | 3e-05 | -1.1674 |
| 3 | bare | -2 | +2.127686157622849 | +2.127686157623 | -1.5099033e-13 | 2e-12 | -0.0755 |
| 3 | bare | -1 | +6.430619440568299 | +6.4306195 | -5.9431700e-08 | 5e-07 | -0.1189 |
| 3 | bare | 0 | -18.74363061444468 | -18.74365 | +1.9385555e-05 | 2e-05 | +0.9693 |
| 3 | UV | 0 | -14.51335118064195 | -14.51338 | +2.8819358e-05 | 2e-05 | +1.4410 |

These are three independent two-loop finite tests, one per phase-space point. At each point the bare and five-flavour UV finite entries use the same two-loop integral. Their difference is determined by lower-order amplitudes, the coupling counterterms and the change of measure. Each leading pole is fixed by the CDR Born, and each simple pole uses only the one-loop finite coefficient and the ε-dependent Born.

The paper prints its first two leading poles without an uncertainty. Their signed relative differences are −1.99e−15 and −1.71e−15, corresponding to −10.66 and −79.94 units of the CSV display tolerances of 5e−16 and 5e−17. These last-digit tolerances represent rounding. The signed statistical pulls in the table use only explicit paper uncertainties. The largest magnitude among those ten pulls is 1.441. The frozen replay checks all 12 entries.

Chen et al. publish six-flavour UV-renormalized **poles** in CDR at four further points. In their notation the double-heavy structures are `F_h` in qqbar and `H_h, I_h` in gg. The 48 positions at ε⁻⁴ through ε⁻¹ are blank in their tables and the public transcription records them as zero. This verifies the published pole pattern. The finite double-heavy coefficients and one-loop squares in the two target events have separate checks. [Chen et al., numerical pole Tables 1–4](https://arxiv.org/abs/2202.02913) · [Transcribed components](../benchmarks/oracle/two_loop/chen_components.csv)

The finite, μ-dependent 5F–6F coupling conversion can shift a finite coefficient while preserving these zero poles. The literature comparison in this release found a published finite double-heavy quark interference and no matching published exact finite double-heavy gluon number at either target event. The gluon comparison uses the explicit graph, current and master-integral checks documented here. Buccioni et al. supply the one-loop AMF master boundary used in the separate six-box scalar check. [One-loop calculation](https://arxiv.org/abs/2312.10015) · [Authors’ frozen master inputs](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow)
