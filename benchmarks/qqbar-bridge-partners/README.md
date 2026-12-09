# Light-bubble partners of the q q̄ → t t̄ H bridge: 12 reducible n_l graphs

In q q̄ → t t̄ H at two loops, a massless quark bubble (one light flavour, n_l¹ n_h⁰) can sit on the s-channel gluon next to a second one-loop piece. Eleven of these reducible graphs put the second loop on the open top line; they are released separately (owner AA). This package releases the **other 12**: the bubble times a one-loop correction to the incoming q q̄ g vertex (Abelian or with a g g g vertex), and the bubble chained with a gluon or ghost bubble on the same propagator. Their bare finite interference per unit n_l is **+1.0496177403e-05 GeV⁻²** (2Re, raw, μ = m_t) at the archived 500 GeV event and **+2.1576974989e-07 GeV⁻²** at the authors' 1 TeV event. These graphs are not a physical or gauge-invariant subset. The 23-graph union with the eleven is **pending** a public pin of AA's release (see [Combination with the eleven](#combination-with-the-eleven-pending)). An independent review (2026-12-09) passed the physics and numerics of all 12 with no blockers; its reporting items are applied below ([Review](#independent-review)). [Per-order results](results.json)

## Observable, conventions and conversions

- **Observable.** 2⟨B|M₂⟩ = 2 Σ_{h,c} B* M₂ and its doubled imaginary part. The sum runs over the 16 four-dimensional external helicities and the explicit SU(3) colours, with no initial-state average, in GeV⁻². It is given **per unit n_l**: one massless flavour runs in the s-channel bubble. B is the q q̄ colour-octet tree with two diagrams (Higgs next to t, Higgs next to t̄).
- **Scheme.** 't Hooft–Veltman (4-d external states, D = 4 − 2ε inside loops), Feynman gauge with Faddeev–Popov ghosts, +i0 propagators, g_s = |g_Htt| = 1. The values are **bare**: no coupling counterterm, no LSZ factors, no IR subtraction.
- **Measure.** "raw": each loop carries (i/16π²)(μ²)^ε d^Dk/(iπ^{D/2}). "exp": raw × e^{2γ_E ε} for the two loops. The (4π)^ε factor is not included.
- **Conversions** (all exact, checked by `verify.py` order by order):
  - exp from raw: c_exp[n] = Σ_j c_raw[n−j] (2γ_E)^j / j!.
  - scale: c(μ²)[n] = Σ_j c(μ₀²)[n−j] (2 ln(μ²/μ₀²))^j / j!. The stored scales are μ² = m_t² and μ² = 1 GeV². The ε⁻³ pole is scale independent.
  - n_f flavours: multiply by n_l. The five-flavour inventory (60 graphs) gives exactly 5 × the one-flavour totals.
  - The Born normalisation Σ_{h,c}|B|² is stored per event (1.5537364205e−3 GeV⁻² at 500 GeV). It is bit-identical to the eleven-graph runs.
- **Orders.** ε⁻⁴ … ε⁰ are physical; ε¹ is stored but not needed. ε⁻⁴ and 2Im ε⁻³ vanish analytically and are marked "0 (exact)".

## Events

| event | √s (GeV) | m_t (GeV) | m_H (GeV) | source |
|---|---:|---:|---:|---|
| archived | 500 | 173.3 | 125 | `benchmarks/two-loop-complete-mixed-gg.json`, point `archived` ([fixture](fixtures/archived-point.json)) |
| authors1tev | 1000 | 175.00000000000017 | 124.99999999999945 | the authors' stored binary64 event, same file as the eleven-graph campaign ([fixture](fixtures/authors1tev-point.json)) |

Both events are taken as given in binary64. At 1 TeV the masses are the binary64 values stored with the event, not rounded to 175 and 125 GeV. The eleven use the same convention.

## The 12 directed graphs

The [census](census_partners.py) cuts every native route of the one-flavour inventory (87 routes per light species; the five-flavour inventory has 5 × 87 = 435) at its loop-independent gluons and labels the blocks along the s-channel spine: `Vq0` bare and `Vq1-A`/`Vq1-NA` one-loop incoming vertex (Abelian / with g g g), `Bq` light, `Bg` gluon and `Bgh` ghost bubble, `T0` tree and `T1` one-loop top current. The 87 routes split exactly into

| class | one flavour | five flavours | in this release |
|---|---:|---:|---|
| coupled (non-factorisable) | 56 | 280 | no |
| `Vq0 \| Bq \| T1`, the eleven (AA) | 11 | 55 | no |
| `Vq1-A \| Bq \| T0`, Abelian incoming vertex | 2 | 10 | **yes** |
| `Vq1-NA \| Bq \| T0`, g g g incoming vertex | 2 | 10 | **yes** |
| `Vq0 \| Bg \| Bq \| T0` and `Vq0 \| Bq \| Bg \| T0`, gluon bubble | 4 | 20 | **yes** |
| `Vq0 \| Bgh \| Bq \| T0` and `Vq0 \| Bq \| Bgh \| T0`, ghost bubble | 4 | 20 | **yes** |
| top-bubble chains (n_l n_h) | 4 | 20 | no |
| other factorised n_l n_h | 4 | 20 | no |

The 12 form two **independent selections** that never share a graph:

- **incoming vertex** (4): Abelian D094, D102 (colour T_F(C_F − C_A/2) = −1/12 per octet) and non-Abelian D030, D035 (g g g vertex, colour +0.75 i in the native phase);
- **s-channel self-energy chained with the light bubble** (8): gluon bubble D012, D013, D015, D016 (colour +T_F C_A = +1.5, symmetry factor 1/2) and ghost bubble D000, D001, D002, D003 (colour −T_F C_A = −1.5). Both orders of each two-bubble chain are separate graphs.

Every partner sits on the s-channel momentum p₁ + p₂ only and multiplies exactly one Born diagram. The 12 IDs are disjoint from the eleven, from the 56 coupled graphs, from the 8 n_l n_h graphs and from the eight published C_F top-line graphs. The five-flavour copies are identified by a flavour-blind structural key, with none unmatched. The one-flavour inventory `fixtures/qqbar-native-one.json.gz` agrees with the older `checks/two-loop-qqbar.json` on all common fields (edges, vertices, weights, IDs) and adds a `ghosts` metadata key that the older file lacks. Two classification corrections relative to earlier censuses: D030/D035 are g g g vertex graphs and D094/D102 Abelian (previously lumped together), and the four ghost chains D000–D003 are the Feynman-gauge partners of the four gluon-bubble chains D012/D013/D015/D016 (previously filed as ghost-trace/extra-top content). The "D" names are local to each inventory (the five-flavour file numbers its graphs differently); the 32-hex directed IDs are the stable keys.

The gluon and ghost bubbles **must be used together**. Only their sum is transverse in Feynman gauge (native fit: gluon alone q·Π/|Π| = 0.16, ghost alone 1.0, sum ≤ 1.2e−14). The separate numbers are still well defined here, because only the g^{μν} part of each bubble survives between the transverse light bubble and conserved currents.

## Results

All values are per unit n_l in GeV⁻². δ is the componentwise per-order uncertainty defined under [Error sources](#error-sources-and-precision); the δ columns show the larger of the 2Re and 2Im values (they are equal wherever the floor dominates). `results.json` also holds ε¹, every selection at every event, scale and normalisation, and each graph in raw and exp.

### Totals of the 12

**500 GeV (archived), μ = m_t** (μ² = 30032.890000000003 GeV², Born Σ|B|² = 1.5537364205e-03 GeV⁻²)

| order | raw 2Re | raw 2Im | exp 2Re | exp 2Im | δ raw | δ exp |
|---|---:|---:|---:|---:|---:|---:|
| ε^-4 | 0 (exact) | 0 (exact) | 0 (exact) | 0 (exact) | 3.9e-20 | 3.7e-20 |
| ε^-3 | -2.7692066878e-08 | 0 (exact) | -2.7692066878e-08 | 0 (exact) | 3.9e-20 | 3.7e-20 |
| ε^-2 | -6.4450238783e-07 | -1.7399438773e-07 | -6.7647097742e-07 | -1.7399438773e-07 | 3.9e-20 | 3.7e-20 |
| ε^-1 | +1.5597478113e-06 | -4.0495279336e-06 | +7.9726129198e-07 | -4.2503925060e-06 | 3.9e-20 | 3.7e-20 |
| ε^0 | +1.0496177403e-05 | +7.5105101644e-06 | +1.1860230390e-05 | +2.7196660692e-06 | 3.9e-20 | 3.7e-20 |

**500 GeV (archived), μ² = 1 GeV²** (μ² = 1.0 GeV², Born Σ|B|² = 1.5537364205e-03 GeV⁻²)

| order | raw 2Re | raw 2Im | exp 2Re | exp 2Im | δ raw | δ exp |
|---|---:|---:|---:|---:|---:|---:|
| ε^-4 | 0 (exact) | 0 (exact) | 0 (exact) | 0 (exact) | 3.9e-19 | 3.6e-19 |
| ε^-3 | -2.7692066878e-08 | 0 (exact) | -2.7692066878e-08 | 0 (exact) | 3.9e-19 | 3.6e-19 |
| ε^-2 | -7.3489288582e-08 | -1.7399438773e-07 | -1.0545787817e-07 | -1.7399438773e-07 | 3.9e-19 | 3.6e-19 |
| ε^-1 | +8.9622767412e-06 | -4.6174681825e-07 | +8.8589856333e-06 | -6.6261139066e-07 | 3.9e-19 | 3.6e-19 |
| ε^0 | -1.1821875003e-04 | +5.4021971172e-05 | -1.0792848781e-04 | +5.3372974001e-05 | 3.9e-19 | 3.6e-19 |

**1 TeV (authors), μ = m_t** (μ² = 30625.00000000006 GeV², Born Σ|B|² = 8.5547399534e-05 GeV⁻²)

| order | raw 2Re | raw 2Im | exp 2Re | exp 2Im | δ raw | δ exp |
|---|---:|---:|---:|---:|---:|---:|
| ε^-4 | 0 (exact) | 0 (exact) | 0 (exact) | 0 (exact) | 3.0e-21 | 2.6e-21 |
| ε^-3 | -1.5247015374e-09 | 0 (exact) | -1.5247015374e-09 | 0 (exact) | 3.0e-21 | 2.6e-21 |
| ε^-2 | -3.1317915599e-08 | -9.5799822977e-09 | -3.3078078823e-08 | -9.5799822977e-09 | 3.0e-21 | 2.6e-21 |
| ε^-1 | +1.7718368245e-07 | -1.9677626715e-07 | +1.4001330572e-07 | -2.0783569885e-07 | 3.0e-21 | 2.6e-21 |
| ε^0 | +2.1576974989e-07 | +9.8721039633e-07 | +3.9905630283e-07 | +7.5366203136e-07 | 3.0e-21 | 2.6e-21 |

**1 TeV (authors), μ² = 1 GeV²** (μ² = 1.0 GeV², Born Σ|B|² = 8.5547399534e-05 GeV⁻²)

| order | raw 2Re | raw 2Im | exp 2Re | exp 2Im | δ raw | δ exp |
|---|---:|---:|---:|---:|---:|---:|
| ε^-4 | 0 (exact) | 0 (exact) | 0 (exact) | 0 (exact) | 2.5e-20 | 2.4e-20 |
| ε^-3 | -1.5247015374e-09 | 0 (exact) | -1.5247015374e-09 | 0 (exact) | 2.5e-20 | 2.4e-20 |
| ε^-2 | +1.8111285996e-10 | -9.5799822977e-09 | -1.5790503634e-09 | -9.5799822977e-09 | 2.5e-20 | 2.4e-20 |
| ε^-1 | +4.9881352658e-07 | +1.1379656607e-09 | +4.9800661515e-07 | -9.9214660428e-09 | 2.5e-20 | 2.4e-20 |
| ε^0 | -7.8873080974e-06 | +3.0080703073e-06 | -7.3117324140e-06 | +3.0030003333e-06 | 2.5e-20 | 2.4e-20 |

### Independent selections, raw, ε⁰ (2Re, 2Im), μ = m_t

| selection | graphs | 500 GeV 2Re | 500 GeV 2Im | 1 TeV 2Re | 1 TeV 2Im |
|---|---:|---:|---:|---:|---:|
| incoming_vertex_abelian | 2 | -9.824671e-07 | +2.000391e-07 | -9.586057e-08 | -8.307354e-08 |
| incoming_vertex_nonabelian | 2 | -2.015289e-06 | -1.351493e-06 | -5.295247e-08 | -1.922548e-07 |
| incoming_vertex_total | 4 | -2.997756e-06 | -1.151454e-06 | -1.488130e-07 | -2.753283e-07 |
| gluon_bubble | 4 | +1.279283e-05 | +8.385461e-06 | +3.411488e-07 | +1.208034e-06 |
| ghost_bubble | 4 | +7.011008e-07 | +2.765033e-07 | +2.343398e-08 | +5.450495e-08 |
| gluon_plus_ghost_bubbles | 8 | +1.349393e-05 | +8.661964e-06 | +3.645828e-07 | +1.262539e-06 |
| all_12 | 12 | +1.049618e-05 | +7.510510e-06 | +2.157697e-07 | +9.872104e-07 |

### Selections, raw, μ = m_t, 500 GeV, all orders (2Re)

| selection | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ |
|---|---:|---:|---:|---:|
| incoming_vertex_abelian | -2.769207e-08 | +6.164532e-08 | +3.962502e-07 | -9.824671e-07 |
| incoming_vertex_nonabelian | +1.302710e-23 | +1.246143e-07 | -2.150968e-07 | -2.015289e-06 |
| gluon_bubble | -2.111718e-22 | -7.892239e-07 | +1.334588e-06 | +1.279283e-05 |
| ghost_bubble | +3.434404e-24 | -4.153810e-08 | +4.400686e-08 | +7.011008e-07 |

### Graphs (raw, 500 GeV, μ = m_t)

| directed ID | native | group | Born diagram | 2Re ε⁻³ | 2Re ε⁻² | 2Re ε⁻¹ | 2Re ε⁰ | 2Im ε⁰ | rel. native − closed form |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| `7fabd43c620d3009b026387be27f118c` | D000 | ghost_bubble | H next to t | 0 | -1.084437e-08 | +1.148889e-08 | +1.830366e-07 | +7.218680e-08 | 3.4e-15 |
| `5f2aeb5d0d853f934f53e6ca4eacbec6` | D001 | ghost_bubble | H next to t | 0 | -1.084437e-08 | +1.148889e-08 | +1.830366e-07 | +7.218680e-08 | 3.4e-15 |
| `f9537b6011856bd92172d60092820248` | D002 | ghost_bubble | H next to tbar | 0 | -9.924683e-09 | +1.051454e-08 | +1.675138e-07 | +6.606482e-08 | 3.3e-15 |
| `8cdda415e6b1a41348bfa40d05b29372` | D003 | ghost_bubble | H next to tbar | 0 | -9.924683e-09 | +1.051454e-08 | +1.675138e-07 | +6.606482e-08 | 3.3e-15 |
| `3468fcf6cc4a642beaef0b8cdb1afaee` | D012 | gluon_bubble | H next to t | 0 | -2.060430e-07 | +3.484212e-07 | +3.339829e-06 | +2.189195e-06 | 1.0e-15 |
| `73d5cb705f80d8abc9111fc4615e0836` | D013 | gluon_bubble | H next to t | 0 | -2.060430e-07 | +3.484212e-07 | +3.339829e-06 | +2.189195e-06 | 1.0e-15 |
| `9e03a633f319ecab068cd130f21197da` | D015 | gluon_bubble | H next to tbar | 0 | -1.885690e-07 | +3.188725e-07 | +3.056587e-06 | +2.003535e-06 | 6.8e-16 |
| `dd7074ad8650612b108dd1cd20ea21e2` | D016 | gluon_bubble | H next to tbar | 0 | -1.885690e-07 | +3.188725e-07 | +3.056587e-06 | +2.003535e-06 | 6.8e-16 |
| `6be738a3ccac6fe96021576939fc57fc` | D030 | incoming_vertex_nonabelian | H next to t | 0 | +6.506620e-08 | -1.123108e-07 | -1.052264e-06 | -7.056695e-07 | 5.1e-15 |
| `87255ca32989f3390dbf135fdeb866f8` | D035 | incoming_vertex_nonabelian | H next to tbar | 0 | +5.954810e-08 | -1.027860e-07 | -9.630244e-07 | -6.458234e-07 | 5.0e-15 |
| `a34433dc1e937f1ba8d4b3326018683e` | D094 | incoming_vertex_abelian | H next to t | -1.445916e-08 | +3.218753e-08 | +2.068984e-07 | -5.129861e-07 | +1.044485e-07 | 7.3e-15 |
| `5afcf6afa5ab039b36f526d71ee38a2a` | D102 | incoming_vertex_abelian | H next to tbar | -1.323291e-08 | +2.945779e-08 | +1.893518e-07 | -4.694810e-07 | +9.559053e-08 | 7.5e-15 |

### Five-flavour map (pdg 1 d, 2 u, 3 s, 4 c, 5 b; flavour 1 is the one-flavour graph itself)

| parent | u (2) | s (3) | c (4) | b (5) |
|---|---|---|---|---|
| `7fabd43c620d3009b026387be27f118c` | `8b0cb2c0dadcb751927e3d28124f4d38` | `faa799d9e9c2ef0997cf264be1fcd4c8` | `6a7048b38604f7d17cb424524dd98e84` | `735b72b5867f6bc92863635c6956b910` |
| `5f2aeb5d0d853f934f53e6ca4eacbec6` | `fb62cf5163fea5bb5d89979acd3a7222` | `85fcee24d98e5033c42119c77a84bbc2` | `14717dfdea7fb7db3d6b5b350d5ecc2e` | `4b1c4f7cdaa462834160bc28dc2e7e4a` |
| `f9537b6011856bd92172d60092820248` | `ae9a5eeaac8194413ba6dec13d6741e4` | `744f40fd993b2ad976f9c5e862083634` | `8dfdf4dd57a9d4c1f6fd7a8002c52d40` | `4818b4692232e999060fed1d6539359c` |
| `8cdda415e6b1a41348bfa40d05b29372` | `8f677d6733b5f03bd02dcf041c8a649e` | `f53f395e04323333c20a423e917b46be` | `7630b5765e88395ba9381b56767c801a` | `caa48095f47e88831aece0ec28e3d8a6` |
| `3468fcf6cc4a642beaef0b8cdb1afaee` | `a3597fe357f30553d91e4ccb7907788a` | `aae3f0f24f0998a3108a03ee96f4d9e2` | `3b334c40d454f7fb6f13b89d578f8d36` | `935e9158d34adaa3488047fefb26caaa` |
| `73d5cb705f80d8abc9111fc4615e0836` | `dae15212563d157bea23d7415e88fc92` | `34de59fa064e6e9b7a133e28844e281a` | `c7e81409a762b86b6b4c760ebe8589ce` | `114b43bc8ba671fb8dac1a6cddc39f4a` |
| `9e03a633f319ecab068cd130f21197da` | `2035e02d8c57acd3dcafb7fdbba3d7e6` | `816e564b7e190d23b44e8a357caf1e5e` | `f1c6a7132296df7bb6906aa6171ba6e2` | `69e8f6b2025a4f2306a5475777577586` |
| `dd7074ad8650612b108dd1cd20ea21e2` | `9174ace4a47efcfb7c8bb68f2270c70e` | `ec971ccd8d65f31bb13d05fb4f831ff6` | `f099f1b131b81beb285fbbe665343f3a` | `c7de9e8ed9e8597b67383f302a78f9a6` |
| `6be738a3ccac6fe96021576939fc57fc` | `bcb423a8f58bdb49f46f2deae32fd1fc` | `78dc2e9efcf04b21f8e7cbcc1f08aebc` | `1ca22caa5dd1409954ab412cd06e9888` | `e2e54ca15d89caedf16951190e07a5d0` |
| `87255ca32989f3390dbf135fdeb866f8` | `9171655c913f5919a20ce9e187ebe0f8` | `b52b1f1d3fda9d915fe9d93c55c877b8` | `7b1862300f8e516902779f35291a1af4` | `7da39b11c20934cd138bf07c8f751a5c` |
| `a34433dc1e937f1ba8d4b3326018683e` | `a6160e6666007f2db1b179b12bd3d530` | `20db45c70e87e14d300e06bd5347f048` | `9103aa2aea623a6dcc66c5f95c7a2dbc` | `dd882f510104a10de02a3154c4b49410` |
| `5afcf6afa5ab039b36f526d71ee38a2a` | `4ef564e7ea93f20d88e28b395d53fe3c` | `8af00cae2e4886ad0f38a659d35351b4` | `2bc1f89b4ee1a44d3368d3699339f6b8` | `e9ba79593f0be86dbdd6bb15c097109c` |

## Error sources and precision

The central values are the native graph-by-graph evaluation. Each coefficient carries a componentwise uncertainty

δ_n = max(|native_n − closed form_n|, 3·10⁻¹⁵ × max_{m = −3…0} |closed form_m|),

separately for 2Re and 2Im, for every selection, event, scale and normalisation. The floor uses the physical orders only; ε¹ is not part of it. It replaces the producer's 4·10⁻¹⁶ floor, which included ε¹: the independent review found that both routes compute the Born overlaps in binary64 with ≈ 1.2·10⁻¹⁵ relative error, which their difference cannot see. With the old floor the 500 GeV exp ε⁰ 2Re missed the 60-digit oracle by 19 % (review item R1). With the new floor, all 8 blocks × 4 orders × (2Re, 2Im) lie within δ of the review's independent 60-digit oracle (largest ratio 0.87; checked by `verify.py`).

δ at ε⁰ and the separate terms it bounds (GeV⁻², 2Re / 2Im; `results.json → values → … → error_budget` has every order):

| block | δ (ε⁰) | native − closed form | native − 60-digit oracle | binary64 Born overlap | ½ ULP of the result |
|---|---:|---:|---:|---:|---:|
| 500 GeV, μ = m_t, raw | 3.87e-20 | 1.7e-21 / 1.1e-20 | 0.0e+00 / 9.3e-21 | 1.1e-20 / 7.7e-21 | 8.5e-22 / 4.2e-22 |
| 500 GeV, μ = m_t, exp | 3.65e-20 | 6.8e-21 / 1.1e-20 | 8.5e-21 / 9.7e-21 | 1.2e-20 / 2.9e-21 | 8.5e-22 / 2.1e-22 |
| 500 GeV, μ² = 1 GeV², raw | 3.90e-19 | 3.8e-19 / 1.0e-19 | 3.4e-19 / 7.5e-20 | 1.2e-19 / 5.4e-20 | 6.8e-21 / 3.4e-21 |
| 500 GeV, μ² = 1 GeV², exp | 3.61e-19 | 3.4e-19 / 1.1e-19 | 3.1e-19 / 8.8e-20 | 1.1e-19 / 5.3e-20 | 6.8e-21 / 3.4e-21 |
| 1 TeV, μ = m_t, raw | 3.03e-21 | 1.9e-21 / 0.0e+00 | 1.9e-21 / 4.2e-22 | 5.5e-23 / 2.5e-22 | 1.3e-23 / 1.1e-22 |
| 1 TeV, μ = m_t, exp | 2.56e-21 | 2.1e-21 / 3.2e-22 | 1.9e-21 / 6.4e-22 | 1.0e-22 / 1.9e-22 | 2.6e-23 / 5.3e-23 |
| 1 TeV, μ² = 1 GeV², raw | 2.53e-20 | 1.4e-20 / 1.7e-21 | 1.5e-20 / 1.7e-21 | 2.0e-21 / 7.7e-22 | 8.5e-22 / 2.1e-22 |
| 1 TeV, μ² = 1 GeV², exp | 2.37e-20 | 1.2e-20 / 0.0e+00 | 1.4e-20 / 0.0e+00 | 1.9e-21 / 7.6e-22 | 4.2e-22 / 2.1e-22 |

So δ ranges from about 2.6·10⁻²¹ (1 TeV, μ = m_t, i.e. 1.2·10⁻¹⁴ of the finite part) to about 3.9·10⁻¹⁹ GeV⁻² (500 GeV, μ² = 1 GeV²). Over all eight blocks, the native totals agree with the 60-digit oracle to ≤ 2.69·10⁻¹⁵ relative and single graphs to ≤ 7.28·10⁻¹⁵ (review). Against our own closed form, the largest total difference is 3.02e-15 of the largest physical coefficient. The producer milestone's "1.9·10⁻¹⁵" covered μ = m_t only (R3).

**Input convention (not in δ).** The events are their stored binary64 four-vectors and masses, as for the eleven. Other readings of the same events shift ε⁰ (raw, μ = m_t) by amounts comparable to δ, listed in `input_sensitivity_not_in_delta`:

- 500 GeV: on-shell energy reprojection 1.66e-21 / 1.19e-21; s from incoming vs outgoing momenta 8.73e-22 / 2.27e-21.
- 1 TeV: μ² = 30625 instead of the stored m_t² = 30625.000000000058, 6.88e-22 / 7.65e-22; exact m_t = 175 GeV, 9.45e-22 / 4.11e-22.

No integration or sampling error enters: every block is massless and evaluated with exact Feynman-parameter kernels. The closed form uses mpmath at 40 digits. Cold re-runs, the review's replay and the re-runs from this package (`run.sh`) are bit-identical. Five-flavour copies are identical to their parents.

## Effect of the positive-order term

The light bubble Π_q starts at ε⁻¹ (UV). The ε⁰ coefficient therefore contains Π_q[−1] × X[+1], where X is the other one-loop factor (vertex form factor or gluon/ghost bubble) at order ε¹. The table splits ε⁰ by the order of Π_q, using the closed-form factor series.

| event, scale | 2Re | 2Im | share of ε⁰ 2Re | share of ε⁰ 2Im |
|---|---:|---:|---:|---:|
| 500 GeV (archived), μ = m_t | +2.3872e-06 | +1.2732e-06 | +22.7 % | +17.0 % |
| 500 GeV (archived), μ² = 1 GeV² | -3.3442e-05 | +1.8448e-05 | +28.3 % | +34.1 % |
| 1 TeV (authors), μ = m_t | +6.0119e-08 | +2.2474e-07 | +27.9 % | +22.8 % |
| 1 TeV (authors), μ² = 1 GeV² | -2.3163e-06 | +1.1041e-06 | +29.4 % | +36.7 % |

Per group, 500 GeV, μ = m_t (2Re, 2Im):

| group | Π_q[−1]·X[1] | Π_q[0]·X[0] | Π_q[1]·X[−1] | Π_q[2]·X[−2] |
|---|---:|---:|---:|---:|
| incoming_vertex_abelian | -9.645e-08, -9.772e-08 | -3.888e-07, +8.131e-08 | -3.975e-07, +1.977e-07 | -9.970e-08, +1.871e-08 |
| incoming_vertex_nonabelian | -4.380e-07, -2.726e-07 | -1.141e-06, -6.757e-07 | -4.368e-07, -4.031e-07 | — |
| gluon_bubble | +2.775e-06, +1.640e-06 | +7.252e-06, +4.193e-06 | +2.766e-06, +2.553e-06 | — |
| ghost_bubble | +1.468e-07, +3.878e-09 | +4.087e-07, +1.383e-07 | +1.456e-07, +1.344e-07 | — |


The ε¹ parts of the one-loop factors contribute **17 – 37 %** of the bare ε⁰ coefficient. Dropping them (control A6: truncating every one-loop factor at ε⁰) changes the 12-graph total by 45 % at 500 GeV and 48 % at 1 TeV (maximum over orders). The ε¹ parts used here are exact in both routes (closed forms in D dimensions in `analytic.py`, exact kernels natively) and agree with the review's independent 60-digit oracle, which reproduces the same decomposition term by term. Externally, only F_A's ε¹ part is checked against the literature. In a renormalised result, the MS̄ n_l coupling counterterm times the one-loop amplitude kept through O(ε) cancels this term together with the UV pole of Π_q. A counterterm with a different ε-normalisation from the bare measure leaves finite conversion terms, so the raw/exp choice must match.

## Validation

| check | independent of | scope | result |
|---|---|---|---|
| independent review, first-principles 60-digit oracle (symbolic derivation + Feynman-parameter quadrature + Weyl traces) | everything in this package | all 12 graphs and five one-loop factors through ε², both events and scales, raw and exp | totals ≤ 2.69e−15 relative over all 8 blocks, graphs ≤ 7.28e−15; every total within δ |
| closed form (`analytic.py`) vs native | all native code: kernels, HV reduction, colour network, weights, spinors, Born | 12 graphs, both events and scales, ε⁻⁴ … ε¹ | totals ≤ 3.0e−15 of the largest physical coefficient; graphs ≤ 7.5e−15 |
| MadLoop 3.7.0, d d̄ → t t̄ H, UV couplings zeroed, R2 kept | our one-loop factors, including the rational terms | the **summed** factors F_A + F_NA and π_gl + π_gh only, per helicity (8 non-zero + sum), ε⁻², ε⁻¹, ε⁰, at μ_R = 1 GeV, both events | ≤ 1.3e−12 relative per helicity; analytic zeros ≤ 2e−14 of the Born |
| Gehrmann–Huber–Maître 2005, massless quark form factor | our derivation | the Abelian scalar factor F_A only (not its colour, F_NA, π_gl, π_gh or π_q), ε⁻² … ε¹ | difference 1e−39 |
| Feynman-gauge Z₃ pole coefficients | the bubble derivations | 16π² × ε⁻¹ of the closed-form π_gl, π_gh, π_q series (computed in `build.py`; `analytic.py`'s own `z3_poles` field is a hard-coded constant and is not used) | 19/12 C_A, 1/12 C_A, −4/3 T_F, to rounding |
| transversality of the native bubbles | — | through ε² | light bubble ≤ 1.7e−15; gluon + ghost ≤ 1.2e−14; each alone is not transverse |
| Π_q vs the eleven-graph run | — | ε⁻¹ … ε², both events and scales | identical to ≤ 4e−41 relative |
| five flavours | — | 60 graphs, both events and scales | total = 5 × one flavour; copies identical |

**Reach of the external checks.** MadLoop has **no positive-order reach**: it outputs ε⁻² … ε⁰ of the summed vertex and summed self-energy factors at μ_R = 1 GeV only, and it does not test the two-loop products. GHM 2005 checks only the Abelian scalar F_A, through ε¹. The ε¹ (and, for Π_q, ε²) parts of all five factors, which enter ε⁰ through the positive-order term, are covered independently only by the review's first-principles oracle. Our closed form and native route were written by the same producer and share the Feynman rules and conventions (Peskin–Schroeder rules, g_s = 1, colour basis); the controls below test those conventions. We know of no published two-loop value for this subset.

## Falsification controls

`controls.py` mutates one ingredient at a time at both events (μ = m_t). A mutation must move the total by more than 1e−6 (relative); an invariance must hold below 1e−12. All pass.

| control | type | 500 GeV | 1 TeV |
|---|---|---:|---:|
| N1 light string walked from the quark end (D094) | detect | 0.9 | 0.67 |
| N1 same, g g g graph D030 | detect | 6 | 6 |
| N2 reversed ghost arrow | invariance | 0 | 0 |
| N3 ghost colour sign | detect | 2 | 2 |
| N4 top current → q_μ | must vanish | 7.5e-30 | 3.3e-29 |
| N5 incoming current Q → Q + 3.7 q | invariance | 7.3e-17 | 1.6e-16 |
| A1 light-loop sign | detect | 2 | 2 |
| A2 wrong time-like branch (−i0) | detect | 1.2 | 2 |
| A3 ghosts omitted | detect | 0.058 | 0.059 |
| A4 gluon symmetry factor 1 | detect | 1.2 | 1.2 |
| A5 four-dimensional prefactors | detect | 0.071 | 0.05 |
| A6 one-loop factors truncated at ε⁰ | detect | 0.45 | 0.48 |
| A7 Abelian colour C_F instead of C_F − C_A/2 | detect | 0.7 | 1.1 |
| A8 g g g vertex sign | detect | 0.38 | 0.39 |
| A9 Born assignment swapped, graph check | detect | 0.085 | 0.2 |
| A9 same, sum only | blind (expected) | 8.6e-16 | 1.9e-15 |

`verify.py --self-test` also corrupts `results.json` in 19 ways (sign of one graph, a δ below the 2e−15 oracle floor, exp normalisation, scale conversion, a duplicated or relabelled five-flavour ID, a moved selection label, a zeroed δ, a nonzero exact-zero order, the five-flavour total, the positive-order term, an undetected control, a broken invariance, the Born, the literature and MadLoop comparisons, a dropped graph) and checks that each is rejected.

## Independent review

A separate review (Neon, `checks/native-campaign/post-maintenance-20261209T0909Z/milestones/qqbar-bridge-partners-review.json`, sha256 `2c5b1a91…5b56`) re-derived the census, colours, signs and weights and built a first-principles 60-digit oracle reaching ε² of every one-loop factor. It replayed the native runs bit for bit and ran its own mutations. Verdict: physics and numerics PASS for the 12; no physics blockers. Its reporting items and how this release handles them:

| item | finding | here |
|---|---|---|
| R1 | the producer's δ (4e−16 floor) understated the binary64 Born error; the 500 GeV exp ε⁰ 2Re missed the oracle by 19 % | floor raised to 3e−15 over physical orders; all totals checked within δ of the oracle (`verify.py`) |
| R2 | "≈ 1e−20" shorthand; floor inflated by ε¹; input effects comparable to δ | per-block componentwise δ and separate terms tabulated; input convention stated, its shifts listed |
| R3 | the producer's max relative difference covered μ = m_t only | 2.69e−15 over all 8 blocks (oracle), 7.28e−15 per graph |
| R4 | the producer's 11 + 12 δ used the complex modulus | `union23.py` propagates componentwise |
| R5 | external-check reach; hard-coded Z₃ constants; inventory wording | MadLoop and GHM reach stated; Z₃ computed from the series; `ghosts` metadata key noted |
| R6 | the 23 at 1 TeV inherit the D125/D126 ε¹ caveat | stated with the conditional 23 |

The fixture `fixtures/review-oracle60.json` carries the oracle totals, the separate ULP and Born terms, the input sensitivities and the review items verbatim, pinned to the review file's sha256.

## Gauge and renormalisation status

- **Gauge.** The 12 (and the 23 with the eleven) are the Feynman-gauge reducible bridge class. The internal-gluon gauge dependence of the vertex and top-current corrections cancels only together with the coupled n_l graphs (light bubble inside a box gluon) and the external-leg terms. These graphs are **not separately ξ-independent**. Only the light bubble alone and the gluon + ghost combination are transverse, as shown above.
- **Renormalisation.** Everything is bare. The MS̄ n_l coupling counterterm removes Π_q's UV pole and, with it, the dependence on the ε¹ parts discussed above. External massless-quark self-energies are scaleless and vanish; external top-leg corrections are amputated in the native inventory and enter only with on-shell LSZ/mass renormalisation.
- **Not included.** The n_l n_h top-bubble chains (D140, D149, D154, D159), the other n_l n_h factorised graphs (D141, D142, D150, D152), n_l² double light bubbles, and the 56 coupled graphs.

## Combination with the eleven (pending)

The eleven bubble × one-loop-top-current graphs (`Vq0 | Bq | T1`) are released by AA, not here. Per unit n_l the two sets add: in Feynman gauge the 23 graphs equal

Π_q(s) × [M₁(top current, 11) + M₁(incoming vertex, 4) + 2 M₁(gluon + ghost s-channel self-energy, 4)],

where the factor 2 counts the two positions of the light bubble. The union is **not part of this release**. It needs the eleven read from an immutable public revision. [`union23.py`](union23.py) then checks, before adding anything:

- **IDs**: the eleven are exactly the census `Vq0 | Bq | T1` chains, and 11 ∩ 12 = 55 ∩ 60 = ∅;
- **events and Born**: identical momenta and masses where shipped, and Σ|B|² equal to 1e−15;
- **flavour**: both per unit n_l, and the eleven's five-flavour total is 5 × one;
- **branch and measure**: the declared Feynman-gauge/HV/bare/exp conventions, exp = raw × e^{2γ_E ε} and the (μ²)^{2ε} scale law, both applied to the eleven's own numbers;
- **uncertainties**: present, finite and non-negative; the union adds them linearly and **componentwise** (2Re to 2Re, 2Im to 2Im). The producer's draft combination used the complex modulus of δ₁₂ for both components (review R4; conservative by ≤ 5e−21, negligible next to the eleven's ≈ 1e−12).

It rejects 8 of 8 deliberately corrupted elevens (overlapping ID, overlapping five-flavour ID, Born, exp, scale, negative uncertainty, missing gauge declaration, five-flavour total). Run it as `python -B union23.py --eleven-git <public commit>:<path to the eleven's results> --out union23.json`.

**Conditions that stay attached to the 23** (scope separate from the 12):

- the eleven enter only from AA's public revision, keeping that release's own provenance gate (`union23.py` refuses a revision that is not an ancestor of `origin/main`);
- at the authors' 1 TeV event the 23 inherit the eleven-graph review's qualification: the two soft Abelian boxes D125/D126 have **no dedicated independent transverse ε¹ anchor** at 1 TeV (only the C_A Ward identity to 6.7e−6, COLLIER/MadLoop through ε⁰ and internal variations), and D042's independent ε¹ check agrees to 7.5e−7 relative (≈ 1e−13 on 2Im ε⁰). This stays until dedicated independent evidence arrives. At 500 GeV all 23 have independent ε¹ validation;
- the 23-graph uncertainty is dominated by the eleven (≈ 1e8–1e9 × δ₁₂);
- bare, HV, Feynman gauge only; not separately ξ-independent.

For orientation only, the eleven-graph **producer** values (not a release) give at 500 GeV, μ = m_t, raw: 23-graph ε⁰ = +1.2536366146e−5 (2Re) and +1.1729382026e−5 (2Im) GeV⁻², with uncertainty ≈ 1e−12 dominated by the eleven. There the positive-order term of the eleven (−1.43e−6 in 2Re) partly cancels that of the 12 (+2.39e−6). These numbers will be replaced by the pinned public ones.

## Reproduction

Python 3 with numpy and mpmath (tested: Python 3.14.7, numpy 2.5.2, mpmath 1.4.1) for the evaluations; `build.py`, `verify.py`, `census_partners.py` and `union23.py` need only the standard library. The native route uses the tracked `benchmarks/gg-factorized-top-current` machinery and the archived event from `benchmarks/two-loop-complete-mixed-gg.json`. The eleven-graph module `qq_bridge.py` (Born, spinors, light vertices) is vendored here as a frozen copy (see [provenance](provenance.json)).

```
cd benchmarks/qqbar-bridge-partners
python -B verify.py --self-test          # 0.2 s: hashes, rebuild, all consistency checks, 19 corruptions
PY=python3 bash run.sh OUT               # census + closed form + native 12 graphs at both events (~1.5 min)
PY=python3 bash run.sh OUT all           # adds the 60 five-flavour copies and the controls (~10 min)
python -B build.py --check               # results.json from fixtures/, byte for byte
```

`run.sh` ends with `verify.py --rerun OUT`, which requires every fresh output to equal the shipped producer run exactly (timings excepted). The MadLoop comparison needs MG5_aMC 3.7.0 and the tracked `benchmarks/oracle` driver: `python -B madloop_partners.py MG5_aMC_v3_7_0/bin/mg5_aMC WORKDIR OUT.json` then `python -B compare_madloop.py OUT.json CMP.json`.

## Costs

Measured with GNU `time` on a shared 384-core node, one BLAS thread ([costs.json](costs.json)). The 12 graphs at one event and both scales take 26–40 s wall (each block 4–5 s per scale). The 60 five-flavour copies take ≈ 3 min per event. The closed form for both events and scales takes 7 s; the controls 48–95 s per event; MadLoop 30 s including two builds. A complete `run.sh OUT all` from this package took 573 s wall at load average ≈ 750. The verifier runs in under a second.

## Files

| file | content |
|---|---|
| `results.json` | everything above: events, 12 graphs with selections and five-flavour copies, per graph/selection/total values (raw, exp, 2Re, 2Im, ε⁻⁴ … ε¹) with δ, ε⁰ decomposition, controls, external checks |
| `verify.py`, `build.py` | standard-library verifier and the builder of `results.json` from `fixtures/` |
| `union23.py` | validator and adder for the 23-graph union (needs the public eleven) |
| `census_partners.py`, `partners.py`, `qq_bridge.py`, `analytic.py`, `controls.py`, `madloop_partners.py`, `compare_madloop.py`, `run.sh` | producer code (paths adapted) and the re-run driver |
| `fixtures/` | events, census, both native inventories, the producer's native, closed-form, control and MadLoop runs |
| `fixtures/review-oracle60.json` | the independent review's 60-digit oracle totals, error terms and items |
| `provenance.json`, `provenance_build.py` | sha256 of every file, and the pins to the frozen producer |
| `costs.json` | measured costs |
