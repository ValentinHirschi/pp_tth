# M292c53ee32 (b46), batch C: 96 single-graph Born interferences in three cells

**GAUGE-DEPENDENT SUBSET.** Every value is one bare Feynman-gauge two-loop graph (not gauge invariant), at one phase-space point: the **archived 500 GeV** event. There are no two-loop master values at the 1 TeV event yet, so no 1 TeV value is given. Use these values as single-graph benchmarks, never as an amplitude.

**Identify every graph by (stable_id, cell), never by display name.** 22 of the 96 display names also name a different graph in another cell, and for 44 graphs the generator's internal name differs from the dashboard display name. Every fixture, table row, reviewer value and dashboard move of this package is keyed by `stable_id|cell`; per-graph fixtures live at `fixtures/graphs/<cell>/<stable_id>.json.gz`.

| cell | graphs | dashboard move |
|---|---|---|
| gg-two_loop_born-1 (gg n_l^1) | 28 | 26 `not_started -> complete (release with label)`; 2 `partial -> complete (release with label)` |
| gg-two_loop_born-0 (gg n_l^0) | 56 | 56 `not_started -> complete (release with label)` |
| qqbar-two_loop_born-0 (qqbar n_l^0) | 12 | 12 `not_started -> complete (release with label)` |

Decision for all 96: **release with label**, after an independent review (Claude Opus 5.5, fresh context, independent account): **0 release, 96 release-with-label, 0 withhold** of 96. Every graph uses at least one master row that is reached only through the public bank T2 (chart `m292_id`, 48 graphs) or ZT2 (chart `m292_beam_heavy`, 48 graphs), with no second T1 contraction route; that is why every graph carries a label. All master rows used are rows of the PUBLIC master bank `benchmarks/oracle/native_planar/bank-archived.json.gz` (T1, T2, ZT2); no private master and no new transport is used.

## Labels (from the independent review, verbatim after redaction)

Every graph's labels are in `fixtures/release-table.json` (`labels`, and `notes` for non-blocking notes):

- **All 96:** "bare Feynman-gauge single graph (not gauge invariant)" and the exact list of the graph's T2/ZT2-only master rows (of T2[5], T2[7], T2[12], T2[13], T2[14], T2[15], T2[18], T2[19] for `m292_id` and ZT2[5], ZT2[7], ZT2[12], ZT2[13], ZT2[14], ZT2[15], ZT2[18], ZT2[19] for `m292_beam_heavy`).
- **The 88 graphs outside the pre-registered S3 set:** the numerator was verified word by word at one fresh prime; the second prime by Schwartz-Zippel at 4 random points (pre-registered budget substitute). The 8 S3 graphs had both further primes word by word: D0409 [gg-two_loop_born-1] (`03d24d5e579365973675dfdb14728450`), D0410 [gg-two_loop_born-1] (`09d61eb8e4f5d5d7225f895b9c4d5ddc`), D0415 [gg-two_loop_born-1] (`a62b38ef298233c7e26289ecd3eda508`), D0992 [gg-two_loop_born-1] (`ecc3843b6e08e92c7fb0a9d8f9fe66d5`), D1010 [gg-two_loop_born-1] (`b934c76dbab84b689fc2c5fe55a4fad5`), D0541 [gg-two_loop_born-0] (`d1caccc817e25ba12319bf94f3927c1e`), D240 [qqbar-two_loop_born-0] (`5a95f52fc14620689fdc9b3eee23878f`), D428 [qqbar-two_loop_born-0] (`9af43cc231a1dd5200559b73de62e285`).
- **D0409 [gg-two_loop_born-1] (`03d24d5e579365973675dfdb14728450`) and D0410 [gg-two_loop_born-1] (`09d61eb8e4f5d5d7225f895b9c4d5ddc`):** dashboard status `partial` before this batch (earlier benchmark work, no released value); the release supersedes it: `partial -> complete (release with label)`.
- **22 display-name clashes:** the graph's display name also names a different graph in another cell; the label gives its (stable_id, cell).
- **44 generator-name notes (not blocking):** regenerating the cells gives these graphs (all gg n_l^0) a different generator-internal name than their dashboard display name; the stable_id matches in every case.
- **Package note, P8 calibration:** the producer's batch-C contraction of the already released D0128 [gg-two_loop_born-1] (fe791035d566558a938cec76eeb61b07), D0373 [gg-two_loop_born-1] (f7e8afd040e723c079a0051e1c0e774d) and D0911 [gg-two_loop_born-1] (d0fcf97adaefd300d477b1592f3c11d1) reproduces benchmarks/gg-light-massless72 to <= 1.83e-15 of the largest coefficient (reviewer: 1.825e-15, 6.709e-16, 5.004e-16; producer: max relative 1.608e-15, 6.102e-16, 4.770e-16), and the producer's 'identical to batch B' holds to the 30 printed significant digits of batch B (max relative difference 3.8e-30), not byte for byte.

## Graphs

| graph (display name [cell]) | stable id | chart | T2/ZT2-only rows | raw eps^0 (2 Im S) | u(eps^0) | notes |
|---|---|---|---|---|---|---|
| D0399 [gg-two_loop_born-1] | `6ef0243ef925c839e4eb82e36490b0fa` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[12], ZT2[13], ZT2[14], ZT2[15], ZT2[18], ZT2[19] | 5.5075678931789722e-07 | 2.867e-28 | name clash |
| D0400 [gg-two_loop_born-1] | `a8896291971ab3b3574182bd83db2e98` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[12], ZT2[13], ZT2[14], ZT2[15], ZT2[18], ZT2[19] | 1.9276487626126403e-06 | 1.004e-27 | name clash |
| D0401 [gg-two_loop_born-1] | `5a4163bb8f7b6acda5d1fbc10fde635e` | m292_beam_heavy | ZT2[7], ZT2[13] | -8.1490048300033244e-07 | 1.211e-29 | name clash |
| D0402 [gg-two_loop_born-1] | `f4f2673c5f8b062d9926f0ae0db34dca` | m292_beam_heavy | ZT2[7], ZT2[13] | -2.8521516905011634e-06 | 4.237e-29 | name clash |
| D0407 [gg-two_loop_born-1] | `3e6901896ad19e079d91051970e2d688` | m292_beam_heavy | ZT2[5], ZT2[12] | -1.0267058165474751e-06 | 9.144e-30 | name clash |
| D0408 [gg-two_loop_born-1] | `0cf5a2e55da99411791d240a820ec366` | m292_beam_heavy | ZT2[5], ZT2[12] | -3.5934703579161626e-06 | 3.200e-29 | name clash |
| D0409 [gg-two_loop_born-1] | `03d24d5e579365973675dfdb14728450` | m292_id | T2[5], T2[7], T2[12], T2[13], T2[14], T2[15], T2[18], T2[19] | 1.6652102278961580e-06 | 7.965e-28 | S3, was partial, name clash |
| D0410 [gg-two_loop_born-1] | `09d61eb8e4f5d5d7225f895b9c4d5ddc` | m292_id | T2[5], T2[7], T2[12], T2[13], T2[14], T2[15], T2[18], T2[19] | 4.7577435082747372e-07 | 2.276e-28 | S3, was partial, name clash |
| D0415 [gg-two_loop_born-1] | `a62b38ef298233c7e26289ecd3eda508` | m292_id | T2[5], T2[12] | -3.6110231306285129e-06 | 2.129e-29 | S3 |
| D0416 [gg-two_loop_born-1] | `ce52cf0e11b05319f8c81497bd4331d6` | m292_id | T2[5], T2[12] | -1.0317208944652894e-06 | 6.082e-30 |  |
| D0417 [gg-two_loop_born-1] | `2ff5410a7c2a1b55ae06f0ea565aaefe` | m292_id | T2[7], T2[13] | -2.8766680412986091e-06 | 5.495e-29 |  |
| D0418 [gg-two_loop_born-1] | `f56093aae4605b95ce043609657ce90a` | m292_id | T2[7], T2[13] | -8.2190515465674549e-07 | 1.570e-29 |  |
| D0992 [gg-two_loop_born-1] | `ecc3843b6e08e92c7fb0a9d8f9fe66d5` | m292_id | T2[7] | -4.7649886878254349e-07 | 6.280e-32 | S3 |
| D0993 [gg-two_loop_born-1] | `83d7034efdfcfdb8666ffd5ab4aad6e1` | m292_id | T2[5], T2[7], T2[14], T2[15] | 2.7858789019302132e-07 | 2.960e-30 |  |
| D0994 [gg-two_loop_born-1] | `9b36f5edf36ebc34b3812d2768e73f8d` | m292_id | T2[7] | -1.3614253393786958e-07 | 1.794e-32 |  |
| D0995 [gg-two_loop_born-1] | `4ab443a9142a815cdfdfb36c044d4d81` | m292_id | T2[5] | 1.8737563741232325e-07 | 1.136e-32 |  |
| D0996 [gg-two_loop_born-1] | `326ee1bc679f9be0b85a5cb95c943ad9` | m292_id | T2[5], T2[7], T2[14], T2[15] | 7.9596540055148946e-08 | 8.456e-31 |  |
| D0997 [gg-two_loop_born-1] | `68730718beaacc3c28d7d9d2d2ff062d` | m292_id | T2[5] | 6.5581473094313138e-07 | 3.975e-32 |  |
| D0998 [gg-two_loop_born-1] | `30f196247e3cd90aaf3cca2af026d4c7` | m292_id | T2[7] | 5.4906615914871529e-07 | 1.169e-31 |  |
| D1000 [gg-two_loop_born-1] | `59ee82416b8d5df2ab1bea1e9bb29b3f` | m292_id | T2[7] | 1.5687604547106150e-07 | 3.340e-32 |  |
| D1009 [gg-two_loop_born-1] | `a9acab6c03d7de08baa4b9e9517e434d` | m292_beam_heavy | ZT2[7] | 1.6187486639609355e-07 | 2.595e-32 |  |
| D1010 [gg-two_loop_born-1] | `b934c76dbab84b689fc2c5fe55a4fad5` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[14], ZT2[15] | 7.5159051292568361e-08 | 7.165e-31 | S3 |
| D1012 [gg-two_loop_born-1] | `94c61a7a16830f70be00e4dd6fbffc05` | m292_beam_heavy | ZT2[7] | -1.7151478679171378e-07 | 1.586e-32 |  |
| D1015 [gg-two_loop_born-1] | `8d663e13a9015a78d7df2f0a0eb7a72d` | m292_beam_heavy | ZT2[7] | 5.6656203238632741e-07 | 9.082e-32 |  |
| D1016 [gg-two_loop_born-1] | `6d2fd510b85c2b58c582daceb53dfcb5` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[14], ZT2[15] | 2.6305667952398924e-07 | 2.508e-30 |  |
| D1018 [gg-two_loop_born-1] | `4f629cce512e6fa09ed94b59f279ee65` | m292_beam_heavy | ZT2[7] | -6.0030175377099819e-07 | 5.552e-32 |  |
| D1029 [gg-two_loop_born-1] | `467a7871bb92e8387a979858872794bd` | m292_beam_heavy | ZT2[5] | 1.7567614049178293e-07 | 1.587e-32 |  |
| D1031 [gg-two_loop_born-1] | `276de598aa60f6e4d4e0abf757fbab8d` | m292_beam_heavy | ZT2[5] | 6.1486649172124022e-07 | 5.554e-32 |  |
| D0099 [gg-two_loop_born-0] | `0bcfcd9868976817f9cbb4358dd70798` | m292_id | T2[5], T2[7], T2[12], T2[13], T2[14], T2[15], T2[18], T2[19] | -6.2736788365229561e-07 | 1.054e-28 |  |
| D0101 [gg-two_loop_born-0] | `b8e1bb8164e0e9efa4c6b08ad1f4c414` | m292_id | T2[5], T2[7], T2[12], T2[13], T2[14], T2[15], T2[18], T2[19] | -2.9752301359093921e-07 | 1.050e-28 |  |
| D0102 [gg-two_loop_born-0] | `52ada98544617065600bc953229d8826` | m292_id | T2[5], T2[12] | 2.6700719509312809e-07 | 2.729e-30 |  |
| D0104 [gg-two_loop_born-0] | `c85968df7075ae715e0913c090549e62` | m292_id | T2[5], T2[12] | 4.4517944633967855e-07 | 2.531e-30 |  |
| D0107 [gg-two_loop_born-0] | `37f2c1448d2e1dd51ba755828c0a9c66` | m292_id | T2[7], T2[13] | 1.6158821356027911e-07 | 6.827e-30 |  |
| D0109 [gg-two_loop_born-0] | `047a1aa5dd8e340dd31e01326f52f882` | m292_id | T2[7], T2[13] | 6.1577839523616441e-07 | 7.647e-30 |  |
| D0116 [gg-two_loop_born-0] | `d5eded39201a8c937e0f3fc986237f2c` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[12], ZT2[13], ZT2[14], ZT2[15], ZT2[18], ZT2[19] | -6.2028779036907532e-07 | 1.338e-28 |  |
| D0118 [gg-two_loop_born-0] | `5ecc13adac67b30f91a17a7992074108` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[12], ZT2[13], ZT2[14], ZT2[15], ZT2[18], ZT2[19] | -3.8957467068085034e-07 | 1.335e-28 |  |
| D0121 [gg-two_loop_born-0] | `be278c87d9a1f6a1b291a188030532fa` | m292_beam_heavy | ZT2[7], ZT2[13] | 1.9224087871603455e-07 | 5.156e-30 | name clash |
| D0123 [gg-two_loop_born-0] | `9863fa92ef3b83c9ecb0be6d79f99fb6` | m292_beam_heavy | ZT2[7], ZT2[13] | 5.9809101532379926e-07 | 5.831e-30 | name clash |
| D0124 [gg-two_loop_born-0] | `a4eddb4c96058ff12276c787a4e06ada` | m292_beam_heavy | ZT2[5], ZT2[12] | 2.6910483426694096e-07 | 4.422e-30 | name clash |
| D0126 [gg-two_loop_born-0] | `6b0a63109bf8f5ad90aeee37e94dc216` | m292_beam_heavy | ZT2[5], ZT2[12] | 4.2030339542777499e-07 | 3.944e-30 | name clash |
| D0194 [gg-two_loop_born-0] | `8144f3084ec0904e99ebc2567c42ac67` | m292_id | T2[7] | 1.5462436420100155e-08 | 1.136e-33 | generator name differs |
| D0195 [gg-two_loop_born-0] | `f0f9a9bfea98b8ca92270bab22f2cfdb` | m292_id | T2[5], T2[7], T2[14], T2[15] | 1.7637940845647796e-07 | 8.036e-31 | generator name differs |
| D0196 [gg-two_loop_born-0] | `7cec7d283c944b3e8bcec869ce9d4bb7` | m292_id | T2[7] | 1.2762179601444197e-07 | 3.940e-32 | generator name differs |
| D0197 [gg-two_loop_born-0] | `30307056e9cca8aea2e83710f65c1b43` | m292_id | T2[5] | -6.6435416807449350e-08 | 1.017e-32 | generator name differs |
| D0198 [gg-two_loop_born-0] | `13d3fa2f34cc78ba80cf6143e224aaab` | m292_id | T2[5], T2[7], T2[14], T2[15] | -1.6872243067967027e-07 | 9.970e-31 | generator name differs |
| D0199 [gg-two_loop_born-0] | `c77290882594c18696b26f50e6dc4277` | m292_id | T2[5] | -6.3237348657590764e-08 | 1.267e-32 | generator name differs |
| D0200 [gg-two_loop_born-0] | `7ae241360a364ddc35ac63e13ec58051` | m292_id | T2[7] | 3.9787819879057414e-08 | 5.539e-33 | generator name differs |
| D0202 [gg-two_loop_born-0] | `ac99cd1d55d8da0c0d2b91db40e71261` | m292_id | T2[7] | -1.8096300298905410e-07 | 5.546e-32 | generator name differs |
| D0211 [gg-two_loop_born-0] | `ce9d578fb0e86e8add18d72fc774efb7` | m292_beam_heavy | ZT2[7] | 2.5400784504761403e-08 | 4.962e-33 | generator name differs |
| D0212 [gg-two_loop_born-0] | `7d0bb2ac6da0b462d974bb9b7722374f` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[14], ZT2[15] | 1.3753718652516028e-07 | 5.173e-31 | generator name differs |
| D0214 [gg-two_loop_born-0] | `a2dde3e7d866eb5a2a004d4066da2757` | m292_beam_heavy | ZT2[7] | 3.4424076041156413e-08 | 5.778e-34 | generator name differs |
| D0217 [gg-two_loop_born-0] | `4446f10ae2b0e5cad63510b60bcceaf7` | m292_beam_heavy | ZT2[7] | -1.5240648263969320e-07 | 4.413e-32 | generator name differs |
| D0218 [gg-two_loop_born-0] | `c634f0f00299eea22cd0b5ccc3b5b18f` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[14], ZT2[15] | -1.0320237423649092e-07 | 5.910e-31 | generator name differs |
| D0220 [gg-two_loop_born-0] | `d5e9ce8aecb3039aa0e81fad4d768f97` | m292_beam_heavy | ZT2[7] | 1.3456391935893628e-07 | 3.972e-32 | generator name differs |
| D0231 [gg-two_loop_born-0] | `d602dcb31427f5fa6e114b6ff6196827` | m292_beam_heavy | ZT2[5] | -7.3988332637836390e-08 | 1.804e-32 | generator name differs |
| D0233 [gg-two_loop_born-0] | `451f6d342ccecee615b6b2f8d0c3b387` | m292_beam_heavy | ZT2[5] | -8.7168764820353033e-08 | 9.766e-33 | generator name differs |
| D0537 [gg-two_loop_born-0] | `e40e7b82fd85c099004db6f7815f5b3e` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[12], ZT2[13], ZT2[14], ZT2[15], ZT2[18], ZT2[19] | 3.0016048642440358e-05 | 3.371e-26 | generator name differs |
| D0541 [gg-two_loop_born-0] | `d1caccc817e25ba12319bf94f3927c1e` | m292_id | T2[5], T2[7], T2[12], T2[13], T2[14], T2[15], T2[18], T2[19] | 3.0858520714229258e-05 | 2.810e-26 | S3, generator name differs |
| D0552 [gg-two_loop_born-0] | `aee1c9558bf6ffed8396036ecc75d182` | m292_beam_heavy | ZT2[7], ZT2[13] | -1.8603569456914862e-05 | 2.587e-27 | generator name differs |
| D0553 [gg-two_loop_born-0] | `0050fdce775053ad75ce1a1e82f8bd4a` | m292_id | T2[5], T2[12] | -1.0995639232105464e-05 | 9.888e-28 | generator name differs |
| D0565 [gg-two_loop_born-0] | `9cd6d947543ca8e75fd8a50f295b6d5c` | m292_beam_heavy | ZT2[5], ZT2[12] | -1.0631593554152631e-05 | 1.808e-27 | generator name differs |
| D0569 [gg-two_loop_born-0] | `99924bca273df84fba6a74353ab7a8bc` | m292_id | T2[7], T2[13] | -1.6389070205469302e-05 | 3.725e-27 | generator name differs |
| D0843 [gg-two_loop_born-0] | `ca3931967681a4d0d73f919ee27266c1` | m292_id | T2[7] | -8.6430966541226667e-06 | 1.499e-30 | name clash, generator name differs |
| D0844 [gg-two_loop_born-0] | `3b1586da21d4cc680631ddb5c962f725` | m292_id | T2[5] | 3.9357302058293067e-06 | 1.005e-30 | name clash, generator name differs |
| D0845 [gg-two_loop_born-0] | `36f34396a63901cce94bce5607067f2d` | m292_id | T2[5], T2[7], T2[14], T2[15] | 4.6698041209519577e-06 | 2.139e-28 | name clash, generator name differs |
| D0852 [gg-two_loop_born-0] | `7ae8fc185926534e42ee80e6bc2a90d3` | m292_id | T2[7] | 9.5280593640316662e-06 | 3.163e-30 | name clash, generator name differs |
| D0874 [gg-two_loop_born-0] | `0f54ca02e21a08f01fe280a5bca11a15` | m292_beam_heavy | ZT2[7] | 7.4937437782561658e-06 | 2.440e-30 | generator name differs |
| D0875 [gg-two_loop_born-0] | `326b7cd41c9f67d04b16e3d630315ebd` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[14], ZT2[15] | 3.7358577748107177e-06 | 1.748e-28 | generator name differs |
| D0877 [gg-two_loop_born-0] | `679ed3d7bb3643381bb8b88a0eabbd8d` | m292_beam_heavy | ZT2[7] | -9.3467256742923564e-06 | 1.640e-30 | generator name differs |
| D0896 [gg-two_loop_born-0] | `fb353f812dc7395c76856810331790d5` | m292_beam_heavy | ZT2[5] | 4.1521270530210176e-06 | 1.326e-30 | generator name differs |
| D0925 [gg-two_loop_born-0] | `c845a6c3695311216816747b191a96f0` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[12], ZT2[13], ZT2[14], ZT2[15], ZT2[18], ZT2[19] | -1.7805606664660768e-05 | 4.930e-27 | name clash, generator name differs |
| D0933 [gg-two_loop_born-0] | `2306f4293c799f4ffaa27bcc22258cf6` | m292_beam_heavy | ZT2[7], ZT2[13] | 1.7354467682846545e-05 | 2.685e-28 | name clash, generator name differs |
| D0939 [gg-two_loop_born-0] | `b1c05dec4cdd5f0b496bae8a1b28bed2` | m292_beam_heavy | ZT2[5], ZT2[12] | 1.7217274171107412e-05 | 3.149e-28 | name clash, generator name differs |
| D0959 [gg-two_loop_born-0] | `95f730afd898a111cc54d551dd910a90` | m292_id | T2[5], T2[7], T2[12], T2[13], T2[14], T2[15], T2[18], T2[19] | -1.5491370328979506e-05 | 3.880e-27 | name clash, generator name differs |
| D0965 [gg-two_loop_born-0] | `1ff185e37dd80b0f925171ecd6e488a6` | m292_id | T2[5], T2[12] | 1.6638164053805248e-05 | 1.418e-28 | name clash, generator name differs |
| D0973 [gg-two_loop_born-0] | `d4fe57b0aacdee7bdf4673db121a5d72` | m292_id | T2[7], T2[13] | 1.7865376785609453e-05 | 5.056e-28 | name clash, generator name differs |
| D1882 [gg-two_loop_born-0] | `7737bd44edc99165a44af29eda70ec86` | m292_id | T2[7] | 2.7773474856294999e-06 | 2.787e-31 | generator name differs |
| D1883 [gg-two_loop_born-0] | `b57aeb2152f8f87b047714eb3600f4dc` | m292_id | T2[5] | -2.8304530026836757e-06 | 1.868e-31 | generator name differs |
| D1884 [gg-two_loop_born-0] | `abb00f12ff8441317b2342832a353f3e` | m292_id | T2[5], T2[7], T2[14], T2[15] | -1.9702383374479340e-07 | 1.966e-29 | generator name differs |
| D1888 [gg-two_loop_born-0] | `fd5261e7527de7e141c9a399e9997812` | m292_id | T2[7] | -3.8959847497245436e-06 | 3.936e-31 | generator name differs |
| D1917 [gg-two_loop_born-0] | `db6356373fb82bedd37e3ba6491b3546` | m292_beam_heavy | ZT2[7] | -2.9382142248456828e-06 | 3.028e-31 | generator name differs |
| D1918 [gg-two_loop_born-0] | `7d5a7cc65d620c4d7dc58755c1b287d2` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[14], ZT2[15] | -8.8769586117871411e-07 | 1.907e-29 | generator name differs |
| D1920 [gg-two_loop_born-0] | `219ba88b0905cf29a79aab47f293679e` | m292_beam_heavy | ZT2[7] | 2.6584477912407857e-06 | 2.706e-31 | generator name differs |
| D1933 [gg-two_loop_born-0] | `29431cdd9e90af955229cfc58bda0d0a` | m292_beam_heavy | ZT2[5] | -3.6026054975251481e-06 | 2.746e-31 | generator name differs |
| D237 [qqbar-two_loop_born-0] | `97861c40d5271c26e5c1594de7a7372d` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[12], ZT2[13], ZT2[14], ZT2[15], ZT2[18], ZT2[19] | 6.4204478694502263e-06 | 7.738e-28 |  |
| D240 [qqbar-two_loop_born-0] | `5a95f52fc14620689fdc9b3eee23878f` | m292_id | T2[5], T2[7], T2[12], T2[13], T2[14], T2[15], T2[18], T2[19] | 1.4220776926106817e-05 | 6.275e-28 | S3 |
| D248 [qqbar-two_loop_born-0] | `06edf1c5a6241eb0f73c2e499e7d809f` | m292_beam_heavy | ZT2[7], ZT2[13] | 1.5190347229888848e-05 | 1.967e-28 |  |
| D249 [qqbar-two_loop_born-0] | `1b282a0dcd219342cf73dfd7ae2dedc5` | m292_id | T2[5], T2[12] | 1.9225462020191494e-05 | 1.188e-28 |  |
| D257 [qqbar-two_loop_born-0] | `a111f7f30198e28484ff4fd1f52c18fb` | m292_beam_heavy | ZT2[5], ZT2[12] | 1.4526050356176048e-05 | 2.207e-28 |  |
| D260 [qqbar-two_loop_born-0] | `2e89dfaaf6918d76ac1aeaa1ddb4ca2d` | m292_id | T2[7], T2[13] | 1.1483811464161909e-05 | 3.810e-28 |  |
| D427 [qqbar-two_loop_born-0] | `1892707460ebc024fef9b92b44e072ff` | m292_id | T2[5], T2[7], T2[12], T2[13], T2[14], T2[15], T2[18], T2[19] | 4.6520678093948097e-08 | 3.602e-28 |  |
| D428 [qqbar-two_loop_born-0] | `9af43cc231a1dd5200559b73de62e285` | m292_beam_heavy | ZT2[5], ZT2[7], ZT2[12], ZT2[13], ZT2[14], ZT2[15], ZT2[18], ZT2[19] | -3.5568111405785165e-07 | 4.461e-28 | S3 |
| D440 [qqbar-two_loop_born-0] | `470731b8e2726f869a472e5847f9bae5` | m292_id | T2[5], T2[12] | -1.3871378638787398e-06 | 2.097e-29 |  |
| D445 [qqbar-two_loop_born-0] | `2078a7461389c646d5751e8afc0a73fd` | m292_beam_heavy | ZT2[7], ZT2[13] | -4.3594122668649863e-07 | 7.221e-29 |  |
| D455 [qqbar-two_loop_born-0] | `ab04d9ef4e832692146a18aa4bf64e9d` | m292_id | T2[7], T2[13] | -6.6276181564570392e-07 | 6.451e-29 |  |
| D456 [qqbar-two_loop_born-0] | `80f7f9dae47bf780db247ac84fa17cb3` | m292_beam_heavy | ZT2[5], ZT2[12] | -1.2218865020258445e-06 | 2.734e-29 |  |

(raw measure, mu = m_t; shortened to 16 digits here. The fixtures hold the full 45-digit values, the second component -2 Re S, all four variants raw/exp x mu = m_t / mu^2 = 1 GeV^2, orders eps^-4..eps^0, the uncertainty and the complete / compatible-with-zero flags.)

## Values and conventions

value_n = 2 Im S_n / [(16 pi^2)^2 m_t] GeV^-2, second component = -2 Re S_n / [(16 pi^2)^2 m_t], m_t = binary64(173.3); S = sum_w P_w(eps) sum_r K_wr(eps) g_r(eps) / root_r with P_w = exact numerator coefficient / binary64(173.3), K = R den_r eps^-a_r (R the rules-lane reduction cell, den_r and a_r from the literal basis row), g_r the bank master (weights 0..4), root_r the principal root at the bank chart (formulas of `benchmarks/t1-family-born-values/fixtures/conventions.json`). exp measure: x exp(2 gamma_E eps); mu^2 = 1 GeV^2: x exp(2 eps ln(1 GeV^2/m_t^2)). Uncertainty = master bound (sum |C| abs_error / |root|, carried to the variants by exp(|c| eps)) + rounding bound (2^-448 x word-level L1), printed to **4 significant digits**; values are printed to 45 digits, far finer than u everywhere (checked). The released values are the producer's, unchanged.

## Independent review

The reviewer verified the numerators at fresh primes with its own sampler, the reduction tables against its own Laporta at fresh primes, and contracted every graph itself (stdlib Python at 120 digits): all 3840 value entries agree with the producer within the combined uncertainty, worst 7.274E-18 of it (<= 7.3e-18). Disclosed in its record (`records/review-record.json.gz`, failed_or_unmet_first): the pre-registered word-by-word second prime ran for the S3 graphs only (Schwartz-Zippel substitute for the other 88, as labelled); its first numerator sampler was wrong for M292 and was fixed (off-grid self-check) after the first comparison; a numerator run first started without the required library wrapper (lock never touched; rerun through the wrapper); a one-minute core overrun; CPU upper bounds for two killed runs; its uncertainty is slightly more conservative for some exp | mu^2 = 1 GeV^2 entries. The producer's P8 wording 'identical to batch B' holds to the 30 printed significant digits of batch B, not byte for byte (package note above).

## Files

- `fixtures/graphs/<cell>/<stable_id>.json.gz` (96): exact numerators, the producer's contraction output (S, coefficients, values) and the released values.
- `fixtures/reduction-m292_id.json.gz`, `fixtures/reduction-m292_beam_heavy.json.gz`: the literal basis of each chart (rows of the public bank) and the exact reduction cells of every requested word.
- `fixtures/release-table.json`: per (stable_id, cell) the decision, labels, notes and the review's per-graph checks; package labels and the P8 note.
- `fixtures/identity.json`: per (stable_id, cell) the display name, chart, class, dashboard row at the snapshot, display-name clashes and generator-name notes.
- `review/reviewer-values.json.gz`: the reviewer's own values (orders eps^-4..eps^0, four variants).
- `records/`: the producer record (its `worker_directory` withheld), the review record and the review pre-registration, redacted.
- `fixtures/provenance.json`: the sha256 of every source, the public inputs and the redaction rule.
- `catalogue-entry.json`: source rows for dashboard/catalogue.json; every path is a file of this package; `revision` is left to the dashboard steward.

The producer's Rust programs, scripts and logs, and the reviewer's code, jobs and logs are not committed; the package does not need them.

**Redaction rule** (`fixtures/provenance.json`): private paths, the private checks tree and worker or review directory names are replaced by placeholders, quota-receipt names by `<quota receipt>`, the producer's and the reviewer's account labels by "producer" and "reviewer" (also inside key, file and program names), other account labels by "another account".

## verify.py

`python3 -B -I verify.py` (standard library only; reads the public bank and the conventions file of this repository) runs:

- **manifest, records, public_inputs:** file hashes; record pins; released values = the producer's; the bank and conventions pinned.
- **exact_coefficients, values, poles_and_completeness, print_precision:** every master coefficient rebuilt exactly and every S, value, uncertainty and flag recomputed against the public bank, compared with the producer's prints.
- **reviewer_values:** the reviewer's own values within the combined uncertainty.
- **identity, labels, release_table:** (stable_id, cell) everywhere; the clashes; every per-graph label of the review recomputed from the graph's rows, the S3 set, the dashboard snapshot and the clashes; the dashboard moves; the P8 note.
- **catalogue, hygiene, readme.**

Negative controls (each must make exactly its stated check fail) cover values, sign, clashes and keying, labels, privacy and the manifest. Measured values are in `results.json`.
