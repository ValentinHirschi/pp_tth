# M292c53ee32 (b46), batch A (public bank): 94 single-graph Born interferences in two cells

**GAUGE-DEPENDENT SUBSET.** Every value is one bare Feynman-gauge two-loop graph (not gauge invariant), at one phase-space point: the **archived 500 GeV** event. There are no two-loop master values at the 1 TeV event yet, so no 1 TeV value is given. Use these values as single-graph benchmarks, never as an amplitude.

**Identify every graph by (stable_id, cell), never by display name.** 7 of the 94 display names also name a different, already complete graph in another cell (n_l^1), and for 36 graphs the generator's internal name differs from the dashboard display name. Every fixture, table row, reviewer value and dashboard move of this package is keyed by `stable_id|cell`; per-graph fixtures live at `fixtures/graphs/<cell>/<stable_id>.json.gz`.

| cell | graphs | per chart | dashboard move |
|---|---|---|---|
| gg-two_loop_born-0 (gg n_l^0) | 60 | m292_heavy 37, m292_beam 23 | 58 `not_started -> complete`; 2 `not_started -> complete (release with label)` (the exact zeros) |
| qqbar-two_loop_born-0 (qqbar n_l^0) | 34 | m292_heavy 21, m292_beam 13 | 34 `not_started -> complete` |

Decision, after an independent review (Claude Opus 5.5, fresh context, independent account): **92 release, 2 release-with-label, 0 withhold** of 94. The contraction uses the **public release bank T1 rows only** (`benchmarks/oracle/native_planar/bank-archived.json.gz`): no direct masters, no T2 or ZT2 rows, no private master and no new transport. The two labelled graphs are the exact zeros below; the other 92 carry only the gauge label.

## The two exact zeros

D1649 [gg-two_loop_born-0] (`348fc8565020f93ff54a8623dabc06ea`) and D1651 [gg-two_loop_born-0] (`341bd69c30349cffdec9f1f79e81b67e`), chart m292_heavy, are **exactly zero** at the archived event: each has a nonzero 6-word exact numerator; 5 words reduce onto the single master row T1[4] at bank (sector 35, the massless s-channel sunrise) and their coefficients cancel identically, and the 6th word (lines k, k-l, l: scaleless) reduces to 0. Every order eps^-4..eps^0 is 0 with uncertainty 0. Label (from the review): "exactly zero at the archived event: the reduction coefficients onto T1[4] at bank cancel identically". `verify.py` shows the cancellation exactly: at 6 rational eps points the sum over words of numerator x reduction coefficient is exactly 0 with several nonzero terms cancelling, and the exact rebuild has no coefficient.

## Labels and notes (from the independent review, verbatim after redaction)

Every graph's labels are in `fixtures/release-table.json` (`labels`, and `notes`):

- **All 94:** "bare Feynman-gauge single graph (not gauge invariant)".
- **D1649 [gg-two_loop_born-0] and D1651 [gg-two_loop_born-0]:** the exact-zero label above, and the review's exact-zero note.
- **7 display-name clashes** (fixtures/identity.json; not a review label): D0020 [gg-two_loop_born-0] (`bc55a1a8add1da666ad3077122c88f0b`; the other: `d74fcb09e88bf6f192d5a123b842bb80` in gg-two_loop_born-1, complete); D116 [qqbar-two_loop_born-0] (`f045a1d594bf907439aeaa7562bf16b7`; the other: `961b5651e6daebd678e330b99b75dbf5` in qqbar-two_loop_born-1, complete); D117 [qqbar-two_loop_born-0] (`b8e99375519bd3ba3cc18973d993dc21`; the other: `a10c5ff829016442f9502d2d4ab34d51` in qqbar-two_loop_born-1, complete); D120 [qqbar-two_loop_born-0] (`5e3ad84704d569fee716e8283608fd51`; the other: `be40f0e0a8ccd56a9ed0163aa0c4b611` in qqbar-two_loop_born-1, complete); D121 [qqbar-two_loop_born-0] (`ecde2f175c03b41cc506a4e311bfcc7b`; the other: `d4b1d06260d1755039d2ee72b389b7bb` in qqbar-two_loop_born-1, complete); D127 [qqbar-two_loop_born-0] (`da64cb2983870ca7f69714e61dff0aa6`; the other: `15458ecb913b40674af08aca18765146` in qqbar-two_loop_born-1, complete); D128 [qqbar-two_loop_born-0] (`96648b9fdd07eded2af237e638f11520`; the other: `e1e3dca2c30420d9f3c884d7a4910d4c` in qqbar-two_loop_born-1, complete).
- **36 generator-name notes (not blocking):** regenerating the cells gives these graphs a different generator-internal name than their dashboard display name; the stable_id matches in every case (fixtures/identity.json).
- **Package note, P8 calibration (producer):** the producer's batch-A contraction of the already released D0128 [gg-two_loop_born-1] (fe791035d566558a938cec76eeb61b07), D0373 [gg-two_loop_born-1] (f7e8afd040e723c079a0051e1c0e774d) and D0911 [gg-two_loop_born-1] (d0fcf97adaefd300d477b1592f3c11d1) reproduces benchmarks/gg-light-massless72 to max relative 1.608e-15, 6.102e-16, 4.770e-16.

## Graphs

Value column: raw, mu = m_t, eps^0, first component (2 Im S scaled), GeV^-2; u its uncertainty. Rows: the bank T1 rows the graph uses.

| graph (display name [cell]) | stable id | chart | T1 rows used | raw eps^0 (2 Im S) | u(eps^0) | notes |
|---|---|---|---|---|---|---|
| D0005 [gg-two_loop_born-0] | `25685d28425fcc0c3342871881a77c85` | m292_beam | T1[20], T1[4] | 1.0375529935804499e-09 | 6.323e-35 |  |
| D0006 [gg-two_loop_born-0] | `b8c436766b357b0a0719066bb91f328b` | m292_heavy | T1[4] | -5.3012252703419037e-10 | 2.423e-35 |  |
| D0010 [gg-two_loop_born-0] | `436f6ab752754ad20a7c6c7560b7639b` | m292_heavy | T1[20], T1[4] | 1.4349366379357982e-09 | 7.138e-35 |  |
| D0011 [gg-two_loop_born-0] | `e7893be74f0935308341a08848e453d1` | m292_beam | T1[4] | -2.4075409346191733e-10 | 2.726e-35 |  |
| D0019 [gg-two_loop_born-0] | `96b4faacf262bcc86f703d9a680bd9a5` | m292_beam | T1[20], T1[4] | 1.3459956754098508e-09 | 6.654e-35 |  |
| D0020 [gg-two_loop_born-0] | `bc55a1a8add1da666ad3077122c88f0b` | m292_heavy | T1[4] | -2.1302394335664571e-10 | 2.541e-35 | name clash |
| D0024 [gg-two_loop_born-0] | `a0849c5fc08a904ec2352f48e7cee81b` | m292_heavy | T1[20], T1[4] | 9.4861203105450250e-10 | 5.839e-35 |  |
| D0025 [gg-two_loop_born-0] | `beba4d6f80895e3ca6cf4cb21a8930c1` | m292_beam | T1[4] | -5.0239237692891869e-10 | 2.238e-35 |  |
| D0034 [gg-two_loop_born-0] | `0e9a987e7069806845047e85c835872d` | m292_beam | T1[20], T1[4] | 7.1180090323618417e-09 | 8.261e-34 |  |
| D0036 [gg-two_loop_born-0] | `176d9a421b223f6440c25022c82f5f9d` | m292_beam | T1[20], T1[4] | 4.1773753597167340e-09 | 7.020e-34 |  |
| D0037 [gg-two_loop_born-0] | `79f68d579f65cf54ede3d5074cc8fa0d` | m292_beam | T1[20], T1[4] | 5.2823379471482021e-09 | 6.846e-34 |  |
| D0039 [gg-two_loop_born-0] | `de35b51c58a3e320bfb2f22cff0ceb7d` | m292_beam | T1[20], T1[4] | 5.0962764804121731e-09 | 7.286e-34 |  |
| D0048 [gg-two_loop_born-0] | `8d001ab408bb8918a584c1b397486b7d` | m292_heavy | T1[20], T1[4] | 5.7450508803313738e-09 | 7.410e-34 |  |
| D0050 [gg-two_loop_born-0] | `c1b7547d3ec0aa14cbd9ec042b0e3f2d` | m292_heavy | T1[20], T1[4] | 5.4423183009641259e-09 | 7.820e-34 |  |
| D0051 [gg-two_loop_born-0] | `c9f1f2566a678144f9771604f1ce77dd` | m292_heavy | T1[20], T1[4] | 6.6552960991786692e-09 | 7.697e-34 |  |
| D0053 [gg-two_loop_born-0] | `ce3820a8a14fb5d074b94285afa1b20d` | m292_heavy | T1[20], T1[4] | 3.8313335391647803e-09 | 6.486e-34 |  |
| D0076 [gg-two_loop_born-0] | `a60689a32d69604e5e90ac431f88c86b` | m292_heavy | T1[20], T1[4] | -1.7723498356260148e-07 | 1.268e-33 |  |
| D0077 [gg-two_loop_born-0] | `922b554f523c15ae183a93925e9cbfdb` | m292_heavy | T1[20], T1[4] | 7.4516751690412282e-08 | 1.544e-33 |  |
| D0078 [gg-two_loop_born-0] | `6319cf7ad41815ba874289eaa9de2beb` | m292_heavy | T1[20], T1[4] | -1.6250125679864427e-07 | 1.167e-33 |  |
| D0079 [gg-two_loop_born-0] | `fdf81570bb59c99a79f9cb0ad2a5415b` | m292_heavy | T1[20], T1[4] | 7.0109938496700965e-08 | 1.446e-33 |  |
| D0084 [gg-two_loop_born-0] | `a4b875b9b28acbda23d28002b33496ff` | m292_beam | T1[20], T1[4] | -1.7517834983047060e-07 | 1.258e-33 |  |
| D0085 [gg-two_loop_born-0] | `49edafceb7a7f55a8216fa0f2df1fdcf` | m292_beam | T1[20], T1[4] | 7.5506613294884490e-08 | 1.558e-33 |  |
| D0086 [gg-two_loop_born-0] | `0afa07c534aea5b6158c5a2ebfdf0f0f` | m292_beam | T1[20], T1[4] | -1.6455789053077518e-07 | 1.177e-33 |  |
| D0087 [gg-two_loop_born-0] | `b02f41da39cbcf367398b80c170e14df` | m292_beam | T1[20], T1[4] | 6.9120076892228756e-08 | 1.432e-33 |  |
| D0507 [gg-two_loop_born-0] | `123a871026cd8256a813d3e0ef13c6bb` | m292_heavy | T1[20], T1[4] | -2.1404049342208369e-06 | 7.855e-32 | generator name differs |
| D0508 [gg-two_loop_born-0] | `8be1f22efcfcbfc677398d2aefbe26c3` | m292_beam | T1[20], T1[4] | -2.0723122557161944e-06 | 7.912e-32 | generator name differs |
| D0515 [gg-two_loop_born-0] | `356b219bda51c8023c1881f6becb113b` | m292_heavy | T1[20], T1[4] | -1.9207714294386622e-06 | 7.345e-32 | generator name differs |
| D0516 [gg-two_loop_born-0] | `854daf71b40294725dc381ddc35f1cc3` | m292_beam | T1[20], T1[4] | -1.9888641079433047e-06 | 7.288e-32 | generator name differs |
| D0581 [gg-two_loop_born-0] | `e9a6bfceefb2be280392184b05f9914b` | m292_heavy | T1[4] | -1.8357146378165801e-06 | 5.094e-32 | generator name differs |
| D0583 [gg-two_loop_born-0] | `26bddc16b30eba54bd8e9230e3718fab` | m292_beam | T1[4] | -4.3969928014085960e-07 | 5.117e-32 | generator name differs |
| D0585 [gg-two_loop_born-0] | `c637baf1c28f3d365a98a7f6f579dad9` | m292_heavy | T1[4] | -9.3216999498862821e-07 | 5.055e-32 | generator name differs |
| D0587 [gg-two_loop_born-0] | `c81d521167b6904236497ddfba4418c5` | m292_heavy | T1[4] | -1.7036451441942731e-06 | 4.728e-32 | generator name differs |
| D0589 [gg-two_loop_born-0] | `6a5a5d6365192ede3f65e3ab6085fda5` | m292_beam | T1[4] | -8.8282079965349354e-07 | 4.689e-32 | generator name differs |
| D0591 [gg-two_loop_born-0] | `73a370e71554a3383b4b497bbf3543f3` | m292_heavy | T1[4] | -3.9035008480572494e-07 | 4.751e-32 | generator name differs |
| D0597 [gg-two_loop_born-0] | `2c67a2af12656535378dc9bf326bcac2` | m292_heavy | T1[20], T1[4] | -1.4369415358425841e-06 | 5.801e-32 | generator name differs |
| D0598 [gg-two_loop_born-0] | `6a61936370167ec1406d6870c88e9d1e` | m292_beam | T1[4] | 1.0571120167567947e-06 | 4.500e-32 | generator name differs |
| D0599 [gg-two_loop_born-0] | `0a60794adc7726831ea161d932f4ae90` | m292_heavy | T1[20] | 2.2968067580342787e-08 | 1.500e-33 | generator name differs |
| D0604 [gg-two_loop_born-0] | `ec798e8c81166f5f9915af3886176464` | m292_heavy | T1[20], T1[4] | -1.3809112375537992e-06 | 5.802e-32 | generator name differs |
| D0605 [gg-two_loop_born-0] | `bee20ab400eb679bd523a72ae0abd100` | m292_beam | T1[4] | 9.1485655875162928e-07 | 4.198e-32 | generator name differs |
| D0606 [gg-two_loop_born-0] | `c023de9a24b6ff9da88c6dbe908318aa` | m292_heavy | T1[20] | 4.5141321308495474e-08 | 1.510e-33 | generator name differs |
| D0617 [gg-two_loop_born-0] | `0135b626090c2d791473aac0553ab0e6` | m292_beam | T1[20], T1[4] | -1.4860580470915509e-06 | 6.235e-32 | generator name differs |
| D0618 [gg-two_loop_born-0] | `39a9b8b3f0a9e8b5bdce6631967cb1d2` | m292_heavy | T1[4] | 9.8843960971191757e-07 | 4.523e-32 | generator name differs |
| D0619 [gg-two_loop_born-0] | `58cfb3b1694c31b7f3cc85c0385d6ff4` | m292_heavy | T1[20] | 4.7682790120790991e-08 | 1.623e-33 | generator name differs |
| D0624 [gg-two_loop_born-0] | `f762bc5072371a13de8451515a632a68` | m292_beam | T1[20], T1[4] | -1.3317947263048324e-06 | 5.368e-32 | generator name differs |
| D0625 [gg-two_loop_born-0] | `f9bba4915f5af2df0a8b6a080de8fdf4` | m292_heavy | T1[4] | 9.8352896579650629e-07 | 4.175e-32 | generator name differs |
| D0626 [gg-two_loop_born-0] | `0637f1643c96185161c1bc31a873497e` | m292_heavy | T1[20] | 2.0426598768047266e-08 | 1.387e-33 | generator name differs |
| D0898 [gg-two_loop_born-0] | `eb2a2da7e371c63f32f6f88b3704af9e` | m292_heavy | T1[1], T1[2], T1[3], T1[12], T1[13], T1[4], T1[14], T1[15], T1[16], T1[37], T1[38] | -4.1852892982523509e-06 | 4.060e-29 | generator name differs |
| D0899 [gg-two_loop_born-0] | `a9d1534c23950c5b188496d37d9d22b2` | m292_beam | T1[1], T1[9], T1[10], T1[25], T1[26], T1[4], T1[23], T1[24], T1[22], T1[53], T1[54] | -4.1599323197679148e-06 | 3.792e-29 | generator name differs |
| D0901 [gg-two_loop_born-0] | `f1446a27e01d61adab6164a333dfe3ec` | m292_beam | T1[9], T1[10], T1[4], T1[22] | 2.1744390399768884e-07 | 4.839e-31 | generator name differs |
| D0902 [gg-two_loop_born-0] | `1d921f1e9e3d40b9bd05b859b3f777f0` | m292_heavy | T1[1], T1[4], T1[14], T1[15] | 1.8600770145029786e-06 | 3.903e-31 | generator name differs |
| D0904 [gg-two_loop_born-0] | `590be7038fd7b2c12071c71c9c33bf48` | m292_heavy | T1[2], T1[3], T1[4], T1[16] | 2.8968272606728086e-07 | 6.117e-30 | generator name differs |
| D0905 [gg-two_loop_born-0] | `c063788603d45f0de63c85fc7986191c` | m292_beam | T1[1], T1[4], T1[23], T1[24] | 1.7875089327548629e-06 | 5.035e-30 | generator name differs |
| D1646 [gg-two_loop_born-0] | `1c9eb51a012c969b875de5f0c020fc56` | m292_heavy | T1[4] | 1.8149680915385577e-06 | 6.476e-33 | generator name differs |
| D1648 [gg-two_loop_born-0] | `77acb7e5984fbe5bc31032c2d77798ca` | m292_heavy | T1[4] | 1.7701195805651407e-06 | 6.299e-33 | generator name differs |
| D1649 [gg-two_loop_born-0] | `348fc8565020f93ff54a8623dabc06ea` | m292_heavy | none (cancels) | 0 | 0 | **exact zero** (release with label), generator name differs |
| D1651 [gg-two_loop_born-0] | `341bd69c30349cffdec9f1f79e81b67e` | m292_heavy | none (cancels) | 0 | 0 | **exact zero** (release with label), generator name differs |
| D1654 [gg-two_loop_born-0] | `91d2c34171041adf7c68e83fb86ac832` | m292_heavy | T1[4] | 1.9038953882275386e-06 | 6.775e-33 | generator name differs |
| D1656 [gg-two_loop_born-0] | `f29c0a938ca4db1f45d95b4eaf39e186` | m292_heavy | T1[4] | 1.6811922838761598e-06 | 6.000e-33 | generator name differs |
| D1659 [gg-two_loop_born-0] | `0b135249ab39ec8aa3659bf27a8ee787` | m292_heavy | T1[20] | 3.4528382200745617e-08 | 1.009e-33 | generator name differs |
| D1662 [gg-two_loop_born-0] | `70ab0773bfa6749e67f1057df7765267` | m292_heavy | T1[20] | 3.2044256477221487e-08 | 9.368e-34 | generator name differs |
| D116 [qqbar-two_loop_born-0] | `f045a1d594bf907439aeaa7562bf16b7` | m292_heavy | T1[4] | 1.5727322561521385e-06 | 4.039e-33 | name clash |
| D117 [qqbar-two_loop_born-0] | `b8e99375519bd3ba3cc18973d993dc21` | m292_heavy | T1[4] | 1.5727322561521385e-06 | 4.039e-33 | name clash |
| D120 [qqbar-two_loop_born-0] | `5e3ad84704d569fee716e8283608fd51` | m292_heavy | T1[4] | 1.4393528291107468e-06 | 3.697e-33 | name clash |
| D121 [qqbar-two_loop_born-0] | `ecde2f175c03b41cc506a4e311bfcc7b` | m292_heavy | T1[4] | 1.4393528291107468e-06 | 3.697e-33 | name clash |
| D127 [qqbar-two_loop_born-0] | `da64cb2983870ca7f69714e61dff0aa6` | m292_beam | T1[20], T1[4] | -4.2775830912043604e-06 | 1.740e-31 | name clash |
| D128 [qqbar-two_loop_born-0] | `96648b9fdd07eded2af237e638f11520` | m292_heavy | T1[20], T1[4] | -4.2775830912043604e-06 | 1.740e-31 | name clash |
| D135 [qqbar-two_loop_born-0] | `8b522aa984916c9793c2e96393cd2ed2` | m292_beam | T1[20], T1[4] | -3.9148121366474315e-06 | 1.592e-31 |  |
| D136 [qqbar-two_loop_born-0] | `3122da10418757cd435f14845c4af5ac` | m292_heavy | T1[20], T1[4] | -3.9148121366474315e-06 | 1.592e-31 |  |
| D200 [qqbar-two_loop_born-0] | `c8c842a0db3099830fdd6e799c195cd8` | m292_beam | T1[4] | -2.5298770358149549e-06 | 8.066e-33 |  |
| D201 [qqbar-two_loop_born-0] | `b4dd3ac9e27368954fab471e8af5a142` | m292_heavy | T1[4] | -2.5298770358149549e-06 | 8.066e-33 |  |
| D203 [qqbar-two_loop_born-0] | `7e8ba7f02370729d0d371e4ddcddbcb2` | m292_beam | T1[4] | -2.3153245916832748e-06 | 7.382e-33 |  |
| D204 [qqbar-two_loop_born-0] | `b441106da67812bfb1332c97dea13ae4` | m292_heavy | T1[4] | -2.3153245916832748e-06 | 7.382e-33 |  |
| D207 [qqbar-two_loop_born-0] | `3cc32dbe990666ee043aa66f47b4eba3` | m292_heavy | T1[1], T1[2], T1[3], T1[12], T1[13], T1[4], T1[14], T1[15], T1[16], T1[37], T1[38] | -1.0568337406275438e-05 | 4.160e-29 |  |
| D208 [qqbar-two_loop_born-0] | `ed4cce8abbcb61c2a113197c3eb285bf` | m292_beam | T1[1], T1[9], T1[10], T1[25], T1[26], T1[4], T1[23], T1[24], T1[22], T1[53], T1[54] | -1.0412745116908437e-05 | 3.715e-29 |  |
| D210 [qqbar-two_loop_born-0] | `e2f0cf2ba8bbcdfc05fccf67a189a5a1` | m292_beam | T1[9], T1[10], T1[4], T1[22] | 5.3940539690559041e-07 | 5.965e-31 |  |
| D211 [qqbar-two_loop_born-0] | `fb6f452e31184380a72d55fc3b5e212d` | m292_heavy | T1[1], T1[4], T1[14], T1[15] | 4.6980144493086003e-06 | 7.141e-31 |  |
| D213 [qqbar-two_loop_born-0] | `bb1078d5761cc5d8f847f37b96fbdb75` | m292_heavy | T1[2], T1[3], T1[4], T1[16] | 7.2968473019405013e-07 | 6.114e-30 |  |
| D214 [qqbar-two_loop_born-0] | `0b773f7c1be1a52c0ef4d2d7eb187241` | m292_beam | T1[1], T1[4], T1[23], T1[24] | 4.4765933072113940e-06 | 4.267e-30 |  |
| D218 [qqbar-two_loop_born-0] | `295d294a3706316d0e7a6ff9fdb27eb0` | m292_heavy | T1[20], T1[4] | 4.7303631629915005e-07 | 1.297e-32 |  |
| D219 [qqbar-two_loop_born-0] | `5780e71ad5ecc9ef13386357fc53656e` | m292_beam | T1[20], T1[4] | 4.7303631629915005e-07 | 1.297e-32 |  |
| D222 [qqbar-two_loop_born-0] | `84f467a1f5d5f7ff85c30842319756c2` | m292_heavy | T1[20], T1[4] | -4.3623456687496447e-07 | 1.095e-32 |  |
| D224 [qqbar-two_loop_born-0] | `5007df9aaa6a6bb103987dbcf1806380` | m292_beam | T1[20], T1[4] | -4.3623456687496447e-07 | 1.095e-32 |  |
| D229 [qqbar-two_loop_born-0] | `c41b77ba9b859b4de5ab81822f32a7bc` | m292_heavy | T1[20], T1[4] | 4.3291930808561229e-07 | 1.187e-32 |  |
| D230 [qqbar-two_loop_born-0] | `36f1ace6717b7fff2ed628fc134a025a` | m292_beam | T1[20], T1[4] | 4.3291930808561229e-07 | 1.187e-32 |  |
| D233 [qqbar-two_loop_born-0] | `76ae41ce0280700f83ac30b9488de1be` | m292_heavy | T1[20], T1[4] | -3.9923862153345563e-07 | 1.003e-32 |  |
| D235 [qqbar-two_loop_born-0] | `8d6b2ebc862a5621095aebb2a629158c` | m292_beam | T1[20], T1[4] | -3.9923862153345563e-07 | 1.003e-32 |  |
| D376 [qqbar-two_loop_born-0] | `929635f35ba0665dd667e7adb71fe07c` | m292_heavy | T1[4] | -2.9024306064417731e-07 | 3.595e-33 |  |
| D377 [qqbar-two_loop_born-0] | `9f56aad182bf5eb5bcb61bf8faa90f10` | m292_heavy | T1[4] | -2.6562828404757180e-07 | 3.290e-33 |  |
| D378 [qqbar-two_loop_born-0] | `d02681b29dec9a9cdbd2f10a92558a5f` | m292_heavy | T1[4] | 7.7768303252501098e-06 | 3.137e-32 |  |
| D380 [qqbar-two_loop_born-0] | `65d50a704b934126f3c88ddfcfbf0df9` | m292_heavy | T1[4] | 7.1172971027817346e-06 | 2.871e-32 |  |
| D402 [qqbar-two_loop_born-0] | `089a394d0c69eccf28371a03d91889e2` | m292_beam | T1[20], T1[4] | -6.2538762171902331e-08 | 8.161e-33 |  |
| D404 [qqbar-two_loop_born-0] | `2418012aa0f351e7fa6e9c2e86bc74e6` | m292_heavy | T1[20], T1[4] | -6.2538762171902331e-08 | 8.161e-33 |  |
| D416 [qqbar-two_loop_born-0] | `fa1bf749f58603dfcbfba04abed2ce5e` | m292_beam | T1[20], T1[4] | -5.7235008634873526e-08 | 7.469e-33 |  |
| D418 [qqbar-two_loop_born-0] | `9fe19e2a0b1e72d7e51bb4657475b712` | m292_heavy | T1[20], T1[4] | -5.7235008634873526e-08 | 7.469e-33 |  |

## Values

value_n = 2 Im S_n / [(16 pi^2)^2 m_t] GeV^-2, second component = -2 Re S_n / [(16 pi^2)^2 m_t], m_t = binary64(173.3); S = sum_w P_w(eps) sum_r K_wr(eps) g_r(eps) / root_r with P_w = exact numerator coefficient / binary64(173.3), K = R den_r eps^-a_r (R the rules-lane reduction cell, den_r and a_r from the literal basis row), g_r the bank master (weights 0..4), root_r the principal root at the bank chart (formulas of `benchmarks/t1-family-born-values/fixtures/conventions.json`). exp measure: x exp(2 gamma_E eps); mu^2 = 1 GeV^2: x exp(2 eps ln(1 GeV^2/m_t^2)). Uncertainty = master bound (sum |C| abs_error / |root|, carried to the variants by exp(|c| eps)) + rounding bound (2^-448 x word-level L1), printed to **4 significant digits**; values are printed to 45 digits, far finer than u everywhere (checked). The released values are the producer's, unchanged.

## Independent review

The reviewer verified the numerators at 3 fresh primes with its own sampler (266904 complex entries, 0 mismatches), the reduction tables against its own Laporta at fresh primes (348312 cells per chart, 0 mismatches), the literal basis rotation, and contracted every graph itself (own Rust, rug rationals, 512-bit MPFR): all 3760 value entries agree with the producer within the combined uncertainty, worst 5.749e-18 of it. Disclosed in its record (`records/review-record.json.gz`, failed_or_unmet_first): the pre-registered library numerator **sampler** is not valid on M292 charts and was replaced by the reviewer's own full-simplex interpolation (all 94 then agree at 3 primes); its first uncertainty propagation for exp | mu^2 = 1 GeV^2 was sequential (more conservative, values unaffected); the wrong-chart control is vacuous for D376 [qqbar-two_loop_born-0] and D377 [qqbar-two_loop_born-0] (identical in both charts) and the value-level controls are vacuous for the two exact zeros (their word-level controls are caught); the producer's contraction configs and outputs name private paths and are not shipped (their per-graph content ships in each graph fixture, their sha256 in `fixtures/provenance.json`).

## Files

- `fixtures/graphs/<cell>/<stable_id>.json.gz` (94): exact numerators, the producer's contraction output (S, coefficients, values, flags) and the released values.
- `fixtures/reduction-m292_heavy.json.gz`, `fixtures/reduction-m292_beam.json.gz`: the literal basis of each chart (rows of the public bank) and the exact reduction cells of every requested word.
- `fixtures/release-table.json`: per (stable_id, cell) the decision, the review's labels, notes and per-graph checks, and the dashboard move; package labels and notes.
- `fixtures/identity.json`: per (stable_id, cell) the display name, chart, class, dashboard row at the snapshot, display-name clashes and generator-name notes.
- `review/reviewer-values.json.gz`: the reviewer's own values (orders eps^-4..eps^0, four variants).
- `records/`: the producer record (its `worker_directory` and a cluster plan for a later batch withheld), the review record and the review pre-registration, redacted.
- `fixtures/provenance.json`: the sha256 of every source (records, numerators, basis, tables, contraction output, reviewer values), the public inputs, the redaction rule and the sha256 of every shipped fixture's content.
- `catalogue-entry.json`: source rows for dashboard/catalogue.json; every path is a file of this package; `revision` is left to the dashboard steward.

The producer's Rust programs, scripts, logs and contraction configs, and the reviewer's code, jobs and logs are not committed; the package does not need them.

**Redaction rule** (`fixtures/provenance.json`): private paths, the private checks tree and worker or review directory names are replaced by placeholders, quota-receipt names by `<quota receipt>`, the reviewer's account label by "reviewer" (also inside program and key names), other account labels by "another account"; the at-sign is written " at ", so the master-row route suffix reads `T1[4] at bank` throughout.

## verify.py

`python3 -B -I verify.py` (standard library only; reads the public bank and the conventions file of this repository) runs:

- **manifest, records, public_inputs:** file hashes and content hashes; record pins; released values = the producer's; reduction-table pins = the producer record's; the bank and conventions pinned; every row used is a public bank T1 row.
- **exact_coefficients, values, poles_and_completeness, print_precision:** every master coefficient rebuilt exactly and every S, value, uncertainty and flag recomputed against the public bank, compared with the producer's prints.
- **exact_zeros:** the exact cancellation of D1649 [gg-two_loop_born-0] and D1651 [gg-two_loop_born-0], and a nonzero rebuild for every other graph.
- **reviewer_values:** the reviewer's own values within the combined uncertainty.
- **identity, labels, release_table:** (stable_id, cell) everywhere; the clashes and generator names; every label of the review, and the exact-zero label iff the rebuild vanishes; decisions = the review's verdicts; the dashboard moves; the P8 note.
- **catalogue, hygiene, readme.** The hygiene check matches user, host and private-root names by sha256 only.

Negative controls (each must make exactly its stated check fail) cover numerators, sign, roots, measure, scale, a bank master, released values and uncertainties, the exact zeros, clashes and keying, labels, decisions, privacy and the manifest. Measured values are in `results.json`.
