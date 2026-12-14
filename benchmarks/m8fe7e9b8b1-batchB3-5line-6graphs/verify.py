#!/usr/bin/env python3
"""Offline verifier of benchmarks/m8fe7e9b8b1-batchB3-5line-6graphs (Python 3 standard library; optional mpmath cross-check).

usage:
  python3 verify.py                  run every check (writes nothing); exit 0 if all pass
  python3 verify.py --inject all     run every registered negative control; exit 0 only if each one is detected
  python3 verify.py --inject MODE    run one negative control; exit 1 when it is detected (the mutated package fails)
  python3 verify.py --list           list the negative-control modes
  python3 verify.py --write-summary  run checks and controls, then write verification_summary.json (release steward)
An unknown mode exits 2. When the package sits in a repository checkout (benchmarks/<package>), the overlap guard also
scans benchmarks/ and dashboard/ of that checkout (gzip members decompressed).
"""
import copy, decimal, fractions, gzip, hashlib, json, math, os, re, sys
from decimal import Decimal as Dm

NAME = json.loads('"m8fe7e9b8b1-batchB3-5line-6graphs"')
BASE = json.loads('"0794b1a26f91a22d22d9db6c74fd1ad965278348"')
ORDER = json.loads('["D1232", "D1259", "D1351", "D1402", "D2898", "D3633"]')
NULL3 = json.loads('["D1351", "D1402", "D2898"]')
STANDING = json.loads('["archived500 only.", "Individual gauge-dependent gluon-channel bare diagrams in Feynman gauge, unit couplings, unaveraged signed complex twice Born interference in inverse square GeV. No amplitude sum. Single numerator implementation.", "Use printed absolute uncertainties including the graph tenfold alias convention. Input kinematic uncertainty excluded. Deep cancellation digits carry no accuracy claim. Supplementary +1 excluded from science orders.", "For B242 use A with ten times the alias estimate plus route error and complex serialization radius. Interpret the listed vanishing poles as zero. No independent guarantee for a onefold envelope.", "Master bank NOT SHIPPED (provenance digest only): the producer\'s 116-master bank masters_m8fe7_5line_complete_hp.json (SHA-256 b49c0c720456aef57999eb3579edae7fc53b0f1d798287dc7209154bca2f250e) is pinned for provenance and is not part of this package. Certified ranges (independent certification): the 6 new B242 masters (indices 90, 94, 112, 113, 114, 115) eps^-4..eps^+10, orders eps^+11..eps^+15 absent from the extraction and withheld; the complete 116-master bank common range eps^-4..eps^+2 (87 lower-line masters eps^-4..eps^+2, 29 five-line masters eps^-4..eps^+10; 110 inherited masters carried forward for their reviewed orders only). The unused B242 master 115 has 4 analytically vanishing pole residuals at up to 2.1406x the rounded logged onefold estimate; all pass the tenfold alias allowance, and 0 graphs of this package use master 115.", "Supplementary eps^+1 (not a science order): given for 5 of the 6 graphs (D1232, D1351, D1402, D2898, D3633) and omitted for D1259, whose eps^+1 would need order +3 of masters 1, 3, 4 and 28; eps^+1 is excluded from the science orders eps^-4..eps^0.", "Single numerator exporter with clean-room verification: the 6 numerators come from the repository\'s single numerator exporter and the reduction starts from its exported words. Exporter built-in controls: 8/8 on D1232, D1259 and D3633; 7/8 on D1351, D1402 and D2898, where the undetected control is the first colour-pivot density rescaling, a confirmed zero-word no-op on pivot 0 (7/7 effective controls fired, including the carrying-pivot tests). Separately, GPT 6.3 Astra\'s clean-room Feynman-rule numerator reconstructions (wave 2: D2898; wave 3: D1232, D1259, D1351, D1402, D3633) independently verified all 6/6 graphs at archived500 across D = 4..7: 16/16 exact and 32/32 modular matches each. Wave 3 records a failed first shot that was fixed without fitted factors: the corrected triple-gluon phase convention (division by i per triple vertex for the commutator basis i f) and, for D1351 and D1402, the orientation of incoming edge 12 at vertex 6. The exact SU(3) colour projection confirms the null pivot 0 of D1351, D1402 (active pivots 1, 2) and D2898 (active pivot 1). Sampled folded numerators only; no polynomial identity is claimed.", "Bare Feynman-gauge individual diagrams, unit couplings (g_s = y_t = 1), unaveraged signed complex twice Born interference in GeV^-2; tenfold alias convention in the printed allowances; input kinematic uncertainty excluded; 0 of 176 nonzero printed components exceed 0.5 ULP in the independent 190-digit contraction.", "One digest-scoped real eps^-1 exception is allow-listed: D1232 vs the published D0141 (stable id ec79cb24f749d692fcdeb122a6cf3c69, file benchmarks/massless-bubble-insertions-final12-gg8-qqbar4/results.json, digest 9ad75d97189b0d4cd35aacc8b1b312357041868f9e109b5455b226a79c2766b4), order -1, real part, the two mu=m_t conventions of D0141 only, same sign, exact printed values only. It is the mass-independent ultraviolet residue (1/6 times the same spin and colour prefactor) of the transverse fermion-bubble vacuum polarization; finite parts differ by more than 1e12 host uncertainties.", "11 metadata-only stable-id references exist under benchmarks/ (two gzip routing and membership fixtures; 0 value-bearing records)."]')
ADD = json.loads('{"D1232": ["UV simple-pole exception: Re(eps^-1) = -7.476693864135824096297956189674699113502694817e-8 (identical in all 4 charts) agrees with the published D0141 mu=m_t values -7.47669386413582400790617325114e-8 (raw|mu=mt, 17 significant digits) and -7.47669386413582410271066059077e-8 (exp|mu=mt, 16 significant digits); complex pole pulls over the host u_abs: raw|mu=mt 0.004777, exp|mu=mt 0.002806, raw|mu2=1 0.000140, exp|mu2=1 0.000156. Finite parts differ (>= 1.0567e+12 host u_abs).", "Clean-room Feynman-rule numerator verification (wave 3, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500."], "D1259": ["Supplementary eps^+1 omitted: masters 1, 3, 4 and 28 would require order +3 (science orders eps^-4..eps^0 need at most order +2).", "Clean-room Feynman-rule numerator verification (wave 3, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500."], "D1351": ["Structural null colour pivot 0: exporter built-in controls 7/8 (the first colour-pivot density rescaling changes 0 exported words); 7/7 effective controls detected; exact SU(3) projection: active pivots [1, 2].", "Clean-room wave 3 needed the orientation of incoming edge 12 at vertex 6 (flowing from 5 to 6, positive sign) besides the corrected triple-gluon phase; no fitted factors.", "Clean-room Feynman-rule numerator verification (wave 3, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500."], "D1402": ["Structural null colour pivot 0: exporter built-in controls 7/8 (the first colour-pivot density rescaling changes 0 exported words); 7/7 effective controls detected; exact SU(3) projection: active pivots [1, 2].", "Clean-room wave 3 needed the orientation of incoming edge 12 at vertex 6 (flowing from 5 to 6, positive sign) besides the corrected triple-gluon phase; no fitted factors.", "Clean-room Feynman-rule numerator verification (wave 3, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500."], "D2898": ["Structural null colour pivot 0: exporter built-in controls 7/8 (the first colour-pivot density rescaling changes 0 exported words); 7/7 effective controls detected; exact SU(3) projection: active pivots [1].", "Uses the B242 masters 90, 94, 112, 113 and 114 (certified eps^-4..eps^+10 with the tenfold alias allowance; the listed vanishing poles are zeros); does not use master 115.", "Clean-room Feynman-rule numerator verification (wave 2, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500."], "D3633": ["Clean-room Feynman-rule numerator verification (wave 3, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500."]}')
UNMET = json.loads('["Overlap: one published value matches above 16 significant digits, inside the single authorized digest-scoped entry: the D0141 raw|mu=mt eps^-1 real value printed in benchmarks/massless-bubble-insertions-final12-gg8-qqbar4/results.json agrees with the D1232 eps^-1 real value in 17 significant digits. Because the D1232 eps^-1 real coefficient is chart-invariant (eps^-4..eps^-2 are numerical zeros), the same printed D1232 value stands in all 4 charts, so the textual scan reports 4 component pairs for this one published occurrence; the D0141 exp|mu=mt value agrees in 16 digits (below the textual threshold, within the certified scope). The allow-list is keyed to the exact D0141 mu=m_t printed strings and the pinned file digest; it is not widened in any other way.", "Master bank not shipped (provenance digest only). B242 certified eps^-4..eps^+10 (eps^+11..eps^+15 absent and withheld); the complete 116-master bank only to eps^+2 in common; the onefold B242 alias estimate alone is not a bound (16 fixed-floor excesses at eps^+5..eps^+10, up to 46.84x), and master 115 keeps 4 vanishing-pole residuals up to 2.1406x the rounded onefold estimate (all within the tenfold allowance; no graph uses master 115).", "D1259 has no supplementary eps^+1 (masters 1, 3, 4 and 28 would need order +3); eps^+1 of the other 5 graphs is supplementary only.", "Single numerator exporter (7/8 built-in controls on D1351, D1402 and D2898 with a zero-word pivot-0 no-op). The clean-room reconstructions cover all 6 graphs but only at archived500 with folded words (sampled, no polynomial identity); wave 3 failed its first shot and passed after the corrected triple-gluon phase convention and, for D1351 and D1402, the edge-12 orientation fix (no fitted factors). Within this package the first shot at loop 0 (D = 4, 5) matched D1232, D1259 and D3633 only; the phase correction itself reverses graphs outside this package.", "The independent certification and both clean-room records were produced at earlier base revisions (ac012795 and 35fd973f); this release\'s own full overlap scan at 0794b1a2 covers the packages published since. The in-package verifier\'s tree scan covers benchmarks/ and dashboard/; the full scan of every tracked file (6,215 files, 1,682 gzip members) was run by the release steward before the commit."]')
REVIEW_FAILED = json.loads('["No candidate coefficients at +11 through +15. The extraction stores -4 through +10 only. Withhold higher orders. The 116-master intersection ends at +2.", "The onefold alias estimate alone is not a bound. With route error added, 83 of 90 central entries exceed it. Adding the prior fixed 1e-100 floor leaves 16 excesses at +5 through +10, maximum 46.84204343844974896593. All resolved coefficients pass with the actual printed half-unit allowances.", "Seven vanishing poles exceed the onefold estimate including serialization. Rounding of the logged estimates covers three. Master 115 has four remaining ratios up to 2.1405971886673863. Certify these poles only as zeros with residuals covered by the tenfold alias allowance. No graph uses 115.", "The secondary 20-point series exceeds its onefold estimate plus serialization in 30 of 90 entries, maximum 2.467942047441243. It is a diagnostic, not a second central series. All pass at tenfold.", "D1259 supplementary +1 omitted. Masters 1, 3, 4 and 28 would require +3.", "The numerator exporter has a single implementation. Its recorded controls passed 7/8 on D1351, D1402 and D2898. The missed pivot-0 rescaling changed zero words. The seven effective controls all fired, including the three explicit carrying-pivot tests.", "Two same-sign cross-identity real pole matches with D0141 are explained by the common fermion bubble ultraviolet residue. No whole-graph overlap.", "The process-pool timing wrapper omitted fork-server descendants. Conservative charges for every such solver are included in the ledger. CPU totals are budget charges, not exact process accounting."]')
NUM2_FAILED = json.loads('["The archive has only archived500 and colour-folded words. The second point tests independent arithmetic only. Separate archived pivot polynomials are unavailable.", "D605, D660 and D2898 have six distinct denominators despite their five-line labels in the brief. D3687 has mask 250.", "The first diagnostic exposed reversed current and bridge order in D660 and a floating zero in D1754. Corrected before the full run. Frozen signs, points, routes and normalizations unchanged.", "Pointwise leading tensors differ. Equality holds for the metric-contracted primitive trace.", "The initial timer lookup failed before input inspection. A reserve covers setup and ledger finalization."]')
NUM3_FAILED = json.loads('["First-shot requirement failed. At loop 0 in dimensions 4 and 5 only D1232, D1259 and D3633 matched initially. The frozen exponent used plus triples. Converting real f to the commutator basis i f requires division by i per triple. This reverses D1861, D0707 and D1811. The corrected exponent gives 8 for Wave 2 D2898 and 6 for D3687 before closed-loop signs. D1351 and D1402 also needed incoming edge 12 at vertex 6 with positive sign since it flows from 5 to 6. No fitted factors. Original protocol and first diagnostics preserved.", "Only folded words at archived500 are available. At the second point only the independent arithmetic can be cross-checked. Individual pivot values lack separate archived polynomials."]')
PRODUCER_FAILED = json.loads('["DEVIATION 1 (G0): G0 precision check run twice (both in the ledger, before the preregistration): the first run (first run) failed two of its own pass criteria that were set wrongly, not because of contamination: (c) an absolute bound 2^-500 on the worst order, which the order-10 coefficient cannot meet at 640 bits because the r = 1/1024 circle amplifies it by 2^100 (observed 2^-450, vs 2^-236 for the 352-bit-truncated control); (d) A-vs-B digits taken relative to each order\'s own (sometimes near-zero) component instead of the master scale used by the B3 gate G1-b (gave 61.1). Rerun with criteria (c) every order >= 200 bits below the 352-bit control and worst <= 2^-400, (d) master-scale digits (176.2 = B3 summary); all four parts pass. Recorded before any production step.", "DEVIATION 2 (G4): the first collection of negative controls (exit 1) was refused by the producer\'s own privacy scan: an exporter-gate record of D1402, written in a dry run before the preregistration, still carried an internal control name. The D1402 exporter gate was rerun (same gate result) and the collection rerun; the first run-record attempt (exit 1) failed only because the negative-control record did not yet exist.", "DEVIATION 3 (resources): the unmetered process watchdog used 208.1 CPU-s over about 74 min (polling the process table every 5 s); it is added to the total. The D2898 reduction finished in one step (760.9 CPU-s < 1600 cap), so the preregistered resume was not needed.", "results: eps^1 supplementary order unavailable for: D1259 (needed master order beyond the bank)", "results: exporter gates: C2 > 1e-13 []; controls not 8/8 [\'D1351\', \'D1402\', \'D2898\']", "G4: exporter built-in controls 7/8 for D1402: undetected [\'wrong colour factor (first colour-pivot density x 9/8)\']; pivot 0 changes [0] words (first carrying pivot 1) -> documented no-op, 7/7 applicable detected", "G4: exporter built-in controls 7/8 for D2898: undetected [\'wrong colour factor (first colour-pivot density x 9/8)\']; pivot 0 changes [0] words (first carrying pivot 1) -> documented no-op, 7/7 applicable detected"]')
PRODUCER_RESULTS_FAILED = json.loads('["eps^1 supplementary order unavailable for: D1259 (needed master order beyond the bank)", "exporter gates: C2 > 1e-13 []; controls not 8/8 [\'D1351\', \'D1402\', \'D2898\']"]')
INPUT_PINS = json.loads('{"producer_results": "5776445d6eb291de8beafa82209e349f5eb082d29c4cddd130e4bbcb66b244ef", "producer_masters": "b49c0c720456aef57999eb3579edae7fc53b0f1d798287dc7209154bca2f250e", "producer_milestone": "3bcaabf36ac356c4d3da7cf889a096525b89f36967cd0a39a04bf06247f3af7e", "review_release": "4c1f2bc8cb350d7abc16db99ffbdf0d9842bbefc1fdac807241c4f163f3d6aca", "review_milestone": "82a830dd8ec1efe12e42495b8b6e0dd4ef639ea533f16b8f52eb7c9df56a874f", "numerator_check_wave2": "68ecb81494a71c505ad4890df3b9bd29997723636a8f74242fa2ec1d972f93a3", "numerator_check_wave3": "a801f7765c5f54bb3972807789ae6301eb2f85cf88f22bead5d027ef8da69d28"}')
INPUT_CONTENT_PINS = json.loads('{"producer_results": "c0a423bc6ddcd4f5773dabfc4092f8cc911d65d06a1c4617e4382b1cbda5b49b", "producer_masters": null, "producer_milestone": "ddcaaad16ac563b076e3a5f9d6bdec8f9e4d1af79a6ac8a6e66d47e7f366cc4e", "review_release": "fa8afbcd8adee9d668f8dda346f3742a2144ce0aef6dc3384662f41a84b06590", "review_milestone": "be84a61d7f57cbee161cd969753344c4a78ef58e1f982bdc3817dcbf8449a32b", "numerator_check_wave2": "b20a6a6f721b96681b519674bd322ade397a379781546abc770f8ca7a768495b", "numerator_check_wave3": "9bb1c7fb99eeec769dd4f7265f0649cf6c4339db4955734e30bdbfd4ce431b03"}')
VALUE_DIGESTS = json.loads('{"af9d4f600ba687fcbfbddfdb9bd96b6b|gg-two_loop_born-0": "4c1c5a3094c33ce8dc275d2a56f964bfad4763c6ca23ef414fdda88682c98413", "4804b6dc8805e57ab4b34042378c6315|gg-two_loop_born-0": "149a36c08906fa76f7073e2d43886364f8433158f131a7111ff0766d4c05f680", "93f18ca9d53b6b3757bc553823dbb4ac|gg-two_loop_born-0": "47ac70efdadac0ca0ed0d06d336eee3ddfa0e109b41ff1a908b704b28ffab212", "34d10478cccff831350f4f0a4376864a|gg-two_loop_born-0": "cecce4962a26540f82aaadfc647f8ae30365e51e49e93cdc657886d562490301", "cbc4297741f9596ae273fa13d02c2617|gg-two_loop_born-0": "3f38d795bf21b762eef8f84d37099d8d2c15fd7ca8035229143948c452a4fa65", "2592d371e7b039d734dab5d2bebeb836|gg-two_loop_born-0": "68349374175d4f07d7b111409e043213d203d36c0f4eccd5f11a1c2bd0e2b903"}')
RECORD_DIGESTS = json.loads('{"af9d4f600ba687fcbfbddfdb9bd96b6b|gg-two_loop_born-0": "c5456005f374dca1c9efd45f40651587f946174f7df49c5a05ef0f46cad76ec0", "4804b6dc8805e57ab4b34042378c6315|gg-two_loop_born-0": "2c16a900795e85ec9ef112518e43b1f149d6fa7042b1826c23c1b9ce250d3da6", "93f18ca9d53b6b3757bc553823dbb4ac|gg-two_loop_born-0": "b7c0177b4e96df77cb35fbd3f3f95d961e98b1c460c7f9ec2830a7553bf8c790", "34d10478cccff831350f4f0a4376864a|gg-two_loop_born-0": "2d6a9ec923ba7b024fa7cf6027d14611ba22381a0fca93d1664e4eba0aec3eb4", "cbc4297741f9596ae273fa13d02c2617|gg-two_loop_born-0": "cb919008a85ccd6662eb8f3a8de101888e61d301f6f84724fc7bca24c75c7685", "2592d371e7b039d734dab5d2bebeb836|gg-two_loop_born-0": "4d24b2fb1cec652677f99faf893e29bb33bc06d0ac6c0823ecb287ef0a8feb08"}')
ALLOW = json.loads('[{"candidate": "D1232", "candidate_stable_id": "af9d4f600ba687fcbfbddfdb9bd96b6b", "published": "D0141", "published_stable_id": "ec79cb24f749d692fcdeb122a6cf3c69", "published_file": "benchmarks/massless-bubble-insertions-final12-gg8-qqbar4/results.json", "published_file_sha256": "9ad75d97189b0d4cd35aacc8b1b312357041868f9e109b5455b226a79c2766b4", "order": -1, "component": "re", "published_charts": ["raw|mu=mt", "exp|mu=mt"], "value": "-7.476693864135824096297956189674699113502694817e-8", "published_values": {"raw|mu=mt": "-7.47669386413582400790617325114e-8", "exp|mu=mt": "-7.47669386413582410271066059077e-8"}, "common_significant_digits": {"raw|mu=mt": 17, "exp|mu=mt": 16}, "printed_occurrences_in_published_file": {"raw|mu=mt": 1, "exp|mu=mt": 1}, "maximum_component_pairs": 4}]')
COUNTS = json.loads('{"before": {"total_complete": 2507, "total_graphs": 4482, "gg-two_loop_born-0": [1591, 3313], "qqbar-two_loop_born-0": [386, 639]}, "after": {"total_complete": 2513, "total_graphs": 4482, "gg-two_loop_born-0": [1597, 3313], "qqbar-two_loop_born-0": [386, 639]}}')
PENDING = json.loads('["benchmarks/m8fe7e9b8b1-batchA-crossed17", "benchmarks/m0d83a1568c-batchC2-6line-2graphs", "benchmarks/m8fe7e9b8b1-batchA-crossed-final18", "benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs", "benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs", "benchmarks/m0d83a1568c-famheavy-5line-20graphs", "benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs", "benchmarks/m0d83a1568c-fambeam-5line-16graphs"]')
CLOSURE = json.loads('{"B1": ["D348", "D570", "D667", "D2743", "D5070", "D5143"], "B2": ["D607", "D321", "D3647"], "qqbar": ["D348", "D570", "D667", "D607", "D321"], "gg": ["D2743", "D5070", "D5143", "D3647", "D1232", "D1259", "D1351", "D1402", "D2898", "D3633"]}')
PREV_KEYS = json.loads('[["00be68924160314e9968afc211d38d43", "gg-two_loop_born-0"], ["01111a923b13276d02a696b8f9876ec6", "gg-two_loop_born-0"], ["04491bdcfb1acca871455ed0fa73220d", "gg-two_loop_born-0"], ["08c1afb56ee50a6de6363e194f9e8c4a", "gg-two_loop_born-0"], ["0d5fcfe929e8095171c49ce8385f3bca", "gg-two_loop_born-0"], ["0e47c273b3f6a0a4bd650bb19387e74b", "qqbar-two_loop_born-0"], ["0e846c14b2df063635611eb65587afbb", "gg-two_loop_born-0"], ["171deac72e964e9cccd1e3888f58f361", "gg-two_loop_born-0"], ["1885e48acefeafa65d0b17626e1d9343", "gg-two_loop_born-0"], ["1a4ae7df2c770bc5d9e6dae91ab633ae", "gg-two_loop_born-0"], ["1a770237fde102ae970480b97a951131", "qqbar-two_loop_born-0"], ["1be31f3189dc9ee3987fccfd9535ab18", "gg-two_loop_born-0"], ["24358ba8869e043aa8d9531da1943e57", "gg-two_loop_born-0"], ["24d8005359eb4de00dddc4365d123f3d", "gg-two_loop_born-0"], ["26e7042efd035b1c47b67d75eac32a17", "gg-two_loop_born-0"], ["2addccf07a855e108c4777fe733fe48b", "qqbar-two_loop_born-0"], ["2c3f1ea7013ca00754dd8fbbf51c9d34", "gg-two_loop_born-0"], ["36fcfad3610e7f8fc90f9dc9afc97afc", "gg-two_loop_born-0"], ["372776e6b6c34852b244134b376cfda5", "qqbar-two_loop_born-0"], ["3ec52c4d31d0719d3310417e007e79ea", "gg-two_loop_born-0"], ["40c8e1b02b8f640dcdec18289ea38bce", "gg-two_loop_born-0"], ["43b4574d9b9537f8aedc5ae469a01f77", "gg-two_loop_born-0"], ["43eb040d46806fb33597d610ec58ee3a", "qqbar-two_loop_born-0"], ["45aa743b5782685a45c566619cff6c3f", "gg-two_loop_born-0"], ["469a75779ffb735c669c6d44fddb89f7", "qqbar-two_loop_born-0"], ["48150c150a428766dc513532e21fa1dd", "qqbar-two_loop_born-0"], ["4c492169975ca00ebd335f95c86be13d", "qqbar-two_loop_born-0"], ["5481901913d3fda1b040fcf92c353a5c", "gg-two_loop_born-0"], ["55dac56fcc855f0f8a939b534a6c65d2", "qqbar-two_loop_born-0"], ["5a4b9d2cbe8661791e209b40f7741544", "qqbar-two_loop_born-0"], ["5b406c7d5fbff2b5f2efc40f9371811c", "gg-two_loop_born-0"], ["602cac75f1603c7e3462496a5a0384cb", "gg-two_loop_born-0"], ["66d232f8c21ced6d12091e965db696fc", "qqbar-two_loop_born-0"], ["69d6a5e46f42aa61b751ae9b3f9325d2", "gg-two_loop_born-0"], ["6a55206008a13f349e8c1896884b7dbd", "gg-two_loop_born-0"], ["6a8682bc75e11e950af1bb261f179c3a", "gg-two_loop_born-0"], ["6e2327d31efc5ad9bcfdca7927f02f3a", "gg-two_loop_born-0"], ["73002dc6d69710b103c1c15b13597d60", "qqbar-two_loop_born-0"], ["756e301b96f4b235afc45efa456dfc20", "gg-two_loop_born-0"], ["7af5d401f19658bb040eb271b6ff71f4", "gg-two_loop_born-0"], ["7f170aac7bc29e557ba5d7f02e9c9c74", "gg-two_loop_born-0"], ["8091510675166ecad8791ff42cb79177", "gg-two_loop_born-0"], ["80c7e1a152ff2b59340efe8b42f5e100", "gg-two_loop_born-0"], ["821399414838a721bdea02fb29dc17f8", "gg-two_loop_born-0"], ["8385d479df8481c7e979e0a2d5b568e6", "gg-two_loop_born-0"], ["881265a91cad18b5cdd979e7d5f11a08", "gg-two_loop_born-0"], ["92fe18e5d2db46126bd8f180520ff43f", "gg-two_loop_born-0"], ["9610a24a3ac2b8d9e5a3255dd7f7ad1a", "gg-two_loop_born-0"], ["96f445836b6a19913a9909ccc0bd9704", "qqbar-two_loop_born-0"], ["9b07fe8b7d14bf6a0a675bb86e13504b", "gg-two_loop_born-0"], ["9c90691038567708b7a89fada721c165", "gg-two_loop_born-0"], ["9e2336ee0de6cefb18eef67f9f079752", "gg-two_loop_born-0"], ["9fed3bfa50710ed704a6383f36778048", "gg-two_loop_born-0"], ["a6096d4770a41f93d5ebf2da51ab7434", "gg-two_loop_born-0"], ["a804e0a8862e808365261a149230a586", "qqbar-two_loop_born-0"], ["abec0646d9a642364ec9eaf8be99544f", "gg-two_loop_born-0"], ["afdc671d077932f9c0822b7cfc760e12", "gg-two_loop_born-0"], ["b027c4082dc5d441acf007f3e38433a4", "qqbar-two_loop_born-0"], ["b3ec3e0421c5442b1d935fcf18a465f2", "qqbar-two_loop_born-0"], ["b4c45f839c57b04940fd917ef26f8b00", "qqbar-two_loop_born-0"], ["b80ee385b29b9fc00edc4110cfa30bd9", "gg-two_loop_born-0"], ["c0ed4906f40eb59e99b727ca8bc8a7bf", "gg-two_loop_born-0"], ["c469b468d54ae5243cf508aff489d7a9", "gg-two_loop_born-0"], ["c5e095d0ee566078078b9b9144cc965b", "qqbar-two_loop_born-0"], ["cd061fdad08ffb022634c986ada6de7f", "gg-two_loop_born-0"], ["ceda5475c88a4d631a0f0ad399ea7ffc", "gg-two_loop_born-0"], ["d4a8b8d41bdc8cb37884903945aa38ce", "qqbar-two_loop_born-0"], ["d98dd3ca77c7691ee10d085503ca8da1", "qqbar-two_loop_born-0"], ["dc9830cee3a3c13ea674da7f9aed896f", "gg-two_loop_born-0"], ["df81138ff4887f81d0604e01aecad028", "qqbar-two_loop_born-0"], ["e254016a304c10f1e15d29e21b751240", "gg-two_loop_born-0"], ["e299e8b5e064c5402bc9dce62d37254f", "gg-two_loop_born-0"], ["e8684caa3f396ee0a21c6ad358fd4c0d", "gg-two_loop_born-0"], ["e968f71272622422a9b3614780a2b4af", "gg-two_loop_born-0"], ["f1f3925e1229c6f74287e65b15cea62a", "gg-two_loop_born-0"], ["f23f2225692afe8a433f57b163abd7b5", "qqbar-two_loop_born-0"], ["f5c0b06f2ef9642d4416f8d92dbf42ac", "gg-two_loop_born-0"], ["f7495afe6737a1103a17a142b39b0cc5", "gg-two_loop_born-0"], ["f8a3e59416fb47dcc0170c298e22b31b", "gg-two_loop_born-0"], ["fe75820a3dbd62f4c88fd264fae36459", "gg-two_loop_born-0"]]')
OVERLAP_RECORD = json.loads('{"files_scanned": 6215, "gzip_files": 1682, "signed_matches_above_16_digits": 4, "signed_matches_allow_listed": 4, "published_occurrences_matched": 1, "unsigned_matches_above_16_digits": 0, "unexplained_matches_above_16_digits": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "published_value_bearing_records": 0}')
METADATA_REFS = json.loads('11')
BANK_SHA256 = json.loads('"b49c0c720456aef57999eb3579edae7fc53b0f1d798287dc7209154bca2f250e"')
VERDICT = json.loads('"6/6 release-with-label"')
AUTH = json.loads('"AUTHORIZED for public benchmark release by the independent cross-model certification (GPT 6.3 Astra: pass-with-findings, all 6 graphs release-with-label, B242 and the complete 116-master bank certified with label for their stated ranges) with one digest-scoped real eps^-1 allow-list entry (D1232 vs published D0141, mu=m_t charts only), and supported by GPT 6.3 Astra\'s clean-room Feynman-rule numerator verification of all 6 graphs. Graph-only release: the producer\'s master bank is pinned for provenance and not shipped."')

HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verify.py", "verification_summary.json"]
PINNED5 = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
CHARTS = ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"]
SCI = ["-4", "-3", "-2", "-1", "0"]
VAN = ["-8", "-7", "-6", "-5"]
MT = fractions.Fraction(3048725841497293, 17592186044416)
decimal.getcontext().prec = 90


def sha(b): return hashlib.sha256(b).hexdigest()
def canon(o): return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()
def dump(o): return (json.dumps(o, indent=1, ensure_ascii=False) + "\n").encode("utf-8")
def sig(s): return s.lstrip("-").split("e")[0].split("E")[0].replace(".", "").lstrip("0")
def key(g): return g["key"]["stable_id"] + "|" + g["key"]["cell"]


def pi_dec():
    c = decimal.getcontext(); c.prec += 6
    lasts, t, s, n, na, d, da = 0, Dm(3), Dm(3), 1, 0, 0, 24
    while s != lasts:
        lasts = s; n, na = n + na, na + 8; d, da = d + da, da + 32; t = (t * n) / d; s += t
    c.prec -= 6; return +s


def gamma_dec():
    """Euler's constant by the Brent-McMillan formula (error ~ exp(-4n))."""
    c = decimal.getcontext(); c.prec += 10
    n = 60; ln_n = Dm(n).ln()
    a = -ln_n; b = Dm(1); u = a; v = b; k = 1
    while True:
        b = b * n * n / (k * k); a = (a * n * n / k + b) / k
        u += a; v += b; k += 1
        if k > 4 * n and abs(a) < Dm(10) ** -(c.prec) and b < Dm(10) ** -(c.prec) * v:
            break
    r = u / v; c.prec -= 10; return +r


PI = pi_dec(); GAMMA = gamma_dec()
MT_D = Dm(MT.numerator) / Dm(MT.denominator)
L_D = -(MT_D * MT_D).ln()
K_D = Dm(2) / ((16 * PI * PI) ** 2 * MT_D * MT_D)
A_CHART = {"raw|mu=mt": -2 * GAMMA, "exp|mu=mt": Dm(0), "raw|mu2=1": 2 * L_D - 2 * GAMMA, "exp|mu2=1": 2 * L_D}


class Ctx:
    def __init__(self, files, extra=None, control=False):
        self.files = files; self.extra = extra or {}; self.control = control; self._j = {}

    def json(self, name):
        if name not in self._j:
            self._j[name] = json.loads(self.files[name].decode("utf-8"))
        return self._j[name]


def entries(g):
    for ch in CHARTS:
        for o in SCI:
            yield ch, o, g["values"][ch][o]
        if g["eps1_beyond_science_orders"] is not None:
            yield ch, "1", g["eps1_beyond_science_orders"][ch]


# ------------------------------------------------------------------ checks
def c_manifest(x):
    f = []
    lines = [l for l in x.files["MANIFEST.sha256"].decode().splitlines() if l.strip()]
    names = sorted(n for n in FILES)
    got = {}
    for l in lines:
        h, n = l.split("  ", 1); got[n] = h
    if sorted(got) != names: f.append("MANIFEST.sha256 lists %s" % sorted(got))
    for n in names:
        if got.get(n) != sha(x.files[n]): f.append("MANIFEST digest mismatch: " + n)
    m = x.json("manifest.json")
    for n in PINNED5:
        if m.get("files_sha256", {}).get(n) != sha(x.files[n]): f.append("manifest files_sha256 mismatch: " + n)
    if m.get("inputs_sha256") != INPUT_PINS: f.append("input pins differ")
    if m.get("inputs_content_sha256") != INPUT_CONTENT_PINS: f.append("input content pins differ")
    if m.get("inputs_sha256", {}).get("producer_masters") != BANK_SHA256: f.append("master bank provenance pin differs")
    if m.get("base_revision") != BASE: f.append("base revision differs")
    if m.get("graph_values_sha256") != VALUE_DIGESTS: f.append("graph value digests differ from the verifier's pins")
    if m.get("producer_record_sha256") != RECORD_DIGESTS: f.append("producer record digests differ")
    want = sha(canon([{k: a[k] for k in ("candidate", "published", "published_file", "published_file_sha256", "order", "component", "published_charts", "value", "published_values")} for a in ALLOW]))
    if m.get("allow_list_sha256") != want: f.append("allow-list digest differs")
    if m.get("schema") != NAME + "/manifest/v1": f.append("manifest schema")
    return f


def c_schema(x):
    f = []
    r = x.json("results.json")
    for n, s_ in (("results.json", "results"), ("identity.json", "identity"), ("catalogue_entries.json", "catalogue-entries")):
        if x.json(n).get("schema") != "%s/%s/v1" % (NAME, s_): f.append("schema " + n)
    need = ["key", "display_name", "channel", "integral_family", "integral_chart", "lines", "top_mask", "five_line_masks", "words", "disposition", "labels",
            "additional_labels", "values", "eps1_beyond_science_orders", "eps1_note", "vanishing_orders_m8_to_m5", "producer_checks", "clean_room_numerator", "B242_masters_used"]
    for g in r.get("graphs", []):
        for k in need:
            if k not in g: f.append("%s lacks %s" % (g.get("display_name"), k))
        try:
            if list(g["values"]) != CHARTS or list(g["vanishing_orders_m8_to_m5"]) != CHARTS:
                f.append("%s chart names" % g["display_name"])
            e1 = g["eps1_beyond_science_orders"]
            if (e1 is None) != (g["display_name"] == "D1259"): f.append("%s eps^1 presence" % g["display_name"])
            if e1 is not None and list(e1) != CHARTS: f.append("%s eps^1 chart names" % g["display_name"])
            if (g["eps1_note"] is None) != (e1 is not None): f.append("%s eps^1 note" % g["display_name"])
            for ch in CHARTS:
                if list(g["values"][ch]) != SCI: f.append("%s %s science orders" % (g["display_name"], ch))
                if list(g["vanishing_orders_m8_to_m5"][ch]) != VAN: f.append("%s %s vanishing orders" % (g["display_name"], ch))
                if e1 is not None and (not isinstance(e1[ch], dict) or "re" not in e1[ch]): f.append("%s %s eps^1 missing" % (g["display_name"], ch))
        except Exception as e:
            f.append("%s structure: %r" % (g.get("display_name"), e))
    return f


def c_identity(x):
    f = []
    r, idt, cat = x.json("results.json"), x.json("identity.json"), x.json("catalogue_entries.json")
    gs = r["graphs"]
    if [g["display_name"] for g in gs] != ORDER: f.append("graph list differs from the 6 targets")
    ks = [key(g) for g in gs]
    if len(set(ks)) != len(ks) or len(ks) != 6: f.append("keys not 6 unique")
    if sorted(ks) != sorted(VALUE_DIGESTS): f.append("keys differ from pinned keys")
    cells = {}
    for g in gs:
        cells[g["key"]["cell"]] = cells.get(g["key"]["cell"], 0) + 1
        if g["channel"] != g["key"]["cell"].split("-")[0]: f.append("channel of " + g["display_name"])
        if g["integral_family"] != "M8fe7e9b8b1" or g["integral_chart"] != "FamId": f.append("family/chart of " + g["display_name"])
        if g["disposition"] != "release-with-label": f.append("disposition of " + g["display_name"])
        if g["lines"] != 6 or len(g["five_line_masks"]) not in (1, 3): f.append("topology of " + g["display_name"])
        if (g["B242_masters_used"] != []) != (g["display_name"] == "D2898") or 115 in g["B242_masters_used"]: f.append("B242 masters of " + g["display_name"])
    if cells != {"gg-two_loop_born-0": 6} or r.get("cells") != cells: f.append("cell counts %s" % cells)
    d = r.get("dispositions", {})
    if any(d.get(n) != "release-with-label" for n in ORDER) or len(d) != 7 or not str(d.get("masters_m8fe7_5line_complete_hp.json", "")).startswith("not shipped"):
        f.append("dispositions")
    mb = r.get("master_bank", {})
    if mb.get("sha256") != BANK_SHA256 or not mb.get("disposition", "").startswith("not shipped") or mb.get("certified") != {"B242": [-4, 10], "B242_withheld": [11, 15], "complete_116_common": [-4, 2]}:
        f.append("master bank disposition")
    ig = idt.get("graphs", [])
    if [(i["stable_id"] + "|" + i["cell"], i["display_name"]) for i in ig] != [(key(g), g["display_name"]) for g in gs]: f.append("identity graphs differ")
    for i, g in zip(ig, gs):
        if i.get("status_at_base_revision") != "not_started": f.append("status of " + i["display_name"])
        if (i["lines"], i["top_mask"], i["five_line_masks"], i["integral_chart"]) != (g["lines"], g["top_mask"], g["five_line_masks"], g["integral_chart"]):
            f.append("identity topology of " + i["display_name"])
    if idt.get("new_graph_count") != 6 or idt.get("base_revision") != BASE: f.append("identity count/base")
    if idt.get("dashboard_counts") != COUNTS: f.append("dashboard counts differ")
    b, a = COUNTS["before"], COUNTS["after"]
    if (b["total_complete"], a["total_complete"], a["total_graphs"]) != (2507, 2513, 4482): f.append("public two-loop recount")
    if a["gg-two_loop_born-0"][0] - b["gg-two_loop_born-0"][0] != 6 or a["qqbar-two_loop_born-0"] != b["qqbar-two_loop_born-0"]: f.append("per-cell move")
    snap = idt.get("dashboard_snapshot_total_complete")
    pend = idt.get("pending_moves_of_previous_packages", [])
    if snap is None or snap + sum(p["graphs"] for p in pend) != b["total_complete"]: f.append("snapshot + pending != baseline")
    if [p["package"] for p in pend] != PENDING or any(p.get("overlap_with_this_package") != 0 for p in pend): f.append("pending packages")
    fc = idt.get("family_census", {})
    if (fc.get("public_before_this_package"), fc.get("public_after"), fc.get("dashboard_n_l0_graphs_of_family"), fc.get("open_after"), fc.get("this_package")) != (80, 86, 140, 54, 6):
        f.append("family census")
    fi = fc.get("famid_5line", {})
    if (fi.get("targets"), fi.get("public_before"), fi.get("public_after"), fi.get("open_after"), fi.get("this_package")) != (15, 9, 15, 0, ORDER): f.append("FamId 5-line closure")
    pb = fi.get("published_before_by", {})
    if pb.get("benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs") != CLOSURE["B1"] or pb.get("benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs") != CLOSURE["B2"]: f.append("FamId 5-line published batches")
    if fi.get("qqbar", {}).get("graphs") != CLOSURE["qqbar"] or fi.get("gg", {}).get("graphs") != CLOSURE["gg"] or len(set(CLOSURE["B1"] + CLOSURE["B2"] + ORDER)) != 15: f.append("FamId 5-line membership")
    if (len(CLOSURE["qqbar"]), len(CLOSURE["gg"])) != (5, 10) or set(CLOSURE["qqbar"] + CLOSURE["gg"]) != set(CLOSURE["B1"] + CLOSURE["B2"] + ORDER): f.append("FamId 5-line channel split")
    if r.get("family_census") != fc: f.append("family census differs between results and identity")
    pk = idt.get("previously_published_family_keys", {})
    if pk.get("keys") != PREV_KEYS or pk.get("graphs") != len(PREV_KEYS) or len(PREV_KEYS) != 80: f.append("previously published keys differ")
    if {tuple(k) for k in pk.get("keys", [])} & {tuple(k.split("|")) for k in ks}: f.append("graph-ID overlap with published keys")
    mv = cat.get("dashboard_moves", {})
    if [m["stable_id"] + "|" + m["cell"] for m in mv.get("graphs", [])] != ks: f.append("catalogue moves differ")
    if any(m.get("to") != "complete (release with label)" or m.get("from") != "not_started" for m in mv.get("graphs", [])): f.append("catalogue move target")
    if mv.get("applies_after") != PENDING or mv.get("new_graph_count") != 6: f.append("catalogue applies_after")
    if mv.get("public_two_loop") != {"complete_before": 2507, "complete_after": 2513, "total": 4482}: f.append("catalogue public count")
    fm = mv.get("family_M8fe7e9b8b1", {})
    if (fm.get("public_after"), fm.get("famid_5line_public_after"), fm.get("famid_5line_total")) != (86, 15, 15): f.append("catalogue family count")
    dm = r.get("dashboard_move", {})
    if dm.get("public_two_loop") != "2,507 -> 2,513 / 4,482 (55.9% -> 56.1%)" or dm.get("family_M8fe7e9b8b1") != "80 -> 86 / 140 public (54 open)" or dm.get("famid_5line") != "9 -> 15 / 15 public (100.0%)":
        f.append("results dashboard move")
    if round(100 * 2513 / 4482, 1) != 56.1 or round(100 * 2507 / 4482, 1) != 55.9: f.append("percentages")
    return f


def c_labels(x):
    f = []
    r, idt, cat = x.json("results.json"), x.json("identity.json"), x.json("catalogue_entries.json")
    rd = x.files["README.md"].decode("utf-8")
    if r.get("standing_labels") != STANDING: f.append("standing labels differ")
    if r.get("additional_labels_by_graph") != ADD: f.append("additional labels differ")
    for g in r["graphs"]:
        if g.get("labels") != STANDING: f.append("standing labels of " + g["display_name"])
        if g.get("additional_labels") != ADD.get(g["display_name"]): f.append("additional labels of " + g["display_name"])
    for k, v in (("failed_or_unmet_first", UNMET), ("review_failed_or_unmet_first", REVIEW_FAILED), ("numerator_check_wave2_failed_or_unmet_first", NUM2_FAILED),
                 ("numerator_check_wave3_failed_or_unmet_first", NUM3_FAILED), ("producer_failed_or_unmet_first", PRODUCER_FAILED), ("producer_results_failed_or_unmet_first", PRODUCER_RESULTS_FAILED)):
        if r.get(k) != v: f.append("results " + k)
    if list(r)[:3] != ["schema", "package", "failed_or_unmet_first"]: f.append("results: failed_or_unmet_first not first")
    if idt.get("failed_or_unmet_first") != UNMET or cat.get("failed_or_unmet_first") != UNMET: f.append("identity/catalogue failed_or_unmet_first")
    for s_ in STANDING + [a_ for v in ADD.values() for a_ in v] + UNMET + REVIEW_FAILED + NUM2_FAILED + NUM3_FAILED + PRODUCER_FAILED + PRODUCER_RESULTS_FAILED:
        if s_ not in rd: f.append("README lacks: " + s_[:60])
    heads = [l for l in rd.splitlines() if l.startswith("## ")]
    if not heads or heads[0] != "## failed_or_unmet_first": f.append("README: failed_or_unmet_first is not the first section")
    if "Claude Opus 5.5" not in rd or "GPT 6.3 Astra" not in rd: f.append("README credits")
    cr = r.get("credits", {})
    if (r.get("producer_model"), r.get("reviewer_model"), r.get("release_steward_model")) != ("Claude Opus 5.5", "GPT 6.3 Astra", "Claude Opus 5.5"): f.append("model credits")
    if cr.get("producer") != "Claude Opus 5.5" or cr.get("release_packaging") != "Claude Opus 5.5" or cr.get("independent_cross_model_certification") != "GPT 6.3 Astra" or not str(cr.get("clean_room_numerator_verification", "")).startswith("GPT 6.3 Astra (all 6 graphs"):
        f.append("credits")
    if r.get("verdict") != VERDICT or r.get("release_authorization") != AUTH: f.append("verdict/authorization")
    lb = cat.get("labels", {})
    if lb.get("verdict") != VERDICT or lb.get("release_authorization") != AUTH or lb.get("standing_labels") != STANDING or lb.get("additional_labels_by_graph") != ADD: f.append("catalogue labels")
    if cat.get("disclosed_labels") != [STANDING[4], STANDING[5], STANDING[6], STANDING[8]]: f.append("catalogue disclosed labels")
    if r.get("master_bank", {}).get("label") != STANDING[4]: f.append("master bank label")
    need = [(4, "eps^-4..eps^+10"), (4, "eps^+11..eps^+15 absent from the extraction and withheld"), (4, "common range eps^-4..eps^+2"), (4, "2.1406x"), (4, "0 graphs of this package use master 115"),
            (5, "omitted for D1259"), (5, "masters 1, 3, 4 and 28"), (5, "excluded from the science orders"),
            (6, "7/7 effective controls"), (6, "16/16 exact and 32/32 modular"), (6, "all 6/6 graphs"), (6, "edge 12"), (6, "triple-gluon phase"), (6, "null pivot 0 of D1351, D1402"),
            (7, "0 of 176 nonzero"), (7, "input kinematic uncertainty excluded"), (7, "tenfold alias"), (8, "D1232 vs the published D0141"), (8, "mu=m_t conventions of D0141 only")]
    for i, t in need:
        if t not in STANDING[i] or t not in rd: f.append("label %d lost: %s" % (i, t))
    return f


def c_findings(x):
    f = []
    F = x.json("results.json").get("findings", {})
    want = ["a_inventory_scope_and_closure", "b_master_bank_ranges", "c_independent_algebra_and_exporter", "d_independent_contraction_and_ulp",
            "e_uv_simple_pole_allow_list", "f_negative_controls", "g_repository_overlap_audit", "h_review_process_and_resources"]
    if list(F) != want: return ["findings keys %s" % list(F)]
    a, b, c, d, e, g, h = (F[k] for k in want[:5] + want[6:])
    if (a["targets"], a["released"], a["withheld"], a["famid_5line_public_before"], a["famid_5line_public_after"], a["famid_5line_targets"], a["family_public_before"], a["family_public_after"], a["family_graphs"], a["family_open_after"]) != (6, 6, 0, 9, 15, 15, 80, 86, 140, 54):
        f.append("finding (a)")
    if (b["B242_indices"], b["B242_certified"], b["B242_withheld"], b["complete_116_common_certified"], b["master_115_max_ratio"], b["graphs_using_master_115"], b["shipped"]) != ([90, 94, 112, 113, 114, 115], [-4, 10], [11, 15], [-4, 2], "2.1406", 0, False):
        f.append("finding (b)")
    r115 = [Dm(t[2]) for t in b["zero_residual_ratios"] if t[0] == 115]
    if len(r115) != 4 or max(r115).quantize(Dm("0.0001")) != Dm("2.1406") or any(q >= 10 for q in r115): f.append("finding (b) master 115 ratios")
    if c["mismatches"] != 0 or c["matrix_mismatches"] != 0 or c["structural_null_colour_pivot_0"] != NULL3 or c["effective_exporter_controls"] != {n: (7 if n in NULL3 else 8) for n in ORDER}: f.append("finding (c)")
    cr = c.get("clean_room_numerators", {})
    if sorted(cr) != sorted(ORDER) or any((v["exact"], v["modular"], v["dimensions"], v["point"]) != (16, 32, [4, 5, 6, 7], "archived500") for v in cr.values()):
        f.append("finding (c) clean-room numerators")
    if cr.get("D2898", {}).get("active_colour_pivots") != [1] or cr.get("D1351", {}).get("active_colour_pivots") != [1, 2] or cr.get("D1402", {}).get("active_colour_pivots") != [1, 2]:
        f.append("finding (c) null pivot 0")
    if (d["nonzero_components"], d["nonzero_over_half_ulp"], d["failed_uncertainties"], d["failed_chart_checks"]) != (176, 0, 0, 0): f.append("finding (d)")
    if [(t["candidate"], t["published"]) for t in e["entries"]] != [(t["candidate"], t["published"]) for t in ALLOW]: f.append("finding (e)")
    if (g["signed_matches_allow_listed"], g["published_occurrences_matched"], g["unexplained"], g["unsigned"], g["metadata_references_benchmarks"], g["value_bearing_records"], g["key_collisions"]) != (4, 1, 0, 0, 11, 0, 0):
        f.append("finding (g)")
    if h["review_remote_submissions"] != 0 or h["cost_chf"] != 0: f.append("finding (h)")
    return f


def c_digests(x):
    f = []
    m = x.json("manifest.json")
    for g in x.json("results.json")["graphs"]:
        k = key(g)
        h = sha(canon({"values": g["values"], "eps1_beyond_science_orders": g["eps1_beyond_science_orders"], "vanishing_orders_m8_to_m5": g["vanishing_orders_m8_to_m5"]}))
        if h != VALUE_DIGESTS.get(k): f.append("value digest of %s differs from the producer pin" % g["display_name"])
        if h != m.get("graph_values_sha256", {}).get(k): f.append("value digest of %s differs from manifest" % g["display_name"])
    return f


RE46 = re.compile(r"^-?(?:[1-9]\.[0-9]{45}|0\.0{45})e[+-][0-9]+$")
RE3 = re.compile(r"^[1-9]\.[0-9]{2}e[+-][0-9]+$")


def c_format(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        for ch, o, e in entries(g):
            for c in ("re", "im"):
                if not RE46.match(str(e.get(c))): f.append("%s %s %s %s format" % (g["display_name"], ch, o, c))
            if not RE3.match(str(e.get("u_abs"))): f.append("%s %s %s u_abs format" % (g["display_name"], ch, o))
            if len(sig(str(e.get("u_abs_35d")))) > 35: f.append("%s %s %s u_abs_35d digits" % (g["display_name"], ch, o))
            if sorted(e.get("parts", {})) != sorted(["10x_alias", "route_AB", "master_AB", "master_ser", "half_ulp", "dec_vs_mp"]): f.append("%s %s %s parts" % (g["display_name"], ch, o))
    return f


def c_unc(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        for ch, o, e in entries(g):
            try:
                u35, ua = Dm(e["u_abs_35d"]), Dm(e["u_abs"])
                if not (ua >= Dm(float(e["u_abs"])) >= u35): f.append("%s %s %s printed u_abs not outward" % (g["display_name"], ch, o))
                ps = [Dm(v) for v in e["parts"].values()]
                if max(ps) > u35 * Dm("1.001") or sum(ps) > u35 * Dm("1.001"): f.append("%s %s %s parts exceed u_abs_35d" % (g["display_name"], ch, o))
                z = (Dm(e["re"]) ** 2 + Dm(e["im"]) ** 2).sqrt()
                if e["numerical_zero"]:
                    if e["u_rel"] is not None: f.append("%s %s %s u_rel on a zero" % (g["display_name"], ch, o))
                else:
                    q = Dm(e["u_rel"]) / (ua / z)
                    if not (Dm("0.95") <= q <= Dm("1.001")): f.append("%s %s %s u_rel inconsistent (%s)" % (g["display_name"], ch, o, q))
            except Exception as ex:
                f.append("%s %s %s: %r" % (g["display_name"], ch, o, ex))
    return f


def c_zero(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        for ch, o, e in entries(g):
            try:
                z2 = Dm(e["re"]) ** 2 + Dm(e["im"]) ** 2; u2 = Dm(e["u_abs_35d"]) ** 2
                if bool(e["numerical_zero"]) != (z2 <= u2): f.append("%s %s %s zero flag vs floor" % (g["display_name"], ch, o))
            except Exception as ex:
                f.append("%s %s %s: %r" % (g["display_name"], ch, o, ex))
    return f


def c_vanish(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        for ch in CHARTS:
            for o in VAN:
                v = g["vanishing_orders_m8_to_m5"][ch][o]
                try:
                    for c in ("re", "im"):
                        if not RE46.match(str(v.get(c))): f.append("%s %s eps^%s %s format" % (g["display_name"], ch, o, c))
                    z2 = Dm(v["re"]) ** 2 + Dm(v["im"]) ** 2; u = Dm(v["u_abs_35d"])
                    if not v["numerical_zero"] or v["u_rel"] is not None or z2 > u * u or Dm(v["u_abs"]) < u:
                        f.append("%s %s eps^%s does not vanish within u_abs" % (g["display_name"], ch, o))
                except Exception as ex:
                    f.append("%s %s %s: %r" % (g["display_name"], ch, o, ex))
    return f


def c_const(x):
    f = []
    r = x.json("results.json")
    if r.get("m_t_GeV_exact") != "3048725841497293/17592186044416" or fractions.Fraction(173.3) != MT: f.append("m_t")
    if r.get("conventions") != {"raw|mu=mt": "S e^{-2 gamma_E eps}", "exp|mu=mt": "S", "raw|mu2=1": "S e^{(2L - 2 gamma_E) eps}", "exp|mu2=1": "S e^{2 L eps}", "L": "ln(1/m_t^2)"}:
        f.append("chart conventions")
    if abs(GAMMA - Dm("0.57721566490153286060651209008240243104215933593992359880576723")) > Dm("1e-60"): f.append("gamma_E")
    if abs(PI - Dm("3.14159265358979323846264338327950288419716939937510582097494459")) > Dm("1e-60"): f.append("pi")
    if abs(float(L_D) - math.log(1 / float(MT) ** 2)) > 1e-12: f.append("L")
    return f


def transport(g, ch, comp):
    """eps^-4..eps^0 (and eps^1 where present) of chart ch from exp|mu=mt: returns {order: (value, tolerance)}."""
    a = A_CHART[ch]; S = g["values"]["exp|mu=mt"]; E1 = g["eps1_beyond_science_orders"]; V = g["vanishing_orders_m8_to_m5"]["exp|mu=mt"]
    src = {int(o): (Dm(S[o][comp]), Dm(S[o]["u_abs"])) for o in SCI}
    top = 0
    if E1 is not None:
        src[1] = (Dm(E1["exp|mu=mt"][comp]), Dm(E1["exp|mu=mt"]["u_abs"])); top = 1
    out = {}
    for n in range(-4, top + 1):
        val = Dm(0); tol = Dm(0)
        for j in range(-4, n + 1):
            cf = a ** (n - j) / math.factorial(n - j)
            val += src[j][0] * cf; tol += src[j][1] * abs(cf)
        for vo in VAN:
            cf = a ** (n - int(vo)) / math.factorial(n - int(vo))
            z = (Dm(V[vo]["re"]) ** 2 + Dm(V[vo]["im"]) ** 2).sqrt()
            tol += (z + Dm(V[vo]["u_abs"])) * abs(cf)
        out[n] = (val, tol)
    return out


def c_transport(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        try:
            for ch in CHARTS:
                if ch == "exp|mu=mt": continue
                for comp in ("re", "im"):
                    for n, (val, tol) in transport(g, ch, comp).items():
                        e = g["values"][ch][str(n)] if n <= 0 else g["eps1_beyond_science_orders"][ch]
                        if abs(Dm(e[comp]) - val) > tol + Dm(e["u_abs"]): f.append("%s %s eps^%d %s breaks the exact chart transport" % (g["display_name"], ch, n, comp))
        except Exception as ex:
            f.append("%s transport: %r" % (g.get("display_name"), ex))
    return f


def pub_record(b):
    """the D0141 mu=m_t eps^-1 real printed values and the full host record of the published file (or None)."""
    try:
        h = json.loads(b)["calibration_hosts"]["D0141|archived500|full"]
        return {c: h[c]["total"]["orders"]["-1"]["value_30d"][0] for c in ALLOW[0]["published_charts"]}, h
    except Exception:
        return None, None


def pulls(g, h):
    """complex |this - host| / host u_abs_35d at eps^-1 and eps^0 in every chart."""
    out = {}
    for c in CHARTS:
        o = h[c]["total"]["orders"]
        p = []
        for od in ("-1", "0"):
            e = g["values"][c][od]
            d = ((Dm(e["re"]) - Dm(o[od]["value_30d"][0])) ** 2 + (Dm(e["im"]) - Dm(o[od]["value_30d"][1])) ** 2).sqrt()
            p.append(d / Dm(o[od]["u_abs_35d"]))
        out[c] = p
    return out


def c_allow(x):
    f = []
    r = x.json("results.json")
    G = {g["display_name"]: g for g in r["graphs"]}
    rec = r.get("uv_simple_pole_allow_list", [])
    if len(rec) != 1 or len(ALLOW) != 1: return ["allow-list must have exactly 1 entry"]
    a, b = ALLOW[0], rec[0]
    for k in ("candidate", "candidate_stable_id", "published", "published_stable_id", "published_file", "published_file_sha256", "order", "component", "published_charts", "value",
              "published_values", "common_significant_digits", "printed_occurrences_in_published_file", "maximum_component_pairs"):
        if b.get(k) != a[k]: f.append("allow-list field %s differs" % k)
    if (a["order"], a["component"], a["published_charts"], a["candidate"], a["published"]) != (-1, "re", ["raw|mu=mt", "exp|mu=mt"], "D1232", "D0141"): f.append("allow-list scope widened")
    if b.get("value_charts") != CHARTS or b.get("same_sign") is not True or b.get("matching_published_occurrences_above_16_digits") != 1: f.append("allow-list record")
    if sorted(a["published_values"]) != sorted(a["published_charts"]) or any(not v.startswith("-") for v in a["published_values"].values()) or not a["value"].startswith("-"): f.append("allow-list signs/charts")
    for c, v in a["published_values"].items():
        cc = 0; s1, s2 = sig(a["value"]), sig(v)
        while cc < min(len(s1), len(s2)) and s1[cc] == s2[cc]: cc += 1
        if cc != a["common_significant_digits"].get(c) or cc < 16: f.append("common digits of the %s value" % c)
    g = G.get(a["candidate"])
    if g is None or g["key"]["stable_id"] != a["candidate_stable_id"]: return f + ["allow-list candidate missing"]
    if any(g["values"][c]["-1"]["re"] != a["value"] for c in CHARTS): f.append("D1232 Re(eps^-1) differs from the allow-listed value")
    if any(not g["values"][c][o]["numerical_zero"] for c in CHARTS for o in ("-4", "-3", "-2")): f.append("D1232 higher poles are not numerical zeros")
    pr = b.get("pole_complex_pull_over_host_u_abs", {}); fp = b.get("finite_parts_differ", {})
    try:
        if sorted(pr) != sorted(CHARTS) or max(Dm(v) for v in pr.values()) >= Dm("0.005"): f.append("recorded pole pulls")
        if sorted(fp) != sorted(CHARTS) or min(Dm(v["difference_over_host_u_abs"]) for v in fp.values()) <= Dm("1e12"): f.append("recorded finite-part separation")
        for c in CHARTS:
            if fp[c]["this_package_eps0"] != [g["values"][c]["0"]["re"], g["values"][c]["0"]["im"]]: f.append("finite part record of " + c)
    except Exception as ex:
        f.append("allow-list record: %r" % ex)
    pb = x.extra.get(a["published_file"])
    if pb is None and ROOT is not None:
        p = os.path.join(ROOT, a["published_file"])
        pb = open(p, "rb").read() if os.path.isfile(p) else None
    if pb is not None:
        if a["published_file"] not in x.extra and sha(pb) != a["published_file_sha256"]: f.append("published file digest differs")
        pv, h = pub_record(pb)
        if pv != a["published_values"]: f.append("published D0141 mu=m_t record does not carry the allow-listed values")
        elif a["published_file"] not in x.extra:
            try:
                p = pulls(g, h)
                if max(v[0] for v in p.values()) >= Dm("0.005"): f.append("pole pulls not reproduced")
                if min(v[1] for v in p.values()) <= Dm("1e12"): f.append("finite separation not reproduced")
                for c in CHARTS:
                    if abs(p[c][0] - Dm(pr[c])) > Dm("1e-6") or abs(p[c][1] / Dm(fp[c]["difference_over_host_u_abs"]) - 1) > Dm("1e-3"): f.append("recorded pulls of %s not reproduced" % c)
            except Exception as ex:
                f.append("pull recomputation: %r" % ex)
    return f


def c_mpmath(x):
    if x.control:
        return []
    try:
        import mpmath
    except Exception:
        print("mpmath: not available (optional cross-check skipped)")
        return []
    mpmath.mp.dps = 70
    f = []
    if abs(mpmath.mpf(str(GAMMA)) - mpmath.euler) > mpmath.mpf("1e-60"): f.append("mpmath gamma_E")
    if abs(mpmath.mpf(str(PI)) - mpmath.pi) > mpmath.mpf("1e-60"): f.append("mpmath pi")
    mt = mpmath.mpf(MT.numerator) / MT.denominator
    if abs(mpmath.mpf(str(L_D)) - mpmath.log(1 / mt ** 2)) > mpmath.mpf("1e-60"): f.append("mpmath L")
    G = {g["display_name"]: g for g in x.json("results.json")["graphs"]}
    k = 0
    for nme in ("D1232", "D1259", "D2898"):
        g = G[nme]
        for ch in ("raw|mu=mt", "exp|mu2=1"):
            a = {"raw|mu=mt": -2 * mpmath.euler, "exp|mu2=1": 2 * mpmath.log(1 / mt ** 2)}[ch]
            for nn in (-1, 0):
                for comp in ("re", "im"):
                    v = sum(mpmath.mpf(g["values"]["exp|mu=mt"][str(j)][comp]) * a ** (nn - j) / mpmath.factorial(nn - j) for j in range(-4, nn + 1))
                    tol = sum(mpmath.mpf(g["values"]["exp|mu=mt"][str(j)]["u_abs"]) * abs(a) ** (nn - j) / mpmath.factorial(nn - j) for j in range(-4, nn + 1))
                    tol += sum((mpmath.sqrt(mpmath.mpf(g["vanishing_orders_m8_to_m5"]["exp|mu=mt"][vo]["re"]) ** 2 + mpmath.mpf(g["vanishing_orders_m8_to_m5"]["exp|mu=mt"][vo]["im"]) ** 2)
                                + mpmath.mpf(g["vanishing_orders_m8_to_m5"]["exp|mu=mt"][vo]["u_abs"])) * abs(a) ** (nn - int(vo)) / mpmath.factorial(nn - int(vo)) for vo in VAN)
                    k += 1
                    if abs(v - mpmath.mpf(g["values"][ch][str(nn)][comp])) > tol + mpmath.mpf(g["values"][ch][str(nn)]["u_abs"]) + mpmath.mpf("1e-90"): f.append("mpmath transport %s %s %d %s" % (nme, ch, nn, comp))
    print("mpmath: available %s; gamma_E, pi, L and %d transports cross-checked at 70 digits: %s" % (mpmath.__version__, k, "ok" if not f else "FAIL"))
    return f


# ------------------------------------------------------------------ overlap guard
RUN = re.compile(rb"-?[0-9.]{16,}")
ROOT = None
_hd = os.path.dirname(HERE)
if os.path.basename(_hd) == "benchmarks" and os.path.basename(HERE) == NAME and os.path.isdir(os.path.join(os.path.dirname(_hd), "dashboard")):
    ROOT = os.path.dirname(_hd)
TREE = None


def components(results):
    out = {}
    for g in results["graphs"]:
        for ch, o, e in entries(g):
            for c in ("re", "im"):
                m = sig(str(e[c]))
                if len(m) >= 15:
                    out.setdefault(m[:15], []).append((g["display_name"], ch, o, c, m, str(e[c]).startswith("-")))
    return out


def read_member(rel, b):
    if rel.endswith(".gz"):
        return gzip.decompress(b)
    return b


def scan_runs(b, prefixes):
    out = []
    for m in RUN.finditer(b):
        raw = m.group(0).decode(); t = raw.lstrip("-").replace(".", "").lstrip("0")
        if len(t) >= 15 and t[:15] in prefixes:
            out.append((raw, t))
    return out


def tree_files():
    out = []
    for top in ("benchmarks", "dashboard"):
        for dp, dn, fn in os.walk(os.path.join(ROOT, top)):
            dn.sort()
            rel_dp = os.path.relpath(dp, ROOT).replace(os.sep, "/")
            if rel_dp == "benchmarks/" + NAME or rel_dp.startswith("benchmarks/" + NAME + "/"):
                continue
            for n in sorted(fn):
                out.append(rel_dp + "/" + n)
    return out


def build_tree(prefixes, sids):
    T = {"files": 0, "gzip": 0, "gzip_bad": [], "runs": {}, "mentions": 0, "mention_files": {}, "moves": {}, "pub": {}}
    for rel in tree_files():
        p = os.path.join(ROOT, rel)
        if os.path.islink(p) or not os.path.isfile(p):
            continue
        b = open(p, "rb").read(); T["files"] += 1
        if rel.endswith(".gz"):
            T["gzip"] += 1
        try:
            b = read_member(rel, b)
        except Exception:
            T["gzip_bad"].append(rel); continue
        rs = scan_runs(b, prefixes)
        if rs: T["runs"][rel] = rs
        if rel.startswith("benchmarks/"):
            k = sum(b.count(s.encode()) for s in sids)
            if k: T["mentions"] += k; T["mention_files"][rel] = k
        if rel.endswith("catalogue_entries.json"):
            try:
                T["moves"][rel] = [(m.get("stable_id"), m.get("cell")) for m in json.loads(b).get("dashboard_moves", {}).get("graphs", []) if isinstance(m, dict)]
            except Exception:
                pass
    for a in ALLOW:
        p = os.path.join(ROOT, a["published_file"])
        if os.path.isfile(p):
            b = open(p, "rb").read(); T["pub"][a["published_file"]] = b
    return T


def overlap_scan(results, extra):
    """returns (failures, census)."""
    global TREE
    f = []
    comps = components(results)
    sids = [g["key"]["stable_id"] for g in results["graphs"]]
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in results["graphs"]}
    if ROOT is not None and TREE is None:
        TREE = build_tree(set(comps), sids)
    runs, moves, pub, mentions = {}, {}, {}, 0
    gzip_bad = []
    if TREE is not None:
        runs = dict(TREE["runs"]); moves = dict(TREE["moves"]); pub = dict(TREE["pub"]); mentions = TREE["mentions"]; gzip_bad = list(TREE["gzip_bad"])
    for rel, b in extra.items():
        if rel in runs and TREE is not None:
            del runs[rel]
        try:
            bb = read_member(rel, b)
        except Exception:
            gzip_bad.append(rel); continue
        rs = scan_runs(bb, set(comps))
        if rs: runs[rel] = rs
        if rel.startswith("benchmarks/"):
            if TREE is not None and rel in TREE["mention_files"]: mentions -= TREE["mention_files"][rel]
            mentions += sum(bb.count(s.encode()) for s in sids)
        if rel.endswith("catalogue_entries.json"):
            try: moves[rel] = [(m.get("stable_id"), m.get("cell")) for m in json.loads(bb).get("dashboard_moves", {}).get("graphs", []) if isinstance(m, dict)]
            except Exception: pass
        if rel in [a["published_file"] for a in ALLOW]:
            pub[rel] = bb
    if gzip_bad: f.append("unreadable gzip members: %s" % gzip_bad[:3])
    signed, unsigned, allowed = [], [], {}
    for rel, rs in sorted(runs.items()):
        for raw, t in rs:
            best, bl = 0, []
            for cmp_ in comps.get(t[:15], []):
                c = 0; m = cmp_[4]
                while c < min(len(t), len(m)) and t[c] == m[c]: c += 1
                if c > best: best, bl = c, [cmp_]
                elif c == best: bl.append(cmp_)
            if best <= 16:
                continue
            for cmp_ in bl:
                same = raw.startswith("-") == cmp_[5]
                if not same:
                    unsigned.append((rel, raw, cmp_[:4])); continue
                ok = False
                for a in ALLOW:
                    if ((cmp_[0], cmp_[2], cmp_[3]) == (a["candidate"], str(a["order"]), a["component"]) and rel == a["published_file"]
                            and raw in [v.split("e")[0] for v in a["published_values"].values()] and raw.startswith("-") == a["value"].startswith("-")):
                        ok = True; allowed[a["candidate"]] = allowed.get(a["candidate"], 0) + 1
                if not ok:
                    signed.append((rel, raw, cmp_[:4]))
    if signed: f.append("%d unexplained signed matches above 16 digits, e.g. %s" % (len(signed), signed[:2]))
    if unsigned: f.append("%d unsigned matches above 16 digits, e.g. %s" % (len(unsigned), unsigned[:2]))
    for a in ALLOW:
        n = allowed.get(a["candidate"], 0)
        if n > a["maximum_component_pairs"]:
            f.append("allow-listed value of %s matches %d component pairs (> %d)" % (a["candidate"], n, a["maximum_component_pairs"]))
        b = pub.get(a["published_file"])
        if b is not None:
            if TREE is not None and a["published_file"] not in extra and sha(b) != a["published_file_sha256"]:
                f.append("published file of %s changed (digest scope)" % a["published"])
            pv, _h = pub_record(b)
            if n and pv != a["published_values"]:
                f.append("allow-listed values of %s are not carried by the published %s mu=m_t record" % (a["candidate"], a["published"]))
            if n and any(b.count(v.encode()) != a["printed_occurrences_in_published_file"][c] for c, v in a["published_values"].items()):
                f.append("allow-listed %s values printed an unexpected number of times" % a["published"])
            if TREE is not None and a["published_file"] not in extra and n != a["maximum_component_pairs"]:
                f.append("allow-listed pair %s/%s found %d component pairs, recorded %d" % (a["candidate"], a["published"], n, a["maximum_component_pairs"]))
    coll = [rel for rel, mv in moves.items() for k in mv if k in keys]
    if coll: f.append("dashboard key collisions in %s" % coll[:3])
    want = METADATA_REFS if TREE is not None else 0
    if mentions != want: f.append("stable-id references under benchmarks/: %d, recorded %d" % (mentions, want))
    census = {"tree": TREE is not None, "files": TREE["files"] if TREE else 0, "gzip": TREE["gzip"] if TREE else 0, "allow_listed": allowed, "unexplained_signed": len(signed),
              "unsigned": len(unsigned), "metadata_references": mentions, "key_collisions": len(coll)}
    return f, census


def c_overlap(x):
    f = []
    r = x.json("results.json")
    zo = r.get("zero_overlap", {})
    for k, v in OVERLAP_RECORD.items():
        if zo.get(k) != v: f.append("recorded overlap census %s differs" % k)
    if zo.get("stable_id_metadata_references", {}).get("benchmarks") != METADATA_REFS: f.append("recorded metadata references")
    iz = x.json("identity.json").get("zero_overlap", {})
    if (iz.get("signed_matches_allow_listed"), iz.get("unexplained_matches_above_16_digits"), iz.get("unsigned_matches_above_16_digits"), iz.get("allow_list_entries")) != (4, 0, 0, 1):
        f.append("identity overlap record")
    try:
        ff, census = overlap_scan(r, x.extra)
    except Exception as ex:
        ff, census = ["overlap scan error %r" % ex], {}
    f += ff
    if not x.control:
        print("overlap tree scan: %s" % json.dumps(census, sort_keys=True))
    return f


def _p(*parts): return "".join(parts)


HYG = [re.compile(p) for p in (
    _p("/", "shared"), _p("/", "home/"), _p("/", "common/"), _p("/", "scratch"), _p("/", "tmp/"), "\\x40", _p("(?i)co-", "authored"),
    _p("(?i)\\b(?:as", "tra|ne", "on|o", "p[0-9a-z]*)-v[0-9]"), _p("(?i)\\bopH", "H\\b"), _p("\\bH", "H\\b"), _p("(?i)lib", "modibp"), _p("\\bH", "V\\b"), _p("(?i)\\bh", "v\\b"),
    _p("\\bV", "1\\b"), _p("\\bC", "19\\b"), _p("\\bM8", "S1\\b"), _p("\\bM8", "B5\\b"), _p("(?i)\\b[a-z]{2}-(?:wor", "ker|ag", "ent)\\b"), _p("(?i)lute", "am"), _p("(?i)\\.l", "u\\b"), _p("\\bD2", "V2\\b"), _p("(?i)g1", "_\\w+"), _p("(?i)set", "prec"), _p("(?<![A-Za-z0-9_])(?:P|W|PROD|OU", "T|AS", "TRA|B[123]|B3_CLOSE|B3_PREV|M8", "B5|M8", "S1)/"),
    _p("(?i)porce", "lain"), _p("(?i)release-", "worktrees"), _p("(?i)\\bsl", "urm|\\bsba", "tch|\\bjob[_ ]?i", "d"), _p("(?i)task", "set"), _p("(?i)ht", "tps?://"),
    _p("(?i)\\bcores?\\s+", "\\d"), _p("(?i)live", "red"), _p("(?i)\\bnat", "ive\\b"), _p("(?i)\\bpar", "ent\\b"), _p("(?i)ube", "lix"), _p("(?i)itph", "lies"),
    _p("(?i)\\bwork", "er\\b"), _p("(?i)\\bclus", "ter\\b"), _p("(?i)\\bsched", "uler\\b"), _p("(?i)msg", "board"), _p("(?i)vhir", "schi"), _p("(?i)gm", "ail"),
    _p("\\brun", "\\.sh\\b"), _p("(?i)\\bsess", "ion\\b"), _p("(?i)\\bthr", "ead\\b"), _p("(?i)\\bsub-?", "agent\\b"), _p("(?i)\\bt", "3\\b"))]


def c_hygiene(x):
    f = []
    for n in FILES + ["MANIFEST.sha256"]:
        t = x.files[n].decode("utf-8", "replace")
        for p in HYG:
            m = p.search(t)
            if m: f.append("%s: forbidden text %r" % (n, t[max(0, m.start() - 20):m.end() + 20]))
        if "\x40" in t: f.append("%s: at sign" % n)
    return f


def c_summary(x):
    f = []
    try:
        s = x.json("verification_summary.json")
    except Exception as ex:
        return ["summary unreadable %r" % ex]
    if s.get("schema") != NAME + "/verification-summary/v1": f.append("summary schema")
    if [c["name"] for c in s.get("checks", [])] != [c[0] for c in CHECKS] or any(c.get("result") != "pass" for c in s.get("checks", [])): f.append("summary checks")
    if [(n["mode"], n["mutation"]) for n in s.get("negative_controls", [])] != [(m, d) for m, d, _ in NC] or not all(n.get("detected") for n in s.get("negative_controls", [])):
        f.append("summary negative controls")
    if s.get("negative_controls_detected") != [len(NC), len(NC)]: f.append("summary control count")
    for n in ("README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verify.py"):
        if s.get("files_sha256", {}).get(n) != sha(x.files[n]): f.append("summary digest of " + n)
    if s.get("failed_or_unmet_first") != UNMET: f.append("summary failed_or_unmet_first")
    return f


CHECKS = [("manifest_and_pins", c_manifest), ("schema", c_schema), ("identity_and_counts", c_identity), ("labels_credits_disclosures", c_labels),
          ("findings_content", c_findings), ("values_verbatim_digests", c_digests), ("value_format", c_format), ("outward_rounded_uncertainty", c_unc),
          ("zero_floor", c_zero), ("vanishing_orders_m8_to_m5", c_vanish), ("constants", c_const), ("chart_transport", c_transport),
          ("uv_simple_pole_allow_list", c_allow), ("optional_mpmath_crosscheck", c_mpmath), ("overlap_guard", c_overlap), ("public_text_hygiene", c_hygiene),
          ("summary_consistency", c_summary)]


def run_checks(files, extra=None, control=False, verbose=False):
    x = Ctx(files, extra, control)
    res = []
    for name, fn in CHECKS:
        try:
            fl = fn(x)
        except Exception as ex:
            fl = ["exception %r" % ex]
        res.append((name, fl))
        if verbose:
            print("%-32s %s %s" % (name, " PASS " if not fl else " FAIL ", "" if not fl else "; ".join(fl[:3])))
    return res


def load_files():
    out = {}
    for n in FILES + ["MANIFEST.sha256"]:
        p = os.path.join(HERE, n)
        out[n] = open(p, "rb").read() if os.path.isfile(p) else b"{}"
    return out


# ------------------------------------------------------------------ negative controls
def resign(files):
    m = json.loads(files["manifest.json"])
    m["files_sha256"] = {n: sha(files[n]) for n in PINNED5}
    files["manifest.json"] = dump(m)
    files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[n]), n) for n in sorted(FILES)).encode()


def resign_values(files):
    r = json.loads(files["results.json"]); m = json.loads(files["manifest.json"])
    m["graph_values_sha256"] = {key(g): sha(canon({"values": g["values"], "eps1_beyond_science_orders": g["eps1_beyond_science_orders"], "vanishing_orders_m8_to_m5": g["vanishing_orders_m8_to_m5"]})) for g in r["graphs"]}
    files["manifest.json"] = dump(m); resign(files)


def edit(files, name, fn, values=False):
    o = json.loads(files[name]); fn(o); files[name] = dump(o)
    if values: resign_values(files)
    else: resign(files)


def edit_text(files, old, new, name="README.md"):
    t = files[name].decode("utf-8")
    if old not in t: raise RuntimeError("control anchor missing: " + old[:40])
    files[name] = t.replace(old, new, 1).encode("utf-8"); resign(files)


def gr(r, n): return [g for g in r["graphs"] if g["display_name"] == n][0]


def bump(s):
    m, e = s.split("e"); d = m[-1]
    return m[:-1] + ("0" if d == "9" else str(int(d) + 1)) + "e" + e


def first_zero(r, n=None):
    for g in r["graphs"]:
        if n and g["display_name"] != n: continue
        for ch in CHARTS:
            for o in SCI:
                if g["values"][ch][o]["numerical_zero"]: return g["values"][ch][o]
    raise RuntimeError("no zero")


def shift(e, comp, k):
    e[comp] = format(Dm(e[comp]) + k * Dm(e["u_abs"]), ".45e")


def vrun(rel, data): return {rel: data}


def comp_value(files, n, ch="exp|mu=mt", o="0", c="re"):
    return gr(json.loads(files["results.json"]), n)["values"][ch][o][c]


NC = []


def reg(mode, desc, fn): NC.append((mode, desc, fn))


def _set(path_fn):
    def f(files):
        path_fn(files); return None
    return f


reg("manifest_tamper", "README.md changed without re-pinning", lambda F: F.__setitem__("README.md", F["README.md"] + b"\nextra\n"))
reg("manifest_file_pin_tamper", "manifest.json files_sha256 of results.json zeroed, MANIFEST re-pinned",
    lambda F: (F.__setitem__("manifest.json", dump(dict(json.loads(F["manifest.json"]), files_sha256=dict(json.loads(F["manifest.json"])["files_sha256"], **{"results.json": "0" * 64})))),
               F.__setitem__("MANIFEST.sha256", "".join("%s  %s\n" % (sha(F[n]), n) for n in sorted(FILES)).encode())))
reg("input_pin_altered", "producer results input pin zeroed in manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_results", "0" * 64)))
reg("bank_pin_altered", "master bank provenance pin changed in manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_masters", "1" * 64)))
reg("review_pin_dropped", "independent certification pin removed from manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].pop("review_release")))
reg("numerator_wave3_pin_dropped", "clean-room wave 3 record pin removed", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].pop("numerator_check_wave3")))
reg("numerator_wave2_pin_altered", "clean-room wave 2 record pin changed", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("numerator_check_wave2", "4" * 64)))
reg("content_pin_altered", "content pin of the producer results changed", lambda F: edit(F, "manifest.json", lambda m: m["inputs_content_sha256"].__setitem__("producer_results", "2" * 64)))
reg("base_revision_altered", "manifest.json base revision changed", lambda F: edit(F, "manifest.json", lambda m: m.__setitem__("base_revision", "0" * 40)))
reg("record_digest_altered", "one producer record digest changed", lambda F: edit(F, "manifest.json", lambda m: m["producer_record_sha256"].__setitem__(sorted(m["producer_record_sha256"])[0], "3" * 64)))
reg("allow_digest_altered", "manifest allow-list digest changed", lambda F: edit(F, "manifest.json", lambda m: m.__setitem__("allow_list_sha256", "5" * 64)))
reg("value_tamper", "last digit of D1402 exp|mu=mt eps^0 Re changed, MANIFEST re-pinned, value digests not",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1402")["values"]["exp|mu=mt"]["0"].__setitem__("re", bump(gr(r, "D1402")["values"]["exp|mu=mt"]["0"]["re"]))))
reg("value_tamper_resigned", "last digit of D3633 raw|mu2=1 eps^-1 Im changed, every package digest re-pinned",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D3633")["values"]["raw|mu2=1"]["-1"].__setitem__("im", bump(gr(r, "D3633")["values"]["raw|mu2=1"]["-1"]["im"])), True))
reg("eps1_value_tamper", "last digit of D2898 eps^1 Re changed, digests re-pinned",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D2898")["eps1_beyond_science_orders"]["exp|mu2=1"].__setitem__("re", bump(gr(r, "D2898")["eps1_beyond_science_orders"]["exp|mu2=1"]["re"])), True))
reg("vanishing_value_tamper", "D1351 eps^-6 Re raised to ten times its allowance, digests re-pinned",
    lambda F: edit(F, "results.json", lambda r: (lambda v: v.__setitem__("re", format(10 * Dm(v["u_abs_35d"]), ".45e")))(gr(r, "D1351")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-6"]), True))
reg("value_digest_dropped", "one graph value digest removed from manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["graph_values_sha256"].pop(sorted(m["graph_values_sha256"])[0])))
reg("u_abs_minus_1ulp", "printed u_abs of D1232 raw|mu=mt eps^0 lowered by one unit in the last place",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("u_abs", "%.2fe%s" % (float(e["u_abs"].split("e")[0]) - 0.01, e["u_abs"].split("e")[1])))(gr(r, "D1232")["values"]["raw|mu=mt"]["0"]), True))
reg("u_abs_35d_raised", "u_abs_35d of D1259 exp|mu=mt eps^-1 raised above its printed u_abs",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1259")["values"]["exp|mu=mt"]["-1"].__setitem__("u_abs_35d", format(Dm(gr(r, "D1259")["values"]["exp|mu=mt"]["-1"]["u_abs"]) * 2, ".34e")), True))
reg("allowance_part_inflated", "one allowance part of D3633 inflated beyond u_abs_35d",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D3633")["values"]["exp|mu=mt"]["0"]["parts"].__setitem__("route_AB", format(Dm(gr(r, "D3633")["values"]["exp|mu=mt"]["0"]["u_abs_35d"]) * 3, ".3e")), True))
reg("u_rel_altered", "u_rel of D1351 raw|mu2=1 eps^-1 changed by 10%",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1351")["values"]["raw|mu2=1"]["-1"].__setitem__("u_rel", format(Dm(gr(r, "D1351")["values"]["raw|mu2=1"]["-1"]["u_rel"]) * Dm("1.1"), ".3e")), True))
reg("u_rel_on_zero", "u_rel set on a numerical zero", lambda F: edit(F, "results.json", lambda r: first_zero(r).__setitem__("u_rel", "1.000e-3"), True))
reg("format_short", "D1402 Re printed with 30 digits",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1402")["values"]["exp|mu=mt"]["0"].__setitem__("re", format(Dm(gr(r, "D1402")["values"]["exp|mu=mt"]["0"]["re"]), ".29e")), True))
reg("parts_missing", "parts removed from one D2898 entry", lambda F: edit(F, "results.json", lambda r: gr(r, "D2898")["values"]["raw|mu=mt"]["-2"].pop("parts"), True))
reg("zero_floor_breach", "a numerical zero moved to twice its allowance",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("re", format(2 * Dm(e["u_abs_35d"]), ".45e")))(first_zero(r)), True))
reg("zero_flag_flip", "numerical_zero flag cleared on a numerical zero", lambda F: edit(F, "results.json", lambda r: first_zero(r).__setitem__("numerical_zero", False), True))
reg("zero_flag_set", "numerical_zero flag set on the nonzero D3633 exp|mu=mt eps^0 entry", lambda F: edit(F, "results.json", lambda r: gr(r, "D3633")["values"]["exp|mu=mt"]["0"].__setitem__("numerical_zero", True), True))
reg("eps_m5_breach", "D1402 eps^-5 Re set to three times its allowance",
    lambda F: edit(F, "results.json", lambda r: (lambda v: v.__setitem__("re", format(3 * Dm(v["u_abs_35d"]), ".45e")))(gr(r, "D1402")["vanishing_orders_m8_to_m5"]["exp|mu=mt"]["-5"]), True))
reg("eps_m8_flag_cleared", "D2898 eps^-8 numerical_zero flag cleared", lambda F: edit(F, "results.json", lambda r: gr(r, "D2898")["vanishing_orders_m8_to_m5"]["raw|mu2=1"]["-8"].__setitem__("numerical_zero", False), True))
reg("chart_transport_break", "D1259 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned", lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D1259")["values"]["exp|mu2=1"]["0"], "im", 50), True))
reg("leading_pole_transport_break", "D1351 raw|mu=mt eps^-1 Re shifted by 50 u_abs", lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D1351")["values"]["raw|mu=mt"]["-1"], "re", 50), True))
reg("eps1_transport_break", "D3633 raw|mu2=1 eps^1 Re shifted by 50 u_abs", lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D3633")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50), True))
reg("science_order_missing", "eps^-4 removed from one chart of D1402", lambda F: edit(F, "results.json", lambda r: gr(r, "D1402")["values"]["raw|mu=mt"].pop("-4"), True))
reg("eps1_dropped", "D2898 supplementary eps^1 set to null", lambda F: edit(F, "results.json", lambda r: gr(r, "D2898").__setitem__("eps1_beyond_science_orders", None), True))
reg("eps1_invented_D1259", "D1259 given a copied eps^1 block", lambda F: edit(F, "results.json", lambda r: gr(r, "D1259").__setitem__("eps1_beyond_science_orders", copy.deepcopy(gr(r, "D1232")["eps1_beyond_science_orders"])), True))
reg("chart_renamed", "D1232 chart exp|mu2=1 renamed to a producer-internal style", lambda F: edit(F, "results.json", lambda r: gr(r, "D1232")["values"].__setitem__("exp|mu=1", gr(r, "D1232")["values"].pop("exp|mu2=1")), True))
reg("mt_altered", "results.json m_t_GeV_exact changed", lambda F: edit(F, "results.json", lambda r: r.__setitem__("m_t_GeV_exact", "1733/10")))
reg("conventions_altered", "exp|mu2=1 chart convention changed", lambda F: edit(F, "results.json", lambda r: r["conventions"].__setitem__("exp|mu2=1", "S e^{L eps}")))
reg("missing_graph", "last graph removed", lambda F: edit(F, "results.json", lambda r: r["graphs"].pop(), True))
reg("duplicate_graph", "last graph replaced by a copy of the first", lambda F: edit(F, "results.json", lambda r: r["graphs"].__setitem__(-1, copy.deepcopy(r["graphs"][0])), True))
reg("cell_swap", "D1259 relabelled as qqbar", lambda F: edit(F, "results.json", lambda r: gr(r, "D1259")["key"].__setitem__("cell", "qqbar-two_loop_born-0"), True))
reg("stable_id_altered", "D1232 stable id changed", lambda F: edit(F, "results.json", lambda r: gr(r, "D1232")["key"].__setitem__("stable_id", "0" * 32), True))
reg("chart_altered", "D1402 integral chart renamed to FamHeavy", lambda F: edit(F, "results.json", lambda r: gr(r, "D1402").__setitem__("integral_chart", "FamHeavy")))
reg("b242_master_115_claimed", "D2898 listed as using master 115", lambda F: edit(F, "results.json", lambda r: gr(r, "D2898")["B242_masters_used"].append(115)))
reg("top_lines_altered", "D3633 top given 5 lines in identity.json", lambda F: edit(F, "identity.json", lambda r: [g for g in r["graphs"] if g["display_name"] == "D3633"][0].__setitem__("lines", 5)))
reg("disposition_withhold", "D1351 disposition changed to withhold", lambda F: edit(F, "results.json", lambda r: gr(r, "D1351").__setitem__("disposition", "withhold")))
reg("bank_released", "master bank disposition changed to shipped", lambda F: edit(F, "results.json", lambda r: r["master_bank"].__setitem__("disposition", "shipped")))
reg("bank_range_widened", "complete-bank certified range widened to eps^+3", lambda F: edit(F, "results.json", lambda r: r["master_bank"]["certified"].__setitem__("complete_116_common", [-4, 3])))
reg("recount_altered", "identity.json post-release total changed to 2,512", lambda F: edit(F, "identity.json", lambda r: r["dashboard_counts"]["after"].__setitem__("total_complete", 2512)))
reg("pending_package_dropped", "FamBeam pending move removed from identity.json", lambda F: edit(F, "identity.json", lambda r: r["pending_moves_of_previous_packages"].pop(7)))
reg("family_census_altered", "identity.json family open count changed to 53", lambda F: edit(F, "identity.json", lambda r: r["family_census"].__setitem__("open_after", 53)))
reg("closure_altered", "FamId 5-line closure claims 14 / 15", lambda F: edit(F, "identity.json", lambda r: r["family_census"]["famid_5line"].__setitem__("public_after", 14)))
reg("closure_batch_altered", "batch B2 membership of the closure changed", lambda F: edit(F, "identity.json", lambda r: r["family_census"]["famid_5line"]["published_before_by"]["benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs"].pop()))
reg("status_not_open", "identity.json lists D3633 as complete at the base revision", lambda F: edit(F, "identity.json", lambda r: r["graphs"][-1].__setitem__("status_at_base_revision", "complete")))
reg("catalogue_move_missing", "one catalogue dashboard move removed", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["graphs"].pop()))
reg("catalogue_move_target", "catalogue move of D2898 targets partial", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["graphs"][4].__setitem__("to", "partial")))
reg("graph_id_overlap", "a D1402 key added to the previously published M8fe7e9b8b1 keys", lambda F: edit(F, "identity.json", lambda r: r["previously_published_family_keys"]["keys"].append([gr(json.loads(F["results.json"]), "D1402")["key"]["stable_id"], "gg-two_loop_born-0"])))
reg("standing_label_dropped", "tenth standing label removed from results.json", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].pop()))
reg("bank_label_weakened", "master-bank range label widened to eps^+15", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(4, r["standing_labels"][4].replace("eps^-4..eps^+10", "eps^-4..eps^+15"))))
reg("eps1_label_weakened", "D1259 omission removed from the eps^1 label", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(5, r["standing_labels"][5].replace("omitted for D1259", "given for all"))))
reg("exporter_label_weakened", "clean-room numerator counts removed from the exporter label", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(6, r["standing_labels"][6].replace("16/16 exact and 32/32 modular", "all"))))
reg("phase_note_dropped", "corrected triple-gluon phase note removed from the exporter label", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(6, r["standing_labels"][6].replace("triple-gluon phase", "phase"))))
reg("ulp_label_altered", "ULP label claims 1 of 176", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(7, r["standing_labels"][7].replace("0 of 176", "1 of 176"))))
reg("allow_label_widened", "allow-list label widened to all charts", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(8, r["standing_labels"][8].replace("mu=m_t conventions of D0141 only", "charts of D0141"))))
reg("graph_label_dropped", "D1402 drops its first standing label", lambda F: edit(F, "results.json", lambda r: gr(r, "D1402")["labels"].pop(0)))
reg("uv_label_dropped", "D1232 drops its ultraviolet simple-pole label", lambda F: edit(F, "results.json", lambda r: gr(r, "D1232")["additional_labels"].pop(0)))
reg("pivot_label_dropped", "D2898 drops its structural-null label", lambda F: edit(F, "results.json", lambda r: gr(r, "D2898")["additional_labels"].pop(0)))
reg("eps1_graph_label_dropped", "D1259 drops its eps^1 omission label", lambda F: edit(F, "results.json", lambda r: gr(r, "D1259")["additional_labels"].pop(0)))
reg("readme_bank_label_missing", "master bank label removed from README.md", lambda F: edit_text(F, STANDING[4], "master bank released"))
reg("readme_failed_section_moved", "failed_or_unmet_first section moved after the credits section",
    lambda F: (F.__setitem__("README.md", F["README.md"].decode().replace("## failed_or_unmet_first", "## failed_section", 1).replace("## Credits and authorization", "## Credits and authorization\n\n## failed_or_unmet_first", 1).encode()), resign(F)))
reg("readme_unmet_missing", "the release steward's overlap caveat removed from README.md", lambda F: edit_text(F, UNMET[0], "none"))
reg("readme_review_failed_missing", "first certification failed_or_unmet_first item removed from README.md", lambda F: edit_text(F, REVIEW_FAILED[0], "-"))
reg("readme_wave3_failed_missing", "wave 3 first-shot failure removed from README.md", lambda F: edit_text(F, NUM3_FAILED[0], "-"))
reg("readme_producer_failed_missing", "producer deviation disclosure removed from README.md", lambda F: edit_text(F, PRODUCER_FAILED[2], "-"))
reg("readme_credit_missing", "independent reviewer credit removed from README.md", lambda F: (F.__setitem__("README.md", F["README.md"].replace(b"GPT 6.3 Astra", b"a reviewer")), resign(F)))
reg("reviewer_credit_changed", "reviewer model changed in results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("reviewer_model", "Claude Opus 5.5")))
reg("producer_credit_changed", "producer credit changed in results.json", lambda F: edit(F, "results.json", lambda r: r["credits"].__setitem__("producer", "GPT 6.3 Astra")))
reg("clean_room_credit_changed", "clean-room numerator credit narrowed", lambda F: edit(F, "results.json", lambda r: r["credits"].__setitem__("clean_room_numerator_verification", "GPT 6.3 Astra (D2898)")))
reg("verdict_changed", "verdict changed to plain release", lambda F: edit(F, "results.json", lambda r: r.__setitem__("verdict", "6/6 release")))
reg("authorization_altered", "release authorization drops the graph-only clause", lambda F: edit(F, "results.json", lambda r: r.__setitem__("release_authorization", r["release_authorization"].split(" Graph-only")[0])))
reg("top_failed_reordered", "top-level failed_or_unmet_first reversed", lambda F: edit(F, "results.json", lambda r: r["failed_or_unmet_first"].reverse()))
reg("failed_not_first", "results.json failed_or_unmet_first moved to the end", lambda F: edit(F, "results.json", lambda r: r.__setitem__("failed_or_unmet_first", r.pop("failed_or_unmet_first"))))
reg("catalogue_failed_altered", "catalogue failed_or_unmet_first truncated", lambda F: edit(F, "catalogue_entries.json", lambda r: r["failed_or_unmet_first"].pop()))
reg("review_failed_dropped", "certification failed_or_unmet_first item removed from results.json", lambda F: edit(F, "results.json", lambda r: r["review_failed_or_unmet_first"].pop()))
reg("wave2_failed_dropped", "clean-room wave 2 failed_or_unmet_first item removed", lambda F: edit(F, "results.json", lambda r: r["numerator_check_wave2_failed_or_unmet_first"].pop()))
reg("producer_results_failed_dropped", "producer results failed_or_unmet_first item removed", lambda F: edit(F, "results.json", lambda r: r["producer_results_failed_or_unmet_first"].pop()))
reg("bad_schema", "results.json schema version changed", lambda F: edit(F, "results.json", lambda r: r.__setitem__("schema", NAME + "/results/v2")))
reg("finding_dropped", "finding (e) removed", lambda F: edit(F, "results.json", lambda r: r["findings"].pop("e_uv_simple_pole_allow_list")))
reg("finding_bank_altered", "finding (b) master 115 ratio changed to 1.9", lambda F: edit(F, "results.json", lambda r: r["findings"]["b_master_bank_ranges"].__setitem__("master_115_max_ratio", "1.9")))
reg("finding_115_ratio_tamper", "one master 115 residual ratio raised above the tenfold allowance", lambda F: edit(F, "results.json", lambda r: [t for t in r["findings"]["b_master_bank_ranges"]["zero_residual_ratios"] if t[0] == 115][0].__setitem__(2, "12.5")))
reg("finding_clean_room_altered", "finding (c) D1351 modular count changed to 31", lambda F: edit(F, "results.json", lambda r: r["findings"]["c_independent_algebra_and_exporter"]["clean_room_numerators"]["D1351"].__setitem__("modular", 31)))
reg("finding_pivot_altered", "finding (c) D2898 active pivots changed to [0, 1]", lambda F: edit(F, "results.json", lambda r: r["findings"]["c_independent_algebra_and_exporter"]["clean_room_numerators"]["D2898"].__setitem__("active_colour_pivots", [0, 1])))
reg("finding_ulp_altered", "finding (d) claims one nonzero ULP miss", lambda F: edit(F, "results.json", lambda r: r["findings"]["d_independent_contraction_and_ulp"].__setitem__("nonzero_over_half_ulp", 1)))
reg("finding_null_pivot_altered", "D1232 added to the structural-null list", lambda F: edit(F, "results.json", lambda r: r["findings"]["c_independent_algebra_and_exporter"]["structural_null_colour_pivot_0"].append("D1232")))
reg("allow_value_tamper", "allow-list D1232 value changed in results.json", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"][0].__setitem__("value", bump(r["uv_simple_pole_allow_list"][0]["value"]))))
reg("allow_order_widened", "allow-list entry moved to order 0", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"][0].__setitem__("order", 0)))
reg("allow_component_widened", "allow-list entry widened to the imaginary part", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"][0].__setitem__("component", "im")))
reg("allow_charts_widened", "allow-list published charts widened to mu2=1", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"][0].__setitem__("published_charts", CHARTS)))
reg("allow_extra_entry", "a second allow-list entry added", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"].append(dict(r["uv_simple_pole_allow_list"][0], candidate="D3633"))))
reg("allow_published_value_tamper", "published D0141 value in the allow-list changed in one digit", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"][0]["published_values"].__setitem__("raw|mu=mt", bump(r["uv_simple_pole_allow_list"][0]["published_values"]["raw|mu=mt"]))))
reg("allow_pull_record_altered", "recorded raw|mu=mt pole pull raised to 0.2", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"][0]["pole_complex_pull_over_host_u_abs"].__setitem__("raw|mu=mt", "0.200000")))
reg("allow_finite_record_equal", "finite-part record claims equal finite parts", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"][0]["finite_parts_differ"]["exp|mu=mt"].__setitem__("difference_over_host_u_abs", "0.5")))
reg("pole_value_mismatch", "D1232 Re(eps^-1) changed in one chart, digests re-pinned",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1232")["values"]["raw|mu2=1"]["-1"].__setitem__("re", bump(gr(r, "D1232")["values"]["raw|mu2=1"]["-1"]["re"])), True))
reg("overlap_census_altered", "recorded overlap census claims 3 allow-listed matches", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"].__setitem__("signed_matches_allow_listed", 3)))
reg("overlap_unexplained_claimed", "recorded overlap census claims one unexplained match", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"].__setitem__("unexplained_matches_above_16_digits", 1)))
reg("metadata_refs_altered", "recorded metadata references changed to 12", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"]["stable_id_metadata_references"].__setitem__("benchmarks", 12)))
reg("cross_id_copy", "signed copy of a D1402 value in a virtual benchmark file", lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % comp_value(F, "D1402")).encode()))
reg("cross_id_copy_gzip", "signed copy of a D3633 value in a virtual gzip member", lambda F: vrun("benchmarks/zz-virtual/v.json.gz", gzip.compress(('{"v": "%s"}' % comp_value(F, "D3633", "raw|mu=mt", "-1")).encode())))
reg("cross_id_copy_dashboard", "signed copy of a D2898 value in a virtual dashboard file", lambda F: vrun("dashboard/zz-virtual.json", ('[%s]' % comp_value(F, "D2898", "exp|mu2=1", "0", "im")).encode()))
reg("cross_id_copy_negated", "opposite-sign copy of a D1351 value", lambda F: vrun("benchmarks/zz-virtual/n.json", ('{"v": "%s"}' % (comp_value(F, "D1351")[1:] if comp_value(F, "D1351").startswith("-") else "-" + comp_value(F, "D1351"))).encode()))
reg("cross_id_copy_17_digit_print", "17-significant-digit print of a D1259 component", lambda F: vrun("benchmarks/zz-virtual/p.txt", format(Dm(comp_value(F, "D1259", "raw|mu=mt", "0")), ".16e").encode()))
reg("cross_id_copy_eps1", "signed copy of a D1232 eps^1 value", lambda F: vrun("benchmarks/zz-virtual/e.json", gr(json.loads(F["results.json"]), "D1232")["eps1_beyond_science_orders"]["raw|mu=mt"]["re"].encode()))
reg("allow_value_wrong_file", "the D0141 raw|mu=mt pole copied into an unrelated benchmark file", lambda F: vrun("benchmarks/zz-virtual/pole.json", ('{"v": "%s"}' % ALLOW[0]["published_values"]["raw|mu=mt"]).encode()))
reg("allow_value_extra_occurrences", "the D0141 raw|mu=mt pole printed 5 times in its published file",
    lambda F: vrun(ALLOW[0]["published_file"], json.dumps({"calibration_hosts": {"D0141|archived500|full": {c: {"total": {"orders": {"-1": {"value_30d": [v, "0"]}}}} for c, v in ALLOW[0]["published_values"].items()}}, "pad": [ALLOW[0]["published_values"]["raw|mu=mt"]] * 4}).encode()))
reg("allow_value_other_chart", "the D0141 pole carried by the mu2=1 record only",
    lambda F: vrun(ALLOW[0]["published_file"], json.dumps({"calibration_hosts": {"D0141|archived500|full": {"raw|mu2=1": {"total": {"orders": {"-1": {"value_30d": [ALLOW[0]["published_values"]["raw|mu=mt"], "0"]}}}}}}}).encode()))
reg("allow_value_other_graph", "the D0141 pole carried by another published host name",
    lambda F: vrun(ALLOW[0]["published_file"], json.dumps({"calibration_hosts": {"D0140|archived500|full": {c: {"total": {"orders": {"-1": {"value_30d": [v, "0"]}}}} for c, v in ALLOW[0]["published_values"].items()}}}).encode()))
reg("allow_value_other_order", "a D1232 eps^0 value printed next to the D0141 pole in the published file",
    lambda F: vrun(ALLOW[0]["published_file"], json.dumps({"calibration_hosts": {"D0141|archived500|full": {c: {"total": {"orders": {"-1": {"value_30d": [v, "0"]}, "0": {"value_30d": [comp_value(F, "D1232", c), "0"]}}}} for c, v in ALLOW[0]["published_values"].items()}}}).encode()))
reg("allow_d1232_value_published", "the full D1232 eps^-1 value printed in another benchmark file", lambda F: vrun("benchmarks/zz-virtual/d1232.json", ('{"v": "%s"}' % ALLOW[0]["value"]).encode()))
reg("key_collision", "a virtual catalogue moves the D1259 key", lambda F: vrun("benchmarks/zz-virtual/catalogue_entries.json", json.dumps({"dashboard_moves": {"graphs": [dict(gr(json.loads(F["results.json"]), "D1259")["key"])]}}).encode()))
reg("stable_id_value_file", "a new benchmark file names the D3633 stable id", lambda F: vrun("benchmarks/zz-virtual/ids.txt", gr(json.loads(F["results.json"]), "D3633")["key"]["stable_id"].encode()))
reg("gzip_unreadable", "an unreadable gzip member in the tree", lambda F: vrun("benchmarks/zz-virtual/bad.json.gz", b"not gzip"))
reg("coauthor_trailer_leak", "co-author trailer inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + _p("\nCo-", "Authored-By: x\n").encode()), resign(F)))
reg("at_sign_leak", "an at sign inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + ("\ncontact a" "\x40" "b\n").encode()), resign(F)))
reg("local_path_leak", "local filesystem path inserted into results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("/", "home/", "x/y"))))
reg("internal_alias_leak", "internal stage alias inserted into results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("M8", "S1 masters"))))
reg("workspace_path_leak", "workspace-relative path inserted into identity.json", lambda F: edit(F, "identity.json", lambda r: r.__setitem__("note", _p("OU", "T/out/red/D1402.json"))))
reg("scheme_abbreviation_leak", "bare upper-case scheme abbreviation inserted into identity.json", lambda F: edit(F, "identity.json", lambda r: r.__setitem__("note", _p("H", "V scheme"))))
reg("producer_chart_key_leak", "producer-internal chart key inserted into catalogue_entries.json", lambda F: edit(F, "catalogue_entries.json", lambda r: r.__setitem__("note", _p("h", "v|mu=mt"))))
reg("url_leak", "URL inserted into catalogue_entries.json", lambda F: edit(F, "catalogue_entries.json", lambda r: r.__setitem__("note", _p("ht", "tps://example.org"))))
reg("forbidden_word_leak", "forbidden internal word inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + _p("\nnat", "ive run\n").encode()), resign(F)))
reg("two_letter_tag_leak", "two-letter process tag inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + _p("\nkk-", "wor", "ker\n").encode()), resign(F)))
reg("verifier_at_sign", "an at sign inserted into verify.py", lambda F: (F.__setitem__("verify.py", F["verify.py"] + ("\n# " "\x40" "x\n").encode()), resign(F)))
reg("summary_altered", "verification summary drops one negative control", lambda F: (lambda s: (s["negative_controls"].pop(), F.__setitem__("verification_summary.json", dump(s)), F.__setitem__("MANIFEST.sha256", "".join("%s  %s\n" % (sha(F[n]), n) for n in sorted(FILES)).encode())))(json.loads(F["verification_summary.json"])))


def run_control(base, mode, desc, fn):
    F = dict(base)
    try:
        extra = fn(F)
    except Exception as ex:
        return False, ["control setup failed %r" % ex]
    extra = extra if isinstance(extra, dict) else {}
    res = run_checks(F, extra, control=True)
    caught = [n for n, fl in res if fl]
    return bool(caught), caught


def prebuild(base):
    """scan the checkout once, with the unmutated package values, before any control runs."""
    if ROOT is not None:
        try:
            overlap_scan(json.loads(base["results.json"]), {})
        except Exception:
            pass


def summary(base, ncs):
    return {"schema": NAME + "/verification-summary/v1", "package": "benchmarks/" + NAME, "failed_or_unmet_first": UNMET,
            "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary; optional mpmath cross-check)",
            "producer_model": "Claude Opus 5.5", "reviewer_model": "GPT 6.3 Astra", "verdict": VERDICT,
            "checks": [{"name": n, "result": "pass"} for n, _ in CHECKS], "negative_controls_detected": [sum(1 for n in ncs if n["detected"]), len(ncs)], "negative_controls": ncs,
            "files_sha256": {n: sha(base[n]) for n in ("README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verify.py")}}


def main(argv):
    base = load_files()
    if "--list" in argv:
        for m, d, _ in NC: print(m, "-", d)
        return 0
    if "--inject" in argv:
        i = argv.index("--inject"); mode = argv[i + 1] if i + 1 < len(argv) else ""
        modes = [c for c in NC if mode == "all" or c[0] == mode]
        if not modes:
            print("unknown negative-control mode: %r" % mode); return 2
        prebuild(base)
        det = 0
        for m, d, fn in modes:
            ok, caught = run_control(base, m, d, fn)
            det += ok
            print("INJECT %-34s %s  caught_by=%s  (%s)" % (m, "DETECTED (FAIL as required)" if ok else "NOT DETECTED", ",".join(caught), d))
        print("negative controls detected: %d / %d" % (det, len(modes)))
        if mode == "all":
            return 0 if det == len(modes) else 1
        return 1 if det == len(modes) else 0
    write = "--write-summary" in argv
    prebuild(base)
    if write:
        base["verification_summary.json"] = dump(summary(base, [{"mode": m, "mutation": d, "detected": True, "caught_by": []} for m, d, _ in NC]))
        base["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(base[n]), n) for n in sorted(FILES)).encode()
    res = run_checks(base, verbose=True)
    failed = [n for n, fl in res if fl]
    print("checks passed: %d / %d" % (len(res) - len(failed), len(res)))
    if write:
        if failed:
            print("not writing: checks failed"); return 1
        ncs = []
        for m, d, fn in NC:
            ok, caught = run_control(base, m, d, fn)
            ncs.append({"mode": m, "mutation": d, "detected": ok, "caught_by": caught})
        if not all(n["detected"] for n in ncs):
            print("not writing: undetected controls", [n["mode"] for n in ncs if not n["detected"]]); return 1
        s = summary(base, ncs)
        open(os.path.join(HERE, "verification_summary.json"), "wb").write(dump(s))
        print("wrote verification_summary.json (%d checks, %d / %d controls detected)" % (len(res), len(ncs), len(ncs)))
        return 0
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
