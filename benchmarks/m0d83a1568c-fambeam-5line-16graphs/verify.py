#!/usr/bin/env python3
"""Offline verifier of benchmarks/m0d83a1568c-fambeam-5line-16graphs (Python 3 standard library; optional mpmath cross-check).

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

NAME = json.loads('"m0d83a1568c-fambeam-5line-16graphs"')
BASE = json.loads('"35fd973f011aeff4edb1ea68fa2639723d1a17e0"')
ORDER = json.loads('["D605", "D588", "D3720", "D3728", "D3707", "D3710", "D1400", "D1369", "D1552", "D1536", "D1566", "D1543", "D2944", "D3273", "D3019", "D3236"]')
QQ = json.loads('["D605", "D588"]')
GG = json.loads('["D3720", "D3728", "D3707", "D3710", "D1400", "D1369", "D1552", "D1536", "D1566", "D1543", "D2944", "D3273", "D3019", "D3236"]')
SEVEN = json.loads('["D3720", "D3728", "D1400", "D1552", "D1566", "D2944", "D3273"]')
STANDING = json.loads('["archived500 only", "Single numerator exporter. Independent reduction starts from its words.", "Apply per-row serialization of 1e-60 for rows inherited from the batch A crossed-19 bank and 1e-99 for v2 rows, times the sum of absolute components.", "Upstream binary64 kinematic rounding is excluded. Order +1 is auxiliary.", "Master file WITHHELD above eps^+3: the producer\'s master file masters_m0d83_crossed_5line_v2_hp.json (SHA-256 7ef1ec19ba9c8e8cc0ab684c6d9a69eaba84f28befcd1dee840aac9ee09e8752) is not shipped and is withheld from unrestricted reuse above eps^+3. The independent two-radius certification covers all eight FamBeam and FamBeamHeavy systems from eps^-4 through eps^+3; three extended comparisons at eps^+14 and eps^+15 exceed the combined allowance (FamBeam index 57 at +14: 1.1943x; index 18 at +15 in both charts: 1.3051x). No graph contraction of this package needs an order above eps^+3; the digest is pinned for provenance only.", "Single numerator exporter: the 16 numerators come from the repository\'s single numerator exporter and the independent reduction starts from its exported words. Clean-room Feynman-rule numerator verification (GPT 6.3 Astra) of D3720, D3710 and D605 from raw Feynman rules: 16/16 exact and 32/32 modular matches each across D = 4..7; for D3720 the exact SU(3) colour projection finds only pivot 1 active, confirming its structural null colour pivot 0. The other 13 graphs carry the single-exporter label without a second implementation.", "7 graphs (D3720, D3728, D1400, D1552, D1566, D2944, D3273) have a structural null colour pivot 0 (pivot 0 changes 0 exported words, so the first-pivot density control is vacuous); the carrying-pivot control is detected on all 16 graphs.", "3 numerical-zero components of D3728 exceed 0.5 printed ULP at 160 digits and stay within 0.0121 of their u_abs; 0 nonzero components miss.", "78 metadata-only stable-id references exist under benchmarks/ (0 value-bearing records).", "Two digest-scoped real eps^-1 ultraviolet simple-pole exceptions are allow-listed: D3710 vs published D3685 and D3720 vs published D3675 (order -1, real part, all 4 charts, exact values only); all finite parts differ."]')
ADD = json.loads('{"D605": ["Clean-room Feynman-rule numerator verification: 16/16 exact and 32/32 modular matches across D = 4..7."], "D588": [], "D3720": ["Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected.", "UV simple-pole exception 2: Re(eps^-1) = -4.816658663050844519462881623617162532326465173e-7 in all 4 charts equals the published D3675 value (exact 56-word primitive trace match). Finite real parts differ by 3.6754e-7 (3.6681e43 times the combined bounds); finite imaginary parts are both compatible with zero.", "Clean-room Feynman-rule numerator verification: 16/16 exact and 32/32 modular matches across D = 4..7."], "D3728": ["Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected.", "3 numerical-zero components (exp|mu=mt eps^-3 and eps^-2, raw|mu=mt eps^-2) exceed 0.5 printed ULP; worst 0.0121 of u_abs."], "D3707": [], "D3710": ["UV simple-pole exception 1: Re(eps^-1) = -2.919392384736114629600897258648732419377968047e-7 in all 4 charts equals the published D3685 value. Equal primitive ultraviolet residue only under simultaneous beam and heavy exchange. Finite terms differ.", "Clean-room Feynman-rule numerator verification: 16/16 exact and 32/32 modular matches across D = 4..7."], "D1400": ["Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected."], "D1369": [], "D1552": ["Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected.", "4-digit floor note: two padded comparisons against the four-digit D1552 absolute floor 1.194e-61 carry insufficient significant digits for an overlap test."], "D1536": [], "D1566": ["Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected."], "D1543": [], "D2944": ["Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected."], "D3273": ["Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected."], "D3019": [], "D3236": []}')
UNMET = json.loads('["The release request\'s headline \'102 / 102 (100.0%) M0d83a1568c <= 5-line graphs\' is not reproduced here: the dashboard tables carry no per-graph master line count. This package states only what the repository shows: 99 graphs in the M0d83a1568c batches that need at most 5-line masters (batch A 25 + 19, batch B 9 + 10, FamHeavy 20, this package 16) are all public, and 47 of the 164 family graphs remain open.", "Master file withheld above eps^+3 (independent certification): three extended comparisons at eps^+14/+15 exceed the combined allowance by up to 1.3051x; the file is not shipped; no graph contraction needs an order above eps^+3.", "Two signed real eps^-1 matches above 16 digits with published values are allow-listed, scoped to exact digests: D3710 vs D3685 and D3720 vs D3675, 16 component pairs (4 printed occurrences x 4 charts) each. Both are primitive ultraviolet simple-pole residues proved equal from exact rational traces; finite parts differ. For D3720 the finite imaginary parts differ as strings but are both compatible with zero, so a physical imaginary separation is unproved.", "Single numerator exporter for 13 of the 16 graphs; only D3720, D3710 and D605 have a clean-room Feynman-rule numerator verification. The addendum proof starts from exported words and is supported by modular checks and stored master sums, not by an exact symbolic master evaluation.", "The in-package verifier\'s tree scan covers benchmarks/ and dashboard/; the full scan of every tracked file at the base revision (6,207 files, 1,682 gzip members) was run by the release steward before the commit."]')
REVIEW_FAILED = json.loads('["Withhold unrestricted certification through +15. Three extended shared comparisons exceed the combined allowance. FamBeam index 57 at +14 reaches 1.19425026549 and both index 18 entries at +15 reach 1.305102281. The analytic equal-mass bubble times tadpole confirms the latter shortfall on the batch A crossed-19 bank side. The producer claimed comparisons only through +3.", "Independent extraction at +13 to +15 loses precision when subtracting lower poles amplified by 2^384. The 142 excesses in this diagnostic cannot establish producer defects. Full-grid reconstruction uses producer samples and cannot replace independent integration. No graph uses these orders.", "Ledger covers measured compute jobs, including failed probes. Shell inspection, orchestration and report writing were outside the job timer. The first hash step used centisecond resolution. An exact all-process accounting is unavailable."]')
ADDENDUM_FAILED = json.loads('["Finite imaginary strings differ, but both are compatible with zero. A physical imaginary separation is unproved.", "Withhold masters_m0d83_crossed_5line_v2_hp.json above +3. Order +1 for graphs is auxiliary.", "The proof starts at exported words. Modular checks and stored master sums support the reductions, without an independent numerator generator or exact symbolic master evaluation.", "Two timer setup failures preceded measurement. A conservative overhead reserve is separate from measured CPU."]')
NUMERATOR_FAILED = json.loads('["The archive has only archived500 and colour-folded words. The second point tests independent arithmetic only. Separate archived pivot polynomials are unavailable.", "D605, D660 and D2898 have six distinct denominators despite their five-line labels in the brief. D3687 has mask 250.", "The first diagnostic exposed reversed current and bridge order in D660 and a floating zero in D1754. Corrected before the full run. Frozen signs, points, routes and normalizations unchanged.", "Pointwise leading tensors differ. Equality holds for the metric-contracted primitive trace.", "The initial timer lookup failed before input inspection. A reserve covers setup and ledger finalization."]')
PRODUCER_FAILED = json.loads('["none unmet in scope: 16 / 16 graphs harvested (2 qqbar + 14 gg), all exporter_complete = true, N = 40 aliasing >= 86.0 digits on every crossed 5-line master in all 8 systems, 0 exporter cap kills, all gates and negative controls pass", "BUG CAUGHT AND FIXED BEFORE USE (Laurent extraction): the first run of the producer\'s FamBeam Laurent-extraction script had the same import-order defect that an earlier independent audit found in the block-250 v2 reference run (working precision set to 640 bits before importing the flow module, which resets it to 352 bits); its output was overwritten and never used for the bank or the contraction. Fixed: precision set after all imports and asserted to be 640 bits inside the Cauchy step; analytic check: union master 0/1 (massive tadpole^2) vs (e^{eps gamma_E} Gamma(-1 + eps))^2 agrees to 1e-118.2 on the unrounded N = 40 coefficients, eps^-2..15, both charts", "FAILED STEPS (no effect on deliverables, CPU counted): two Laurent re-runs (exit 1: the new analytic check evaluated Gamma at its pole; 3.14 CPU-s) and one boundary-branch-flip control flow (exit 1: wrong command-line form; 0.45 CPU-s, re-run). A further Laurent re-run used a check that started its running maximum at 0.0 (reported 0.0 falsely) and was re-run with the final files. One Laurent admission was refused by the gate cap and re-run after the logged cap change", "DEVIATIONS (logged): gate caps changed twice (G1 1000 -> 1300 -> 1500, G2 6200 -> 2500, G3 4000 -> 3600 -> 6000, G4 400 -> 600; hard cap 11,600 / production stop 10,800 unchanged). exporter_complete rule clarified: the exporter control \\"wrong colour factor (first colour-pivot density x 9/8)\\" is a structural null when the exporter report shows colour pivot 0 changes 0 words (gg graphs with first carrying pivot 1: D3720, D3728 in the first run; D1400, D1552, D1566, D2944, D3273 in the v2 run); the carrying-pivot x 9/8 control is required and is detected for all 16", "NOTE (precision budget): the per-graph u_rel at eps^0 is essentially unchanged from the first run to v2 (max 1.4e-43 over science orders) because it is dominated by the <= 4-line masters inherited unchanged from the batch A crossed-19 bank (N = 20) and the 46-digit printing half-ULP, not by the crossed 5-line masters that the N = 40 upgrade improved", "NOTE (first-run deficit check): the measured N = 20 aliasing |c20 - c40| exceeds the first-run allowance 10 alias + AB only for the 3-line master 18 (mask 224) at eps^0 and eps^2 (max 1.862, both charts, same finding as the block-250 v2 reference run) and stays within the first-run allowance including its 1e-60 serialization term (max 0.707); no crossed 5-line master exceeded its first-run allowance; v2 - first-run Laurent: 0 coefficients outside the first-run own allowance (424 checks per chart); v2 vs first-run graph values: 0 shortfalls in 288 checks", "NOTE (reuse): the 6 v2 re-exports produced word-for-word identical requests to the first run (0 word / coefficient / metadata discrepancies), so the first-run reductions (fresh-prime verified in the first run) are reused unchanged; the exported graph files differ only in timing fields. The 6 graphs already exporter_complete in the first run (D605, D588, D3720, D3728, D3707, D3710) were not re-exported; their status is read from the first-run logs", "NOTE (verifier independence): reductions and fresh-prime verification share the compiled modular IBP engine (as in the first run); flows, contraction and exporter are single implementations. The unmetered budget monitor never fired and was stopped at the end", "EXCLUSION: uncertainties exclude upstream binary64 rounding of the archived500 kinematics; small unmetered work (inspection, hashing, exporter checks, word comparisons, the run record) is outside the producer\'s ledger, estimated < 15 CPU-s"]')
INPUT_PINS = json.loads('{"producer_results": "cd20ac4d8fc5006d469f0671ebe47e292e7e77c30b62a600330451b2bfe43d28", "producer_masters": "7ef1ec19ba9c8e8cc0ab684c6d9a69eaba84f28befcd1dee840aac9ee09e8752", "producer_milestone": "141555e4e428a8e3476dd7dadfd29d34904c8c2c0c76208ff4ce91ea772d2851", "review_release": "489905a8fa2671de6cd873c5e8e5a82fdd2b2f7051805d20882006d28b4d0f1d", "review_milestone": "c52b42105e2b86925f1c5ecd160e59707f760517da55ef964377929a1da98da9", "review_addendum": "ebbfd9352f72e6e39d705cdbaef709a82ceb732bb5de122c3107147d4f9fd497", "addendum_milestone": "61ecc257f93606ea8660ceedcfcc1e7b2491de02f5dfb3bc67ebbc13d86b4f48", "numerator_check_record": "68ecb81494a71c505ad4890df3b9bd29997723636a8f74242fa2ec1d972f93a3"}')
INPUT_CONTENT_PINS = json.loads('{"producer_results": "57489bc9f86fa4193296897c3bb0a189b099fdf327d18fb31aafed5e4972a35f", "producer_masters": null, "producer_milestone": "788cb6b6903e6938ffcd8f78bf6a714563c2e4f314a94b5dbbe7f7945e6d796e", "review_release": "d586b4644013781a87bd2fe551881634ad2baf4075d6d82ffb37d00e4afdf7de", "review_milestone": "4ae09fbda758cf94e2b058572eff4f4bc362e44ec3e3a503e9d57c375addd596", "review_addendum": "2e9b532ea27f07ceb861b25a85c65ba4efd816c0bcd46eb20f7276d300b1546b", "addendum_milestone": "d2dd639e9b4c29d596655e066f34808662813d6671e3c98d657cb9e34ac110ec", "numerator_check_record": "b20a6a6f721b96681b519674bd322ade397a379781546abc770f8ca7a768495b"}')
VALUE_DIGESTS = json.loads('{"9cf84a11d3e566e401429f43dda983d7|qqbar-two_loop_born-0": "c2c138108430cf9e3acd12b1cbb6d23d4f504ad313d9d89d1b4670cf11a70128", "24083f80fbb439402b5e097bd4cbb90f|qqbar-two_loop_born-0": "614f728ec1b197eed6de5538851c24360beb181b1a766f52f3a93d38c86a4d8d", "57c6de94dc3eb3bb66c9a397f6a870ee|gg-two_loop_born-0": "f466424357076c9dfe6f37488b18d958f632631ed311eb5eb92d82de250a9d9a", "5ebbe761cefdc6113123a0f16894b7d0|gg-two_loop_born-0": "e44bb523cfd49dd0ef8921fa6890cc6c56a631379e8956d20b90673c1960fd2c", "c874d08603f96711bee5c24d76d655f4|gg-two_loop_born-0": "9beb80dcc546687077215dd822bc0703becbca9b442037e7aaeb6a56fc17ddad", "9c3172f68881475dc6cecaf0fe283aec|gg-two_loop_born-0": "e14fbb256d0b139f2280d9d25ba6c51f70c364b99e317a4f1f4142e572ba06bc", "928c82b3dbfc724b396c7efa2f1b9770|gg-two_loop_born-0": "f32d3fbd2482ea075da9861cc75d611f88b705cbb0018e62fc7ac055506250fc", "ab3478e69d264c138602dbd26a9bedfc|gg-two_loop_born-0": "bbb3ff268f818eb0397ae7edb351bfe73bad7a962390f03506ed287cbd25e31c", "cb4db00463d5b7650665209da47bde52|gg-two_loop_born-0": "adb577aa47765ac583bcd0bb6a5bca36419281598a3b458dfcbd1ad16b3d8ba6", "cf705492902c2d61784f424c9787d43a|gg-two_loop_born-0": "4082971dab5fdfc2c122669e76914fb25aa774c148230c1fc0e4b6de619688e8", "bfbf480b6bb5365572e87ed263d63e7a|gg-two_loop_born-0": "fbdfc92d7e58f055d31c75ff3c259a4c1fc86f8412a25da62e18e9e6644f8ac2", "1a0c2584dc339191c6ffdd18a61550c2|gg-two_loop_born-0": "3de2e0cc9ba9e5527945f660d9a56ea3a3148abfa149d057e219384a4a5e092d", "bc9831b1d19f22dc0fa6686a8c537a79|gg-two_loop_born-0": "9584f4dcc7ec59da67af08ebf4bad3742bbf03e5af841838cc66f3ca99669e99", "acc9b7a1b287f6f4b34cccfafd86f4fd|gg-two_loop_born-0": "ceaad023a2eaa1f71b14ad38386215f06deca5279092647e820f7b74f5b74c08", "6c88aa48cbf3ee9684404d412f7f4c47|gg-two_loop_born-0": "dbc0753c403ab20ad2c394922494c76c897fdc71bc815087ce831fb957c7bb78", "1affa97823954b663529b35ddc7e2d77|gg-two_loop_born-0": "9f07010a3cb35a88228273bbc6057ff2568abd6833c511d2a522c3e4b51944dc"}')
RECORD_DIGESTS = json.loads('{"9cf84a11d3e566e401429f43dda983d7|qqbar-two_loop_born-0": "dcc3ab2aefe9070132d122d5bda01ba5af67d26eed62e7c8c776f6ad0e9aad7b", "24083f80fbb439402b5e097bd4cbb90f|qqbar-two_loop_born-0": "6fff7a5bfe7956026da1f47d4d652cdbeab49c4272709f1b5eb15e31fd64182f", "57c6de94dc3eb3bb66c9a397f6a870ee|gg-two_loop_born-0": "67f0554428fa79a9742aca1138ecc008e3b06cd50e7790306bfd3d929504805d", "5ebbe761cefdc6113123a0f16894b7d0|gg-two_loop_born-0": "8b7342fb69f97e14ad5336bf08c728fc1bea1ac0933414822b9f8a29753d0ad1", "c874d08603f96711bee5c24d76d655f4|gg-two_loop_born-0": "511dfbb59f4505d7850021de3d79dfd986990bcf7851e15be1153fcd4fc5bd22", "9c3172f68881475dc6cecaf0fe283aec|gg-two_loop_born-0": "dd2f6e1b4aed61273749d36058b1b15ffce3dbb0b4e1e6116a4bec084db53b9c", "928c82b3dbfc724b396c7efa2f1b9770|gg-two_loop_born-0": "bcdaa7379ba84567a52554c4a840caeac09c9c8e021a7c5f6872a5345dfa769d", "ab3478e69d264c138602dbd26a9bedfc|gg-two_loop_born-0": "f3391d7d6458f8f74caf38f8f5a648c766ecb641383a2ab2bab2e3c9ea0281e6", "cb4db00463d5b7650665209da47bde52|gg-two_loop_born-0": "bb794094310570da4bd8238971312a4299447ea5ae76420b7c299199c2737307", "cf705492902c2d61784f424c9787d43a|gg-two_loop_born-0": "281c9aa707ad364b3ec597c7aa3767dd94ced152ecfeef29f4dfe454e51d39f5", "bfbf480b6bb5365572e87ed263d63e7a|gg-two_loop_born-0": "20d4673cfef9e61fb33c3b06ea534ed6628c09a181a3081bc584b1f3168612d1", "1a0c2584dc339191c6ffdd18a61550c2|gg-two_loop_born-0": "d866bf1bcb5c0812a06457d363227f9307cd2130d373f9ea0f21bde5fb2e017d", "bc9831b1d19f22dc0fa6686a8c537a79|gg-two_loop_born-0": "efd404e4fb9bb2f86de5141a339eff51d367fdc6a29a6daa1ee750d6eecd41a6", "acc9b7a1b287f6f4b34cccfafd86f4fd|gg-two_loop_born-0": "172a6be7d6161980b9741e5aecb6eeb3a702aaf3ae0372ff92251bf117838f8f", "6c88aa48cbf3ee9684404d412f7f4c47|gg-two_loop_born-0": "5f8fd8d339afaee7db36df6868edcfeb1bdf4c7c8ac2b9eb0690b5a4c1d1c446", "1affa97823954b663529b35ddc7e2d77|gg-two_loop_born-0": "ebff2eaadba49d0fa032c9ada20d9ef626198d9dc1883c8efbf9e051fe21a883"}')
ALLOW = json.loads('[{"candidate": "D3710", "candidate_stable_id": "9c3172f68881475dc6cecaf0fe283aec", "published": "D3685", "published_stable_id": "bccdde9babd8b54bc488aec32876bd6e", "published_file": "benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json", "published_file_sha256": "46e72dc1566e9f9c1bc66297fe5161f8f83756a5e4f1d91cd06dd079a56cfeaf", "order": -1, "component": "re", "charts": ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"], "value": "-2.919392384736114629600897258648732419377968047e-7", "exact_angular_trace": "10483602641222568360383970576315935661966567762963362761621630689754244189680630685359397478307320987127566736953963302042585648497085110786264214643616514048/47949214747408418461397497440670113721722661456712890432754741671099832211667432372476940262675303653359465700063930292652333093684190594562733455224478475", "printed_occurrences_in_published_file": 4, "maximum_component_pairs": 16}, {"candidate": "D3720", "candidate_stable_id": "57c6de94dc3eb3bb66c9a397f6a870ee", "published": "D3675", "published_stable_id": "0e425adbef95652d248dd61c2ff6876c", "published_file": "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json", "published_file_sha256": "0a200eb82bdce3a68e16f7348818eb896a36614ef789c7feec887976dd64c9e6", "order": -1, "component": "re", "charts": ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"], "value": "-4.816658663050844519462881623617162532326465173e-7", "exact_angular_trace": "35984120285505865198183749674231160817705786292928030042695195987656137858229765450888126547314416145024199647514730313065412966571821783887540825369123749888/99753567779428461654460174982497224098628895542791563594071293617435918658168806094011119079543033028083065534604903495195374844484409968602450887543118125", "printed_occurrences_in_published_file": 4, "maximum_component_pairs": 16}]')
COUNTS = json.loads('{"before": {"total_complete": 2491, "total_graphs": 4482, "gg-two_loop_born-0": [1577, 3313], "qqbar-two_loop_born-0": [384, 639]}, "after": {"total_complete": 2507, "total_graphs": 4482, "gg-two_loop_born-0": [1591, 3313], "qqbar-two_loop_born-0": [386, 639]}}')
FAMILY = json.loads('{"before": 101, "after": 117, "total": 164, "open": 47}')
PENDING = json.loads('["benchmarks/m8fe7e9b8b1-batchA-crossed17", "benchmarks/m0d83a1568c-batchC2-6line-2graphs", "benchmarks/m8fe7e9b8b1-batchA-crossed-final18", "benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs", "benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs", "benchmarks/m0d83a1568c-famheavy-5line-20graphs", "benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs"]')
PREV_KEYS = json.loads('[["02fa1e9019f881c3edea91f0c96cf260", "gg-two_loop_born-0"], ["05b613e00128cdebe1c68af8e8b851b2", "qqbar-two_loop_born-0"], ["0609c2b96584f6b19c539e14d9a91dc2", "gg-two_loop_born-0"], ["08898525e66cedbe7cef99fb63a257e3", "gg-two_loop_born-0"], ["0b9e127d19567a71bc7bf8d3537989f4", "gg-two_loop_born-0"], ["0c4681a5f155b0814da30348cb1ba13a", "gg-two_loop_born-0"], ["0e425adbef95652d248dd61c2ff6876c", "gg-two_loop_born-0"], ["1023156366dd52ee3e6a731f244e206f", "gg-two_loop_born-0"], ["10e79797ec710ae92cb7589a0fbe08e6", "gg-two_loop_born-0"], ["1315c0aa70e98475483c3fce976a0b7a", "gg-two_loop_born-0"], ["155205fe81f63c288fa467fb9d06841d", "gg-two_loop_born-0"], ["1ab0b7f40b332118da3f02a0aa7f34cf", "gg-two_loop_born-0"], ["1b9d6769b546d2de95d80c63809db21d", "qqbar-two_loop_born-0"], ["1be01b146c208a3639ce47598bc5beb7", "gg-two_loop_born-0"], ["1cf8e009baf8af1272c1e6a7e40fe557", "gg-two_loop_born-0"], ["1e645e0c017514600d67f5274aeb6513", "qqbar-two_loop_born-0"], ["24d4f76800c7c7e0f63196a088769a21", "gg-two_loop_born-0"], ["2b5a1ccdf862a406dcfb29fcb745b097", "gg-two_loop_born-0"], ["2be3944c87e567618ee2ac1c9a630450", "gg-two_loop_born-0"], ["312481a2460fa2775e11d5b0fe2ab782", "gg-two_loop_born-0"], ["36b2e03ecd0881c472e96e593eec906d", "gg-two_loop_born-0"], ["37d27cf100913b44aa154ed4f9f98c01", "gg-two_loop_born-0"], ["399410554a043130f0dfdab19bbb7d85", "gg-two_loop_born-0"], ["423b31dc4f67e9692569efd7c3546874", "gg-two_loop_born-0"], ["461ce333ecb8c7e12e1b5933f6f206ce", "gg-two_loop_born-0"], ["472563274fcda24f9d0be352c1ddb55c", "gg-two_loop_born-0"], ["5020abe6291f7082e8a65042fd757fa7", "gg-two_loop_born-0"], ["5022102f1eb379dd785138a6b571553a", "gg-two_loop_born-0"], ["50c954aa5cb47a60a80a62690cee1791", "gg-two_loop_born-0"], ["542cce1f042f773511b7ebbcbdf3e93a", "gg-two_loop_born-0"], ["57cc2472a7d8b191ce95a656b769727e", "gg-two_loop_born-0"], ["5afea0a20e59ef937e9a32d33d7d6d8c", "gg-two_loop_born-0"], ["5ce3f1695b215f313e0c8a8c7817fe7e", "gg-two_loop_born-0"], ["61d035c931e186d90c72eaff688f028c", "qqbar-two_loop_born-0"], ["69c6a00a240726773adb8090dcdc52ca", "qqbar-two_loop_born-0"], ["6b993d7cb8fae5856800c20a163a39ec", "qqbar-two_loop_born-0"], ["6c6de1b3a907abc67f1cd2f510e6512d", "qqbar-two_loop_born-0"], ["7058278f67002d0e8077a22d54825bf3", "gg-two_loop_born-0"], ["7473f2d4e30d2ee66d725ce6b0dd5705", "gg-two_loop_born-0"], ["781e1246eff16598173953d0e0eb8ad1", "gg-two_loop_born-0"], ["7ae7c0aab6c9a17214693186b471e7fd", "qqbar-two_loop_born-0"], ["7d6b361fc8655ae889c7541a7f4b846f", "qqbar-two_loop_born-0"], ["7f6346e185837905dbb8e199d80fab52", "gg-two_loop_born-0"], ["802baeb4d3bf2b45ff24dd60df9ec0ea", "gg-two_loop_born-0"], ["80f6ba1dfa07e78a748bdd9716971605", "qqbar-two_loop_born-0"], ["8441857642218a3346b3e204d79844d8", "gg-two_loop_born-0"], ["85d95b1b00515678aa448a07352aebc3", "qqbar-two_loop_born-0"], ["87fb1813731ac12438ced2fd703b8d75", "gg-two_loop_born-0"], ["898bb8326641d44083a93d12b1d7608b", "qqbar-two_loop_born-0"], ["8d23611c20ceeb53e777918bb37d8e38", "gg-two_loop_born-0"], ["9065dde92d88a57b106a6cea7348fcc6", "gg-two_loop_born-0"], ["90c1f527881d1dc6fb52153957a1267d", "qqbar-two_loop_born-0"], ["91398352d25699888fa9fdd1b8544ea7", "qqbar-two_loop_born-0"], ["923f2c7ef584c5d72092ded540b350d2", "gg-two_loop_born-0"], ["92c196adc50d2f486e79b53fc1867527", "qqbar-two_loop_born-0"], ["9a68c0570032aba5c12dd2aef571d5de", "gg-two_loop_born-0"], ["9db4b0682d5dd3914436e68430021c58", "qqbar-two_loop_born-0"], ["9dfe9f41c263aec46075d6d8ecdbe459", "gg-two_loop_born-0"], ["9e550e58336b379b6c5c964b2b081d26", "gg-two_loop_born-0"], ["9ef4f27c44433e6adc7fc13bd50c3ae3", "gg-two_loop_born-0"], ["9f827433428707c1fe874ffcb863135c", "gg-two_loop_born-0"], ["b513e513f4a1016cbb1b734a4359823d", "gg-two_loop_born-0"], ["ba15217874cb113234f4bf6b8f6a67ad", "gg-two_loop_born-0"], ["bccdde9babd8b54bc488aec32876bd6e", "gg-two_loop_born-0"], ["c527759be5fe337695e567eff45f3acf", "gg-two_loop_born-0"], ["c69454d0a26d665f9005cff2fa1d19be", "gg-two_loop_born-0"], ["c6e79b46db4c52beae249fb79f33f861", "gg-two_loop_born-0"], ["c7b77b66b50c59357e0ee7e826ed9ba0", "qqbar-two_loop_born-0"], ["cad7a9253cc0a5f44125e664da8050a1", "gg-two_loop_born-0"], ["cb1e7d16641a7f0e6551d246b98b76d5", "gg-two_loop_born-0"], ["cc1dcf71c70549b60386e3c6e3ad9cf9", "qqbar-two_loop_born-0"], ["d3bacfd2c638662775bec36e725cc07c", "gg-two_loop_born-0"], ["d6e802d3d3dabef00c0bf079f1a9dcdb", "qqbar-two_loop_born-0"], ["d98db7fc670b60c346f991cdb4805586", "qqbar-two_loop_born-0"], ["dc57c742145ca2ffe15d3816166a94a0", "gg-two_loop_born-0"], ["dc61950ca418592110950546b22fa584", "gg-two_loop_born-0"], ["e494447df9544c9df1a098d5fa6cac8a", "gg-two_loop_born-0"], ["e579e9823b113f9e57de264ee4f48c0d", "gg-two_loop_born-0"], ["e85103eed76bd4b1b50cca6d6229b77c", "qqbar-two_loop_born-0"], ["ea8e8a8f3654e773490f16fb4f62b064", "gg-two_loop_born-0"], ["ec00ff185762c7473dc1492c0b506740", "gg-two_loop_born-0"], ["ef5ff0dc5ec3cee11ca4cd78a8a4a274", "gg-two_loop_born-0"], ["f0317f07dd5d6384f4bffef489c18b4b", "qqbar-two_loop_born-0"], ["f41eb120f6f970294975ccd39f04fffe", "gg-two_loop_born-0"], ["f4becd0a161c51372d46de9e9b293f4a", "gg-two_loop_born-0"], ["f8b31209ce0943154c5e94d31599e8b2", "gg-two_loop_born-0"], ["fcd56cbff054b2ad760484b04762a4a6", "gg-two_loop_born-0"]]')
OVERLAP_RECORD = json.loads('{"files_scanned": 6207, "gzip_files": 1682, "signed_matches_above_16_digits": 32, "signed_matches_allow_listed": 32, "unsigned_matches_above_16_digits": 0, "unexplained_matches_above_16_digits": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "published_value_bearing_records": 0}')
METADATA_REFS = json.loads('78')
BANK_SHA256 = json.loads('"7ef1ec19ba9c8e8cc0ab684c6d9a69eaba84f28befcd1dee840aac9ee09e8752"')
VERDICT = json.loads('"16/16 release-with-label"')
AUTH = json.loads('"AUTHORIZED for public benchmark release by the independent cross-model certification (GPT 6.3 Astra: release all 16 graphs with labels, withhold the unrestricted master file) and its D3720/D3675 ultraviolet simple-pole addendum (GPT 6.3 Astra: 16/16 release-with-label, prior labels preserved), with two digest-scoped real eps^-1 allow-list entries (D3710 vs D3685, D3720 vs D3675). Graph-only release: the producer\'s master file is withheld above eps^+3 and not shipped."')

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
    if m.get("inputs_sha256", {}).get("producer_masters") != BANK_SHA256: f.append("withheld master file pin differs")
    if m.get("base_revision") != BASE: f.append("base revision differs")
    if m.get("graph_values_sha256") != VALUE_DIGESTS: f.append("graph value digests differ from the verifier's pins")
    if m.get("producer_record_sha256") != RECORD_DIGESTS: f.append("producer record digests differ")
    want = sha(canon([{k: a[k] for k in ("candidate", "published", "published_file", "published_file_sha256", "order", "component", "charts", "value", "exact_angular_trace")} for a in ALLOW]))
    if m.get("allow_list_sha256") != want: f.append("allow-list digest differs")
    if m.get("schema") != NAME + "/manifest/v1": f.append("manifest schema")
    return f


def c_schema(x):
    f = []
    r = x.json("results.json")
    for n, s in (("results.json", "results"), ("identity.json", "identity"), ("catalogue_entries.json", "catalogue-entries")):
        if x.json(n).get("schema") != "%s/%s/v1" % (NAME, s): f.append("schema " + n)
    need = ["key", "display_name", "channel", "integral_family", "integral_chart", "lines", "top_mask", "needed_5line_blocks", "words", "disposition", "labels",
            "additional_labels", "values", "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5", "producer_checks"]
    for g in r.get("graphs", []):
        for k in need:
            if k not in g: f.append("%s lacks %s" % (g.get("display_name"), k))
        try:
            if list(g["values"]) != CHARTS or list(g["eps1_beyond_science_orders"]) != CHARTS or list(g["vanishing_orders_m8_to_m5"]) != CHARTS:
                f.append("%s chart names" % g["display_name"])
            for ch in CHARTS:
                if list(g["values"][ch]) != SCI: f.append("%s %s science orders" % (g["display_name"], ch))
                if list(g["vanishing_orders_m8_to_m5"][ch]) != VAN: f.append("%s %s vanishing orders" % (g["display_name"], ch))
                e1 = g["eps1_beyond_science_orders"][ch]
                if not isinstance(e1, dict) or "re" not in e1: f.append("%s %s eps^1 missing" % (g["display_name"], ch))
        except Exception as e:
            f.append("%s structure: %r" % (g.get("display_name"), e))
    return f


def c_identity(x):
    f = []
    r, idt, cat = x.json("results.json"), x.json("identity.json"), x.json("catalogue_entries.json")
    gs = r["graphs"]
    if [g["display_name"] for g in gs] != ORDER: f.append("graph list differs from the 16 targets")
    ks = [key(g) for g in gs]
    if len(set(ks)) != len(ks) or len(ks) != 16: f.append("keys not 16 unique")
    if sorted(ks) != sorted(VALUE_DIGESTS): f.append("keys differ from pinned keys")
    cells = {}
    for g in gs:
        cells[g["key"]["cell"]] = cells.get(g["key"]["cell"], 0) + 1
        if g["channel"] != g["key"]["cell"].split("-")[0]: f.append("channel of " + g["display_name"])
        if g["integral_family"] != "M0d83a1568c" or g["integral_chart"] not in ("FamBeam", "FamBeamHeavy"): f.append("family/chart of " + g["display_name"])
        if g["disposition"] != "release-with-label": f.append("disposition of " + g["display_name"])
        if (g["display_name"] in QQ) != (g["key"]["cell"] == "qqbar-two_loop_born-0"): f.append("cell of " + g["display_name"])
    if cells != {"qqbar-two_loop_born-0": 2, "gg-two_loop_born-0": 14} or r.get("cells") != cells: f.append("cell counts %s" % cells)
    charts = {}
    for g in gs: charts[g["integral_chart"]] = charts.get(g["integral_chart"], 0) + 1
    if charts != {"FamBeam": 8, "FamBeamHeavy": 8}: f.append("chart counts %s" % charts)
    d = r.get("dispositions", {})
    if any(d.get(n) != "release-with-label" for n in ORDER) or len(d) != 17 or not str(d.get("masters_m0d83_crossed_5line_v2_hp.json", "")).startswith("withhold"):
        f.append("dispositions")
    mb = r.get("master_bank", {})
    if mb.get("sha256") != BANK_SHA256 or not mb.get("disposition", "").startswith("withheld above eps^+3"): f.append("master file disposition")
    ig = idt.get("graphs", [])
    if [(i["stable_id"] + "|" + i["cell"], i["display_name"]) for i in ig] != [(key(g), g["display_name"]) for g in gs]: f.append("identity graphs differ")
    for i, g in zip(ig, gs):
        if i.get("status_at_base_revision") != "not_started": f.append("status of " + i["display_name"])
        if (i["lines"], i["top_mask"], i["needed_5line_blocks"], i["integral_chart"]) != (g["lines"], g["top_mask"], g["needed_5line_blocks"], g["integral_chart"]):
            f.append("identity topology of " + i["display_name"])
    if idt.get("new_graph_count") != 16 or idt.get("base_revision") != BASE: f.append("identity count/base")
    if idt.get("dashboard_counts") != COUNTS: f.append("dashboard counts differ")
    b, a = COUNTS["before"], COUNTS["after"]
    if (b["total_complete"], a["total_complete"], a["total_graphs"]) != (2491, 2507, 4482): f.append("public two-loop recount")
    if a["gg-two_loop_born-0"][0] - b["gg-two_loop_born-0"][0] != 14 or a["qqbar-two_loop_born-0"][0] - b["qqbar-two_loop_born-0"][0] != 2: f.append("per-cell move")
    snap = idt.get("dashboard_snapshot_total_complete")
    pend = idt.get("pending_moves_of_previous_packages", [])
    if snap is None or snap + sum(p["graphs"] for p in pend) != b["total_complete"]: f.append("snapshot + pending != baseline")
    if [p["package"] for p in pend] != PENDING or any(p.get("overlap_with_this_package") != 0 for p in pend): f.append("pending packages")
    fc = idt.get("family_census", {})
    if (fc.get("public_before_this_package"), fc.get("public_after"), fc.get("dashboard_n_l0_graphs_of_family"), fc.get("open_after"), fc.get("this_package")) != (101, 117, 164, 47, 16):
        f.append("family census")
    if r.get("family_census") != fc: f.append("family census differs between results and identity")
    pk = idt.get("previously_published_family_keys", {})
    if pk.get("keys") != PREV_KEYS or pk.get("graphs") != len(PREV_KEYS): f.append("previously published keys differ")
    if {tuple(k) for k in pk.get("keys", [])} & {tuple(k.split("|")) for k in ks}: f.append("graph-ID overlap with published keys")
    mv = cat.get("dashboard_moves", {})
    if [m["stable_id"] + "|" + m["cell"] for m in mv.get("graphs", [])] != ks: f.append("catalogue moves differ")
    if any(m.get("to") != "complete (release with label)" or m.get("from") != "not_started" for m in mv.get("graphs", [])): f.append("catalogue move target")
    if mv.get("applies_after") != PENDING or mv.get("new_graph_count") != 16: f.append("catalogue applies_after")
    if mv.get("public_two_loop") != {"complete_before": 2491, "complete_after": 2507, "total": 4482}: f.append("catalogue public count")
    if mv.get("family_M0d83a1568c", {}).get("public_after") != 117: f.append("catalogue family count")
    dm = r.get("dashboard_move", {})
    if dm.get("public_two_loop") != "2,491 -> 2,507 / 4,482 (55.6% -> 55.9%)" or dm.get("family_M0d83a1568c") != "101 -> 117 / 164 public (47 open)": f.append("results dashboard move")
    if round(100 * 2507 / 4482, 1) != 55.9 or round(100 * 2491 / 4482, 1) != 55.6: f.append("percentages")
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
    for k, v in (("failed_or_unmet_first", UNMET), ("review_failed_or_unmet_first", REVIEW_FAILED), ("addendum_failed_or_unmet_first", ADDENDUM_FAILED),
                 ("numerator_check_failed_or_unmet_first", NUMERATOR_FAILED), ("producer_failed_or_unmet_first", PRODUCER_FAILED), ("producer_results_failed_or_unmet_first", ["none"])):
        if r.get(k) != v: f.append("results " + k)
    if list(r)[:3] != ["schema", "package", "failed_or_unmet_first"]: f.append("results: failed_or_unmet_first not first")
    if idt.get("failed_or_unmet_first") != UNMET or cat.get("failed_or_unmet_first") != UNMET: f.append("identity/catalogue failed_or_unmet_first")
    for s in STANDING + [a for v in ADD.values() for a in v] + UNMET + REVIEW_FAILED + ADDENDUM_FAILED + NUMERATOR_FAILED + PRODUCER_FAILED:
        if s not in rd: f.append("README lacks: " + s[:60])
    heads = [l for l in rd.splitlines() if l.startswith("## ")]
    if not heads or heads[0] != "## failed_or_unmet_first": f.append("README: failed_or_unmet_first is not the first section")
    if "Claude Opus 5.5" not in rd or "GPT 6.3 Astra" not in rd: f.append("README credits")
    cr = r.get("credits", {})
    if (r.get("producer_model"), r.get("reviewer_model"), r.get("release_steward_model")) != ("Claude Opus 5.5", "GPT 6.3 Astra", "Claude Opus 5.5"): f.append("model credits")
    if cr.get("producer") != "Claude Opus 5.5" or cr.get("release_packaging") != "Claude Opus 5.5" or cr.get("independent_cross_model_certification") != "GPT 6.3 Astra" or cr.get("uv_simple_pole_addendum") != "GPT 6.3 Astra" or not str(cr.get("clean_room_numerator_verification", "")).startswith("GPT 6.3 Astra"):
        f.append("credits")
    if r.get("verdict") != VERDICT or r.get("release_authorization") != AUTH: f.append("verdict/authorization")
    lb = cat.get("labels", {})
    if lb.get("verdict") != VERDICT or lb.get("release_authorization") != AUTH or lb.get("standing_labels") != STANDING or lb.get("additional_labels_by_graph") != ADD: f.append("catalogue labels")
    if cat.get("disclosed_labels") != [STANDING[4], STANDING[5], STANDING[9]]: f.append("catalogue disclosed labels")
    if r.get("master_bank", {}).get("label") != STANDING[4]: f.append("master file label")
    if "WITHHELD" not in STANDING[4] or "16/16 exact and 32/32 modular" not in STANDING[5]: f.append("pinned labels lost their content")
    return f


def c_findings(x):
    f = []
    F = x.json("results.json").get("findings", {})
    want = ["a_inventory_scope_and_closure", "b_master_bank_withheld_above_plus3", "c_independent_algebra_and_exporter", "d_160_digit_audit_and_numerical_zeros",
            "e_uv_simple_pole_allow_list", "f_negative_controls", "g_repository_overlap_audit", "h_review_process_and_resources"]
    if list(F) != want: return ["findings keys %s" % list(F)]
    a, b, c, d, e, g, h = (F[k] for k in want[:5] + want[6:])
    if (a["targets"], a["released"], a["withheld"], a["family_public_before"], a["family_public_after"], a["family_graphs"], a["family_open_after"], a["five_line_master_batch_graphs_public_after"]) != (16, 16, 0, 101, 117, 164, 47, 99):
        f.append("finding (a)")
    if b["certified_orders"] != [-4, 3] or b["systems"] != 8 or b["max_extended_ratio"] != "1.3051" or b["all_orders_minus4_to_plus3_total_over"] != 0 or len(b["extended_over_allowance"]) != 3:
        f.append("finding (b)")
    if max(Dm(t[3]) for t in b["extended_over_allowance"]).quantize(Dm("0.0001")) != Dm("1.3051"): f.append("finding (b) ratio")
    if c["graph_checks"] != 32 or c["mismatches"] != 0 or c["structural_null_colour_pivot_0"] != SEVEN or c["carrying_pivot_detected"] != 16: f.append("finding (c)")
    cr = c.get("clean_room_numerators", {})
    if sorted(cr) != ["D3710", "D3720", "D605"] or any((v["exact"], v["modular"], v["dimensions"]) != (16, 32, [4, 5, 6, 7]) for v in cr.values()) or cr.get("D3720", {}).get("active_colour_pivots") != [1]:
        f.append("finding (c) clean-room numerators")
    if (d["numerical_zero_over_half_ulp"], d["nonzero_over_half_ulp"], d["worst_zero_ratio"]) != (3, 0, "0.0121"): f.append("finding (d)")
    if [(t["candidate"], t["published"]) for t in e["entries"]] != [(t["candidate"], t["published"]) for t in ALLOW]: f.append("finding (e)")
    if (g["signed_matches_allow_listed"], g["unexplained"], g["unsigned"], g["metadata_references_benchmarks"], g["value_bearing_records"], g["key_collisions"]) != (32, 0, 0, 78, 0, 0):
        f.append("finding (g)")
    if h["review_remote_runs"] != 0 or h["addendum_remote_submissions"] != 0 or h["cost_chf"] != 0: f.append("finding (h)")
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


RE46 = re.compile(r"^-?[1-9]\.[0-9]{45}e[+-][0-9]+$")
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
                    a, u = Dm(v["abs"]), Dm(v["u_abs"])
                    if a < 0 or a > u: f.append("%s %s eps^%s does not vanish within u_abs" % (g["display_name"], ch, o))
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
    """eps^-4..eps^1 of chart ch from exp|mu=mt: returns {order: (value, tolerance)}."""
    a = A_CHART[ch]; S = g["values"]["exp|mu=mt"]; E1 = g["eps1_beyond_science_orders"]["exp|mu=mt"]; V = g["vanishing_orders_m8_to_m5"]["exp|mu=mt"]
    src = {int(o): (Dm(S[o][comp]), Dm(S[o]["u_abs"])) for o in SCI}; src[1] = (Dm(E1[comp]), Dm(E1["u_abs"]))
    out = {}
    for n in range(-4, 2):
        val = Dm(0); tol = Dm(0)
        for j in range(-4, n + 1):
            cf = a ** (n - j) / math.factorial(n - j)
            val += src[j][0] * cf; tol += src[j][1] * abs(cf)
        for vo in VAN:
            cf = a ** (n - int(vo)) / math.factorial(n - int(vo))
            tol += (Dm(V[vo]["abs"]) + Dm(V[vo]["u_abs"])) * abs(cf)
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


def c_allow(x):
    f = []
    r = x.json("results.json")
    G = {g["display_name"]: g for g in r["graphs"]}
    rec = r.get("uv_simple_pole_allow_list", [])
    if len(rec) != 2 or len(ALLOW) != 2: return ["allow-list must have exactly 2 entries"]
    for a, b in zip(ALLOW, rec):
        for k in ("candidate", "candidate_stable_id", "published", "published_stable_id", "published_file", "published_file_sha256", "order", "component", "charts", "value", "exact_angular_trace", "printed_occurrences_in_published_file", "maximum_component_pairs"):
            if b.get(k) != a[k]: f.append("allow-list %s/%s field %s differs" % (a["candidate"], a["published"], k))
        if (a["order"], a["component"], a["charts"]) != (-1, "re", CHARTS): f.append("allow-list scope widened")
        g = G.get(a["candidate"])
        if g is None or g["key"]["stable_id"] != a["candidate_stable_id"]: f.append("allow-list candidate missing"); continue
        if any(g["values"][c]["-1"]["re"] != a["value"] for c in CHARTS): f.append("%s Re(eps^-1) differs from the allow-listed value" % a["candidate"])
        if any(not g["values"][c][o]["numerical_zero"] for c in CHARTS for o in ("-4", "-3", "-2")): f.append("%s higher poles are not numerical zeros" % a["candidate"])
        num, den = (int(t) for t in b.get("exact_angular_trace", "0/1").split("/"))
        pole = K_D * (-(Dm(num) / Dm(den)) / 2)
        if abs(pole - Dm(a["value"])) > Dm("5e-53"): f.append("%s residue -K T/2 does not reproduce the printed value" % a["candidate"])
        for c in CHARTS:
            fp = b.get("finite_parts_differ", {}).get(c, {})
            if fp.get("this_package_re_eps0") != g["values"][c]["0"]["re"] or fp.get("this_package_re_eps0") == fp.get("published_re_eps0"): f.append("%s finite part record" % a["candidate"])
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
    K = 2 / ((16 * mpmath.pi ** 2) ** 2 * mt ** 2)
    for a in ALLOW:
        n, d = (int(t) for t in a["exact_angular_trace"].split("/"))
        p = -K * mpmath.mpf(n) / d / 2
        if abs(p - mpmath.mpf(a["value"])) > mpmath.mpf("5e-53"): f.append("mpmath residue " + a["candidate"])
    G = {g["display_name"]: g for g in x.json("results.json")["graphs"]}
    for nme in ("D605", "D3720", "D3236"):
        g = G[nme]
        for ch in ("raw|mu=mt", "exp|mu2=1"):
            a = {"raw|mu=mt": -2 * mpmath.euler, "exp|mu2=1": 2 * mpmath.log(1 / mt ** 2)}[ch]
            for nn in (-1, 0):
                v = sum(mpmath.mpf(g["values"]["exp|mu=mt"][str(j)]["re"]) * a ** (nn - j) / mpmath.factorial(nn - j) for j in range(-4, nn + 1))
                tol = sum(mpmath.mpf(g["values"]["exp|mu=mt"][str(j)]["u_abs"]) * abs(a) ** (nn - j) / mpmath.factorial(nn - j) for j in range(-4, nn + 1))
                if abs(v - mpmath.mpf(g["values"][ch][str(nn)]["re"])) > tol + mpmath.mpf(g["values"][ch][str(nn)]["u_abs"]) + mpmath.mpf("1e-90"): f.append("mpmath transport %s %s %d" % (nme, ch, nn))
    print("mpmath: available %s; gamma_E, pi, L, both residues and 12 transports cross-checked at 70 digits: %s" % (mpmath.__version__, "ok" if not f else "FAIL"))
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
                    if (cmp_[0], cmp_[2], cmp_[3]) == (a["candidate"], str(a["order"]), a["component"]) and rel == a["published_file"] and t == sig(a["value"]) and raw.startswith("-") == a["value"].startswith("-"):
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
            try:
                pj = json.loads(b)
                hit = [g.get("display_name") for g in pj.get("graphs", []) if all(g.get("values", {}).get(c, {}).get("-1", {}).get("re") == a["value"] for c in CHARTS)]
            except Exception:
                hit = []
            if n and hit != [a["published"]]:
                f.append("allow-listed value of %s is not carried by the published %s entry (found %s)" % (a["candidate"], a["published"], hit))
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
    if (iz.get("signed_matches_allow_listed"), iz.get("unexplained_matches_above_16_digits"), iz.get("unsigned_matches_above_16_digits"), iz.get("allow_list_entries")) != (32, 0, 0, 2):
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
    _p("\\bV", "1\\b"), _p("\\bC", "19\\b"), _p("\\bD2", "V2\\b"), _p("(?i)g1", "_\\w+"), _p("(?i)set", "prec"), _p("(?<![A-Za-z0-9_])(?:P|W|PROD|OU", "T|AS", "TRA)/"),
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
reg("bank_pin_altered", "withheld master file pin changed in manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_masters", "1" * 64)))
reg("addendum_pin_dropped", "ultraviolet simple-pole addendum pin removed from manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].pop("review_addendum")))
reg("numerator_record_pin_dropped", "clean-room numerator record pin removed", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].pop("numerator_check_record")))
reg("content_pin_altered", "content pin of the producer results changed", lambda F: edit(F, "manifest.json", lambda m: m["inputs_content_sha256"].__setitem__("producer_results", "2" * 64)))
reg("base_revision_altered", "manifest.json base revision changed", lambda F: edit(F, "manifest.json", lambda m: m.__setitem__("base_revision", "0" * 40)))
reg("record_digest_altered", "one producer record digest changed", lambda F: edit(F, "manifest.json", lambda m: m["producer_record_sha256"].__setitem__(sorted(m["producer_record_sha256"])[0], "3" * 64)))
reg("value_tamper", "last digit of D605 exp|mu=mt eps^0 Re changed, MANIFEST re-pinned, value digests not",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D605")["values"]["exp|mu=mt"]["0"].__setitem__("re", bump(gr(r, "D605")["values"]["exp|mu=mt"]["0"]["re"]))))
reg("value_tamper_resigned", "last digit of D3236 raw|mu2=1 eps^-1 Im changed, every package digest re-pinned",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D3236")["values"]["raw|mu2=1"]["-1"].__setitem__("im", bump(gr(r, "D3236")["values"]["raw|mu2=1"]["-1"]["im"])), True))
reg("eps1_value_tamper", "last digit of D1536 eps^1 Re changed, digests re-pinned",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1536")["eps1_beyond_science_orders"]["exp|mu2=1"].__setitem__("re", bump(gr(r, "D1536")["eps1_beyond_science_orders"]["exp|mu2=1"]["re"])), True))
reg("vanishing_value_tamper", "D2944 eps^-6 |value| changed within u_abs, digests re-pinned",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D2944")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-6"].__setitem__("abs", "1.000e-110"), True))
reg("value_digest_dropped", "one graph value digest removed from manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["graph_values_sha256"].pop(sorted(m["graph_values_sha256"])[0])))
reg("u_abs_minus_1ulp", "printed u_abs of D605 raw|mu=mt eps^0 lowered by one unit in the last place",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D605")["values"]["raw|mu=mt"]["0"].__setitem__("u_abs", "6.45e-51" if gr(r, "D605")["values"]["raw|mu=mt"]["0"]["u_abs"] == "6.46e-51" else format(Dm(gr(r, "D605")["values"]["raw|mu=mt"]["0"]["u_abs"]) * Dm("0.99"), ".2e")), True))
reg("u_abs_35d_raised", "u_abs_35d of D3707 exp|mu=mt eps^-1 raised above its printed u_abs",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D3707")["values"]["exp|mu=mt"]["-1"].__setitem__("u_abs_35d", format(Dm(gr(r, "D3707")["values"]["exp|mu=mt"]["-1"]["u_abs"]) * 2, ".34e")), True))
reg("allowance_part_inflated", "one allowance part of D588 inflated beyond u_abs_35d",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D588")["values"]["exp|mu=mt"]["0"]["parts"].__setitem__("route_AB", format(Dm(gr(r, "D588")["values"]["exp|mu=mt"]["0"]["u_abs_35d"]) * 3, ".3e")), True))
reg("u_rel_altered", "u_rel of D1400 raw|mu2=1 eps^-1 changed by 10%",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1400")["values"]["raw|mu2=1"]["-1"].__setitem__("u_rel", format(Dm(gr(r, "D1400")["values"]["raw|mu2=1"]["-1"]["u_rel"]) * Dm("1.1"), ".3e")), True))
reg("u_rel_on_zero", "u_rel set on a numerical zero", lambda F: edit(F, "results.json", lambda r: first_zero(r).__setitem__("u_rel", "1.000e-3"), True))
reg("format_short", "D1369 Re printed with 30 digits",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1369")["values"]["exp|mu=mt"]["0"].__setitem__("re", format(Dm(gr(r, "D1369")["values"]["exp|mu=mt"]["0"]["re"]), ".29e")), True))
reg("parts_missing", "parts removed from one D1543 entry", lambda F: edit(F, "results.json", lambda r: gr(r, "D1543")["values"]["raw|mu=mt"]["-2"].pop("parts"), True))
reg("zero_floor_breach", "a numerical zero moved to twice its allowance",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("re", format(2 * Dm(e["u_abs_35d"]), ".45e")))(first_zero(r)), True))
reg("zero_flag_flip", "numerical_zero flag cleared on a numerical zero", lambda F: edit(F, "results.json", lambda r: first_zero(r).__setitem__("numerical_zero", False), True))
reg("zero_flag_set", "numerical_zero flag set on the nonzero D3019 exp|mu=mt eps^0 entry", lambda F: edit(F, "results.json", lambda r: gr(r, "D3019")["values"]["exp|mu=mt"]["0"].__setitem__("numerical_zero", True), True))
reg("eps_m5_breach", "D3273 eps^-5 |value| set to three times its allowance",
    lambda F: edit(F, "results.json", lambda r: (lambda v: v.__setitem__("abs", format(3 * Dm(v["u_abs"]), ".3e")))(gr(r, "D3273")["vanishing_orders_m8_to_m5"]["exp|mu=mt"]["-5"]), True))
reg("eps_m8_negative", "D1566 eps^-8 |value| made negative", lambda F: edit(F, "results.json", lambda r: gr(r, "D1566")["vanishing_orders_m8_to_m5"]["raw|mu2=1"]["-8"].__setitem__("abs", "-1.000e-120"), True))
reg("chart_transport_break", "D1369 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned", lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D1369")["values"]["exp|mu2=1"]["0"], "im", 50), True))
reg("leading_pole_transport_break", "D3707 raw|mu=mt eps^-2 Re shifted by 50 u_abs", lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D3707")["values"]["raw|mu=mt"]["-2"], "re", 50), True))
reg("eps1_transport_break", "D3728 raw|mu2=1 eps^1 Re shifted by 50 u_abs", lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D3728")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50), True))
reg("science_order_missing", "eps^-4 removed from one chart of D1552", lambda F: edit(F, "results.json", lambda r: gr(r, "D1552")["values"]["raw|mu=mt"].pop("-4"), True))
reg("eps1_dropped", "D3236 auxiliary eps^1 set to null", lambda F: edit(F, "results.json", lambda r: gr(r, "D3236")["eps1_beyond_science_orders"].__setitem__("raw|mu=mt", None), True))
reg("chart_renamed", "D605 chart exp|mu2=1 renamed to a producer-internal style", lambda F: edit(F, "results.json", lambda r: gr(r, "D605")["values"].__setitem__("exp|mu=1", gr(r, "D605")["values"].pop("exp|mu2=1")), True))
reg("mt_altered", "results.json m_t_GeV_exact changed", lambda F: edit(F, "results.json", lambda r: r.__setitem__("m_t_GeV_exact", "1733/10")))
reg("missing_graph", "last graph removed", lambda F: edit(F, "results.json", lambda r: r["graphs"].pop(), True))
reg("duplicate_graph", "last graph replaced by a copy of the first", lambda F: edit(F, "results.json", lambda r: r["graphs"].__setitem__(-1, copy.deepcopy(r["graphs"][0])), True))
reg("cell_swap", "D588 relabelled as gg", lambda F: edit(F, "results.json", lambda r: gr(r, "D588")["key"].__setitem__("cell", "gg-two_loop_born-0"), True))
reg("stable_id_altered", "D3710 stable id changed", lambda F: edit(F, "results.json", lambda r: gr(r, "D3710")["key"].__setitem__("stable_id", "0" * 32), True))
reg("chart_altered", "D588 integral chart renamed to FamHeavy", lambda F: edit(F, "results.json", lambda r: gr(r, "D588").__setitem__("integral_chart", "FamHeavy")))
reg("top_lines_altered", "D3720 top given 6 lines in identity.json", lambda F: edit(F, "identity.json", lambda r: [g for g in r["graphs"] if g["display_name"] == "D3720"][0].__setitem__("lines", 6)))
reg("disposition_withhold", "D1552 disposition changed to withhold", lambda F: edit(F, "results.json", lambda r: gr(r, "D1552").__setitem__("disposition", "withhold")))
reg("bank_released", "master file disposition changed to release", lambda F: edit(F, "results.json", lambda r: r["master_bank"].__setitem__("disposition", "release-with-label")))
reg("recount_altered", "identity.json post-release total changed to 2,506", lambda F: edit(F, "identity.json", lambda r: r["dashboard_counts"]["after"].__setitem__("total_complete", 2506)))
reg("pending_package_dropped", "FamHeavy pending move removed from identity.json", lambda F: edit(F, "identity.json", lambda r: r["pending_moves_of_previous_packages"].pop(5)))
reg("family_census_altered", "identity.json family open count changed to 46", lambda F: edit(F, "identity.json", lambda r: r["family_census"].__setitem__("open_after", 46)))
reg("status_not_open", "identity.json lists D3236 as complete at the base revision", lambda F: edit(F, "identity.json", lambda r: r["graphs"][-1].__setitem__("status_at_base_revision", "complete")))
reg("catalogue_move_missing", "one catalogue dashboard move removed", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["graphs"].pop()))
reg("catalogue_move_target", "catalogue move of D3273 targets partial", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["graphs"][13].__setitem__("to", "partial")))
reg("graph_id_overlap", "a D3728 key added to the previously published M0d83a1568c keys", lambda F: edit(F, "identity.json", lambda r: r["previously_published_family_keys"]["keys"].append([gr(json.loads(F["results.json"]), "D3728")["key"]["stable_id"], "gg-two_loop_born-0"])))
reg("standing_label_dropped", "tenth standing label removed from results.json", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].pop()))
reg("bank_label_weakened", "master file label changed from WITHHELD to released", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(4, r["standing_labels"][4].replace("WITHHELD", "released"))))
reg("exporter_label_weakened", "clean-room numerator counts removed from the exporter label", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(5, r["standing_labels"][5].replace("16/16 exact and 32/32 modular", "all"))))
reg("graph_label_dropped", "D1400 drops its first standing label", lambda F: edit(F, "results.json", lambda r: gr(r, "D1400")["labels"].pop(0)))
reg("uv_label_dropped", "D3720 drops its ultraviolet simple-pole label", lambda F: edit(F, "results.json", lambda r: gr(r, "D3720")["additional_labels"].pop(1)))
reg("pivot_label_dropped", "D2944 drops its structural-null label", lambda F: edit(F, "results.json", lambda r: gr(r, "D2944")["additional_labels"].pop(0)))
reg("readme_bank_label_missing", "master file label removed from README.md", lambda F: edit_text(F, STANDING[4], "master file released"))
reg("readme_failed_section_moved", "failed_or_unmet_first section moved after the credits section",
    lambda F: (F.__setitem__("README.md", F["README.md"].decode().replace("## failed_or_unmet_first", "## failed_section", 1).replace("## Credits and authorization", "## Credits and authorization\n\n## failed_or_unmet_first", 1).encode()), resign(F)))
reg("readme_unmet_missing", "the release steward's 102 / 102 caveat removed from README.md", lambda F: edit_text(F, UNMET[0], "closed"))
reg("readme_review_failed_missing", "first certification failed_or_unmet_first item removed from README.md", lambda F: edit_text(F, REVIEW_FAILED[0], "-"))
reg("readme_addendum_failed_missing", "addendum imaginary-part item removed from README.md", lambda F: edit_text(F, ADDENDUM_FAILED[0], "-"))
reg("readme_producer_failed_missing", "producer bug-fix disclosure removed from README.md", lambda F: edit_text(F, PRODUCER_FAILED[1], "-"))
reg("readme_credit_missing", "independent reviewer credit removed from README.md", lambda F: (F.__setitem__("README.md", F["README.md"].replace(b"GPT 6.3 Astra", b"a reviewer")), resign(F)))
reg("reviewer_credit_changed", "reviewer model changed in results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("reviewer_model", "Claude Opus 5.5")))
reg("producer_credit_changed", "producer credit changed in results.json", lambda F: edit(F, "results.json", lambda r: r["credits"].__setitem__("producer", "GPT 6.3 Astra")))
reg("verdict_changed", "verdict changed to plain release", lambda F: edit(F, "results.json", lambda r: r.__setitem__("verdict", "16/16 release")))
reg("authorization_altered", "release authorization drops the master-file withholding", lambda F: edit(F, "results.json", lambda r: r.__setitem__("release_authorization", r["release_authorization"].split(" Graph-only")[0])))
reg("top_failed_reordered", "top-level failed_or_unmet_first reversed", lambda F: edit(F, "results.json", lambda r: r["failed_or_unmet_first"].reverse()))
reg("failed_not_first", "results.json failed_or_unmet_first moved to the end", lambda F: edit(F, "results.json", lambda r: r.__setitem__("failed_or_unmet_first", r.pop("failed_or_unmet_first"))))
reg("catalogue_failed_altered", "catalogue failed_or_unmet_first truncated", lambda F: edit(F, "catalogue_entries.json", lambda r: r["failed_or_unmet_first"].pop()))
reg("review_failed_dropped", "certification failed_or_unmet_first item removed from results.json", lambda F: edit(F, "results.json", lambda r: r["review_failed_or_unmet_first"].pop()))
reg("numerator_failed_dropped", "clean-room numerator failed_or_unmet_first item removed", lambda F: edit(F, "results.json", lambda r: r["numerator_check_failed_or_unmet_first"].pop()))
reg("bad_schema", "results.json schema version changed", lambda F: edit(F, "results.json", lambda r: r.__setitem__("schema", NAME + "/results/v2")))
reg("finding_dropped", "finding (e) removed", lambda F: edit(F, "results.json", lambda r: r["findings"].pop("e_uv_simple_pole_allow_list")))
reg("finding_ratio_altered", "finding (b) extended ratio changed to 0.9", lambda F: edit(F, "results.json", lambda r: r["findings"]["b_master_bank_withheld_above_plus3"].__setitem__("max_extended_ratio", "0.9")))
reg("finding_clean_room_altered", "finding (c) D3710 modular count changed to 31", lambda F: edit(F, "results.json", lambda r: r["findings"]["c_independent_algebra_and_exporter"]["clean_room_numerators"]["D3710"].__setitem__("modular", 31)))
reg("finding_ulp_altered", "finding (d) claims one nonzero ULP miss", lambda F: edit(F, "results.json", lambda r: r["findings"]["d_160_digit_audit_and_numerical_zeros"].__setitem__("nonzero_over_half_ulp", 1)))
reg("finding_null_pivot_altered", "D1369 added to the structural-null list", lambda F: edit(F, "results.json", lambda r: r["findings"]["c_independent_algebra_and_exporter"]["structural_null_colour_pivot_0"].append("D1369")))
reg("allow_value_tamper", "allow-list value of D3720 changed in results.json", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"][1].__setitem__("value", bump(r["uv_simple_pole_allow_list"][1]["value"]))))
reg("allow_order_widened", "allow-list entry of D3710 moved to order 0", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"][0].__setitem__("order", 0)))
reg("allow_component_widened", "allow-list entry of D3720 widened to the imaginary part", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"][1].__setitem__("component", "im")))
reg("allow_extra_entry", "a third allow-list entry added", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"].append(dict(r["uv_simple_pole_allow_list"][0], candidate="D605"))))
reg("allow_trace_tamper", "exact angular trace of D3720 changed in one digit", lambda F: edit(F, "results.json", lambda r: r["uv_simple_pole_allow_list"][1].__setitem__("exact_angular_trace", "4" + r["uv_simple_pole_allow_list"][1]["exact_angular_trace"][1:])))
reg("pole_value_mismatch", "D3720 Re(eps^-1) changed in one chart, digests re-pinned",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D3720")["values"]["raw|mu2=1"]["-1"].__setitem__("re", bump(gr(r, "D3720")["values"]["raw|mu2=1"]["-1"]["re"])), True))
reg("allow_finite_record_equal", "D3710 finite-part record claims equal finite parts", lambda F: edit(F, "results.json", lambda r: (lambda d: d.__setitem__("published_re_eps0", d["this_package_re_eps0"]))(r["uv_simple_pole_allow_list"][0]["finite_parts_differ"]["exp|mu=mt"])))
reg("overlap_census_altered", "recorded overlap census claims 31 allow-listed matches", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"].__setitem__("signed_matches_allow_listed", 31)))
reg("overlap_unexplained_claimed", "recorded overlap census claims one unexplained match", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"].__setitem__("unexplained_matches_above_16_digits", 1)))
reg("metadata_refs_altered", "recorded metadata references changed to 79", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"]["stable_id_metadata_references"].__setitem__("benchmarks", 79)))
reg("cross_id_copy", "signed copy of a D605 value in a virtual benchmark file", lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % comp_value(F, "D605")).encode()))
reg("cross_id_copy_gzip", "signed copy of a D3236 value in a virtual gzip member", lambda F: vrun("benchmarks/zz-virtual/v.json.gz", gzip.compress(('{"v": "%s"}' % comp_value(F, "D3236", "raw|mu=mt", "-1")).encode())))
reg("cross_id_copy_dashboard", "signed copy of a D1543 value in a virtual dashboard file", lambda F: vrun("dashboard/zz-virtual.json", ('[%s]' % comp_value(F, "D1543", "exp|mu2=1", "0", "im")).encode()))
reg("cross_id_copy_negated", "opposite-sign copy of a D3019 value", lambda F: vrun("benchmarks/zz-virtual/n.json", ('{"v": "%s"}' % (comp_value(F, "D3019")[1:] if comp_value(F, "D3019").startswith("-") else "-" + comp_value(F, "D3019"))).encode()))
reg("cross_id_copy_17_digit_print", "17-significant-digit print of a D1369 component", lambda F: vrun("benchmarks/zz-virtual/p.txt", format(Dm(comp_value(F, "D1369", "raw|mu=mt", "0")), ".16e").encode()))
reg("cross_id_copy_eps1", "signed copy of a D588 eps^1 value", lambda F: vrun("benchmarks/zz-virtual/e.json", gr(json.loads(F["results.json"]), "D588")["eps1_beyond_science_orders"]["raw|mu=mt"]["re"].encode()))
reg("allow_value_wrong_file", "the D3720 pole copied into an unrelated benchmark file", lambda F: vrun("benchmarks/zz-virtual/pole.json", ('{"v": "%s"}' % ALLOW[1]["value"]).encode()))
reg("allow_value_extra_occurrences", "the D3710 pole printed 17 times in its published file",
    lambda F: vrun(ALLOW[0]["published_file"], json.dumps({"graphs": [{"display_name": ALLOW[0]["published"], "values": {c: {"-1": {"re": ALLOW[0]["value"]}} for c in CHARTS}}], "pad": [ALLOW[0]["value"]] * 13}).encode()))
reg("allow_value_other_order", "a D3720 eps^0 value printed in the D3675 published file",
    lambda F: vrun(ALLOW[1]["published_file"], json.dumps({"graphs": [{"display_name": ALLOW[1]["published"], "values": {c: {"-1": {"re": ALLOW[1]["value"]}, "0": {"re": comp_value(F, "D3720", c)}} for c in CHARTS}}]}).encode()))
reg("allow_value_other_graph", "the D3675 pole carried by another published graph name",
    lambda F: vrun(ALLOW[1]["published_file"], json.dumps({"graphs": [{"display_name": "D3999", "values": {c: {"-1": {"re": ALLOW[1]["value"]}} for c in CHARTS}}]}).encode()))
reg("key_collision", "a virtual catalogue moves the D3707 key", lambda F: vrun("benchmarks/zz-virtual/catalogue_entries.json", json.dumps({"dashboard_moves": {"graphs": [dict(gr(json.loads(F["results.json"]), "D3707")["key"])]}}).encode()))
reg("stable_id_value_file", "a new benchmark file names the D1566 stable id", lambda F: vrun("benchmarks/zz-virtual/ids.txt", gr(json.loads(F["results.json"]), "D1566")["key"]["stable_id"].encode()))
reg("gzip_unreadable", "an unreadable gzip member in the tree", lambda F: vrun("benchmarks/zz-virtual/bad.json.gz", b"not gzip"))
reg("coauthor_trailer_leak", "co-author trailer inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + _p("\nCo-", "Authored-By: x\n").encode()), resign(F)))
reg("at_sign_leak", "an at sign inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + ("\ncontact a" "\x40" "b\n").encode()), resign(F)))
reg("local_path_leak", "local filesystem path inserted into results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("/", "home/", "x/y"))))
reg("internal_alias_leak", "internal first-run alias inserted into results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("V", "1/out/red/D3720.json"))))
reg("scheme_abbreviation_leak", "bare upper-case scheme abbreviation inserted into identity.json", lambda F: edit(F, "identity.json", lambda r: r.__setitem__("note", _p("H", "V scheme"))))
reg("url_leak", "URL inserted into catalogue_entries.json", lambda F: edit(F, "catalogue_entries.json", lambda r: r.__setitem__("note", _p("ht", "tps://example.org"))))
reg("forbidden_word_leak", "forbidden internal word inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + _p("\nnat", "ive run\n").encode()), resign(F)))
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
