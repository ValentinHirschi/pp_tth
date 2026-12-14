#!/usr/bin/env python3
"""Offline verifier of benchmarks/meac331a29c-le6-leading-nc-8graphs (Python 3 standard library; optional mpmath cross-check).

usage:
  python3 verify.py                  run every check (writes nothing); exit 0 if all pass
  python3 verify.py --inject all     run every registered negative control; exit 0 only if each one is detected
  python3 verify.py --inject MODE    run one negative control; exit 1 when it is detected (the mutated package fails)
  python3 verify.py --list           list the negative-control modes
  python3 verify.py --write-summary  run checks and controls, then write verification_summary.json (release steward)
An unknown mode exits 2.

Repository guard: when the package sits in a repository checkout (benchmarks/<package>), the guard reads the
value-bearing benchmark result tables of that checkout (results.json and release-table.json under benchmarks/, gzip
members decompressed) and fails only on (a) a graph record carrying numerical values under a (stable_id, cell) key of
this package, or (b) a value of this package printed to more than 16 significant digits in a table that does not cite
this package or the graph's stable id. Stable-id mentions in metadata (provenance records, READMEs, allow-lists,
catalogues, dashboard tables, fixtures) are counted for information only, so later packages and dashboard recounts that
cite this package keep the verifier green.
"""
import copy, decimal, fractions, gzip, hashlib, json, math, os, re, sys
from decimal import Decimal as Dm

NAME = json.loads('"meac331a29c-le6-leading-nc-8graphs"')
BASE = json.loads('"3567e02b17ea7e9151c58244bfdf074c040d8e43"')
ORDER = json.loads('["D656", "D669", "D2732", "D5339", "D5459", "D2745", "D5201", "D5214"]')
ORDERED4 = json.loads('["D5201", "D5214", "D5339", "D5459"]')
KEYS = json.loads('["f34801133a50747983147c5c21f49b40|qqbar-two_loop_born-0", "d98522041b1c1211037df3c8a647f964|qqbar-two_loop_born-0", "ca478a4999ba2ad7f956f79c03a65b7e|gg-two_loop_born-0", "509fad3ccc3271457e7e3e6829814ab6|gg-two_loop_born-0", "bda9a199e69391b920e5495cb5ab6036|gg-two_loop_born-0", "b0e2bbfb8424ab77bf6ec1719477828e|gg-two_loop_born-0", "24aafbbf91b90a713540a72570f17642|gg-two_loop_born-0", "b9de5a575750d3d9e2b029fc3cfe116e|gg-two_loop_born-0"]')
TARGETS = json.loads('{"D656": {"chart": "FamId", "colour_support": "leading N_c^2 support (value is the full SU(3) graph)", "su3": {"colour_factor": "C_F^2", "SU3": "16/9", "N_basis": {"N0": "-1/2", "N1": "0", "N2": "1/4", "Nm1": "0", "Nm2": "1/4"}, "full_to_normalized_N2_coefficient": "9/128"}, "born_projections": "single colour structure"}, "D669": {"chart": "FamHeavy", "colour_support": "leading N_c^2 support (value is the full SU(3) graph)", "su3": {"colour_factor": "C_F^2", "SU3": "16/9", "N_basis": {"N0": "-1/2", "N1": "0", "N2": "1/4", "Nm1": "0", "Nm2": "1/4"}, "full_to_normalized_N2_coefficient": "9/128"}, "born_projections": "single colour structure"}, "D2732": {"chart": "FamId", "colour_support": "leading N_c^3 support (value is the full SU(3) graph)", "su3": {"projections_re_im": [["0", "-32/3"], ["0", "32/3"], ["0", "0"]], "antisymmetric_pair_magnitude": "32/3", "support": ["full", "gauge", "gauge_N-1", "gauge_N1", "gauge_N3"]}, "born_projections": "antisymmetric pair"}, "D5339": {"chart": "FamId", "colour_support": "leading N_c^3 support (value is the full SU(3) graph)", "su3": {"projections_re_im": [["256/27", "0"], ["-32/27", "0"], ["64/9", "0"]], "ordered_pair": ["256/27", "-32/27"], "support": ["full", "gauge", "gauge_N-3", "gauge_N-1", "gauge_N1", "gauge_N3"]}, "born_projections": "ordered pair: leading and second subleading Born projection"}, "D5459": {"chart": "FamId", "colour_support": "leading N_c^3 support (value is the full SU(3) graph)", "su3": {"projections_re_im": [["-32/27", "0"], ["256/27", "0"], ["64/9", "0"]], "ordered_pair": ["-32/27", "256/27"], "support": ["full", "gauge", "gauge_N-3", "gauge_N-1", "gauge_N1", "gauge_N3"]}, "born_projections": "ordered pair: leading and second subleading Born projection"}, "D2745": {"chart": "FamHeavy", "colour_support": "leading N_c^3 support (value is the full SU(3) graph)", "su3": {"projections_re_im": [["0", "-32/3"], ["0", "32/3"], ["0", "0"]], "antisymmetric_pair_magnitude": "32/3", "support": ["full", "gauge", "gauge_N-1", "gauge_N1", "gauge_N3"]}, "born_projections": "antisymmetric pair"}, "D5201": {"chart": "FamHeavy", "colour_support": "leading N_c^3 support (value is the full SU(3) graph)", "su3": {"projections_re_im": [["256/27", "0"], ["-32/27", "0"], ["64/9", "0"]], "ordered_pair": ["256/27", "-32/27"], "support": ["full", "gauge", "gauge_N-3", "gauge_N-1", "gauge_N1", "gauge_N3"]}, "born_projections": "ordered pair: leading and second subleading Born projection"}, "D5214": {"chart": "FamHeavy", "colour_support": "leading N_c^3 support (value is the full SU(3) graph)", "su3": {"projections_re_im": [["-32/27", "0"], ["256/27", "0"], ["64/9", "0"]], "ordered_pair": ["-32/27", "256/27"], "support": ["full", "gauge", "gauge_N-3", "gauge_N-1", "gauge_N1", "gauge_N3"]}, "born_projections": "ordered pair: leading and second subleading Born projection"}}')
STANDING = json.loads('["archived500 only: a single archived 500 GeV event; no other phase-space point.", "Full SU(3) bare unaveraged complex Born interference of each individual graph with leading-colour support, including the factor two, in GeV^-2, with unit couplings (g_s = y_t = 1), four-dimensional external states in the \'t Hooft-Veltman scheme and Feynman gauge; gauge dependent; no cell or amplitude completion. Withhold as isolated leading-power coefficients: the values are full SU(3) Born interferences, not isolated leading-colour coefficients, and the four ordered gg graphs (D5201, D5214, D5339, D5459) also carry a second, subleading Born projection.", "Clean-room polynomial Feynman-rule numerators (GPT 6.3 Astra) verified for all 8 graphs by exact polynomial equality in all eleven denominator variables at D = 4, 5, 6, 7, at archived500 and after exchanging the incoming beams (beam crossing); the unrelated rational on-shell event passed an independent self-check only.", "Graph orders eps^-4..eps^0 plus supplemental eps^+1 for all 8 graphs (every master order it needs is certified; eps^+1 is not a science order); eps^-8..eps^-5 are printed as diagnostic exact-zero checks.", "Master banks NOT SHIPPED (provenance digests only): the producer\'s two 44-master banks of mask 237, FamId (SHA-256 ad61bec2de69f568de6cc6116bfbb9471dffb16df3a7921001173ca38fd63a87) and FamHeavy (SHA-256 b43ac563a1b99d1e4875fdca3864a8516a73e3c52df15d3ecc5d7d8680ae5d95), combined file SHA-256 14e7a38caff14bbbb2b0ae8a8f69c374363997e07504612cd08c31bdd9652f42, are certified eps^-4..eps^+3 by the independent certification (704 certified master coefficients); orders outside eps^-4..eps^+3 are diagnostic only. Worst saved boundary residual 2^-606.99031 < 2^-580 (29 of 60 saved points per chart above 2^-608). The on-shell bubble x tadpole masters are N = 40 aliasing-limited: analytic errors up to 1.906e-107 through eps^+2 and 3.812e-107 at eps^+3, covered by the reported alias uncertainties.", "Use the printed absolute uncertainties u_abs (tenfold alias estimate plus route, master, serialization and arithmetic terms and the half-ULP of the 45-digit print). Treat the high poles (eps^-8..eps^-3) and the imaginary double-pole residual (Im eps^-2) as numerical zero within u_abs; residual digits there carry no physical precision. Input kinematic uncertainty excluded.", "Single numerator exporter: the reductions start from the repository exporter\'s words; built-in exporter controls 8/8 on D656, D669, D2732, D2745, D5201 and D5339, 7/8 on D5214 and D5459 (documented zero-word pivot-0 no-op). The clean-room numerators of the third label are an independent implementation."]')
LABEL_PHRASES = json.loads('[[0, "archived500 only"], [1, "Full SU(3) bare unaveraged complex Born interference"], [1, "including the factor two, in GeV^-2"], [1, "\'t Hooft-Veltman scheme and Feynman gauge"], [1, "gauge dependent; no cell or amplitude completion"], [1, "Withhold as isolated leading-power coefficients"], [1, "second, subleading Born projection"], [2, "D = 4, 5, 6, 7"], [2, "beam crossing"], [2, "independent self-check only"], [3, "supplemental eps^+1"], [3, "diagnostic"], [4, "NOT SHIPPED"], [4, "eps^-4..eps^+3"], [4, "2^-606.99031 < 2^-580"], [4, "1.906e-107"], [4, "3.812e-107"], [4, "diagnostic only"], [4, "704 certified master coefficients"], [5, "imaginary double-pole residual"], [5, "numerical zero within u_abs"], [5, "Input kinematic uncertainty excluded"], [6, "7/8 on D5214 and D5459"]]')
ADD = json.loads('{"D656": ["Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as \'t Hooft-Veltman): D656, qqbar, FamId, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^2 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, \'t Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.", "q qbar colour: C_F^2 = (N^2 - 2 + N^-2)/4, SU(3) value 16/9 in the normalized inventory; the shipped full number includes the octet norm 2, so the N^2 part (coefficient 1/4) is 9/128 of it (bookkeeping from the certification; the value itself stays the full SU(3) graph)."], "D669": ["Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as \'t Hooft-Veltman): D669, qqbar, FamHeavy, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^2 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, \'t Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.", "q qbar colour: C_F^2 = (N^2 - 2 + N^-2)/4, SU(3) value 16/9 in the normalized inventory; the shipped full number includes the octet norm 2, so the N^2 part (coefficient 1/4) is 9/128 of it (bookkeeping from the certification; the value itself stays the full SU(3) graph)."], "D2732": ["Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as \'t Hooft-Veltman): D2732, gg, FamId, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, \'t Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.", "Antisymmetric gg colour pair: SU(3) projections -32/3 i and +32/3 i on the two ordered Born structures and 0 on the third."], "D5339": ["Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as \'t Hooft-Veltman): D5339, gg, FamId, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, \'t Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.", "Ordered gg colour pair: SU(3) projections 256/27 and -32/27 on the two ordered Born structures and 64/9 on the third; the graph has a second, subleading Born projection, so a pure N_c^3 coefficient needs separate Born projections."], "D5459": ["Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as \'t Hooft-Veltman): D5459, gg, FamId, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, \'t Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.", "Ordered gg colour pair: SU(3) projections -32/27 and 256/27 on the two ordered Born structures and 64/9 on the third; the graph has a second, subleading Born projection, so a pure N_c^3 coefficient needs separate Born projections.", "Exporter built-in controls 7/8: the undetected control is the documented zero-word pivot-0 no-op (7/7 effective)."], "D2745": ["Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as \'t Hooft-Veltman): D2745, gg, FamHeavy, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, \'t Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.", "Antisymmetric gg colour pair: SU(3) projections -32/3 i and +32/3 i on the two ordered Born structures and 0 on the third."], "D5201": ["Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as \'t Hooft-Veltman): D5201, gg, FamHeavy, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, \'t Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.", "Ordered gg colour pair: SU(3) projections 256/27 and -32/27 on the two ordered Born structures and 64/9 on the third; the graph has a second, subleading Born projection, so a pure N_c^3 coefficient needs separate Born projections."], "D5214": ["Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as \'t Hooft-Veltman): D5214, gg, FamHeavy, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, \'t Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.", "Ordered gg colour pair: SU(3) projections -32/27 and 256/27 on the two ordered Born structures and 64/9 on the third; the graph has a second, subleading Born projection, so a pure N_c^3 coefficient needs separate Born projections.", "Exporter built-in controls 7/8: the undetected control is the documented zero-word pivot-0 no-op (7/7 effective)."]}')
UNMET = json.loads('["Full SU(3) values, not isolated leading-colour coefficients: the 8 graphs were selected for leading-colour support (q qbar N_c^2, gg N_c^3), but every printed number is the full SU(3) bare Born interference of the individual graph. Withhold them as isolated leading-power coefficients; the four ordered gg graphs (D5201, D5214, D5339, D5459) also carry a second, subleading Born projection (SU(3) weights 256/27 and -32/27).", "Single archived500 event only. The clean-room numerators are verified as exact polynomials at archived500 and after a beam exchange; at an unrelated rational on-shell event only an independent self-check of the two calculations exists.", "Master banks not shipped (provenance digests only), certified eps^-4..eps^+3. The 1e-118 analytic Laurent goal is missed for the on-shell bubble x tadpole masters (N = 40 aliasing: up to 1.906e-107 through eps^+2 and 3.812e-107 at eps^+3), covered by the reported alias uncertainties; the worst saved boundary point 2^-606.99031 (29 of 60 saved points per chart above 2^-608) passes the 2^-580 gate.", "High poles eps^-8..eps^-3 and Im eps^-2 are numerical zeros within u_abs. With independently extracted masters 288 of the 640 printed components (residuals at orders -6..-3 and Im eps^-2) change beyond half a last digit, all within u_abs: residual digits carry no physical precision.", "Exporter: D5214 and D5459 reach 7/8 built-in negative controls (documented zero-word pivot-0 no-op); the other 6 graphs 8/8.", "The independent certification ran at a1db282a; this release\'s own full overlap scan ran at 3567e02b (the dashboard v56 commit; no benchmark file changed in between). The in-package verifier\'s repository guard reads value-bearing benchmark result tables only (results.json, release-table.json and their gzip forms) and counts stable-id mentions in metadata for information only, so later citations of this package keep it green; the full scan of every tracked file was run by the release steward before the commit.", "Count correction: the producer\'s \'not covered\' item (verbatim below) speaks of 54 non-leading open gg Meac331a29c graphs; the independent gg colour inventory gives 60 open gg graphs of the family, 12 with leading N_c^3 support and 48 without, so the non-leading count is 48 (54 is the number of gg graphs of the family still open after this package: the other 6 leading ones plus the 48 non-leading ones).", "Producer process deviations (6 ledger lines reconstructed from GNU time files, early metering wrappers pinned after start, one 0.07 CPU-s import failure recorded post hoc, gg reductions on 38 + 1 primes) are disclosed below; none changes a value."]')
REVIEW_FAILED = json.loads('["The graph values are full SU(3) Born interferences for graphs with leading-colour support. They cannot be used directly as isolated leading-power coefficients. The four ordered gg graphs have a second, subleading Born projection.", "The producer boundary summary covers k=0,1 on two routes. Across all saved points 29 of 60 per chart exceed 2^-608. The worst is 2^-606.99031 and passes the preregistered 2^-580 gate.", "The absolute 1e-118 analytic Laurent goal fails for the on-shell bubble times tadpole at N=40. Errors reach 1.906e-107 through +2 and 3.812e-107 at +3. The reported alias estimates cover them.", "The supplied exports contain only the archived event. A beam exchange gives an exact crossed-event comparison. At an unrelated rational event only the two independent calculations can be compared.", "Half-ULP replay passes for all printed components using the serialized bank. With independently extracted masters, the tiny residuals at orders -6 through -3 and the imaginary part at -2 change beyond half a last digit. All are within u_abs. Do not interpret the residual digits as physical precision.", "Six producer timing records were reconstructed. One 0.07 CPU-s failure was estimated. The gg construction prime allocation was extended as disclosed."]')
PRODUCER_FAILED = json.loads('["G3 ran 2 new mask-223 construction primes (roles 16, 17), not the requested 6-8: the preregistered G3 sub-cap of 800 CPU-s holds two ~298 CPU-s primes plus the 109 CPU-s progress monitor (704 CPU-s used); 16 checkpoints, 32.4% of coefficients stabilized, 0 contradictions", "Ledger incident: the metering wrapper script was rewritten in place (an affinity patch) while 6 metered steps were running, so those steps did not append their ledger lines; the CPU time and RSS of the two bank reconstructions (FamId, FamHeavy) and four exports (D390, D656, D669, D2803) were taken from their GNU time files and appended afterwards with a note; no CPU went unmeasured.", "Early metering wrappers (not the compute processes) were started without CPU affinity before that patch and were pinned afterwards to the run\'s reserved CPU set; every compute process ran pinned.", "One direct 0.07 CPU-s run (an import error in the contraction script) was recorded post hoc in the ledger with a note.", "analytic Laurent calibration <= 1e-118 met for the double-tadpole masters only (5.4228e-119); the on-shell bubble x tadpole masters reach 1.906e-107 at N = 40 (aliasing-limited, Laurent radius 1/2; covered by their alias estimate; same-40-point analytic vs flow 8.4554e-174)", "gg reductions needed 38 + 1 primes: the 36 preregistered construction roles were extended by spare roles 58..63 (fresh, disjoint from all verification roles)", "G0 calibration on the FamHeavy chart (D2803) is limited to 14.91 digits by the binary64 public values (FamId: D390 44.84, D707 44.45 digits)", "G2: the eta-DE of the FULL closure(255) systems was not resolved (64-point eta slice of the top rows did not fit); diagonal (maximal-cut) blocks are characterised. M477c971056 sector 255 has 0 maximal-cut masters. The CPU-h estimate (three families 131.2-1123.5 CPU-h) is a model, not a measurement", "not covered: the other 6 open gg leading N_c^3 Meac331a29c graphs (sectors 238/239, 7-line) and the 54 non-leading open gg Meac331a29c graphs; M0d83a1568c open graphs (8 qqbar N_c^2, 31 gg N_c^3) are outside this slot", "The preregistration record carries an internal path component 3 times (it was hashed before the run\'s word list was applied to it); the run record has 0 such hits. Some census and exporter field names carry the same word; they are tool field names, not labels.", "12 metered steps exited non-zero and were rerun: the census, the preregistration, two calibration steps, the two gg reductions and their two verifications, three steps of the probe of M477c971056 and the preflight overlap scan."]')
PRODUCER_RESULTS_FAILED = json.loads('["analytic Laurent calibration <= 1e-118 met only for the double-tadpole masters (5.4e-119); the on-shell bubble x tadpole masters (Laurent radius 1/2) reach 1.9e-107 at N = 40, i.e. they are N = 40 aliasing-limited (their alias estimate covers the true error; same-40-point analytic vs flow agreement 2.5e-173; pointwise >= 183.5 digits)", "gg reductions (jobs gg-FamId, gg-FamHeavy) needed 38 construction primes + 1 stability prime: the 36 preregistered construction roles were extended by spare roles 58..63 (fresh, disjoint from every verification role); documented deviation", "G0 calibration of the FamHeavy chart (D2803) is limited to 14.91 digits by the binary64 public values; FamId (D390, D707) agree to 44.8 / 44.5 digits with the 35-digit public values"]')
CREDITS = json.loads('{"producer": "Claude Opus 5.5", "release_packaging": "Claude Opus 5.5", "independent_cross_model_certification": "GPT 6.3 Astra", "clean_room_numerator_verification": "GPT 6.3 Astra (all 8 graphs, D = 4..7 polynomial identity including beam crossing)"}')
INPUT_PINS = json.loads('{"producer_results": "3b6b715b8289cf80e094031b15769fee862f832c411e12b15c6153ef1d6ee5c3", "producer_masters_combined": "14e7a38caff14bbbb2b0ae8a8f69c374363997e07504612cd08c31bdd9652f42", "producer_masters_famid": "ad61bec2de69f568de6cc6116bfbb9471dffb16df3a7921001173ca38fd63a87", "producer_masters_famheavy": "b43ac563a1b99d1e4875fdca3864a8516a73e3c52df15d3ecc5d7d8680ae5d95", "producer_milestone": "b772d24ff5a39c1e55f44a322f139d9163a31aa541b507fbd381a92fe881f1cf", "review_milestone": "5306c0eaa7a6a10ac67a139625fc04b6369736f4563263c6e6db1f0bc8bb539d", "colour_inventory_qqbar": "742997254034c220da8818dd05a4f7419980983fb429f3ae7d9894afe3e27603", "colour_inventory_gg": "7ca631463c1a23c8dfa46369d7fb3a0c6c2697e92a7c4ef97f4c935a871c55b0"}')
INPUT_CONTENT_PINS = json.loads('{"producer_results": "d3248fbbd5fce15fe13348ca80ccf6057178f7cc0594fd9b03c3ae5081b38653", "producer_milestone": "52ba00cbf56208a146dd872075510f783289f7f3f6fb40261e05de061f857b64", "review_milestone": "7b8892d0cf048aa4a96420b883f365d87af15f7b8d7b5381fea9131ca6ac3264"}')
VALUE_DIGESTS = json.loads('{"f34801133a50747983147c5c21f49b40|qqbar-two_loop_born-0": "8db3e653bbec02bed98854abdc151e56bd61bdf45eadd03ef75b0db3dd2921ca", "d98522041b1c1211037df3c8a647f964|qqbar-two_loop_born-0": "df9bfb302ff57b411035aeac129286816f8d77248d3fea998e996a82ad288fbe", "ca478a4999ba2ad7f956f79c03a65b7e|gg-two_loop_born-0": "ff1adb9bdfabc1d854ff7d651c7575e3e8209fc812b9598fc3be087499c22b2f", "509fad3ccc3271457e7e3e6829814ab6|gg-two_loop_born-0": "6870af467b46e8d5317d75e8defda90582faed44ec0677b720160da4a5ad4291", "bda9a199e69391b920e5495cb5ab6036|gg-two_loop_born-0": "a05e4a994dc4ab3df267006bb98fd01415a609a8b2954ea8ab81920306324220", "b0e2bbfb8424ab77bf6ec1719477828e|gg-two_loop_born-0": "8641dbd4ca668a0b1e4bfff3960094e599c7b5cb7ef3a7cff07b2617fe3fe521", "24aafbbf91b90a713540a72570f17642|gg-two_loop_born-0": "9e3a585a0f0b18ef90abda53a4c24dd86d68f2869f48959c83a163c355590378", "b9de5a575750d3d9e2b029fc3cfe116e|gg-two_loop_born-0": "e5acca26ddf902c7f233340b2f9d78f3434f9ae5155c85509da3ca7171cd6d74"}')
RECORD_DIGESTS = json.loads('{"f34801133a50747983147c5c21f49b40|qqbar-two_loop_born-0": "c8601d501876771c4312b7c79974abdc89a02298085573dce59850f164819db8", "d98522041b1c1211037df3c8a647f964|qqbar-two_loop_born-0": "f2a09cab58d086951cb990668d717e95bd074190ae7a5f687338120944d2970e", "ca478a4999ba2ad7f956f79c03a65b7e|gg-two_loop_born-0": "44061bb60a587b6134b3d196f6ddc74bd4748e6951469fdd09f080e2d513962c", "509fad3ccc3271457e7e3e6829814ab6|gg-two_loop_born-0": "63339ed4a2bd88d106561bde49520cc3ff3fdece2a4349bf1e2f3215eae553d7", "bda9a199e69391b920e5495cb5ab6036|gg-two_loop_born-0": "72dc79ec2ffd61649b8805482bf61069967bc4375d2d9561759c4ab57440ddf5", "b0e2bbfb8424ab77bf6ec1719477828e|gg-two_loop_born-0": "cd548d0d44038e2bb052cfef14779619b570c402bd6f82d8c4e724f6d4460d63", "24aafbbf91b90a713540a72570f17642|gg-two_loop_born-0": "eb3cec26a0abf418493b18d809e26ca07e815d9e108f000113594b98909cb017", "b9de5a575750d3d9e2b029fc3cfe116e|gg-two_loop_born-0": "79c1fb6f9f7ba864152032dba29f11588573cb583d2017192739674c28fe8131"}')
COUNTS = json.loads('{"before": {"total_complete": 2513, "total_graphs": 4482, "gg-two_loop_born-0": [1597, 3313], "qqbar-two_loop_born-0": [386, 639]}, "after": {"total_complete": 2521, "total_graphs": 4482, "gg-two_loop_born-0": [1603, 3313], "qqbar-two_loop_born-0": [388, 639]}}')
FAMILY = json.loads('{"integral_family": "Meac331a29c", "dashboard_n_l0_graphs_of_family": 62, "public_before_this_package": 0, "this_package": 8, "public_after": 8, "open_after": 54, "per_cell": {"gg-two_loop_born-0": {"graphs": 60, "public_before": 0, "public_after": 6, "open_after": 54}, "qqbar-two_loop_born-0": {"graphs": 2, "public_before": 0, "public_after": 2, "open_after": 0, "percent_public_after": "100.0%"}}, "selection": "the 8 open n_l^0 graphs of Meac331a29c with leading-colour support (q qbar N_c^2, gg N_c^3) on 6-line tops of mask 237 reduced to the 44-master banks of the FamId and FamHeavy charts", "not_covered": "the other 6 open gg graphs with leading N_c^3 support (masks 238 and 239) and the 48 open gg graphs without leading-colour support", "inventory_families": {"q qbar gauge-top-line": 2, "gg two-loop-vertex-top-line": 6}, "note": "both q qbar n_l^0 graphs of Meac331a29c (D656, D669; leading N_c^2 support) are public after this package: 2 / 2 = 100.0%; gg 6 / 60; 8 of the 62 n_l^0 graphs of Meac331a29c are public and 54 remain open"}')
OVERLAP_RECORD = json.loads('{"base_revision": "3567e02b17ea7e9151c58244bfdf074c040d8e43", "files_scanned": 6223, "gzip_files": 1682, "signed_matches_above_16_digits": 0, "unsigned_matches_above_16_digits": 0, "unexplained_matches_above_16_digits": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "value_bearing_duplicate_keys": 0, "positive_controls": "4/4"}')
BANK_SHA256 = json.loads('{"producer_masters_combined": "14e7a38caff14bbbb2b0ae8a8f69c374363997e07504612cd08c31bdd9652f42", "producer_masters_famid": "ad61bec2de69f568de6cc6116bfbb9471dffb16df3a7921001173ca38fd63a87", "producer_masters_famheavy": "b43ac563a1b99d1e4875fdca3864a8516a73e3c52df15d3ecc5d7d8680ae5d95"}')
VERDICT = json.loads('"8/8 release-with-label"')
AUTH = json.loads('"AUTHORIZED for public benchmark release by the independent cross-model certification (GPT 6.3 Astra: PASS-WITH-FINDINGS, all 8 graphs release-with-label with the isolated leading-colour coefficient withheld, both 44-master banks certified eps^-4..eps^+3) and its clean-room polynomial Feynman-rule numerator verification of all 8 graphs. Graph-only release: the producer\'s master banks are pinned for provenance and not shipped."')

HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verify.py", "verification_summary.json"]
PINNED5 = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
CHARTS = ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"]
SCI = ["-4", "-3", "-2", "-1", "0"]
VAN = ["-8", "-7", "-6", "-5"]
ALLO = VAN + SCI + ["1"]
PARTS = ["10x_alias", "route_AB", "master_AB", "master_ser", "dec_vs_mp"]
MT = fractions.Fraction(3048725841497293, 17592186044416)
decimal.getcontext().prec = 120


def sha(b): return hashlib.sha256(b).hexdigest()
def canon(o): return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()
def dump(o): return (json.dumps(o, indent=1, ensure_ascii=False) + "\n").encode("utf-8")
def sig(s): return s.lstrip("-").split("e")[0].split("E")[0].replace(".", "").lstrip("0")
def key(g): return g["key"]["stable_id"] + "|" + g["key"]["cell"]
def vdig(g): return sha(canon({"values": g["values"], "eps1_beyond_science_orders": g["eps1_beyond_science_orders"], "vanishing_orders_m8_to_m5": g["vanishing_orders_m8_to_m5"]}))


def pi_dec():
    c = decimal.getcontext(); c.prec += 6
    lasts, t, s, n, na, d, da = 0, Dm(3), Dm(3), 1, 0, 0, 24
    while s != lasts:
        lasts = s; n, na = n + na, na + 8; d, da = d + da, da + 32; t = (t * n) / d; s += t
    c.prec -= 6; return +s


def gamma_dec():
    """Euler's constant by the Brent-McMillan formula (error ~ exp(-4n))."""
    c = decimal.getcontext(); c.prec += 10
    n = 80; ln_n = Dm(n).ln()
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
A_CHART = {"raw|mu=mt": -2 * GAMMA, "exp|mu=mt": Dm(0), "raw|mu2=1": 2 * L_D - 2 * GAMMA, "exp|mu2=1": 2 * L_D}


class Ctx:
    def __init__(self, files, extra=None, control=False):
        self.files = files; self.extra = extra or {}; self.control = control; self._j = {}

    def json(self, name):
        if name not in self._j:
            self._j[name] = json.loads(self.files[name].decode("utf-8"))
        return self._j[name]


def allord(g, ch):
    """every printed order of chart ch: {order: entry} for -8..+1."""
    out = dict(g["vanishing_orders_m8_to_m5"][ch]); out.update(g["values"][ch]); out["1"] = g["eps1_beyond_science_orders"][ch]
    return out


def entries(g):
    for ch in CHARTS:
        for o in SCI:
            yield ch, o, g["values"][ch][o]
        yield ch, "1", g["eps1_beyond_science_orders"][ch]
        for o in VAN:
            yield ch, o, g["vanishing_orders_m8_to_m5"][ch][o]


# ------------------------------------------------------------------ checks
def c_manifest(x):
    f = []
    lines = [l for l in x.files["MANIFEST.sha256"].decode().splitlines() if l.strip()]
    got = {}
    for l in lines:
        h, _, n = l.partition("  ")
        got[n] = h
    names = sorted(FILES)
    if sorted(got) != names: f.append("MANIFEST.sha256 lists %s" % sorted(got))
    for n in names:
        if got.get(n) != sha(x.files[n]): f.append("MANIFEST digest mismatch: " + n)
    m = x.json("manifest.json")
    for n in PINNED5:
        if m.get("files_sha256", {}).get(n) != sha(x.files[n]): f.append("manifest files_sha256 mismatch: " + n)
    if m.get("inputs_sha256") != INPUT_PINS: f.append("input pins differ")
    if m.get("inputs_content_sha256") != INPUT_CONTENT_PINS: f.append("input content pins differ")
    for k, v in BANK_SHA256.items():
        if m.get("inputs_sha256", {}).get(k) != v: f.append("master bank provenance pin %s differs" % k)
    if m.get("base_revision") != BASE: f.append("base revision differs")
    if m.get("graph_values_sha256") != VALUE_DIGESTS: f.append("graph value digests differ from the verifier's pins")
    if m.get("producer_record_sha256") != RECORD_DIGESTS: f.append("producer record digests differ")
    if m.get("schema") != NAME + "/manifest/v1": f.append("manifest schema")
    return f


def c_schema(x):
    f = []
    r = x.json("results.json")
    for n, s_ in (("results.json", "results"), ("identity.json", "identity"), ("catalogue_entries.json", "catalogue-entries")):
        if x.json(n).get("schema") != "%s/%s/v1" % (NAME, s_): f.append("schema " + n)
    need = ["key", "display_name", "channel", "integral_family", "integral_chart", "lines", "top_mask", "colour_support", "su3_colour_projection", "born_projections",
            "disposition", "labels", "additional_labels", "values", "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5", "producer_checks", "clean_room_numerator",
            "independent_review", "exporter_numerator_checks", "reduction_verification"]
    for g in r.get("graphs", []):
        for k in need:
            if k not in g: f.append("%s lacks %s" % (g.get("display_name"), k))
        try:
            for blk in ("values", "vanishing_orders_m8_to_m5", "eps1_beyond_science_orders"):
                if not isinstance(g[blk], dict) or list(g[blk]) != CHARTS: f.append("%s %s chart names" % (g["display_name"], blk))
            for ch in CHARTS:
                if list(g["values"][ch]) != SCI: f.append("%s %s science orders" % (g["display_name"], ch))
                if list(g["vanishing_orders_m8_to_m5"][ch]) != VAN: f.append("%s %s vanishing orders" % (g["display_name"], ch))
                if not isinstance(g["eps1_beyond_science_orders"][ch], dict) or "re" not in g["eps1_beyond_science_orders"][ch]: f.append("%s %s eps^1 missing" % (g["display_name"], ch))
        except Exception as e:
            f.append("%s structure: %r" % (g.get("display_name"), e))
    return f


def c_identity(x):
    f = []
    r, idt, cat = x.json("results.json"), x.json("identity.json"), x.json("catalogue_entries.json")
    gs = r["graphs"]
    if [g["display_name"] for g in gs] != ORDER: f.append("graph list differs from the 8 targets")
    ks = [key(g) for g in gs]
    if len(set(ks)) != len(ks) or len(ks) != 8: f.append("keys not 8 unique")
    if ks != [k for k in KEYS]: f.append("keys differ from pinned keys")
    cells = {}
    for g in gs:
        n = g["display_name"]; t = TARGETS.get(n, {})
        cells[g["key"]["cell"]] = cells.get(g["key"]["cell"], 0) + 1
        if g["channel"] != g["key"]["cell"].split("-")[0]: f.append("channel of " + n)
        if (g["integral_family"], g["integral_chart"], g["lines"], g["top_mask"]) != ("Meac331a29c", t.get("chart"), 6, 237): f.append("family/chart/top of " + n)
        if g["colour_support"] != t.get("colour_support") or g["su3_colour_projection"] != t.get("su3"): f.append("colour of " + n)
        if g["born_projections"] != t.get("born_projections"): f.append("Born projections of " + n)
        if g["disposition"] != "release-with-label": f.append("disposition of " + n)
    if sorted(n for n in ORDER if TARGETS[n]["born_projections"] == "ordered pair: leading and second subleading Born projection") != sorted(ORDERED4) or len(ORDERED4) != 4:
        f.append("ordered gg graphs")
    if cells != {"qqbar-two_loop_born-0": 2, "gg-two_loop_born-0": 6} or r.get("cells") != cells: f.append("cell counts %s" % cells)
    d = r.get("dispositions", {})
    if any(d.get(n) != "release-with-label" for n in ORDER) or len(d) != 9 or not str(d.get("master banks (FamId, FamHeavy)", "")).startswith("not shipped"):
        f.append("dispositions")
    mb = r.get("master_bank", {})
    if mb.get("sha256") != BANK_SHA256 or not mb.get("disposition", "").startswith("not shipped") or mb.get("certified") != [-4, 3] or mb.get("masters_per_chart") != 44:
        f.append("master bank disposition")
    ig = idt.get("graphs", [])
    if [(i["stable_id"] + "|" + i["cell"], i["display_name"]) for i in ig] != [(key(g), g["display_name"]) for g in gs]: f.append("identity graphs differ")
    for i, g in zip(ig, gs):
        if i.get("status_at_base_revision") != "not_started": f.append("status of " + i["display_name"])
        if (i["lines"], i["top_mask"], i["integral_chart"], i["integral_family"]) != (g["lines"], g["top_mask"], g["integral_chart"], g["integral_family"]):
            f.append("identity topology of " + i["display_name"])
    if idt.get("new_graph_count") != 8 or idt.get("base_revision") != BASE: f.append("identity count/base")
    if idt.get("dashboard_counts") != COUNTS: f.append("dashboard counts differ")
    b, a = COUNTS["before"], COUNTS["after"]
    if (b["total_complete"], a["total_complete"], a["total_graphs"]) != (2513, 2521, 4482): f.append("public two-loop recount")
    if a["gg-two_loop_born-0"][0] - b["gg-two_loop_born-0"][0] != 6 or a["qqbar-two_loop_born-0"][0] - b["qqbar-two_loop_born-0"][0] != 2: f.append("per-cell move")
    if (b["gg-two_loop_born-0"], a["gg-two_loop_born-0"], b["qqbar-two_loop_born-0"], a["qqbar-two_loop_born-0"]) != ([1597, 3313], [1603, 3313], [386, 639], [388, 639]): f.append("per-cell counts")
    if idt.get("dashboard_snapshot_total_complete") != b["total_complete"] or idt.get("pending_moves_of_previous_packages") != []: f.append("snapshot baseline / pending moves")
    fc = idt.get("family_census", {})
    if fc != FAMILY or r.get("family_census") != fc: f.append("family census")
    if (fc.get("dashboard_n_l0_graphs_of_family"), fc.get("public_before_this_package"), fc.get("this_package"), fc.get("public_after"), fc.get("open_after")) != (62, 0, 8, 8, 54):
        f.append("family census counts")
    q = fc.get("per_cell", {}).get("qqbar-two_loop_born-0", {})
    if (q.get("graphs"), q.get("public_after"), q.get("open_after"), q.get("percent_public_after")) != (2, 2, 0, "100.0%"): f.append("qqbar closure")
    gq = fc.get("per_cell", {}).get("gg-two_loop_born-0", {})
    if (gq.get("graphs"), gq.get("public_after"), gq.get("open_after")) != (60, 6, 54): f.append("gg family census")
    if idt.get("previously_published_family_keys", {}).get("graphs") != 0: f.append("previously published family keys")
    mv = cat.get("dashboard_moves", {})
    if [m["stable_id"] + "|" + m["cell"] for m in mv.get("graphs", [])] != ks: f.append("catalogue moves differ")
    if any(m.get("to") != "complete (release with label)" or m.get("from") != "not_started" for m in mv.get("graphs", [])): f.append("catalogue move target")
    if mv.get("applies_after") != [] or mv.get("new_graph_count") != 8 or mv.get("integral_family") != "Meac331a29c": f.append("catalogue applies_after")
    if mv.get("public_two_loop") != {"complete_before": 2513, "complete_after": 2521, "total": 4482}: f.append("catalogue public count")
    fm = mv.get("family_Meac331a29c", {})
    if (fm.get("public_before"), fm.get("public_after"), fm.get("total"), fm.get("qqbar_public_after"), fm.get("qqbar_total")) != (0, 8, 62, 2, 2): f.append("catalogue family count")
    dm = r.get("dashboard_move", {})
    if (dm.get("public_two_loop"), dm.get("family_Meac331a29c"), dm.get("qqbar_Meac331a29c")) != ("2,513 -> 2,521 / 4,482 (56.1% -> 56.2%)", "0 -> 8 / 62 public (54 open)", "0 -> 2 / 2 public (100.0%)"):
        f.append("results dashboard move")
    if round(100 * 2521 / 4482, 1) != 56.2 or round(100 * 2513 / 4482, 1) != 56.1: f.append("percentages")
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
    for k, v in (("failed_or_unmet_first", UNMET), ("review_failed_or_unmet_first", REVIEW_FAILED), ("producer_failed_or_unmet_first", PRODUCER_FAILED),
                 ("producer_results_failed_or_unmet_first", PRODUCER_RESULTS_FAILED)):
        if r.get(k) != v: f.append("results " + k)
    if list(r)[:3] != ["schema", "package", "failed_or_unmet_first"]: f.append("results: failed_or_unmet_first not first")
    if idt.get("failed_or_unmet_first") != UNMET or cat.get("failed_or_unmet_first") != UNMET: f.append("identity/catalogue failed_or_unmet_first")
    for s_ in STANDING + [a_ for v in ADD.values() for a_ in v] + UNMET + REVIEW_FAILED + PRODUCER_FAILED + PRODUCER_RESULTS_FAILED:
        if s_ not in rd: f.append("README lacks: " + s_[:60])
    heads = [l for l in rd.splitlines() if l.startswith("## ")]
    if not heads or heads[0] != "## failed_or_unmet_first": f.append("README: failed_or_unmet_first is not the first section")
    if "Claude Opus 5.5" not in rd or "GPT 6.3 Astra" not in rd: f.append("README credits")
    cr = r.get("credits", {})
    if (r.get("producer_model"), r.get("reviewer_model"), r.get("release_steward_model")) != ("Claude Opus 5.5", "GPT 6.3 Astra", "Claude Opus 5.5"): f.append("model credits")
    if cr != CREDITS: f.append("credits")
    if r.get("verdict") != VERDICT or r.get("release_authorization") != AUTH: f.append("verdict/authorization")
    lb = cat.get("labels", {})
    if lb.get("verdict") != VERDICT or lb.get("release_authorization") != AUTH or lb.get("standing_labels") != STANDING or lb.get("additional_labels_by_graph") != ADD or lb.get("credits") != CREDITS:
        f.append("catalogue labels")
    if r.get("master_bank", {}).get("label") != STANDING[4]: f.append("master bank label")
    for i, t in LABEL_PHRASES:
        if t not in STANDING[i] or t not in rd: f.append("label %d lost: %s" % (i, t))
    for n in ORDER:
        req = [s_ for s_ in ADD[n] if s_.startswith("Independent certification required label")]
        if len(req) != 1 or "'t Hooft-Veltman external states" not in req[0] or "Single archived500 event only" not in req[0]: f.append("required label of " + n)
        if (n in ORDERED4) != any("second, subleading Born projection" in s_ for s_ in ADD[n]): f.append("ordered-pair label of " + n)
    return f


def c_findings(x):
    f = []
    F = x.json("results.json").get("findings", {})
    want = ["a_inventory_scope", "b_master_banks", "c_independent_algebra", "d_independent_contraction_and_ulp", "e_clean_room_numerators_and_colour",
            "f_negative_controls", "g_repository_overlap_audit", "h_review_process_and_resources"]
    if list(F) != want: return ["findings keys %s" % list(F)]
    a, b, c, d, e, g, h = (F[k] for k in want[:5] + want[6:])
    if (a["targets"], a["released"], a["withheld"], a["family_public_before"], a["family_public_after"], a["family_graphs"], a["family_open_after"], a["qqbar_family_public_after"], a["qqbar_family_graphs"]) != (8, 8, 0, 0, 8, 62, 54, 2, 2):
        f.append("finding (a)")
    if (b["certified_orders"], b["masters_per_chart"], b["charts"], b["shipped"], b["worst_saved_boundary_log2"], b["boundary_gate_log2"], b["onshell_bubble_tadpole_error_through_plus2"], b["onshell_bubble_tadpole_error_at_plus3"], b["certified_coefficients"]) != (
            [-4, 3], 44, ["FamId", "FamHeavy"], False, "-606.99031", -580, "1.906e-107", "3.812e-107", 704):
        f.append("finding (b)")
    if (c["verdict"], c["mismatches"], c["primes"], c["basis_per_chart"]) != ("PASS", 0, 4, 44): f.append("finding (c)")
    if (d["complex_values"], d["printed_components"], d["zero_flags"], d["half_ulp_replay_serialized_bank"], d["components_changing_beyond_half_ulp_with_independent_masters"], d["all_within_u_abs"]) != (320, 640, 192, "pass", 288, True):
        f.append("finding (d)")
    cr = e.get("clean_room_numerators", {})
    if sorted(cr) != sorted(ORDER) or any((v["dimensions"], v["beam_crossing"], v["polynomial_identity"], v["unrelated_rational_event"]) != ([4, 5, 6, 7], True, True, "independent self-check only") for v in cr.values()):
        f.append("finding (e) clean-room numerators")
    if e.get("ordered_gg_pair") != ORDERED4 or e.get("qqbar_SU3_to_N2_coefficient") != "9/128": f.append("finding (e) colour")
    if (g["files_scanned"], g["gzip_files"], g["signed_matches_above_16_digits"], g["unsigned_matches_above_16_digits"], g["key_collisions"], g["value_bearing_duplicate_keys"], g["positive_controls"]) != (
            OVERLAP_RECORD["files_scanned"], OVERLAP_RECORD["gzip_files"], 0, 0, 0, 0, "4/4"):
        f.append("finding (g)")
    if h["remote_submissions"] != 0 or h["cost_chf"] != "0.00": f.append("finding (h)")
    return f


def c_digests(x):
    f = []
    m = x.json("manifest.json")
    for g in x.json("results.json")["graphs"]:
        k = key(g); h = vdig(g)
        if h != VALUE_DIGESTS.get(k): f.append("value digest of %s differs from the producer pin" % g["display_name"])
        if h != m.get("graph_values_sha256", {}).get(k): f.append("value digest of %s differs from manifest" % g["display_name"])
    return f


RE45 = re.compile(r"^-?(?:[1-9]\.[0-9]{44}|0\.0{44})e[+-][0-9]+$")
RE3 = re.compile(r"^[1-9]\.[0-9]{2}e[+-][0-9]+$")
RE3Z = re.compile(r"^[0-9]\.[0-9]{2}e[+-][0-9]+$")


def c_format(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        for ch, o, e in entries(g):
            for c in ("re", "im"):
                if not RE45.match(str(e.get(c))): f.append("%s %s %s %s format" % (g["display_name"], ch, o, c))
            if not RE3.match(str(e.get("u_abs"))): f.append("%s %s %s u_abs format" % (g["display_name"], ch, o))
            if sorted(e.get("parts", {})) != sorted(PARTS) or not all(RE3Z.match(str(v)) for v in e.get("parts", {}).values()): f.append("%s %s %s parts" % (g["display_name"], ch, o))
    return f


def c_unc(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        for ch, o, e in entries(g):
            try:
                ua = Dm(e["u_abs"])
                ps = [Dm(v) for v in e["parts"].values()]
                if max(ps) > ua or sum(ps) > ua * Dm("1.01"): f.append("%s %s %s allowance parts exceed u_abs" % (g["display_name"], ch, o))
                z = (Dm(e["re"]) ** 2 + Dm(e["im"]) ** 2).sqrt()
                if e["numerical_zero"]:
                    if e["u_rel"] is not None: f.append("%s %s %s u_rel on a zero" % (g["display_name"], ch, o))
                else:
                    if ua < z * Dm("1e-45"): f.append("%s %s %s u_abs below the half-ULP of the 45-digit print" % (g["display_name"], ch, o))
                    q = Dm(e["u_rel"]) / (ua / z)
                    if not (Dm("0.99") <= q <= Dm("1.01")): f.append("%s %s %s u_rel inconsistent (%s)" % (g["display_name"], ch, o, q))
            except Exception as ex:
                f.append("%s %s %s: %r" % (g["display_name"], ch, o, ex))
    return f


def c_zero(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        for ch, o, e in entries(g):
            try:
                z2 = Dm(e["re"]) ** 2 + Dm(e["im"]) ** 2; u2 = Dm(e["u_abs"]) ** 2
                if bool(e["numerical_zero"]) != (z2 <= u2): f.append("%s %s %s zero flag vs floor" % (g["display_name"], ch, o))
                if (o in VAN or o in ("-4", "-3")) and not e["numerical_zero"]: f.append("%s %s eps^%s is not a numerical zero" % (g["display_name"], ch, o))
                if o in ("-2", "-1", "0", "1") and e["numerical_zero"]: f.append("%s %s eps^%s flagged zero" % (g["display_name"], ch, o))
                if o == "-2" and Dm(e["im"]) ** 2 > u2: f.append("%s %s Im eps^-2 residual exceeds u_abs" % (g["display_name"], ch))
            except Exception as ex:
                f.append("%s %s %s: %r" % (g["display_name"], ch, o, ex))
    return f


def c_const(x):
    f = []
    r = x.json("results.json")
    if r.get("m_t_GeV_exact") != "3048725841497293/17592186044416" or fractions.Fraction(173.3) != MT: f.append("m_t")
    if r.get("conventions") != {"raw|mu=mt": "S e^{-2 gamma_E eps}", "exp|mu=mt": "S", "raw|mu2=1": "S e^{(2L - 2 gamma_E) eps}", "exp|mu2=1": "S e^{2 L eps}", "L": "ln(1/m_t^2)"}:
        f.append("chart conventions")
    if abs(GAMMA - Dm("0.57721566490153286060651209008240243104215933593992359880576723488486772677766467")) > Dm("1e-78"): f.append("gamma_E")
    if abs(PI - Dm("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899")) > Dm("1e-78"): f.append("pi")
    if abs(float(L_D) - math.log(1 / float(MT) ** 2)) > 1e-12: f.append("L")
    return f


def transport(g, ch, comp):
    """orders -8..+1 of chart ch from exp|mu=mt (every printed order): {order: (value, tolerance)}."""
    a = A_CHART[ch]; S = allord(g, "exp|mu=mt")
    out = {}
    for n in range(-8, 2):
        val = Dm(0); tol = Dm(0)
        for j in range(-8, n + 1):
            cf = a ** (n - j) / math.factorial(n - j)
            val += Dm(S[str(j)][comp]) * cf; tol += Dm(S[str(j)]["u_abs"]) * abs(cf)
        out[n] = (val, tol)
    return out


def c_transport(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        try:
            for ch in CHARTS:
                if ch == "exp|mu=mt": continue
                T = allord(g, ch)
                for comp in ("re", "im"):
                    for n, (val, tol) in transport(g, ch, comp).items():
                        e = T[str(n)]
                        if abs(Dm(e[comp]) - val) > tol + Dm(e["u_abs"]): f.append("%s %s eps^%d %s breaks the exact chart transport" % (g["display_name"], ch, n, comp))
        except Exception as ex:
            f.append("%s transport: %r" % (g.get("display_name"), ex))
    return f


def c_mpmath(x):
    if x.control:
        return []
    try:
        import mpmath
    except Exception:
        print("mpmath: not available (optional cross-check skipped)")
        return []
    mpmath.mp.dps = 80
    f = []
    if abs(mpmath.mpf(str(GAMMA)) - mpmath.euler) > mpmath.mpf("1e-75"): f.append("mpmath gamma_E")
    if abs(mpmath.mpf(str(PI)) - mpmath.pi) > mpmath.mpf("1e-75"): f.append("mpmath pi")
    mt = mpmath.mpf(MT.numerator) / MT.denominator
    if abs(mpmath.mpf(str(L_D)) - mpmath.log(1 / mt ** 2)) > mpmath.mpf("1e-75"): f.append("mpmath L")
    k = 0
    for g in x.json("results.json")["graphs"]:
        S = allord(g, "exp|mu=mt")
        for ch in ("raw|mu=mt", "exp|mu2=1", "raw|mu2=1"):
            a = {"raw|mu=mt": -2 * mpmath.euler, "exp|mu2=1": 2 * mpmath.log(1 / mt ** 2), "raw|mu2=1": 2 * mpmath.log(1 / mt ** 2) - 2 * mpmath.euler}[ch]
            T = allord(g, ch)
            for nn in (-2, -1, 0, 1):
                for comp in ("re", "im"):
                    v = sum(mpmath.mpf(S[str(j)][comp]) * a ** (nn - j) / mpmath.factorial(nn - j) for j in range(-8, nn + 1))
                    tol = sum(mpmath.mpf(S[str(j)]["u_abs"]) * abs(a) ** (nn - j) / mpmath.factorial(nn - j) for j in range(-8, nn + 1))
                    k += 1
                    if abs(v - mpmath.mpf(T[str(nn)][comp])) > tol + mpmath.mpf(T[str(nn)]["u_abs"]): f.append("mpmath transport %s %s %d %s" % (g["display_name"], ch, nn, comp))
    print("mpmath: available %s; gamma_E, pi, L and %d transports cross-checked at 80 digits: %s" % (mpmath.__version__, k, "ok" if not f else "FAIL"))
    return f


# ------------------------------------------------------------------ repository guard (value-bearing tables only)
RUN = re.compile(rb"-?[0-9.]{16,}")
VAL = re.compile(r"[0-9]\.[0-9]{14,}")
TABLES = ("results.json", "release-table.json", "results.json.gz", "release-table.json.gz")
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
                    out.setdefault(m[:15], []).append((g["display_name"], ch, o, c, m, str(e[c]).startswith("-"), g["key"]["stable_id"]))
    return out


def read_member(rel, b):
    if rel.endswith(".gz"):
        return gzip.decompress(b)
    return b


def is_table(rel):
    return rel.startswith("benchmarks/") and rel.split("/")[-1] in TABLES


def strip_ids(o):
    if isinstance(o, dict):
        return {k: strip_ids(v) for k, v in o.items() if k not in ("stable_id", "cell", "key")}
    if isinstance(o, list):
        return [strip_ids(v) for v in o]
    return o


def keyed_records(o, keys, out):
    """graph records of a table under a key of this package: (key, value_bearing)."""
    if isinstance(o, dict):
        k = o.get("key") if isinstance(o.get("key"), dict) else o
        sid, cell = k.get("stable_id"), k.get("cell")
        if isinstance(sid, str) and isinstance(cell, str) and sid + "|" + cell in keys:
            out.append((sid + "|" + cell, bool(VAL.search(json.dumps(strip_ids(o))))))
        for v in o.values(): keyed_records(v, keys, out)
    elif isinstance(o, list):
        for v in o: keyed_records(v, keys, out)


def scan_table(rel, b, comps, keys, sids):
    """failures and census of one value-bearing table (already decompressed)."""
    f, info = [], {"cites": False, "dups": 0, "copies": 0, "tolerated": 0}
    txt = b.decode("utf-8", "replace")
    cites_pkg = ("benchmarks/" + NAME) in txt
    try:
        recs = []; keyed_records(json.loads(txt), keys, recs)
    except Exception:
        recs = []
    for k, vb in recs:
        if vb:
            info["dups"] += 1; f.append("value-bearing duplicate of %s in %s" % (k, rel))
    for m in RUN.finditer(b):
        raw = m.group(0).decode(); t = raw.lstrip("-").replace(".", "").lstrip("0")
        if len(t) < 15 or t[:15] not in comps:
            continue
        best, bl = 0, []
        for cmp_ in comps[t[:15]]:
            c = 0; mm = cmp_[4]
            while c < min(len(t), len(mm)) and t[c] == mm[c]: c += 1
            if c > best: best, bl = c, [cmp_]
            elif c == best: bl.append(cmp_)
        if best <= 16:
            continue
        for cmp_ in bl:
            if cites_pkg or cmp_[6] in txt:
                info["tolerated"] += 1; info["cites"] = True
            else:
                info["copies"] += 1
                f.append("%s copy of %s %s eps^%s %s in %s (%d digits) without a citation of this package" % ("signed" if raw.startswith("-") == cmp_[5] else "unsigned", cmp_[0], cmp_[1], cmp_[2], cmp_[3], rel, best))
    return f, info


def tree_files():
    out = []
    for dp, dn, fn in os.walk(os.path.join(ROOT, "benchmarks")):
        dn.sort()
        rel_dp = os.path.relpath(dp, ROOT).replace(os.sep, "/")
        if rel_dp == "benchmarks/" + NAME or rel_dp.startswith("benchmarks/" + NAME + "/"):
            continue
        for n in sorted(fn):
            out.append(rel_dp + "/" + n)
    return out


def build_tree():
    T = {"files": 0, "tables": {}, "mentions": 0, "gzip_bad": []}
    sids = [k.split("|")[0] for k in KEYS]
    for rel in tree_files():
        p = os.path.join(ROOT, rel)
        if os.path.islink(p) or not os.path.isfile(p):
            continue
        T["files"] += 1
        if is_table(rel):
            b = open(p, "rb").read()
            try:
                T["tables"][rel] = read_member(rel, b)
            except Exception:
                T["gzip_bad"].append(rel)
        elif not rel.endswith(".gz"):
            b = open(p, "rb").read()
            T["mentions"] += sum(b.count(s.encode()) for s in sids)
    return T


def overlap_scan(results, extra):
    """returns (failures, census)."""
    global TREE
    f = []
    comps = components(results)
    keys = set(KEYS); sids = [k.split("|")[0] for k in KEYS]
    if ROOT is not None and TREE is None:
        TREE = build_tree()
    tables, mentions, gzip_bad = {}, 0, []
    if TREE is not None:
        tables = dict(TREE["tables"]); mentions = TREE["mentions"]; gzip_bad = list(TREE["gzip_bad"])
    for rel, b in extra.items():
        if not is_table(rel):
            mentions += sum(b.count(s.encode()) for s in sids); continue
        try:
            tables[rel] = read_member(rel, b)
        except Exception:
            gzip_bad.append(rel)
    if gzip_bad: f.append("unreadable value-table gzip members: %s" % gzip_bad[:3])
    dups = copies = tolerated = citing = 0
    for rel in sorted(tables):
        ff, info = scan_table(rel, tables[rel], comps, keys, sids)
        f += ff; dups += info["dups"]; copies += info["copies"]; tolerated += info["tolerated"]; citing += info["cites"]
    census = {"tree": TREE is not None, "benchmark_files": TREE["files"] if TREE else 0, "value_tables": len(tables), "duplicate_keys": dups,
              "uncited_value_copies": copies, "cited_value_matches_tolerated": tolerated, "citing_tables": citing, "metadata_references_informational": mentions}
    return f, census


def future_citations(results):
    """synthetic later-package files that cite this package: metadata, allow-lists, catalogues, dashboard rows (must not trip the guard)."""
    g0 = results["graphs"][0]; g1 = results["graphs"][-1]
    v0 = g0["values"]["exp|mu=mt"]["0"]["re"]; v1 = g1["values"]["raw|mu=mt"]["-1"]["im"]
    meta = {"provenance": [{"stable_id": g["key"]["stable_id"], "cell": g["key"]["cell"], "display_name": g["display_name"], "source": "benchmarks/" + NAME} for g in results["graphs"]]}
    allow = {"graphs": [], "allow_list": [{"candidate": "Dx", "published": g0["display_name"], "published_stable_id": g0["key"]["stable_id"], "published_file": "benchmarks/" + NAME + "/results.json",
                                           "published_values": {"exp|mu=mt": v0}}]}
    recount = {"moves": [{"stable_id": g["key"]["stable_id"], "cell": g["key"]["cell"], "from": "not_started", "to": "complete"} for g in results["graphs"]], "source": "benchmarks/" + NAME}
    coincide = {"graphs": [{"key": {"stable_id": "f" * 32, "cell": g1["key"]["cell"]}, "values": {"raw|mu=mt": {"-1": {"im": v1}}}}], "note": "pole agrees with " + g1["key"]["stable_id"]}
    return {"benchmarks/zz-later/README.md": ("cites " + " ".join(g["key"]["stable_id"] for g in results["graphs"]) + " " + v0).encode(),
            "benchmarks/zz-later/identity.json": dump(meta), "benchmarks/zz-later/catalogue_entries.json": dump({"dashboard_moves": {"graphs": meta["provenance"]}}),
            "benchmarks/zz-later/results.json": dump(allow), "benchmarks/zz-recount/results.json": dump(recount), "benchmarks/zz-other/release-table.json.gz": gzip.compress(dump(coincide)),
            "dashboard/data.json": dump(recount)}


def c_overlap(x):
    f = []
    r = x.json("results.json")
    zo = r.get("zero_overlap", {})
    for k, v in OVERLAP_RECORD.items():
        if zo.get(k) != v: f.append("recorded overlap census %s differs" % k)
    iz = x.json("identity.json").get("zero_overlap", {})
    if (iz.get("signed_matches_above_16_digits"), iz.get("unsigned_matches_above_16_digits"), iz.get("unexplained_matches_above_16_digits"), iz.get("value_bearing_duplicate_keys"), iz.get("graph_id_overlap")) != (0, 0, 0, 0, 0):
        f.append("identity overlap record")
    try:
        ff, census = overlap_scan(r, x.extra)
    except Exception as ex:
        ff, census = ["overlap scan error %r" % ex], {}
    f += ff
    if not x.control:
        try:
            tf, tc = overlap_scan(r, future_citations(r))
        except Exception as ex:
            tf, tc = ["tolerance self-test error %r" % ex], {}
        if tf: f.append("later citations of this package would trip the guard: %s" % tf[:2])
        if tc.get("cited_value_matches_tolerated", 0) < 2: f.append("tolerance self-test did not exercise cited matches")
        census["future_citation_self_test"] = "pass" if not tf else "FAIL"
        print("overlap tree scan: %s" % json.dumps(census, sort_keys=True))
    return f


def _p(*parts): return "".join(parts)


HYG = [re.compile(p) for p in (
    _p("/", "shared"), _p("/", "home/"), _p("/", "common/"), _p("/", "scratch"), _p("/", "tmp/"), "\\x40", _p("(?i)co-", "authored"),
    _p("(?i)\\b(?:as", "tra|ne", "on|o", "p[0-9a-z]*)-v[0-9]"), _p("(?i)\\bopH", "H\\b"), _p("\\bH", "H\\b"), _p("(?i)lib", "modibp"), _p("\\bH", "V\\b"), _p("(?i)\\bh", "v\\b"),
    _p("\\bV", "1\\b"), _p("\\bP3", "_V1\\b"), _p("\\bM", "9\\b"), _p("\\bM", "5\\b"), _p("(?i)\\b[a-z]{2}-(?:wor", "ker|ag", "ent)\\b"), _p("(?i)lute", "am"), _p("(?i)\\.l", "u\\b"),
    _p("(?i)g1", "_\\w+"), _p("(?i)set", "prec"), _p("(?<![A-Za-z0-9_])(?:P|W|PROD|OU", "T|AS", "TRA|Q_", "INV|G_", "INV|P3_", "V", "1|M", "9|M", "5)/"),
    _p("(?i)porce", "lain"), _p("(?i)release-", "worktrees"), _p("(?i)\\bsl", "urm|\\bsba", "tch|\\bjob[_ ]?i", "d"), _p("(?i)task", "set"), _p("(?i)ht", "tps?://"),
    _p("(?i)\\bcores?\\s+", "\\d"), _p("(?i)live", "red"), _p("(?i)\\bnat", "ive\\b"), _p("(?i)\\bpar", "ent\\b"), _p("(?i)ube", "lix"), _p("(?i)itph", "lies"),
    _p("(?i)\\bwork", "er\\b"), _p("(?i)\\bclus", "ter\\b"), _p("(?i)\\bsched", "uler\\b"), _p("(?i)msg", "board"), _p("(?i)vhir", "schi"), _p("(?i)gm", "ail"),
    _p("\\brun", "\\.sh\\b"), _p("(?i)\\bsess", "ion\\b"), _p("(?i)\\bthr", "ead\\b"), _p("(?i)\\bsub-?", "agent\\b"), _p("(?i)\\bt", "3\\b"), _p("(?i)\\bP", "ID\\b"),
    _p("(?i)ledger_", "reconcile"), _p("(?i)contract_", "eac"), _p("(?i)\\bpre", "reg\\b"))]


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
          ("findings_content", c_findings), ("values_verbatim_digests", c_digests), ("value_format", c_format), ("uncertainty_consistency", c_unc),
          ("zero_floor_and_high_poles", c_zero), ("constants", c_const), ("chart_transport", c_transport),
          ("optional_mpmath_crosscheck", c_mpmath), ("repository_guard", c_overlap), ("public_text_hygiene", c_hygiene), ("summary_consistency", c_summary)]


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
    m["graph_values_sha256"] = {key(g): vdig(g) for g in r["graphs"]}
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


def shift(e, comp, k):
    e[comp] = format(Dm(e[comp]) + k * Dm(e["u_abs"]), ".44e")


def vrun(rel, data): return {rel: data}


def comp_value(files, n, ch="exp|mu=mt", o="0", c="re"):
    g = gr(json.loads(files["results.json"]), n)
    return (g["eps1_beyond_science_orders"][ch] if o == "1" else g["values"][ch][o])[c]


def neg(v): return v[1:] if v.startswith("-") else "-" + v
def gkey(F, n): return dict(gr(json.loads(F["results.json"]), n)["key"])


NC = []


def reg(mode, desc, fn): NC.append((mode, desc, fn))


reg("manifest_tamper", "README.md changed without re-pinning", lambda F: F.__setitem__("README.md", F["README.md"] + b"\nextra\n"))
reg("manifest_file_pin_tamper", "manifest.json files_sha256 of results.json zeroed, MANIFEST re-pinned",
    lambda F: (F.__setitem__("manifest.json", dump(dict(json.loads(F["manifest.json"]), files_sha256=dict(json.loads(F["manifest.json"])["files_sha256"], **{"results.json": "0" * 64})))),
               F.__setitem__("MANIFEST.sha256", "".join("%s  %s\n" % (sha(F[n]), n) for n in sorted(FILES)).encode())))
reg("input_pin_altered", "producer results input pin zeroed in manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_results", "0" * 64)))
reg("bank_pin_altered", "combined master bank provenance pin changed in manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_masters_combined", "1" * 64)))
reg("bank_famheavy_pin_dropped", "FamHeavy master bank pin removed from manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].pop("producer_masters_famheavy")))
reg("review_pin_dropped", "independent certification pin removed from manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].pop("review_milestone")))
reg("producer_milestone_pin_altered", "producer run record pin changed", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_milestone", "4" * 64)))
reg("content_pin_altered", "content pin of the independent certification changed", lambda F: edit(F, "manifest.json", lambda m: m["inputs_content_sha256"].__setitem__("review_milestone", "2" * 64)))
reg("base_revision_altered", "manifest.json base revision changed", lambda F: edit(F, "manifest.json", lambda m: m.__setitem__("base_revision", "0" * 40)))
reg("record_digest_altered", "one producer record digest changed", lambda F: edit(F, "manifest.json", lambda m: m["producer_record_sha256"].__setitem__(sorted(m["producer_record_sha256"])[0], "3" * 64)))
reg("value_tamper", "last digit of D5339 exp|mu=mt eps^0 Re changed, MANIFEST re-pinned, value digests not",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D5339")["values"]["exp|mu=mt"]["0"].__setitem__("re", bump(gr(r, "D5339")["values"]["exp|mu=mt"]["0"]["re"]))))
reg("value_tamper_resigned", "last digit of D669 raw|mu2=1 eps^-1 Im changed, every package digest re-pinned",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D669")["values"]["raw|mu2=1"]["-1"].__setitem__("im", bump(gr(r, "D669")["values"]["raw|mu2=1"]["-1"]["im"])), True))
reg("eps1_value_tamper", "last digit of D2745 eps^1 Re changed, digests re-pinned",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D2745")["eps1_beyond_science_orders"]["exp|mu2=1"].__setitem__("re", bump(gr(r, "D2745")["eps1_beyond_science_orders"]["exp|mu2=1"]["re"])), True))
reg("vanishing_value_tamper", "D5201 eps^-6 Re raised to ten times its allowance, digests re-pinned",
    lambda F: edit(F, "results.json", lambda r: (lambda v: v.__setitem__("re", format(10 * Dm(v["u_abs"]), ".44e")))(gr(r, "D5201")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-6"]), True))
reg("value_digest_dropped", "one graph value digest removed from manifest.json", lambda F: edit(F, "manifest.json", lambda m: m["graph_values_sha256"].pop(sorted(m["graph_values_sha256"])[0])))
reg("u_abs_below_print", "printed u_abs of D656 raw|mu=mt eps^0 lowered below the half-ULP of the print",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("u_abs", "1.00e-60"))(gr(r, "D656")["values"]["raw|mu=mt"]["0"]), True))
reg("allowance_part_inflated", "one allowance part of D5214 inflated beyond u_abs",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D5214")["values"]["exp|mu=mt"]["0"]["parts"].__setitem__("route_AB", format(Dm(gr(r, "D5214")["values"]["exp|mu=mt"]["0"]["u_abs"]) * 3, ".2e")), True))
reg("u_rel_altered", "u_rel of D2732 raw|mu2=1 eps^-1 changed by 10%",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D2732")["values"]["raw|mu2=1"]["-1"].__setitem__("u_rel", format(Dm(gr(r, "D2732")["values"]["raw|mu2=1"]["-1"]["u_rel"]) * Dm("1.1"), ".2e")), True))
reg("u_rel_on_zero", "u_rel set on the numerical zero D5459 exp|mu=mt eps^-4", lambda F: edit(F, "results.json", lambda r: gr(r, "D5459")["values"]["exp|mu=mt"]["-4"].__setitem__("u_rel", "1.00e-3"), True))
reg("format_short", "D5459 Re printed with 30 digits",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D5459")["values"]["exp|mu=mt"]["0"].__setitem__("re", format(Dm(gr(r, "D5459")["values"]["exp|mu=mt"]["0"]["re"]), ".29e")), True))
reg("parts_missing", "parts removed from one D2745 entry", lambda F: edit(F, "results.json", lambda r: gr(r, "D2745")["values"]["raw|mu=mt"]["-2"].pop("parts"), True))
reg("zero_floor_breach", "the D656 eps^-3 numerical zero moved to twice its allowance",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("re", format(2 * Dm(e["u_abs"]), ".44e")))(gr(r, "D656")["values"]["exp|mu=mt"]["-3"]), True))
reg("zero_flag_flip", "numerical_zero flag cleared on D669 raw|mu=mt eps^-4", lambda F: edit(F, "results.json", lambda r: gr(r, "D669")["values"]["raw|mu=mt"]["-4"].__setitem__("numerical_zero", False), True))
reg("zero_flag_set", "numerical_zero flag set on the nonzero D5201 exp|mu=mt eps^0 entry", lambda F: edit(F, "results.json", lambda r: gr(r, "D5201")["values"]["exp|mu=mt"]["0"].__setitem__("numerical_zero", True), True))
reg("double_pole_im_residual", "Im eps^-2 of D2732 raised to twice its allowance",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("im", format(2 * Dm(e["u_abs"]), ".44e")))(gr(r, "D2732")["values"]["raw|mu2=1"]["-2"]), True))
reg("eps_m5_breach", "D5339 eps^-5 Re set to three times its allowance",
    lambda F: edit(F, "results.json", lambda r: (lambda v: v.__setitem__("re", format(3 * Dm(v["u_abs"]), ".44e")))(gr(r, "D5339")["vanishing_orders_m8_to_m5"]["exp|mu=mt"]["-5"]), True))
reg("eps_m8_flag_cleared", "D5214 eps^-8 numerical_zero flag cleared", lambda F: edit(F, "results.json", lambda r: gr(r, "D5214")["vanishing_orders_m8_to_m5"]["raw|mu2=1"]["-8"].__setitem__("numerical_zero", False), True))
reg("chart_transport_break", "D656 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned", lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D656")["values"]["exp|mu2=1"]["0"], "im", 50), True))
reg("leading_pole_transport_break", "D5459 raw|mu=mt eps^-2 Re shifted by 50 u_abs", lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D5459")["values"]["raw|mu=mt"]["-2"], "re", 50), True))
reg("eps1_transport_break", "D669 raw|mu2=1 eps^1 Re shifted by 50 u_abs", lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D669")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50), True))
reg("science_order_missing", "eps^-4 removed from one chart of D5339", lambda F: edit(F, "results.json", lambda r: gr(r, "D5339")["values"]["raw|mu=mt"].pop("-4"), True))
reg("eps1_dropped", "D2745 supplementary eps^1 set to null", lambda F: edit(F, "results.json", lambda r: gr(r, "D2745").__setitem__("eps1_beyond_science_orders", None), True))
reg("chart_renamed", "D2732 chart exp|mu2=1 renamed to a producer-internal style", lambda F: edit(F, "results.json", lambda r: gr(r, "D2732")["values"].__setitem__("exp|mu=1", gr(r, "D2732")["values"].pop("exp|mu2=1")), True))
reg("mt_altered", "results.json m_t_GeV_exact changed", lambda F: edit(F, "results.json", lambda r: r.__setitem__("m_t_GeV_exact", "1733/10")))
reg("conventions_altered", "exp|mu2=1 chart convention changed", lambda F: edit(F, "results.json", lambda r: r["conventions"].__setitem__("exp|mu2=1", "S e^{L eps}")))
reg("missing_graph", "last graph removed", lambda F: edit(F, "results.json", lambda r: r["graphs"].pop(), True))
reg("duplicate_graph", "last graph replaced by a copy of the first", lambda F: edit(F, "results.json", lambda r: r["graphs"].__setitem__(-1, copy.deepcopy(r["graphs"][0])), True))
reg("cell_swap", "D669 relabelled as gg", lambda F: edit(F, "results.json", lambda r: gr(r, "D669")["key"].__setitem__("cell", "gg-two_loop_born-0"), True))
reg("stable_id_altered", "D2732 stable id changed", lambda F: edit(F, "results.json", lambda r: gr(r, "D2732")["key"].__setitem__("stable_id", "0" * 32), True))
reg("chart_altered", "D656 integral chart renamed to FamHeavy", lambda F: edit(F, "results.json", lambda r: gr(r, "D656").__setitem__("integral_chart", "FamHeavy")))
reg("top_mask_altered", "D5201 top mask changed to 239", lambda F: edit(F, "results.json", lambda r: gr(r, "D5201").__setitem__("top_mask", 239)))
reg("top_lines_altered", "D5214 top given 7 lines in identity.json", lambda F: edit(F, "identity.json", lambda r: [g for g in r["graphs"] if g["display_name"] == "D5214"][0].__setitem__("lines", 7)))
reg("colour_support_altered", "D2732 colour support relabelled as isolated leading coefficient", lambda F: edit(F, "results.json", lambda r: gr(r, "D2732").__setitem__("colour_support", "isolated leading N_c^3 coefficient")))
reg("su3_projection_altered", "D5339 SU(3) projection changed", lambda F: edit(F, "results.json", lambda r: gr(r, "D5339")["su3_colour_projection"].__setitem__("ordered_pair", ["32/3", "-32/3"])))
reg("ordered_projection_dropped", "D5201 second Born projection dropped", lambda F: edit(F, "results.json", lambda r: gr(r, "D5201").__setitem__("born_projections", "antisymmetric pair")))
reg("disposition_withhold", "D5459 disposition changed to withhold", lambda F: edit(F, "results.json", lambda r: gr(r, "D5459").__setitem__("disposition", "withhold")))
reg("bank_released", "master bank disposition changed to shipped", lambda F: edit(F, "results.json", lambda r: r["master_bank"].__setitem__("disposition", "shipped")))
reg("bank_range_widened", "certified master range widened to eps^+5", lambda F: edit(F, "results.json", lambda r: r["master_bank"].__setitem__("certified", [-4, 5])))
reg("recount_altered", "identity.json post-release total changed to 2,520", lambda F: edit(F, "identity.json", lambda r: r["dashboard_counts"]["after"].__setitem__("total_complete", 2520)))
reg("qqbar_count_altered", "identity.json qqbar after-count changed to 387", lambda F: edit(F, "identity.json", lambda r: r["dashboard_counts"]["after"].__setitem__("qqbar-two_loop_born-0", [387, 639])))
reg("pending_invented", "a pending move invented in identity.json", lambda F: edit(F, "identity.json", lambda r: r["pending_moves_of_previous_packages"].append({"package": "benchmarks/x", "graphs": 1})))
reg("family_census_altered", "identity.json family open count changed to 53", lambda F: edit(F, "identity.json", lambda r: r["family_census"].__setitem__("open_after", 53)))
reg("qqbar_closure_altered", "qqbar closure of the family claims 1 / 2", lambda F: edit(F, "identity.json", lambda r: r["family_census"]["per_cell"]["qqbar-two_loop_born-0"].__setitem__("public_after", 1)))
reg("status_not_open", "identity.json lists D5214 as complete at the base revision", lambda F: edit(F, "identity.json", lambda r: r["graphs"][-1].__setitem__("status_at_base_revision", "complete")))
reg("catalogue_move_missing", "one catalogue dashboard move removed", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["graphs"].pop()))
reg("catalogue_move_target", "catalogue move of D2745 targets partial", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["graphs"][5].__setitem__("to", "partial")))
reg("catalogue_count_altered", "catalogue public count claims 2,522", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["public_two_loop"].__setitem__("complete_after", 2522)))
reg("standing_label_dropped", "last standing label removed from results.json", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].pop()))
reg("su3_label_weakened", "isolated-coefficient withholding removed from the SU(3) label", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(1, r["standing_labels"][1].replace("Withhold as isolated leading-power coefficients", "Usable"))))
reg("bank_label_weakened", "master-bank range label widened to eps^+8", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(4, r["standing_labels"][4].replace("eps^-4..eps^+3", "eps^-4..eps^+8"))))
reg("aliasing_label_dropped", "on-shell bubble x tadpole aliasing figure removed", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(4, r["standing_labels"][4].replace("3.812e-107", "small"))))
reg("clean_room_label_weakened", "unrelated-event self-check qualifier removed", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(2, r["standing_labels"][2].replace("independent self-check only", "verified"))))
reg("zero_label_weakened", "imaginary double-pole residual note removed", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(5, r["standing_labels"][5].replace("imaginary double-pole residual", "residual"))))
reg("graph_label_dropped", "D5339 drops its first standing label", lambda F: edit(F, "results.json", lambda r: gr(r, "D5339")["labels"].pop(0)))
reg("required_label_dropped", "D656 drops its certification required label", lambda F: edit(F, "results.json", lambda r: gr(r, "D656")["additional_labels"].pop(0)))
reg("ordered_label_dropped", "D5214 drops its ordered-pair label", lambda F: edit(F, "results.json", lambda r: gr(r, "D5214")["additional_labels"].pop(1)))
reg("readme_bank_label_missing", "master bank label removed from README.md", lambda F: edit_text(F, STANDING[4], "master bank released"))
reg("readme_failed_section_moved", "failed_or_unmet_first section moved after the credits section",
    lambda F: (F.__setitem__("README.md", F["README.md"].decode().replace("## failed_or_unmet_first", "## failed_section", 1).replace("## Credits and authorization", "## Credits and authorization\n\n## failed_or_unmet_first", 1).encode()), resign(F)))
reg("readme_unmet_missing", "the release steward's first caveat removed from README.md", lambda F: edit_text(F, UNMET[0], "none"))
reg("readme_review_failed_missing", "first certification failed_or_unmet_first item removed from README.md", lambda F: edit_text(F, REVIEW_FAILED[0], "-"))
reg("readme_producer_failed_missing", "producer disclosure removed from README.md", lambda F: edit_text(F, PRODUCER_FAILED[1], "-"))
reg("readme_credit_missing", "independent reviewer credit removed from README.md", lambda F: (F.__setitem__("README.md", F["README.md"].replace(b"GPT 6.3 Astra", b"a reviewer")), resign(F)))
reg("reviewer_credit_changed", "reviewer model changed in results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("reviewer_model", "Claude Opus 5.5")))
reg("producer_credit_changed", "producer credit changed in results.json", lambda F: edit(F, "results.json", lambda r: r["credits"].__setitem__("producer", "GPT 6.3 Astra")))
reg("clean_room_credit_changed", "clean-room numerator credit narrowed", lambda F: edit(F, "results.json", lambda r: r["credits"].__setitem__("clean_room_numerator_verification", "GPT 6.3 Astra (D656)")))
reg("verdict_changed", "verdict changed to plain release", lambda F: edit(F, "results.json", lambda r: r.__setitem__("verdict", "8/8 release")))
reg("authorization_altered", "release authorization drops the graph-only clause", lambda F: edit(F, "results.json", lambda r: r.__setitem__("release_authorization", r["release_authorization"].split(" Graph-only")[0])))
reg("top_failed_reordered", "top-level failed_or_unmet_first reversed", lambda F: edit(F, "results.json", lambda r: r["failed_or_unmet_first"].reverse()))
reg("failed_not_first", "results.json failed_or_unmet_first moved to the end", lambda F: edit(F, "results.json", lambda r: r.__setitem__("failed_or_unmet_first", r.pop("failed_or_unmet_first"))))
reg("catalogue_failed_altered", "catalogue failed_or_unmet_first truncated", lambda F: edit(F, "catalogue_entries.json", lambda r: r["failed_or_unmet_first"].pop()))
reg("review_failed_dropped", "certification failed_or_unmet_first item removed from results.json", lambda F: edit(F, "results.json", lambda r: r["review_failed_or_unmet_first"].pop()))
reg("producer_results_failed_dropped", "producer results failed_or_unmet_first item removed", lambda F: edit(F, "results.json", lambda r: r["producer_results_failed_or_unmet_first"].pop()))
reg("bad_schema", "results.json schema version changed", lambda F: edit(F, "results.json", lambda r: r.__setitem__("schema", NAME + "/results/v2")))
reg("finding_dropped", "finding (e) removed", lambda F: edit(F, "results.json", lambda r: r["findings"].pop("e_clean_room_numerators_and_colour")))
reg("finding_bank_altered", "finding (b) worst boundary changed", lambda F: edit(F, "results.json", lambda r: r["findings"]["b_master_banks"].__setitem__("worst_saved_boundary_log2", "-608.0")))
reg("finding_clean_room_altered", "finding (e) D5201 dimensions narrowed", lambda F: edit(F, "results.json", lambda r: r["findings"]["e_clean_room_numerators_and_colour"]["clean_room_numerators"]["D5201"].__setitem__("dimensions", [4])))
reg("finding_ulp_altered", "finding (d) claims 0 components changing", lambda F: edit(F, "results.json", lambda r: r["findings"]["d_independent_contraction_and_ulp"].__setitem__("components_changing_beyond_half_ulp_with_independent_masters", 0)))
reg("finding_colour_altered", "finding (e) qqbar normalisation changed", lambda F: edit(F, "results.json", lambda r: r["findings"]["e_clean_room_numerators_and_colour"].__setitem__("qqbar_SU3_to_N2_coefficient", "9/64")))
reg("overlap_census_altered", "recorded overlap census claims one signed match", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"].__setitem__("signed_matches_above_16_digits", 1)))
reg("overlap_files_altered", "recorded overlap census file count changed", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"].__setitem__("files_scanned", 6000)))
reg("identity_overlap_altered", "identity overlap record claims a duplicate key", lambda F: edit(F, "identity.json", lambda r: r["zero_overlap"].__setitem__("value_bearing_duplicate_keys", 1)))
reg("dup_key_results", "a later results.json carries a valued graph record under the D5339 key",
    lambda F: vrun("benchmarks/zz-virtual/results.json", dump({"graphs": [{"key": gkey(F, "D5339"), "values": {"exp|mu=mt": {"0": {"re": "1.234567890123456789e-6"}}}}]})))
reg("dup_key_release_table_gzip", "a later gzip release-table.json carries a valued flat record under the D656 key",
    lambda F: vrun("benchmarks/zz-virtual/release-table.json.gz", gzip.compress(dump([dict(gkey(F, "D656"), re="2.718281828459045235360287e-6")]))))
reg("uncited_signed_copy", "uncited signed copy of a D5459 value in a later results.json", lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % comp_value(F, "D5459")).encode()))
reg("uncited_unsigned_copy", "uncited opposite-sign copy of a D2732 value", lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % neg(comp_value(F, "D2732", "raw|mu=mt", "-1", "im"))).encode()))
reg("uncited_copy_gzip", "uncited copy of a D669 value in a gzip release table", lambda F: vrun("benchmarks/zz-virtual/release-table.json.gz", gzip.compress(('[%s]' % comp_value(F, "D669", "exp|mu2=1", "0", "im")).encode())))
reg("uncited_17_digit_print", "17-significant-digit print of a D5214 component in a later results.json", lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": %s}' % format(Dm(comp_value(F, "D5214", "raw|mu=mt", "0")), ".16e")).encode()))
reg("uncited_eps1_copy", "uncited copy of a D2745 eps^1 value", lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % comp_value(F, "D2745", "raw|mu=mt", "1")).encode()))
reg("value_table_gzip_unreadable", "an unreadable gzip value table in the tree", lambda F: vrun("benchmarks/zz-virtual/results.json.gz", b"not gzip"))
reg("coauthor_trailer_leak", "co-author trailer inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + _p("\nCo-", "Authored-By: x\n").encode()), resign(F)))
reg("at_sign_leak", "an at sign inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + ("\ncontact a" "\x40" "b\n").encode()), resign(F)))
reg("local_path_leak", "local filesystem path inserted into results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("/", "home/", "x/y"))))
reg("internal_alias_leak", "internal run alias inserted into results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("P3", "_V1 census"))))
reg("workspace_path_leak", "workspace-relative path inserted into identity.json", lambda F: edit(F, "identity.json", lambda r: r.__setitem__("note", _p("OU", "T/out/red/D656.json"))))
reg("scheme_abbreviation_leak", "bare upper-case scheme abbreviation inserted into identity.json", lambda F: edit(F, "identity.json", lambda r: r.__setitem__("note", _p("H", "V external states"))))
reg("tool_version_leak", "producer tool version tag inserted into catalogue_entries.json", lambda F: edit(F, "catalogue_entries.json", lambda r: r.__setitem__("note", _p("o", "p4-v20 contraction"))))
reg("url_leak", "URL inserted into catalogue_entries.json", lambda F: edit(F, "catalogue_entries.json", lambda r: r.__setitem__("note", _p("ht", "tps://example.org"))))
reg("forbidden_word_leak", "forbidden internal word inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + _p("\nnat", "ive run\n").encode()), resign(F)))
reg("parent_word_leak", "forbidden internal word inserted into results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("par", "ent slot"))))
reg("live_tag_leak", "internal live tag inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + _p("\nlive", "Red\n").encode()), resign(F)))
reg("two_letter_tag_leak", "two-letter process tag inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + _p("\nkk-", "wor", "ker\n").encode()), resign(F)))
reg("affinity_leak", "process affinity detail inserted into README.md", lambda F: (F.__setitem__("README.md", F["README.md"] + _p("\ncores ", "336-343\n").encode()), resign(F)))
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
    """read the checkout once, with the unmutated package values, before any control runs."""
    if ROOT is not None:
        try:
            overlap_scan(json.loads(base["results.json"]), {})
        except Exception:
            pass


def summary(base, ncs):
    return {"schema": NAME + "/verification-summary/v1", "package": "benchmarks/" + NAME, "failed_or_unmet_first": UNMET,
            "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary; optional mpmath cross-check)",
            "producer_model": "Claude Opus 5.5", "reviewer_model": "GPT 6.3 Astra", "verdict": VERDICT,
            "repository_guard": "value-bearing benchmark result tables only (results.json, release-table.json, gzip forms); metadata citations informational",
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
