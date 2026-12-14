#!/usr/bin/env python3
"""Offline verifier of benchmarks/frontC-wave1-15graphs-m5a08-m477 (Python 3 standard library only; writes nothing unless --write-summary).

usage:
  python3 verify.py                  package checks (and, inside a repository checkout, the repository guard); exit 0 if all pass
  python3 verify.py --inject all     run every registered negative control; exit 0 only if each one is detected with its predicted diagnostic
  python3 verify.py --inject MODE    run one negative control; exit 1 when it is detected with its predicted diagnostic
  python3 verify.py --list           list the negative-control modes and their predicted diagnostics
  python3 verify.py --write-summary  run checks and controls, then write verification_summary.json and MANIFEST.sha256 (release steward)
An unknown mode exits 2.

The package checks validate the pinned files, schema, identity and counts, labels and disclosures, findings, the verbatim value
digests, the value format, the uncertainty flags, the zero floors and high poles, the constants, the exact chart transport
(gamma_E by Brent-McMillan and ln(1/m_t^2) in decimal arithmetic), the published u_abs rounding rule, the pinned overlap
registry, public-text hygiene and the summary, with no repository access. Inside a repository checkout (benchmarks/<package>
next to dashboard/) the repository guard additionally reads the value-bearing benchmark result tables (results.json and
release-table.json under benchmarks/, gzip members decompressed) and fails on a graph record carrying values under a
(stable_id, cell) key of this package, or on a value of this package printed to more than 16 significant digits in a table
that cites neither this package nor the graph's stable id. A built-in self-test confirms that later citations of this package
keep the guard green.
"""
import copy, gzip, hashlib, json, os, re, sys
from decimal import Decimal as Dm, getcontext, localcontext, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN
from fractions import Fraction

SPEC = json.loads('{"name": "frontC-wave1-15graphs-m5a08-m477", "base": "119a12f123fe8d3920ac582f08705c569e7c8565", "order": ["D1435", "D1438", "D1466", "D1478", "D1480", "D1484", "D1518", "D1521", "D1549", "D1561", "D1563", "D1567", "D3427", "D3460", "D3467"], "keys": ["cf408d680e9a4215751edc2d1871554e|gg-two_loop_born-0", "cb16c54c60a4e58db9a49663d33c2c7e|gg-two_loop_born-0", "72fdd4cac8d9ffadd68de9eed9fef002|gg-two_loop_born-0", "edae48892c5f9223b6c9346dad6ad45c|gg-two_loop_born-0", "c88f04026b2fd25f70b6bf4214833e20|gg-two_loop_born-0", "e7c00a5c09c923c73d8997541be903e4|gg-two_loop_born-0", "4dacb061473f84759fcb1b30e4dd884e|gg-two_loop_born-0", "08ea63db97c38c6de450d5679fa85f7e|gg-two_loop_born-0", "b7c710f59e58ba0d013a28f2a66b2302|gg-two_loop_born-0", "31cca1fdccbb5883e175737179d7075c|gg-two_loop_born-0", "839fd228b0c12abf9b62fe45e0ef7120|gg-two_loop_born-0", "f4837701572312276835d657e85536e4|gg-two_loop_born-0", "f5a725d581894f040c8f87f744f74c11|gg-two_loop_born-0", "5ead0bf2cd4dd82e60a7556fcb57d38b|gg-two_loop_born-0", "0913928c67ff8d36fd1248aee33518cf|gg-two_loop_born-0"], "held": [{"display_name": "D3447", "cell": "gg-two_loop_born-0", "integral_family": "M5a08cd7164", "integral_chart": "FamBeam", "certification_disposition": "release-with-label (exact outward u_abs)", "status": "held from this release; not_started in the dashboard", "reason": "precision: max u_abs/|X| 1.87e-02 in exp|mu=mt and 1.85e-01 (19% relative error) in raw|mu2=1 from a 7.0e6 x reduction-coefficient cancellation in chart FamBeam; pending a higher-digit master refresh", "stable_id": "937fb6a300d5686a46dc457280e00dab"}], "targets": {"D1435": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamId", "lines": 6, "master_bank": "M5a08cd7164 RustFlow bank (sha256 553ee64b3c1a...); 12 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1438": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamId", "lines": 6, "master_bank": "M5a08cd7164 RustFlow bank (sha256 553ee64b3c1a...); 12 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1466": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamHeavy", "lines": 6, "master_bank": "M5a08cd7164_FamHeavy RustFlow bank (sha256 b61ec09f20a2...); 12 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1478": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamBeam", "lines": 6, "master_bank": "M5a08cd7164_FamBeam RustFlow bank (sha256 496e823bfd9e...); 17 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1480": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamHeavy", "lines": 6, "master_bank": "M5a08cd7164_FamHeavy RustFlow bank (sha256 b61ec09f20a2...); 12 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1484": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamBeamHeavy", "lines": 6, "master_bank": "M5a08cd7164_FamBeamHeavy RustFlow bank (sha256 e8f550aaa450...); 17 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1518": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamBeam", "lines": 6, "master_bank": "M5a08cd7164_FamBeam RustFlow bank (sha256 496e823bfd9e...); 12 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1521": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamBeam", "lines": 6, "master_bank": "M5a08cd7164_FamBeam RustFlow bank (sha256 496e823bfd9e...); 12 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1549": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamBeamHeavy", "lines": 6, "master_bank": "M5a08cd7164_FamBeamHeavy RustFlow bank (sha256 e8f550aaa450...); 12 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1561": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamId", "lines": 6, "master_bank": "M5a08cd7164 RustFlow bank (sha256 553ee64b3c1a...); 17 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1563": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamBeamHeavy", "lines": 6, "master_bank": "M5a08cd7164_FamBeamHeavy RustFlow bank (sha256 e8f550aaa450...); 12 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1567": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamHeavy", "lines": 6, "master_bank": "M5a08cd7164_FamHeavy RustFlow bank (sha256 b61ec09f20a2...); 17 nonzero masters; max master order +3", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D3427": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamHeavy", "lines": 6, "master_bank": "M5a08cd7164_FamHeavy RustFlow bank (sha256 b61ec09f20a2...); 34 nonzero masters; max master order +2", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D3460": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamBeamHeavy", "lines": 6, "master_bank": "M5a08cd7164_FamBeamHeavy RustFlow bank (sha256 e8f550aaa450...); 34 nonzero masters; max master order +2", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D3467": {"front": "C", "channel": "gg", "integral_family": "M5a08cd7164", "integral_chart": "FamId", "lines": 6, "master_bank": "M5a08cd7164 RustFlow bank (sha256 553ee64b3c1a...); 34 nonzero masters; max master order +2", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}}, "cert_orders": {"D1435": [-4, 1], "D1438": [-4, 1], "D1466": [-4, 1], "D1478": [-4, 1], "D1480": [-4, 1], "D1484": [-4, 1], "D1518": [-4, 1], "D1521": [-4, 1], "D1549": [-4, 1], "D1561": [-4, 1], "D1563": [-4, 1], "D1567": [-4, 1], "D3427": [-4, 1], "D3460": [-4, 1], "D3467": [-4, 1]}, "eps1": ["D1435", "D1438", "D1466", "D1478", "D1480", "D1484", "D1518", "D1521", "D1549", "D1561", "D1563", "D1567", "D3427", "D3460", "D3467"], "eps1_status": {"D1435": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D1438": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D1466": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D1478": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D1480": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D1484": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D1518": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D1521": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D1549": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D1561": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D1563": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D1567": "released: eps^+1 needs master orders only through +3 (certified window [-4,+3])", "D3427": "released: eps^+1 needs master orders only through +2 (certified window [-4,+3])", "D3460": "released: eps^+1 needs master orders only through +2 (certified window [-4,+3])", "D3467": "released: eps^+1 needs master orders only through +2 (certified window [-4,+3])"}, "standing": ["Front C gg graphs: all 15 are gluon-channel graphs of the producer\'s Front C in cell gg-two_loop_born-0 (integral family M5a08cd7164, open top line, n_l^0, no closed fermion loop). The certification run was dispatched under a Front D Wave 3 label; the published front tag is C.", "single numerator exporter: every graph\'s Born-interference words come from one numerator export (no second independent numerator export, no clean-room numerator check for these graphs).", "single-route RustFlow master uncertainty: A/B are two RustFlow regulator fits of the same engine (empirical comparison allowance, verified_digits 10, no rigorous enclosure); analytic cross-checks cover only double tadpoles and tadpole x bubble masters, all other masters rest on RustFlow alone.", "archived500 only: a single archived 500 GeV event (m_t = binary64(173.3) GeV); no other phase-space point. Allowances exclude upstream binary64 kinematic rounding.", "same-checkpoint fresh-prime check: the fresh-prime residues are the stored same-checkpoint RustRed points (primes 900/901), re-derived exactly from the exact reduction rational functions by the certification (189,288 residues over the 16 certified graphs, 169,908 over the 15 released, 0 mismatches; no independent IBP reduction); licensed Symbolica exact Q*L == P witnesses 300 / 300 over the 16 certified graphs (266 / 266 over the 15 released).", "Analytic-check precision: the double tadpoles agree with their closed forms to <= 1.96e-48, and 32 / 35 analytic checks of the four M5a08cd7164 banks pass <= 4e-48. The other 3 are tadpole x on-shell-bubble masters [0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0], [0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 0], [1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0] of the M5a08cd7164 FamId bank: bank A differs from the exact closed form by 1.735e-44 at eps^+3 (5.5e-45 at eps^+2; 1.9e-36 of the declared allowance). None of the 15 graphs uses them (propagated impact exactly 0). The producer\'s worst-case 1.96e-48 covers the double tadpoles only and is not a bound for every bank master.", "Full SU(3) bare unaveraged signed doubled Born interference 2 sum_{spins,colours} B^* M_G of each individual graph, in GeV^-2, with unit couplings (g_s = y_t = 1), \'t Hooft-Veltman scheme (D_s = D = 4 - 2 eps) and Feynman gauge; gauge dependent; not a channel total; no leading-colour claim.", "Published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1; eps^-8..eps^-5 printed as diagnostic numerical zeros); certified master window eps^-4..eps^+3, master tails beyond eps^+3 uncertified; no published order needs master order +4.", "HEPKit-only provenance: RustRed exact reductions, RustFlow master banks and licensed Symbolica (exact truncated Laurent quotients with exact witnesses, 640-bit contraction in hkc); the hkc and RustFlow binaries carry transitive rug symbols from the Symbolica stack (no direct rug calls, no standalone rug contractor). Master banks not shipped (provenance digests only).", "u_abs is the producer\'s outward ceiling, published verbatim: the exact propagated u_abs (hkc formula: direct comparison_allowance, exact |A - B|, string-digit term, Euclidean route) rounded up (ROUND_CEILING) to 6 significant digits. The release recomputation in licensed Symbolica 1400-bit Float, from the pinned exact Laurent rationals and master banks, confirms u_abs = ceiling of the exact value and u_abs >= exact on 100% (600 / 600) of chart x order entries (the certification: 0 / 640 shortfalls). Central values are bit-identical to the certified producer values.", "D3447 HELD: the 16th certified graph (D3447, chart FamBeam) is withheld from this release purely for precision. Its worst u_abs/|X| is 1.87e-02 in exp|mu=mt and 1.85e-01 (a 19% relative error) in raw|mu2=1, from a 7.0e6 x reduction-coefficient cancellation, pending a higher-digit master refresh. No value of D3447 is printed here (its eps^-2 and eps^-1 Re equal the shared poles of its released crossing partner D3427; its finite parts, Im parts and u_abs appear nowhere).", "Within-set shared poles, never deduplicate: D3460 and D3467 have identical eps^-2 Re and eps^-1 Re (certification: <= 1.8e-40 relative; release recomputation from the printed values: <= 2.8e-39 relative, <= 1.5e-34 of the combined u_abs) and are clearly distinct at eps^0 and eps^+1 Re (up to 2.3e+04 x combined uncertainty, exp|mu=mt eps^+1; at least 9.05 x, raw|mu2=1 eps^0). Distinct stable IDs and propagator sets: count both graphs; never sum or deduplicate them.", "Same-propagator-multiset pairs D1435/D1438, D1466/D1480, D1518/D1521 and D1549/D1563 differ at every order (>= 412 x u by the certification); no closed-top-loop orientation pairs (no graph has a closed fermion loop)."], "label_phrases": [[0, "Front C"], [0, "gg-two_loop_born-0"], [1, "single numerator exporter"], [2, "single-route RustFlow master uncertainty"], [3, "archived500 only"], [4, "same-checkpoint fresh-prime check"], [4, "189,288 residues"], [4, "300 / 300"], [5, "<= 1.96e-48"], [5, "32 / 35"], [5, "1.735e-44"], [5, "propagated impact exactly 0"], [6, "Feynman gauge"], [6, "in GeV^-2"], [6, "no leading-colour claim"], [7, "eps^-8..eps^+1"], [7, "eps^-4..eps^+3"], [8, "transitive rug symbols"], [9, "ROUND_CEILING"], [9, "100%"], [9, "bit-identical"], [10, "D3447 HELD"], [10, "higher-digit master refresh"], [11, "never sum or deduplicate"], [11, "D3460 and D3467"], [12, "D1435/D1438"]], "additional": {"D1435": ["Front C, integral family M5a08cd7164, export chart FamId, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164 (sha256 553ee64b3c1a...); 12 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 175 / 175 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 1.27e-06, raw|mu=mt 3.04e-07, exp|mu2=1 1.07e-06, raw|mu2=1 1.17e-06."], "D1438": ["Front C, integral family M5a08cd7164, export chart FamId, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164 (sha256 553ee64b3c1a...); 12 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 175 / 175 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 2.89e-07, raw|mu=mt 1.83e-07, exp|mu2=1 9.63e-07, raw|mu2=1 1.05e-06."], "D1466": ["Front C, integral family M5a08cd7164, export chart FamHeavy, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164_FamHeavy (sha256 b61ec09f20a2...); 12 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 175 / 175 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 2.27e-07, raw|mu=mt 1.64e-07, exp|mu2=1 1.10e-06, raw|mu2=1 1.20e-06."], "D1478": ["Front C, integral family M5a08cd7164, export chart FamBeam, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164_FamBeam (sha256 496e823bfd9e...); 17 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 247 / 247 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 4.71e-07, raw|mu=mt 6.15e-07, exp|mu2=1 5.39e-05, raw|mu2=1 6.28e-05."], "D1480": ["Front C, integral family M5a08cd7164, export chart FamHeavy, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164_FamHeavy (sha256 b61ec09f20a2...); 12 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 175 / 175 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 5.58e-07, raw|mu=mt 2.49e-07, exp|mu2=1 1.24e-06, raw|mu2=1 1.35e-06."], "D1484": ["Front C, integral family M5a08cd7164, export chart FamBeamHeavy, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164_FamBeamHeavy (sha256 e8f550aaa450...); 17 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 247 / 247 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 6.20e-07, raw|mu=mt 8.14e-07, exp|mu2=1 6.97e-05, raw|mu2=1 8.13e-05."], "D1518": ["Front C, integral family M5a08cd7164, export chart FamBeam, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164_FamBeam (sha256 496e823bfd9e...); 12 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 175 / 175 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 3.28e-07, raw|mu=mt 2.08e-07, exp|mu2=1 1.55e-06, raw|mu2=1 1.69e-06."], "D1521": ["Front C, integral family M5a08cd7164, export chart FamBeam, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164_FamBeam (sha256 496e823bfd9e...); 12 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 175 / 175 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 1.98e-07, raw|mu=mt 1.61e-07, exp|mu2=1 1.39e-06, raw|mu2=1 1.52e-06."], "D1549": ["Front C, integral family M5a08cd7164, export chart FamBeamHeavy, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164_FamBeamHeavy (sha256 e8f550aaa450...); 12 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 175 / 175 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 2.10e-07, raw|mu=mt 1.60e-07, exp|mu2=1 1.20e-06, raw|mu2=1 1.31e-06."], "D1561": ["Front C, integral family M5a08cd7164, export chart FamId, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164 (sha256 553ee64b3c1a...); 17 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 247 / 247 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 7.46e-07, raw|mu=mt 9.52e-07, exp|mu2=1 8.16e-05, raw|mu2=1 9.51e-05."], "D1563": ["Front C, integral family M5a08cd7164, export chart FamBeamHeavy, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164_FamBeamHeavy (sha256 e8f550aaa450...); 12 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 175 / 175 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 4.93e-07, raw|mu=mt 2.44e-07, exp|mu2=1 1.37e-06, raw|mu2=1 1.49e-06."], "D1567": ["Front C, integral family M5a08cd7164, export chart FamHeavy, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164_FamHeavy (sha256 b61ec09f20a2...); 17 nonzero master coefficients; R_r(eps) valuations [-2, -1, 0]; max master order used +3 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 247 / 247 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 2.01e-06, raw|mu=mt 1.21e-06, exp|mu2=1 9.39e-05, raw|mu2=1 1.09e-04."], "D3427": ["Front C, integral family M5a08cd7164, export chart FamHeavy, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164_FamHeavy (sha256 b61ec09f20a2...); 34 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 416 / 416 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 5.99e-06, raw|mu=mt 1.69e-06, exp|mu2=1 3.53e-05, raw|mu2=1 4.02e-05.", "Crossing partner D3447 (identical eps^-2 Re and eps^-1 Re by the certification) is HELD from this release for precision; D3427 is released on its own and carries the shared poles at much higher precision (5.99e-06 in exp|mu=mt)."], "D3460": ["Front C, integral family M5a08cd7164, export chart FamBeamHeavy, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164_FamBeamHeavy (sha256 e8f550aaa450...); 34 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 416 / 416 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 9.92e-04, raw|mu=mt 1.69e-04, exp|mu2=1 1.34e-03, raw|mu2=1 1.52e-03.", "LOW PRECISION (release label): worst u_abs/|X| = 1.0e-3 in exp|mu=mt (9.92e-04) and 1.5e-3 in raw|mu2=1 (1.52e-03), from a 4.0e5 x reduction-coefficient cancellation in chart FamBeamHeavy that amplifies the 1e-10-level empirical master allowances; u_abs is exact and outward, but the value carries only about 3 to 4 significant digits at its worst order.", "Within-set shared poles with D3467: identical eps^-2 Re and eps^-1 Re (<= 2.8e-39 relative); distinct at eps^0 and eps^+1 Re by 9.05 to 2.3e+04 x combined u_abs; distinct graphs: never sum or deduplicate as one graph."], "D3467": ["Front C, integral family M5a08cd7164, export chart FamId, 6 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M5a08cd7164 (sha256 553ee64b3c1a...); 34 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 416 / 416 coefficients).", "u_abs: the producer\'s outward ceiling, published verbatim; release recomputation confirms u_abs = ceiling of the exact value on 40 / 40 chart x order entries.", "Relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 7.26e-06, raw|mu=mt 2.36e-06, exp|mu2=1 4.28e-05, raw|mu2=1 4.88e-05.", "Within-set shared poles with D3460: identical eps^-2 Re and eps^-1 Re (<= 2.8e-39 relative); distinct at eps^0 and eps^+1 Re by 9.05 to 2.3e+04 x combined u_abs; distinct graphs: never sum or deduplicate as one graph."]}, "graph_phrases": {"D1435": ["Front C", "max master order used +3", "40 / 40"], "D1438": ["Front C", "max master order used +3", "40 / 40"], "D1466": ["Front C", "max master order used +3", "40 / 40"], "D1478": ["Front C", "max master order used +3", "40 / 40"], "D1480": ["Front C", "max master order used +3", "40 / 40"], "D1484": ["Front C", "max master order used +3", "40 / 40"], "D1518": ["Front C", "max master order used +3", "40 / 40"], "D1521": ["Front C", "max master order used +3", "40 / 40"], "D1549": ["Front C", "max master order used +3", "40 / 40"], "D1561": ["Front C", "max master order used +3", "40 / 40"], "D1563": ["Front C", "max master order used +3", "40 / 40"], "D1567": ["Front C", "max master order used +3", "40 / 40"], "D3427": ["Front C", "max master order used +2", "40 / 40", "D3447", "HELD from this release"], "D3460": ["Front C", "max master order used +2", "40 / 40", "LOW PRECISION (release label)", "4.0e5 x", "never sum or deduplicate as one graph"], "D3467": ["Front C", "max master order used +2", "40 / 40", "never sum or deduplicate as one graph"]}, "cert_labels": {"D1435": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamId", "R valuation -2, max master order used +3; masters used 12, of which 3 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 1.27e-06, raw|mu2=1 1.17e-06", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D1438": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamId", "R valuation -2, max master order used +3; masters used 12, of which 3 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 2.89e-07, raw|mu2=1 1.05e-06", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D1466": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamHeavy", "R valuation -2, max master order used +3; masters used 12, of which 3 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 2.27e-07, raw|mu2=1 1.20e-06", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D1478": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamBeam", "R valuation -2, max master order used +3; masters used 17, of which 4 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 3.80e-07, raw|mu2=1 5.74e-05", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D1480": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamHeavy", "R valuation -2, max master order used +3; masters used 12, of which 3 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 5.58e-07, raw|mu2=1 1.35e-06", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D1484": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamBeamHeavy", "R valuation -2, max master order used +3; masters used 17, of which 4 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 5.94e-07, raw|mu2=1 6.49e-05", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D1518": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamBeam", "R valuation -2, max master order used +3; masters used 12, of which 3 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 3.28e-07, raw|mu2=1 1.69e-06", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D1521": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamBeam", "R valuation -2, max master order used +3; masters used 12, of which 3 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 1.98e-07, raw|mu2=1 1.52e-06", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D1549": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamBeamHeavy", "R valuation -2, max master order used +3; masters used 12, of which 3 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 2.10e-07, raw|mu2=1 1.31e-06", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D1561": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamId", "R valuation -2, max master order used +3; masters used 17, of which 4 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 7.05e-07, raw|mu2=1 9.41e-05", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D1563": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamBeamHeavy", "R valuation -2, max master order used +3; masters used 12, of which 3 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 4.93e-07, raw|mu2=1 1.49e-06", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D1567": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 6-edge open top line, two triple-gluon vertices, 4 gluon propagators; export chart FamHeavy", "R valuation -2, max master order used +3; masters used 17, of which 4 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 1.49e-06, raw|mu2=1 1.09e-04", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs"], "D3427": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 7-edge open top line, one triple-gluon vertex, 3 gluon propagators; export chart FamHeavy", "R valuation -1, max master order used +2; masters used 34, of which 7 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 5.99e-06, raw|mu2=1 4.02e-05", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs", "within-set partner D3447: eps^-2 re and eps^-1 re identical (<= 1.8e-40 rel, all 4 charts); distinct graphs (distinct stable IDs and propagator sets) separated at eps^0/eps^+1 re by up to 238 x combined u (exp|mu=mt eps^1 re). Never sum or deduplicate the pair as one graph; in the mu2=1 charts eps^0 and eps^+1 re of this pair agree within combined u (0.095 x, 0.50 x) because of D3447\'s large u"], "D3460": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 7-edge open top line, one triple-gluon vertex, 3 gluon propagators; export chart FamBeamHeavy", "R valuation -1, max master order used +2; masters used 34, of which 7 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 1.93e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 9.92e-04, raw|mu2=1 1.52e-03", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs", "LOW PRECISION (mandatory): reduction coefficients in chart FamBeamHeavy cancel by up to 4.0e5 x; empirical 1e-10-level master allowances are amplified accordingly. u_abs is honest and outward but the value carries only ~4 significant digits in exp|mu=mt and ~3 in raw|mu2=1 at its worst order", "within-set partner D3467: eps^-2 re and eps^-1 re identical (<= 1.8e-40 rel, all 4 charts); distinct graphs (distinct stable IDs and propagator sets) separated at eps^0/eps^+1 re by up to 2.3e+04 x combined u (exp|mu=mt eps^1 re). Never sum or deduplicate the pair as one graph"], "D3467": ["cell gg-two_loop_born-0 (producer labels these 16 as Front C gluon graphs; dispatched to review as Front D Wave 3 / the GPT 6.3 Astra wave-3 run): keep the producer front tag C in the published record", "family M5a08cd7164, open top line, n_l^0, no closed fermion loop", "single numerator exporter (no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = stored same-checkpoint RustRed points at primes 900/901, re-derived exactly (no independent IBP reduction)", "published orders eps^-8..eps^+1; certified master window [-4,+3]", "u_abs = outward Decimal ROUND_CEILING at 6 significant figures of the exact hkc formula (direct comparison_allowance, exact |A-B|, string-digit term, Euclidean route); reviewer reproduced the unrounded value to <= 3e-170 rel and confirmed 0/640 shortfalls", "value is a bare per-graph Born interference: gauge dependent, not a channel total", "topology: 7-edge open top line, one triple-gluon vertex, 3 gluon propagators; export chart FamId", "R valuation -1, max master order used +2; masters used 34, of which 7 analytically verified (tadpole x tadpole / tadpole x bubble, max |A-exact| 3.88e-48); the rest RustFlow-only", "relative precision max u_abs/|X| (orders >= -2): exp|mu=mt 7.26e-06, raw|mu2=1 4.88e-05", "repo overlap: 0 numeric matches in the repository at >= 12 significant digits, all 62 nonzero re/im components x 4 charts, both signs", "within-set partner D3460: eps^-2 re and eps^-1 re identical (<= 1.8e-40 rel, all 4 charts); distinct graphs (distinct stable IDs and propagator sets) separated at eps^0/eps^+1 re by up to 2.3e+04 x combined u (exp|mu=mt eps^1 re). Never sum or deduplicate the pair as one graph"]}, "numerator": {"D1435": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D1438": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D1466": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D1478": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D1480": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D1484": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D1518": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D1521": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D1549": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D1561": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D1563": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D1567": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D3427": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D3460": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D3467": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}}, "unmet": ["D3447 HELD from this release (release-steward decision, precision only): the 16th graph certified by Claude Opus 5.5 (release-with-label, exact outward u_abs) has worst u_abs/|X| = 1.87e-02 in exp|mu=mt and 1.85e-01 (a 19% relative error) in raw|mu2=1, from a 7.0e6 x reduction-coefficient cancellation in chart FamBeam (all masters well determined). It is held pending a higher-digit master refresh; no value, u_abs or stable id of D3447 is printed in this package (its eps^-2 and eps^-1 Re coincide with the shared poles printed for D3427), and it stays not_started in the dashboard. Its crossing partner D3427 carries the same eps^-2 and eps^-1 Re at 5.99e-06 relative precision (exp|mu=mt) and is released.", "D3460 LOW PRECISION (release label): worst u_abs/|X| = 1.0e-3 in exp|mu=mt (9.92e-04) and 1.5e-3 in raw|mu2=1 (1.52e-03), from a 4.0e5 x reduction-coefficient cancellation in chart FamBeamHeavy; u_abs is exact and outward. The other 14 graphs have u_abs/|X| <= 1.1e-04 in every chart.", "Within-set shared poles D3460/D3467 (label, never deduplicate): identical eps^-2 Re and eps^-1 Re. The certification states <= 1.8e-40 relative; the release recomputation from the printed values finds <= 2.8e-39 relative (largest at eps^-1, exp|mu=mt), still <= 1.5e-34 of the combined u_abs. The pair is clearly distinct at eps^0 and eps^+1 Re: up to 2.3e+04 x combined uncertainty (exp|mu=mt eps^+1), but only 9.05 x at the weakest (raw|mu2=1 eps^0; the mu2=1 charts give 9 to 59 x).", "Analytic-check precision (honest scope): the double tadpoles agree with their closed forms to <= 1.96e-48, and 32 / 35 analytic checks pass <= 4e-48. The other 3 are unused tadpole x on-shell-bubble masters of the M5a08cd7164 FamId bank, which differ by 1.735e-44 at eps^+3 (1.9e-36 of the allowance). They have zero effect on any of the 15 graphs. The producer\'s worst-case 1.96e-48 is not a bound for every bank master.", "Standing labels on every graph: single numerator exporter (no second numerator export, no clean-room numerator check); single-route RustFlow master uncertainty (A/B fits of one engine, empirical, verified_digits 10); archived500 only; same-checkpoint fresh-prime check (stored RustRed points at primes 900/901, 189,288 residues with 0 mismatches over the 16 certified graphs; no independent IBP reduction); 300 / 300 licensed Symbolica Q*L == P witnesses; bare per-graph gauge-dependent Born interference; master banks not shipped; transitive rug symbols in the hkc/RustFlow binaries (no direct rug calls).", "Front tag: these are Front C gluon graphs (cell gg-two_loop_born-0). The certification run was dispatched as Front D Wave 3; the published record keeps the producer\'s front tag C.", "Dashboard not updated by this commit (by design): 15 pending moves for the dashboard steward; public two-loop 2,586 -> 2,601 / 4,482 = 58.0%; gg-two_loop_born-0 1,658 -> 1,673 / 3,313."], "cert_failed": {"certification": ["G0 analytic gate (<= 4e-48) NOT met for 3 bank masters (bank-level, zero impact on the 16): bank M5a08cd7164 (FamId) masters [0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0], [0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 0], [1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0] are tadpole x on-shell bubble(0, m_t; p^2 = m_t^2). Bank A deviates from the exact closed form exp(2 gE eps) Gamma(1+eps)^2/((1-eps)(1-2eps) eps^2), checked independently, by 1.735e-44 at eps^+3 and 5.5e-45 at eps^+2. Orders <= +1 are within 1.2e-53, and the reviewer\'s 60-digit quadrature matches the closed form to 2.2e-55. The deviation is 1.9e-36 of the declared allowance. None of the 16 graphs uses these masters (propagated impact exactly 0). The producer\'s \'worst_tadpole_absolute 1.96e-48\' covers only double tadpoles and must not be cited for these masters.", "LOW PRECISION, release-with-label: D3447 (FamBeam) has max u_abs/|X| = 1.87e-02 in exp|mu=mt and 1.85e-01 in raw|mu2=1. D3460 (FamBeamHeavy) has 9.92e-04 and 1.52e-03. Cause: reduction coefficients cancel by 7.0e6 x (D3447) and 4.0e5 x (D3460), against 10-480 x for the other 14, while every master involved is well determined (allowance ~1e-9). Their crossing partners D3427 (6.0e-6) and D3467 (7.3e-6) carry the same eps^-2 and eps^-1 information at much higher precision. The release steward may prefer to hold D3447; this review certifies its u_abs as exact and outward.", "Within-set shared poles (label, not withheld): D3427/D3447 and D3460/D3467 have identical eps^-2 re AND eps^-1 re (<= 1.8e-40 rel, all charts). They are distinct graphs with distinct stable IDs and propagator sets. eps^0/eps^+1 re separate by 238 x and 2.3e+04 x combined u. In the mu2=1 charts, D3427/D3447 eps^0 and eps^+1 re agree within combined u (0.095 x, 0.50 x), so the pair is resolved only in the mu=mt charts. Same-propagator-multiset pairs D1435/D1438, D1466/D1480, D1518/D1521 and D1549/D1563 differ at every order (>= 412 x u). Closed-top-loop orientation pairs: 0 (no graph has a closed fermion loop).", "G2 repo-wide overlap: 0 numeric hits. The >= 16 and 12-16 significant-figure classes were both scanned over every nonzero component (992 = 16 graphs x 4 charts x re/im, significant or not) in all 6287 tracked files at 119a12f123fe, plus HEAD blobs of the 40 modified files, plain/.gz/.xz. Stable IDs appear only in 3 metadata files per graph (0 value-bearing). Allow-list needed by the release steward: none.", "Reviewer-process disclosures. (a) The Wave 2 G2 in-worker positive control built its opposite-sign literal as -|x|. When the first component is negative, both injected literals have the same sign. The first Wave 3 G2 run therefore reported controls False and was discarded; the scanner was correct. The control now flips the sign properly, the rerun has all 96 x 3 controls True, and the superseded report is kept in the certification\'s work files (g2_report.superseded-control-bug.json). The Wave 2 Part B certification was unaffected: its first component was positive and its controls passed. (b) The first closed-form G0b attempt (200-digit Cauchy contour) was aborted after about 8 CPU-min and replaced with the pole-free closed form. (c) The first G1 run crashed on log10(0) at exact-zero orders eps^-8..-5 and was fixed before any result was used.", "Repository HEAD drift during review: started at 60e9942b; the release-steward/coordinator commit 119a12f1 (dashboard v58 recount, 12 dashboard files) landed mid-review. G2 was re-run in full at 119a12f1 with 0 numeric hits, 0 value-bearing ID records and all controls True. The 60e9942b scan (also 0/0) is kept in the certification\'s work files (g2_report.head-60e9942b.json). The serving checkout\'s working-tree status stayed at 64 lines / 83aff241 throughout.", "Standing scope (zero-Cargo mandate): no RustRed or RustFlow rerun; no independent IBP reduction or second numerator export. Fresh-prime residues are the stored same-checkpoint points (primes 900/901), re-derived exactly. RustFlow masters are single-route (A/B are two fits of one engine) with empirical uncertainty.", "Chart transport between published charts closes to 1e-143..1e-149 relative on 9 graphs, consistent with the 145-digit bank strings (|A - exp(2 gE eps) raw| <= 8.5e-145). That is far below u: 0 violations.", "Environment note: the licensed Symbolica wheel is symbolica-3.0.3 but symbolica.__version__ reports \'3.0.2\' (is_licensed() == True)."]}, "num_failed": {}, "producer_disclosures": {"producer_milestone": ["16 new four-chart graphs, below the 50-graph target.", "All 70 previously open Front D graphs and all four newly completed Front D reductions still need masters. The 16 new contractions are all Front C gluon graphs.", "M5a08cd7164 covers 97 of 172 identity-chart candidates through six lines. 1 negative ISP candidate remains excluded pending translation.", "M477c971056 covers 132 of 195 identity-chart candidates through six lines. 1 negative ISP candidate remains excluded pending translation.", "No selected leading-colour qqbar reduction on Front C was completed at the snapshot.", "The first local launcher attempts lacked the license environment and aborted or were stopped before any usable output. All retained results used the licensed environment. Some later sectors failed numerical or symbolic checks or exceeded CPU limits.", "The supplied warm binaries include transitive rug symbols via Symbolica. No direct rug calls. Empirical error estimates only. No independent certification or release.", "status partial (the producer milestone covers the whole wave-3 harvest; its 16 contracted graphs are Front C gluon graphs of M5a08cd7164, complete in all four charts; 15 are released here and D3447 is held)"]}, "provenance": "Producer provenance (GPT 6.3 Astra): HEPKit only. RustRed exact Q(d) reductions (rustred 7142e80e, graphs af92d53d) verified at fresh primes; licensed Symbolica exact truncated Laurent quotients with exact Q*L == P witnesses; RustFlow master banks (rustflow 8e5cb6cf), certified window eps^-4..eps^+3; hkc (sha256 e63a1df32905...) 640-bit licensed Symbolica Float/Complex contraction in four charts with outward ceiling u_abs. No bespoke C, FLINT, MPFR, libmodibp, PARI/GP or standalone rug code. Release recomputation of the exact u_abs: licensed Symbolica 1400-bit Float.", "credits": {"producer": "GPT 6.3 Astra", "release_packaging": "Claude Opus 5.5", "independent_cross_model_certification": "Claude Opus 5.5 (16-graph Front C certification, fresh context, HEPKit-only)", "clean_room_numerator_checks": "none (single numerator exporter)"}, "credit_models": ["GPT 6.3 Astra", "Claude Opus 5.5"], "producer_model": "GPT 6.3 Astra", "reviewer_models": ["Claude Opus 5.5"], "verdict": "15/15 release-with-label (D3447 held)", "auth": "AUTHORIZED for public benchmark release by the independent cross-model HEPKit-only certification of Claude Opus 5.5 (16-graph Front C certification: CERTIFIED release-with-label for 16/16, withheld none; certification content digest 89227f53a50d2b7a...), with every mandatory certification label carried per graph. The release steward publishes 15 of the 16 and holds D3447 for precision. Graph-only release: no master bank is shipped.", "transformations": ["certification texts that name workspace aliases, the release-steward slot or the producer run tag are restated with them written out (the repository, the serving checkout, the release steward, the certification\'s work files, the GPT 6.3 Astra wave-3 run); no other change", "the producer milestone carries workspace scripts, cluster paths and unrelated batch items; its failed_or_unmet_first items are given verbatim, the remaining content is pinned by SHA-256 and content digest in manifest.json", "per-graph producer file locations and process metadata are omitted (the complete producer graph records are pinned by digest in manifest.json)", "the certification covers 16 graphs; its texts about the held graph D3447 are carried verbatim, but no value, u_abs or stable id of D3447 is printed in this package"], "dispositions": {"D1435": "release-with-label", "D1438": "release-with-label", "D1466": "release-with-label", "D1478": "release-with-label", "D1480": "release-with-label", "D1484": "release-with-label", "D1518": "release-with-label", "D1521": "release-with-label", "D1549": "release-with-label", "D1561": "release-with-label", "D1563": "release-with-label", "D1567": "release-with-label", "D3427": "release-with-label", "D3460": "release-with-label", "D3467": "release-with-label", "D3447": "held from this release (precision; certified release-with-label)", "M5a08cd7164": "not shipped (provenance digest only)", "M5a08cd7164_FamHeavy": "not shipped (provenance digest only)", "M5a08cd7164_FamBeam": "not shipped (provenance digest only)", "M5a08cd7164_FamBeamHeavy": "not shipped (provenance digest only)"}, "master_banks": {"M5a08cd7164": {"file": "masters_M5a08cd7164_rustflow.json", "sha256": "553ee64b3c1ac5629ae7584e8e21b5fe87356164fac1ffd0e36e37d38f7e5312", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1435", "D1438", "D1561", "D3467"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)", "analytic_check_note": "3 unused tadpole x on-shell-bubble masters [0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0], [0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 0], [1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0] differ from the exact closed form by 1.735e-44 at eps^+3 (1.9e-36 of allowance); zero effect on the 15 graphs"}, "M5a08cd7164_FamHeavy": {"file": "masters_M5a08cd7164_FamHeavy_rustflow.json", "sha256": "b61ec09f20a2e29921ef6fa413b71ccabd0819cf783abf066d01633f524d6c84", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1466", "D1480", "D1567", "D3427"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M5a08cd7164_FamBeam": {"file": "masters_M5a08cd7164_FamBeam_rustflow.json", "sha256": "496e823bfd9e15f46dd62a37c5ccab6b44fc916e9674a5a75717475a2f6ea433", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1478", "D1518", "D1521"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M5a08cd7164_FamBeamHeavy": {"file": "masters_M5a08cd7164_FamBeamHeavy_rustflow.json", "sha256": "e8f550aaa45031499c7831dd56e378d1654311b2537eef4270924134d9408100", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1484", "D1549", "D1563", "D3460"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}}, "label_rule": "Every graph carries all standing labels plus its additional_labels and the certification\'s own labels. All 15 graphs are released with label; the 16th certified graph D3447 is held from this release (not withheld by the certification).", "extra_results": {"u_abs_rounding": {"rule": "outward ceiling: u_abs = ROUND_CEILING(u_abs_exact_45d, 6 significant digits) on every chart x order entry, applied by the producer and confirmed at release; central values unchanged", "producer_mode": "outward_ceiling", "exact_recomputation": "licensed Symbolica 1400-bit Float from the pinned exact R_r(eps) Laurent rationals (series_sha256) and RustFlow banks (bank_sha256); identical to the certification\'s exact rebuild", "entries": 600, "entries_raised_from_producer": 0, "producer_shortfall_entries": 0, "producer_max_shortfall_rel": 0.0, "published_shortfall_entries": 0, "certification_reported_shortfalls": "0/640 over the 16 certified graphs (0/600 over the 15 released)"}, "scope_note": "15 bare single-graph two-loop n_l^0 gg Born interferences of the producer\'s Front C (cell gg-two_loop_born-0, integral family M5a08cd7164) at the archived 500 GeV event: D1435, D1438, D1466, D1478, D1480, D1484, D1518, D1521, D1549, D1561, D1563, D1567, D3427, D3460, D3467. The 16th certified graph D3447 is held for precision. The package name follows the producer\'s M5a08cd7164 / M477c971056 Front C harvest; all 15 graphs are M5a08cd7164. Public two-loop count 2,586 -> 2,601 / 4,482 (58.0%).", "families": ["M5a08cd7164"], "front": "C"}, "inputs_sha256": {"producer_results": "17a167d87a354f1b16d720b8e0ead06a83cc61b4bfc7c9195dc4ebff6bff2653", "producer_milestone": "c106734ca7c9765e3b587ce00fbf36199ec17892f910d50ba5b7770bd0c39726", "certification": "de140b83e18a63edfefb9b9e9a9e5d4e2556028cff0b472a32ee01cfacf1a577", "release_exact_u_abs_recomputation": "5f2bd799bd5bc634cd403fe9ccb921fa7e262cc3aeb76aa33bee3bded394f59b"}, "inputs_content_sha256": {"producer_milestone": "4eaf7da6d8f0e1587af41c3196626da13371fc45c483921d752353e139f4d0cb", "certification": "89227f53a50d2b7a712cb3ca3a8677e6976cde2327584636a78cfdc3d2e897b4"}, "value_digests": {"cf408d680e9a4215751edc2d1871554e|gg-two_loop_born-0": "af04b4476407f61ad3cab472b632f45def1370ecd44a258674eb177906584b4b", "cb16c54c60a4e58db9a49663d33c2c7e|gg-two_loop_born-0": "9620ccfcf37fb13c5c70804144da239562916adb9a8348489189c429da142254", "72fdd4cac8d9ffadd68de9eed9fef002|gg-two_loop_born-0": "42195bf3663042c5df92a159405349dc5228ac6cda7d472545116c64aa9ae4d2", "edae48892c5f9223b6c9346dad6ad45c|gg-two_loop_born-0": "e434311314de15017bb76784ea60cbbfecb1a4f4d905ee0c4b9cf533c24736a0", "c88f04026b2fd25f70b6bf4214833e20|gg-two_loop_born-0": "2bb7cd6963f389f976e87b6d3674ffa1f14ee3d2b0250d9acd32688eafb57350", "e7c00a5c09c923c73d8997541be903e4|gg-two_loop_born-0": "7d172ffc9a4ea70ace1f6d9837e69adc2aa9242bdcc1a778f57f40317ca6558b", "4dacb061473f84759fcb1b30e4dd884e|gg-two_loop_born-0": "b4f38b91fe21991f8afdaba2b31a87dc748f79b9f69c569f06e486f5bb299664", "08ea63db97c38c6de450d5679fa85f7e|gg-two_loop_born-0": "3e159297a545101ad17b30ced9ea312c685aed8b584d8837ba32c63085139b38", "b7c710f59e58ba0d013a28f2a66b2302|gg-two_loop_born-0": "59a234ac31a4794a295033015ef9aebf3bfee0e62229dcd585f4842fbb7026b3", "31cca1fdccbb5883e175737179d7075c|gg-two_loop_born-0": "3084342290dc1140f8278ec77629fc73e0889b7212c9b0924b55c9767089a368", "839fd228b0c12abf9b62fe45e0ef7120|gg-two_loop_born-0": "1ce8ae46393a3fad601b9a9740d156cdcf6cc1ce6b50be9ff2dcc473a2a39364", "f4837701572312276835d657e85536e4|gg-two_loop_born-0": "00971c2f91d6c5d9b5f70b258960f5e21c478b6b43371fb71f29fc47c3b4f456", "f5a725d581894f040c8f87f744f74c11|gg-two_loop_born-0": "8756ca6a69f1923e299287a0f131ed5c8901658d4844881797828fb2d8337f5b", "5ead0bf2cd4dd82e60a7556fcb57d38b|gg-two_loop_born-0": "ad5677e51677a47db4e48bc75bebd9dc76937531c1e76b0a8503df7693534170", "0913928c67ff8d36fd1248aee33518cf|gg-two_loop_born-0": "d5d4e46be942fa2d8ccde09f2efd2e745ba14cd1e1e193952a26febadf1dfb5a"}, "record_digests": {"cf408d680e9a4215751edc2d1871554e|gg-two_loop_born-0": "e86c1835371ed3a989f81e484db388e92fa42466c11cb092643d9ea9a06055aa", "cb16c54c60a4e58db9a49663d33c2c7e|gg-two_loop_born-0": "2671559648c059c88a508375c58d5e72eddfe4a4d52e6d90322b01f7dacdf5e2", "72fdd4cac8d9ffadd68de9eed9fef002|gg-two_loop_born-0": "6150f539f745a0147e517bff8f8e42eb2edca074280b6d336bd353a189358d4e", "edae48892c5f9223b6c9346dad6ad45c|gg-two_loop_born-0": "bb54a8b5640ce2a6618364dc9600196ae1614dd3f54f2af475c29719a2b1c1f7", "c88f04026b2fd25f70b6bf4214833e20|gg-two_loop_born-0": "c9365bdb61dbc688ab231686ba2d865274799d1ccddd0dc81dd22d0841841ca7", "e7c00a5c09c923c73d8997541be903e4|gg-two_loop_born-0": "0cbc17c3431578ed7b079f7b587001f4a2139d3f9b509629384d05bebcb54054", "4dacb061473f84759fcb1b30e4dd884e|gg-two_loop_born-0": "98b9c2e84a611169abff46a73d080a66ff4096e68372257dbb4c90818775e07f", "08ea63db97c38c6de450d5679fa85f7e|gg-two_loop_born-0": "279e2db4b74dc6cfecb244af4441f1a143024a6f5fb4e934f5515d67f7bea506", "b7c710f59e58ba0d013a28f2a66b2302|gg-two_loop_born-0": "d2ad570a7cc229db0b9f7a0382dbb4ffdf98a331b8c9268f059ffbf532244e91", "31cca1fdccbb5883e175737179d7075c|gg-two_loop_born-0": "0fb715855147fb2c0784cf082c04b09cb123de87186499fb8636523e297a6bf4", "839fd228b0c12abf9b62fe45e0ef7120|gg-two_loop_born-0": "8b6b041db6e3a7cbb3253c9ebd9c077831226be9324a8bb6536479a969fdd3ac", "f4837701572312276835d657e85536e4|gg-two_loop_born-0": "7b7fbcd9d8eaf33d6b3ff3fc576a5cc2212ec7212b1bc171690acd6c8c23ceed", "f5a725d581894f040c8f87f744f74c11|gg-two_loop_born-0": "8021db21663745c74ee62e040cb43f8098026e0969044df94b0622d5e74491fa", "5ead0bf2cd4dd82e60a7556fcb57d38b|gg-two_loop_born-0": "05dc0dcad88694e3817a93c90deb4278dfe49e86c504dd3ecd2772b9b3cd78ec", "0913928c67ff8d36fd1248aee33518cf|gg-two_loop_born-0": "054d9c5b4d44865a0469f043028094e12d78d91117446869990681536a1db820"}, "counts": {"before": {"dashboard_complete": 2586, "pending_moves": 0, "total_complete": 2586, "total_graphs": 4482, "cells": {"gg-two_loop_born-0": [1658, 3313], "qqbar-two_loop_born-0": [398, 639]}}, "after": {"total_complete": 2601, "total_graphs": 4482, "cells": {"gg-two_loop_born-0": [1673, 3313], "qqbar-two_loop_born-0": [398, 639]}}}, "family_census": {"by_family": {"M5a08cd7164": {"dashboard_n_l0_graphs_of_family": 48, "public_before_this_package": 8, "this_package": 15, "public_after": 23, "open_after": 25}}, "note": "n_l^0 graphs per integral family in the dashboard tables at the base revision (cells gg-two_loop_born-0 and qqbar-two_loop_born-0); no pending package moves (the dashboard tables at the base revision already count every earlier package)"}, "closures": {}, "dashboard_move": {"graphs": 15, "from": "not_started", "to": "complete (release with label)", "applies_after": [], "public_two_loop": "2,586 -> 2,601 / 4,482 (57.7% -> 58.0%)", "cells": {"gg-two_loop_born-0": "1,658 -> 1,673 / 3,313"}, "families": {"M5a08cd7164": "8 -> 23 / 48 public (25 open)"}, "held": "D3447 stays not_started", "baseline": "dashboard tables at the base revision (2,586 complete; no pending moves)"}, "findings": {"a_inventory_scope": {"statement": "15 bare single-graph two-loop n_l^0 gg Born interferences of the producer\'s Front C (cell gg-two_loop_born-0, integral family M5a08cd7164) at the archived 500 GeV event: D1435, D1438, D1466, D1478, D1480, D1484, D1518, D1521, D1549, D1561, D1563, D1567, D3427, D3460, D3467. The 16th certified graph D3447 is held for precision. The package name follows the producer\'s M5a08cd7164 / M477c971056 Front C harvest; all 15 graphs are M5a08cd7164. Public two-loop count 2,586 -> 2,601 / 4,482 (58.0%).", "targets": 16, "released": 15, "withheld": 1, "withheld_graphs": ["D3447"], "withheld_by": "release steward (precision), not by the certification", "family_public_before": {"M5a08cd7164": 8}, "family_public_after": {"M5a08cd7164": 23}}, "b_certification": {"reviewer": "Claude Opus 5.5", "verdict": "CERTIFIED: release-with-label for 16/16 (D1435, D1438, D1466, D1478, D1480, D1484, D1518, D1521, D1549, D1561, D1563, D1567, D3427, D3447, D3460, D3467); withheld: []", "failed_or_unmet_first_items": 9, "content_sha256": "89227f53a50d2b7a712cb3ca3a8677e6976cde2327584636a78cfdc3d2e897b4", "negative_controls": "6/6", "scope": "exact Fraction and licensed Symbolica Laurent rebuild and Q*L == P witnesses, stored fresh-prime residues re-derived, 200-digit four-chart contraction, chart transport, zero floors and high poles, analytic master checks, repository-wide overlap scan, loud negative controls; no RustRed or RustFlow rerun"}, "c_master_banks": {"M5a08cd7164": {"file": "masters_M5a08cd7164_rustflow.json", "sha256": "553ee64b3c1ac5629ae7584e8e21b5fe87356164fac1ffd0e36e37d38f7e5312", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1435", "D1438", "D1561", "D3467"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)", "analytic_check_note": "3 unused tadpole x on-shell-bubble masters [0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0], [0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 0], [1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0] differ from the exact closed form by 1.735e-44 at eps^+3 (1.9e-36 of allowance); zero effect on the 15 graphs"}, "M5a08cd7164_FamHeavy": {"file": "masters_M5a08cd7164_FamHeavy_rustflow.json", "sha256": "b61ec09f20a2e29921ef6fa413b71ccabd0819cf783abf066d01633f524d6c84", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1466", "D1480", "D1567", "D3427"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M5a08cd7164_FamBeam": {"file": "masters_M5a08cd7164_FamBeam_rustflow.json", "sha256": "496e823bfd9e15f46dd62a37c5ccab6b44fc916e9674a5a75717475a2f6ea433", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1478", "D1518", "D1521"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M5a08cd7164_FamBeamHeavy": {"file": "masters_M5a08cd7164_FamBeamHeavy_rustflow.json", "sha256": "e8f550aaa45031499c7831dd56e378d1654311b2537eef4270924134d9408100", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1484", "D1549", "D1563", "D3460"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}}, "d_clean_room_numerators": "none (single numerator exporter on every graph)", "e_u_abs": {"rule": "outward ceiling: u_abs = ROUND_CEILING(u_abs_exact_45d, 6 significant digits) on every chart x order entry, applied by the producer and confirmed at release; central values unchanged", "producer_mode": "outward_ceiling", "exact_recomputation": "licensed Symbolica 1400-bit Float from the pinned exact R_r(eps) Laurent rationals (series_sha256) and RustFlow banks (bank_sha256); identical to the certification\'s exact rebuild", "entries": 600, "entries_raised_from_producer": 0, "producer_shortfall_entries": 0, "producer_max_shortfall_rel": 0.0, "published_shortfall_entries": 0, "certification_reported_shortfalls": "0/640 over the 16 certified graphs (0/600 over the 15 released)"}, "f_repository_overlap_audit": {"base_revision": "119a12f123fe8d3920ac582f08705c569e7c8565", "files_scanned": 6287, "plain_files": 4596, "gzip_files": 1682, "xz_files": 9, "read_errors": 0, "bytes_scanned_decompressed": 2630945427, "components_scanned": 936, "signed_matches_ge16_digits": 0, "unsigned_matches_ge16_digits": 0, "allow_listed_matches_ge16_digits": 0, "unexplained_matches_ge16_digits": 0, "hits_at_12_digits": 0, "hits_at_12_digits_by_order_part": {}, "finite_order_hits_at_12_digits": 0, "allow_listed_tags": 0, "explained_coincidence_tags_below_16_digits": 0, "positive_controls": "real control (D2928|exp|mu=mt|0|re, a published value) found 2 times in 2 files; in-worker injections (signed and unsigned, plain, gzip, xz) fire in 8 / 8 workers", "stable_id_metadata_mentions": 45, "value_bearing_stable_id_mentions": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "exception_records": 0, "repository_guard_allow_listed_tables": 0, "repository_guard_tables_simulated": 138, "certification_scan": "0 numeric hits (>= 16 and 12-16 significant-figure classes) over 992 components of the 16 certified graphs in all 6287 tracked files at 119a12f1, plus HEAD blobs of 40 modified files, plain/.gz/.xz"}, "g_shared_value_pairs": [{"kind": "crossing", "graphs": ["D3460", "D3467"], "shared_orders": ["-2", "-1"], "separated_orders": ["0", "1"], "min_separation_over_u": "5", "min_separation_observed_over_u": "9.05", "min_separation_at": "raw|mu2=1 eps^0 Re", "max_separation_observed_over_u": "2.30e+04", "max_separation_at": "exp|mu=mt eps^+1 Re", "shared_max_rel": "2.85e-39", "shared_max_over_combined_u": "1.52e-34", "statement": "within-set crossing pair D3460 / D3467: identical eps^-2 Re and eps^-1 Re (shared poles, max relative difference 2.8e-39, at most 1.5e-34 of the combined u_abs, all 4 charts); clearly distinct at eps^0 and eps^+1 Re (9.05 x combined u_abs at the weakest, raw|mu2=1 eps^0; up to 2.3e+04 x, exp|mu=mt eps^+1); distinct stable IDs and propagator sets; never sum or deduplicate as one graph"}], "h_resources": {"remote_submissions": 0, "cost_chf": "0.00", "release_cores": "16 pinned cores", "release_cpu_cap_s": 2400}}, "overlap_record": {"base_revision": "119a12f123fe8d3920ac582f08705c569e7c8565", "files_scanned": 6287, "plain_files": 4596, "gzip_files": 1682, "xz_files": 9, "read_errors": 0, "bytes_scanned_decompressed": 2630945427, "components_scanned": 936, "signed_matches_ge16_digits": 0, "unsigned_matches_ge16_digits": 0, "allow_listed_matches_ge16_digits": 0, "unexplained_matches_ge16_digits": 0, "hits_at_12_digits": 0, "hits_at_12_digits_by_order_part": {}, "finite_order_hits_at_12_digits": 0, "allow_listed_tags": 0, "explained_coincidence_tags_below_16_digits": 0, "positive_controls": "real control (D2928|exp|mu=mt|0|re, a published value) found 2 times in 2 files; in-worker injections (signed and unsigned, plain, gzip, xz) fire in 8 / 8 workers", "stable_id_metadata_mentions": 45, "value_bearing_stable_id_mentions": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "exception_records": 0, "repository_guard_allow_listed_tables": 0, "repository_guard_tables_simulated": 138, "certification_scan": "0 numeric hits (>= 16 and 12-16 significant-figure classes) over 992 components of the 16 certified graphs in all 6287 tracked files at 119a12f1, plus HEAD blobs of 40 modified files, plain/.gz/.xz"}, "exception_records": [], "exception_sha": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945", "coincidences": [], "pairs": [{"kind": "crossing", "graphs": ["D3460", "D3467"], "shared_orders": ["-2", "-1"], "separated_orders": ["0", "1"], "min_separation_over_u": "5", "min_separation_observed_over_u": "9.05", "min_separation_at": "raw|mu2=1 eps^0 Re", "max_separation_observed_over_u": "2.30e+04", "max_separation_at": "exp|mu=mt eps^+1 Re", "shared_max_rel": "2.85e-39", "shared_max_over_combined_u": "1.52e-34", "statement": "within-set crossing pair D3460 / D3467: identical eps^-2 Re and eps^-1 Re (shared poles, max relative difference 2.8e-39, at most 1.5e-34 of the combined u_abs, all 4 charts); clearly distinct at eps^0 and eps^+1 Re (9.05 x combined u_abs at the weakest, raw|mu2=1 eps^0; up to 2.3e+04 x, exp|mu=mt eps^+1); distinct stable IDs and propagator sets; never sum or deduplicate as one graph"}], "guard_allow": {}, "guard_allow_first": null, "results_keys": ["schema", "package", "failed_or_unmet_first", "producer_model", "reviewer_models", "release_steward_model", "credits", "verdict", "release_authorization", "producer_provenance", "certification_failed_or_unmet_first", "numerator_check_failed_or_unmet_first", "producer_disclosures", "public_text_transformations", "dispositions", "held_from_release", "master_banks", "scope_note", "front", "families", "cells", "family_census", "key", "point", "m_t_GeV_exact", "quantity", "normalisation", "conventions", "orders", "units", "uncertainty", "u_abs_rounding", "standing_labels", "additional_labels_by_graph", "label_rule", "findings", "zero_overlap", "dashboard_move", "graphs"], "identity_keys": ["schema", "failed_or_unmet_first", "key", "families", "base_revision", "new_graph_count", "family_census", "dashboard_snapshot_by_cell", "dashboard_snapshot_total_complete", "pending_moves_of_previous_packages", "dashboard_counts", "held_from_release", "previously_published_keys", "zero_overlap", "graphs", "overlap_exceptions", "explained_coincidences_below_16_digits", "shared_value_pairs"], "catalogue_keys": ["schema", "failed_or_unmet_first", "note", "sources", "disclosed_labels", "labels", "dashboard_moves"], "manifest_keys": ["schema", "producer_model", "reviewer_models", "release_steward_model", "base_revision", "inputs_sha256", "inputs_content_sha256", "inputs_roles", "inputs_note", "graph_values_sha256", "producer_record_sha256", "producer_record_note", "exception_registry_sha256", "files_sha256"], "graph_keys": ["key", "display_name", "front", "channel", "integral_family", "integral_chart", "lines", "master_bank", "inventory_family", "certification", "isolated_leading_coefficient", "disposition", "certified_graph_orders", "labels", "additional_labels", "certification_labels", "clean_room_numerator", "dashboard_move", "values", "eps1_beyond_science_orders", "eps1_status", "vanishing_orders_m8_to_m5", "producer_checks"], "entry_keys": ["re", "im", "u_abs", "u_abs_producer", "u_abs_exact_45d", "route_AB", "numerical_zero", "u_rel"], "value_fields": ["values", "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5"], "science_orders": [-4, 0], "vanishing": true, "high_pole_orders": [-4, -3], "high_pole_orders_by_graph": {"D1435": [], "D1438": [], "D1466": [], "D1478": [-4, -3], "D1480": [], "D1484": [-4, -3], "D1518": [], "D1521": [], "D1549": [], "D1561": [-4, -3], "D1563": [], "D1567": [-4, -3], "D3427": [-4, -3], "D3460": [-4, -3], "D3467": [-4, -3]}, "u_abs_digits": 6, "min_value_digits": 185, "transport_rel_tol": "1e-170", "rounding": {"mode": "outward_ceiling", "record": {"rule": "outward ceiling: u_abs = ROUND_CEILING(u_abs_exact_45d, 6 significant digits) on every chart x order entry, applied by the producer and confirmed at release; central values unchanged", "producer_mode": "outward_ceiling", "exact_recomputation": "licensed Symbolica 1400-bit Float from the pinned exact R_r(eps) Laurent rationals (series_sha256) and RustFlow banks (bank_sha256); identical to the certification\'s exact rebuild", "entries": 600, "entries_raised_from_producer": 0, "producer_shortfall_entries": 0, "producer_max_shortfall_rel": 0.0, "published_shortfall_entries": 0, "certification_reported_shortfalls": "0/640 over the 16 certified graphs (0/600 over the 15 released)"}, "producer_shortfalls": {"D1435": {"entries": 0, "max_rel": 0.0}, "D1438": {"entries": 0, "max_rel": 0.0}, "D1466": {"entries": 0, "max_rel": 0.0}, "D1478": {"entries": 0, "max_rel": 0.0}, "D1480": {"entries": 0, "max_rel": 0.0}, "D1484": {"entries": 0, "max_rel": 0.0}, "D1518": {"entries": 0, "max_rel": 0.0}, "D1521": {"entries": 0, "max_rel": 0.0}, "D1549": {"entries": 0, "max_rel": 0.0}, "D1561": {"entries": 0, "max_rel": 0.0}, "D1563": {"entries": 0, "max_rel": 0.0}, "D1567": {"entries": 0, "max_rel": 0.0}, "D3427": {"entries": 0, "max_rel": 0.0}, "D3460": {"entries": 0, "max_rel": 0.0}, "D3467": {"entries": 0, "max_rel": 0.0}}, "ceiling_table": []}, "zero_pattern": {"D1435": [["raw|mu=mt", -4, false], ["raw|mu=mt", -3, false], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, false], ["exp|mu=mt", -3, false], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, false], ["raw|mu2=1", -3, false], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, false], ["exp|mu2=1", -3, false], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D1438": [["raw|mu=mt", -4, false], ["raw|mu=mt", -3, false], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, false], ["exp|mu=mt", -3, false], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, false], ["raw|mu2=1", -3, false], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, false], ["exp|mu2=1", -3, false], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D1466": [["raw|mu=mt", -4, false], ["raw|mu=mt", -3, false], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, false], ["exp|mu=mt", -3, false], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, false], ["raw|mu2=1", -3, false], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, false], ["exp|mu2=1", -3, false], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D1478": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D1480": [["raw|mu=mt", -4, false], ["raw|mu=mt", -3, false], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, false], ["exp|mu=mt", -3, false], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, false], ["raw|mu2=1", -3, false], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, false], ["exp|mu2=1", -3, false], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D1484": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D1518": [["raw|mu=mt", -4, false], ["raw|mu=mt", -3, false], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, false], ["exp|mu=mt", -3, false], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, false], ["raw|mu2=1", -3, false], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, false], ["exp|mu2=1", -3, false], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D1521": [["raw|mu=mt", -4, false], ["raw|mu=mt", -3, false], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, false], ["exp|mu=mt", -3, false], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, false], ["raw|mu2=1", -3, false], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, false], ["exp|mu2=1", -3, false], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D1549": [["raw|mu=mt", -4, false], ["raw|mu=mt", -3, false], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, false], ["exp|mu=mt", -3, false], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, false], ["raw|mu2=1", -3, false], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, false], ["exp|mu2=1", -3, false], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D1561": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D1563": [["raw|mu=mt", -4, false], ["raw|mu=mt", -3, false], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, false], ["exp|mu=mt", -3, false], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, false], ["raw|mu2=1", -3, false], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, false], ["exp|mu2=1", -3, false], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D1567": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D3427": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D3460": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D3467": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]]}, "conventions": {"raw|mu=mt": "S e^{-2 gamma_E eps}", "exp|mu=mt": "S", "raw|mu2=1": "S e^{(2L - 2 gamma_E) eps}", "exp|mu2=1": "S e^{2 L eps}", "L": "ln(1/m_t^2)"}, "normalisation": "X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1)", "quantity": "signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, \'t Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg: physical polarisation sums as in the exporter (calibrated against the public opposite-beam-reference values)", "point": "archived 500 GeV event, m_t = binary64(173.3) GeV", "uncertainty": "u_abs = ROUND_CEILING to 6 significant digits of u_abs_exact_45d = K sum_k |f_k| sum_r |rho_r| (10 x alias + |A - B| + (|Re A| + |Im A|) 10^-(string digits of Re A - 1)) + |route A - route B| (bank comparison allowances, exact |A - B|, Euclidean route; f_k the chart factors), as printed by the producer and recomputed at release; u_abs_producer = the producer\'s print (identical); values printed to 185 significant digits, route_AB = |route A - route B|; numerical_zero: max(|re|, |im|) <= u_abs; u_rel = u_abs / max(|re|, |im|)", "orders": "science orders eps^-4..eps^0 in values; eps^+1 in eps1_beyond_science_orders (all graphs); eps^-8..eps^-5 in vanishing_orders_m8_to_m5 as diagnostic numerical zeros; eps^-4 and eps^-3 are genuine nonzero poles for the 8 graphs D1435, D1438, D1466, D1480, D1518, D1521, D1549, D1563 and numerical zeros for the other 7"}')
NAME = SPEC["name"]
HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verify.py", "verification_summary.json"]
PINNED = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
CHARTS = ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"]
getcontext().prec = 260


def sha(b): return hashlib.sha256(b).hexdigest()
def canon(o): return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()
def dump(o): return (json.dumps(o, indent=1, ensure_ascii=False) + "\n").encode("utf-8")
def key(g): return g["key"]["stable_id"] + "|" + g["key"]["cell"]
def vdig(g): return sha(canon({k: g.get(k) for k in SPEC["value_fields"]}))
def J(F, n): return json.loads(F[n])


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


# ---------------------------------------------------------------- constants in decimal arithmetic
def gamma_e(prec):
    """Euler-Mascheroni constant by the Brent-McMillan algorithm (error ~ pi e^(-4n))"""
    with localcontext() as c:
        c.prec = prec + 20
        n = int(prec * 0.5757) + 10
        A = -Dm(n).ln(); B = Dm(1); U = A; V = B; k = 1; n2 = Dm(n * n)
        eps = Dm(10) ** (-(prec + 15))
        while True:
            B = B * n2 / (k * k); A = (A * n2 / k + B) / k
            U += A; V += B; k += 1
            if k > 3 * n and abs(A) < eps * abs(U) and B < eps * V:
                break
        return +(U / V)


MT = Fraction(3048725841497293, 17592186044416)
GAMMA = gamma_e(250)
LOGINV = (Dm(MT.denominator) * Dm(MT.denominator) / (Dm(MT.numerator) * Dm(MT.numerator))).ln()
SHIFT = {"raw|mu=mt": -2 * GAMMA, "exp|mu=mt": Dm(0), "raw|mu2=1": 2 * LOGINV - 2 * GAMMA, "exp|mu2=1": 2 * LOGINV}


def qn(d, mode):
    """round d to SPEC u_abs_digits significant digits in the given direction"""
    if d == 0:
        return Dm(0)
    e = d.adjusted()
    return d.scaleb(-e).quantize(Dm(1).scaleb(-(SPEC["u_abs_digits"] - 1)), rounding=mode).scaleb(e)


def sigdigits(s):
    m = s.lstrip("+-").replace("E", "e").split("e")[0]
    return len(m.replace(".", "").lstrip("0"))


def half_ulp(s):
    d = Dm(s)
    if d == 0:
        return Dm(0)
    return Dm(5).scaleb(d.adjusted() - sigdigits(s))


# ---------------------------------------------------------------- iteration helpers
def graphs(r): return r["graphs"]
def gby(r, n): return [g for g in r["graphs"] if g["display_name"] == n][0]


def all_entries(g):
    out = []
    for c in CHARTS:
        for o, e in g["values"][c].items():
            out.append((c, int(o), e, "values"))
        if g.get("eps1_beyond_science_orders"):
            out.append((c, 1, g["eps1_beyond_science_orders"][c], "eps1"))
        if g.get("vanishing_orders_m8_to_m5"):
            for o, e in g["vanishing_orders_m8_to_m5"][c].items():
                out.append((c, int(o), e, "vanishing"))
    return out


def chart_series(g, c):
    s = {}
    for chn, o, e, where in all_entries(g):
        if chn == c:
            s[o] = e
    return s


# ---------------------------------------------------------------- checks
def c_manifest(F, ctx):
    lines = F["MANIFEST.sha256"].decode().splitlines()
    pins = {}
    for ln in lines:
        h, _, n = ln.partition("  ")
        pins[n] = h
    need(sorted(pins) == sorted(FILES), "MANIFEST file list mismatch")
    for n in FILES:
        need(pins[n] == sha(F[n]), "MANIFEST digest mismatch: " + n)
    m = J(F, "manifest.json")
    for n in PINNED:
        need(m["files_sha256"].get(n) == sha(F[n]), "manifest files_sha256 mismatch: " + n)
    need(m["inputs_sha256"] == SPEC["inputs_sha256"], "manifest input pin mismatch")
    need(m["inputs_content_sha256"] == SPEC["inputs_content_sha256"], "manifest input content pin mismatch")
    need(m["base_revision"] == SPEC["base"], "manifest base revision mismatch")
    need(m["graph_values_sha256"] == SPEC["value_digests"], "manifest graph value digests mismatch")
    need(m["producer_record_sha256"] == SPEC["record_digests"], "manifest producer record digests mismatch")


def c_schema(F, ctx):
    r = J(F, "results.json"); i = J(F, "identity.json"); c = J(F, "catalogue_entries.json"); m = J(F, "manifest.json")
    for doc, kind, req in ((r, "results", SPEC["results_keys"]), (i, "identity", SPEC["identity_keys"]),
                           (c, "catalogue-entries", SPEC["catalogue_keys"]), (m, "manifest", SPEC["manifest_keys"])):
        need(doc.get("schema") == NAME + "/" + kind + "/v1", "schema string mismatch: " + kind)
        need(list(doc.keys()) == req, "key set or key order mismatch: " + kind)
        need(next(iter(doc)) == "schema" and list(doc.keys())[1] in ("package", "failed_or_unmet_first", "producer_model"), "first keys mismatch: " + kind)
    need(r["package"] == "benchmarks/" + NAME, "package path mismatch")
    for g in graphs(r):
        need(list(g.keys()) == SPEC["graph_keys"], "graph record keys mismatch: " + g["display_name"])
        need(sorted(g["values"].keys()) == sorted(CHARTS), "chart set mismatch: " + g["display_name"])
        for chn in CHARTS:
            for o, e in g["values"][chn].items():
                need(list(e.keys()) == SPEC["entry_keys"], "entry keys mismatch: %s %s %s" % (g["display_name"], chn, o))


def c_identity(F, ctx):
    r = J(F, "results.json"); i = J(F, "identity.json"); c = J(F, "catalogue_entries.json")
    for h in SPEC.get("held", []):
        need(h["display_name"] not in [g["display_name"] for g in graphs(r)] + [x["display_name"] for x in i["graphs"]] + [x["display_name"] for x in c["dashboard_moves"]["graphs"]],
             "held graph published: " + h["display_name"])
        need(h["stable_id"].encode() not in F["results.json"] + F["identity.json"] + F["catalogue_entries.json"], "held graph stable id printed: " + h["display_name"])
    if "held" in SPEC:
        need(r["held_from_release"] == i["held_from_release"] == [{k: v for k, v in h.items() if k != "stable_id"} for h in SPEC["held"]], "held-graph record mismatch")
    need([g["display_name"] for g in graphs(r)] == SPEC["order"], "graph order mismatch")
    need([key(g) for g in graphs(r)] == SPEC["keys"], "graph key mismatch")
    for g in graphs(r):
        t = SPEC["targets"][g["display_name"]]
        for k, v in t.items():
            need(g.get(k) == v, "graph field mismatch: %s %s" % (g["display_name"], k))
        need(g["disposition"] == "release-with-label", "disposition mismatch: " + g["display_name"])
        need(g["certified_graph_orders"] == SPEC["cert_orders"][g["display_name"]], "certified orders mismatch: " + g["display_name"])
    ig = [(x["display_name"], x["stable_id"] + "|" + x["cell"]) for x in i["graphs"]]
    need(ig == list(zip(SPEC["order"], SPEC["keys"])), "identity graph list mismatch")
    for x in i["graphs"]:
        need(x["status_at_base_revision"] == "not_started", "identity status mismatch: " + x["display_name"])
    need(i["base_revision"] == SPEC["base"], "identity base revision mismatch")
    need(i["new_graph_count"] == len(SPEC["order"]), "new graph count mismatch")
    cnt = SPEC["counts"]
    need(i["dashboard_counts"] == cnt, "dashboard counts mismatch")
    b, a = cnt["before"], cnt["after"]
    need(a["total_complete"] == b["total_complete"] + len(SPEC["order"]), "count arithmetic mismatch: total")
    cells = {}
    for k in SPEC["keys"]:
        cells[k.split("|")[1]] = cells.get(k.split("|")[1], 0) + 1
    for cell, (cb, tot) in b["cells"].items():
        need(a["cells"][cell] == [cb + cells.get(cell, 0), tot], "count arithmetic mismatch: " + cell)
    snap = i["dashboard_snapshot_by_cell"]
    need(sum(v["complete"] for v in snap.values()) == b["dashboard_complete"] == i["dashboard_snapshot_total_complete"], "dashboard snapshot sum mismatch")
    need(b["total_complete"] == b["dashboard_complete"] + b["pending_moves"] == b["dashboard_complete"] + sum(x["graphs"] for x in i["pending_moves_of_previous_packages"]),
         "pending move arithmetic mismatch")
    need(sum(v["total"] for v in snap.values()) == b["total_graphs"] == a["total_graphs"], "dashboard snapshot total mismatch")
    fam = SPEC["family_census"]
    need(r["family_census"] == fam == i["family_census"], "family census mismatch")
    per = {}
    for k in SPEC["keys"]:
        f = SPEC["targets"][SPEC["order"][SPEC["keys"].index(k)]]["integral_family"]
        per[f] = per.get(f, 0) + 1
    need(sorted(per) == sorted(fam["by_family"]), "family census family set mismatch")
    for f, x in fam["by_family"].items():
        need(x["this_package"] == per[f], "family census package count mismatch: " + f)
        need(x["public_after"] == x["public_before_this_package"] + x["this_package"], "family census arithmetic mismatch: " + f)
        need(x["open_after"] == x["dashboard_n_l0_graphs_of_family"] - x["public_after"], "family census open mismatch: " + f)
    for k, v in SPEC["closures"].items():
        need(r.get(k) == v and i.get(k) == v, "closure record mismatch: " + k)
    dm = c["dashboard_moves"]
    need([(x["stable_id"] + "|" + x["cell"], x["display_name"], x["from"], x["to"]) for x in dm["graphs"]] ==
         [(k, n, "not_started", "complete (release with label)") for k, n in zip(SPEC["keys"], SPEC["order"])], "dashboard move list mismatch")
    need(dm["public_two_loop"] == {"complete_before": b["total_complete"], "complete_after": a["total_complete"], "total": a["total_graphs"]},
         "dashboard move totals mismatch")
    need(r["dashboard_move"] == SPEC["dashboard_move"], "results dashboard move mismatch")
    need(r["cells"] == cells, "cells count mismatch")


def c_labels(F, ctx):
    r = J(F, "results.json"); i = J(F, "identity.json"); c = J(F, "catalogue_entries.json"); s = J(F, "verification_summary.json")
    rd = F["README.md"].decode("utf-8")
    U = SPEC["unmet"]
    need(r["failed_or_unmet_first"] == U, "failed_or_unmet_first mismatch: results")
    need(i["failed_or_unmet_first"] == U, "failed_or_unmet_first mismatch: identity")
    need(c["failed_or_unmet_first"] == U, "failed_or_unmet_first mismatch: catalogue")
    need(s["failed_or_unmet_first"] == U, "failed_or_unmet_first mismatch: summary")
    p0 = rd.find("\n## failed_or_unmet_first\n")
    need(0 <= p0 < rd.find("\n## Credits"), "README failed_or_unmet_first is not first")
    for u in U:
        need(("- " + u) in rd, "README misses failed_or_unmet_first item: " + u[:40])
    need(r["standing_labels"] == SPEC["standing"] == c["disclosed_labels"] == c["labels"]["standing_labels"], "standing labels mismatch")
    for k, (idx, ph) in enumerate(SPEC["label_phrases"]):
        need(ph in SPEC["standing"][idx], "standing label phrase missing: " + ph)
    for n, lab in enumerate(SPEC["standing"]):
        need(("%d. %s" % (n + 1, lab)) in rd, "README misses standing label %d" % (n + 1))
    need(r["additional_labels_by_graph"] == SPEC["additional"] == c["labels"]["additional_labels_by_graph"], "additional labels mismatch")
    for g in graphs(r):
        n = g["display_name"]
        need(g["labels"] == SPEC["standing"], "graph standing labels mismatch: " + n)
        need(g["additional_labels"] == SPEC["additional"][n], "graph additional labels mismatch: " + n)
        need(g["certification_labels"] == SPEC["cert_labels"][n], "certification labels mismatch: " + n)
        need(g["clean_room_numerator"] == SPEC["numerator"][n], "clean-room numerator record mismatch: " + n)
        for ph in SPEC["graph_phrases"][n]:
            need(any(ph in a for a in g["additional_labels"]), "graph label phrase missing: %s %s" % (n, ph))
        for a in g["additional_labels"]:
            need(a in rd, "README misses additional label: %s %s" % (n, a[:40]))
        for a in g["certification_labels"]:
            need(a in rd, "README misses certification label: %s %s" % (n, a[:40]))
    need(r["certification_failed_or_unmet_first"] == SPEC["cert_failed"], "certification failed_or_unmet_first mismatch")
    for lst in SPEC["cert_failed"].values():
        for u in lst:
            need(("- " + u) in rd, "README misses certification item: " + u[:40])
    need(r["numerator_check_failed_or_unmet_first"] == SPEC["num_failed"], "numerator check failed_or_unmet_first mismatch")
    for lst in SPEC["num_failed"].values():
        for u in lst:
            need(("- " + u) in rd, "README misses numerator check item: " + u[:40])
    need(r["producer_disclosures"] == SPEC["producer_disclosures"], "producer disclosures mismatch")
    for lst in SPEC["producer_disclosures"].values():
        for u in lst:
            need(("- " + u) in rd, "README misses producer disclosure: " + u[:40])
    need(r["producer_provenance"] == SPEC["provenance"], "producer provenance mismatch")
    need(r["credits"] == SPEC["credits"] == c["labels"]["credits"], "credits mismatch")
    for model in SPEC["credit_models"]:
        need(model in rd, "README misses model credit: " + model)
    need(r["producer_model"] == SPEC["producer_model"] and r["release_steward_model"] == "Claude Opus 5.5", "model fields mismatch")
    need(r["reviewer_models"] == SPEC["reviewer_models"], "reviewer models mismatch")
    need(r["verdict"] == SPEC["verdict"] == c["labels"]["verdict"] == s["verdict"], "verdict mismatch")
    need(r["release_authorization"] == SPEC["auth"] and SPEC["auth"] in rd, "release authorization mismatch")
    need(r["public_text_transformations"] == SPEC["transformations"], "public-text transformations mismatch")
    for t in SPEC["transformations"]:
        need(t in rd, "README misses public-text transformation: " + t[:40])
    need(r["dispositions"] == SPEC["dispositions"], "dispositions mismatch")
    need(r["master_banks"] == SPEC["master_banks"], "master bank record mismatch")
    for b in SPEC["master_banks"].values():
        need(b["shipped"] is False, "master bank marked shipped")
    need(r["label_rule"] == SPEC["label_rule"] and SPEC["label_rule"] in rd, "label rule mismatch")
    for k, v in SPEC.get("extra_results", {}).items():
        need(r.get(k) == v, "results record mismatch: " + k)


def c_findings(F, ctx):
    r = J(F, "results.json")
    f = r["findings"]
    a = f["a_inventory_scope"]
    nh = len(SPEC.get("held", []))
    need(a["released"] == len(SPEC["order"]) and a["withheld"] == nh and a["targets"] == a["released"] + a["withheld"], "findings inventory mismatch")
    need(a.get("withheld_graphs", []) == [h["display_name"] for h in SPEC.get("held", [])], "findings inventory mismatch: withheld graphs")
    fam = SPEC["family_census"]["by_family"]
    need(a["family_public_before"] == {f: x["public_before_this_package"] for f, x in fam.items()} and
         a["family_public_after"] == {f: x["public_after"] for f, x in fam.items()}, "findings family mismatch")
    need(f == SPEC["findings"], "findings record mismatch")
    need(r["zero_overlap"] == SPEC["overlap_record"] == J(F, "identity.json")["zero_overlap"], "zero-overlap record mismatch")
    need(SPEC["overlap_record"]["unexplained_matches_ge16_digits"] == 0, "overlap record reports unexplained matches")
    need(SPEC["overlap_record"]["unsigned_matches_ge16_digits"] == SPEC["overlap_record"]["allow_listed_matches_ge16_digits"],
         "overlap record: matches at 16 or more digits outside the allow-list")


def c_digests(F, ctx):
    r = J(F, "results.json")
    for g in graphs(r):
        need(vdig(g) == SPEC["value_digests"][key(g)], "value digest mismatch: " + g["display_name"])


def c_format(F, ctx):
    r = J(F, "results.json")
    num = re.compile(r"^-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][-+]?\d+)?$")
    for g in graphs(r):
        n = g["display_name"]
        lo, hi = SPEC["science_orders"]
        for chn in CHARTS:
            need(sorted(int(o) for o in g["values"][chn]) == list(range(lo, hi + 1)), "science orders mismatch: %s %s" % (n, chn))
            need(list(g["values"][chn].keys()) == [str(o) for o in range(lo, hi + 1)], "science order sequence mismatch: %s %s" % (n, chn))
        if n in SPEC["eps1"]:
            need(isinstance(g["eps1_beyond_science_orders"], dict) and sorted(g["eps1_beyond_science_orders"]) == sorted(CHARTS),
                 "eps^+1 missing: " + n)
        else:
            need(g["eps1_beyond_science_orders"] is None, "eps^+1 printed for an omitted graph: " + n)
        need(g["eps1_status"] == SPEC["eps1_status"][n], "eps^+1 status mismatch: " + n)
        if SPEC["vanishing"]:
            for chn in CHARTS:
                need(list(g["vanishing_orders_m8_to_m5"][chn].keys()) == ["-8", "-7", "-6", "-5"], "vanishing orders mismatch: %s %s" % (n, chn))
        else:
            need(g["vanishing_orders_m8_to_m5"] is None, "vanishing orders printed: " + n)
        for chn, o, e, where in all_entries(g):
            for p in ("re", "im", "u_abs"):
                need(isinstance(e[p], str) and num.match(e[p]) is not None, "non-numeric %s: %s %s %d" % (p, n, chn, o))
            need(Dm(e["u_abs"]) >= 0, "negative u_abs: %s %s %d" % (n, chn, o))
            if Dm(e["u_abs"]) != 0:
                need(sigdigits(e["u_abs"]) == SPEC["u_abs_digits"], "u_abs digits mismatch: %s %s %d" % (n, chn, o))
            for p in ("re", "im"):
                if Dm(e[p]) != 0:
                    need(sigdigits(e[p]) >= SPEC["min_value_digits"], "value digits below %d: %s %s %d %s" % (SPEC["min_value_digits"], n, chn, o, p))


def c_unc(F, ctx):
    r = J(F, "results.json")
    for g in graphs(r):
        n = g["display_name"]
        for chn, o, e, where in all_entries(g):
            re_, im_, u = Dm(e["re"]), Dm(e["im"]), Dm(e["u_abs"])
            mx = max(abs(re_), abs(im_))
            z = mx <= u
            need(e["numerical_zero"] is z, "numerical_zero flag mismatch: %s %s %d" % (n, chn, o))
            if z:
                need(e["u_rel"] is None, "u_rel printed for a numerical zero: %s %s %d" % (n, chn, o))
            else:
                ur = Dm(e["u_rel"])
                with localcontext() as cx:
                    cx.prec = 50
                    exact = u / mx
                need(abs(ur - exact) <= Dm("0.0051") * exact, "u_rel mismatch: %s %s %d" % (n, chn, o))
        for (chn, o, z) in SPEC["zero_pattern"][n]:
            ent = chart_series(g, chn)[o]
            need(ent["numerical_zero"] is z, "numerical-zero pattern mismatch: %s %s %d" % (n, chn, o))


def c_zero(F, ctx):
    r = J(F, "results.json")
    for g in graphs(r):
        n = g["display_name"]
        for chn, o, e, where in all_entries(g):
            if where == "vanishing" or o in SPEC.get("high_pole_orders_by_graph", {}).get(n, SPEC["high_pole_orders"]):
                need(e["numerical_zero"] is True, "high pole not a numerical zero: %s %s %d" % (n, chn, o))
                need(max(abs(Dm(e["re"])), abs(Dm(e["im"]))) <= Dm(e["u_abs"]), "high pole above u_abs: %s %s %d" % (n, chn, o))


def c_const(F, ctx):
    r = J(F, "results.json")
    need(Fraction(173.3) == MT, "m_t is not binary64(173.3)")
    need(r["m_t_GeV_exact"] == "%d/%d" % (MT.numerator, MT.denominator), "m_t exact string mismatch")
    need(r["conventions"] == SPEC["conventions"], "chart conventions mismatch")
    need(r["normalisation"] == SPEC["normalisation"] and r["quantity"] == SPEC["quantity"], "quantity or normalisation mismatch")
    need(r["point"] == SPEC["point"] and r["units"] == "GeV^-2", "point or units mismatch")
    need(str(GAMMA)[:62] == "0.577215664901532860606512090082402431042159335939923598805767", "gamma_E self-test failed")
    need(r["uncertainty"] == SPEC["uncertainty"] and r["orders"] == SPEC["orders"], "uncertainty or orders text mismatch")


def transport(series, shift, n):
    """value at order n of S e^{shift eps} from the exp|mu=mt series S"""
    v = [Dm(0), Dm(0)]; scale = Dm(0); f = Dm(1); k = 0
    while (n - k) in series:
        if k:
            f = f * shift / k
        e = series[n - k]
        v[0] += f * Dm(e["re"]); v[1] += f * Dm(e["im"])
        scale += abs(f) * (max(abs(Dm(e["re"])), abs(Dm(e["im"]))) + Dm(e["u_abs"]))
        k += 1
    return v, scale


def c_transport(F, ctx):
    r = J(F, "results.json")
    tol = Dm(SPEC["transport_rel_tol"])
    for g in graphs(r):
        n = g["display_name"]
        base = chart_series(g, "exp|mu=mt")
        lowest = min(base)
        for chn in CHARTS:
            if chn == "exp|mu=mt":
                continue
            tgt = chart_series(g, chn)
            for o, e in tgt.items():
                sub = {k: v for k, v in base.items() if k <= o}
                need(lowest == min(tgt), "chart lowest order mismatch: %s %s" % (n, chn))
                v, scale = transport(sub, SHIFT[chn], o)
                for p, val in (("re", v[0]), ("im", v[1])):
                    d = abs(val - Dm(e[p]))
                    need(d <= tol * (scale + abs(Dm(e[p]))), "chart transport violation: %s %s %d %s" % (n, chn, o, p))


def c_rounding(F, ctx):
    r = J(F, "results.json")
    rule = SPEC["rounding"]
    if rule["mode"] == "verbatim":
        for g in graphs(r):
            for chn, o, e, where in all_entries(g):
                need(set(e.keys()) == set(SPEC["entry_keys"]), "entry keys mismatch (verbatim rule)")
        need(r["u_abs_rounding"] == rule["record"], "u_abs rounding record mismatch")
        return
    need(r["u_abs_rounding"] == rule["record"], "u_abs rounding record mismatch")
    table = {(x["graph"], x["chart"], x["order"]): x for x in rule.get("ceiling_table", [])}
    changed = set()
    for g in graphs(r):
        n = g["display_name"]
        short = 0; mx = Dm(0)
        for chn, o, e, where in all_entries(g):
            ex = Dm(e["u_abs_exact_45d"]); pub = Dm(e["u_abs"]); prod = Dm(e["u_abs_producer"])
            need(ex == 0 or sigdigits(e["u_abs_exact_45d"]) >= 40, "exact u_abs digits too few: %s %s %d" % (n, chn, o))
            need(pub == qn(ex, ROUND_CEILING), "published u_abs is not the outward ceiling of the exact u_abs: %s %s %d" % (n, chn, o))
            need(pub >= ex, "published u_abs below the exact propagated u_abs: %s %s %d" % (n, chn, o))
            if rule["record"].get("producer_mode") == "outward_ceiling":
                need(prod == qn(ex, ROUND_CEILING) and prod == pub, "producer u_abs is not the outward ceiling of the exact u_abs: %s %s %d" % (n, chn, o))
            else:
                need(prod == qn(ex, ROUND_HALF_EVEN), "producer u_abs is not the round-to-nearest of the exact u_abs: %s %s %d" % (n, chn, o))
            if prod < ex:
                short += 1; mx = max(mx, (ex - prod) / ex)
            if pub != prod:
                changed.add((n, chn, o))
            if "half_ulp_print" in e:
                hu = max(half_ulp(e["re"]), half_ulp(e["im"]))
                need(Dm(e["half_ulp_print"]) == qn(hu, ROUND_CEILING), "half-ULP print bound mismatch: %s %s %d" % (n, chn, o))
            t = table.get((n, chn, o))
            if t is not None:
                need(Dm(t["u_abs_outward_ceiling6"]) == pub and t["u_abs_published"] == e["u_abs_producer"],
                     "published u_abs differs from the certification ceiling table: %s %s %d" % (n, chn, o))
        exp = rule["producer_shortfalls"][n]
        need(short == exp["entries"], "producer shortfall count mismatch: %s" % n)
        need(abs(float(mx) - exp["max_rel"]) < 5e-9, "producer max shortfall mismatch: %s" % n)
    if table:
        need(changed == set(table), "entries adjusted at release differ from the certification ceiling table")


def ptag(t):
    s = t.split("|")
    return s[1] + "|" + s[2], s[3], s[4]


def c_exceptions(F, ctx):
    i = J(F, "identity.json")
    oe = i["overlap_exceptions"]
    need(oe["records"] == SPEC["exception_records"], "overlap exception records mismatch")
    need(sha(canon(oe["records"])) == SPEC["exception_sha"], "overlap exception registry digest mismatch")
    need(oe["results_sha256"] == sha(F["results.json"]), "overlap registry results pin mismatch")
    co = i["explained_coincidences_below_16_digits"]
    need(co == SPEC["coincidences"], "explained coincidence registry mismatch")
    r = J(F, "results.json")
    for x in co:
        g = gby(r, x["graph"])
        for tag in x["tags"]:
            chn, o, p = ptag(tag)
            v = Dm(g["values"][chn][o][p]); w = Dm(x["other_value"])
            with localcontext() as cx:
                cx.prec = 40
                dig = float(-((abs(v - w) / abs(w)).log10()))
            need(abs(dig - x["digits"]) < 0.01, "coincidence digits mismatch: " + tag)
            need(dig < 16, "coincidence reaches 16 digits: " + tag)
        need(x["other_orders_distinct"] is True, "coincidence other orders not distinct: " + x["graph"])
    need(i["shared_value_pairs"] == SPEC["pairs"], "shared-value pair registry mismatch")
    for pr in SPEC["pairs"]:
        a, b = gby(r, pr["graphs"][0]), gby(r, pr["graphs"][1])
        need(a["key"] != b["key"], "pair members share a key: %s" % pr["graphs"])
        if pr["kind"] == "orientation":
            need(a["values"] == b["values"] and a["eps1_beyond_science_orders"] == b["eps1_beyond_science_orders"],
                 "orientation pair not bit-identical: %s" % pr["graphs"])
        else:
            def ent(g, chn, o):
                return g["eps1_beyond_science_orders"][chn] if o == "1" else g["values"][chn][o]
            for chn in CHARTS:
                for o in pr.get("shared_orders", ["-2"]):
                    x, y = Dm(ent(a, chn, o)["re"]), Dm(ent(b, chn, o)["re"])
                    need(abs(x - y) <= Dm("1e-30") * abs(x), "crossing pair eps^%s Re not shared: %s %s" % (o, pr["graphs"], chn))
                for o in pr.get("separated_orders", ["-1", "0"]):
                    x, y = Dm(ent(a, chn, o)["re"]), Dm(ent(b, chn, o)["re"])
                    u = Dm(ent(a, chn, o)["u_abs"]) + Dm(ent(b, chn, o)["u_abs"])
                    need(abs(x - y) > Dm(pr["min_separation_over_u"]) * u, "crossing pair not separated: %s %s %s" % (pr["graphs"], chn, o))


# ---------------------------------------------------------------- repository guard
NUMTOK = re.compile(rb"[-+]?\d[\d.]{15,}(?:[eE][-+]?\d{1,4})?")


def normtok(t):
    neg = t.startswith("-"); t = t.lstrip("+-")
    m, _, ex = t.replace("E", "e").partition("e")
    if m.count(".") > 1:
        return None
    ip, _, fp = m.partition(".")
    d = ip + fp; st = d.lstrip("0")
    if not st:
        return None
    return neg, st, len(ip) - 1 - (len(d) - len(st)) + int(ex or 0)


def components(r):
    out = {}
    for g in graphs(r):
        for chn, o, e, where in all_entries(g):
            for p in ("re", "im"):
                if Dm(e[p]) != 0 and sigdigits(e[p]) >= 17:
                    n = normtok(e[p])
                    out.setdefault((n[2], n[1][:17]), []).append("%s|%s|%d|%s" % (g["display_name"], chn, o, p))
    return out


def is_table(rel):
    b = os.path.basename(rel)
    return rel.startswith("benchmarks/") and b in ("results.json", "results.json.gz", "release-table.json", "release-table.json.gz")


def keyed_records(o, keys, out):
    if isinstance(o, dict):
        k = o.get("key"); sid = o.get("stable_id"); cell = o.get("cell")
        if isinstance(k, dict):
            sid = sid or k.get("stable_id"); cell = cell or k.get("cell")
        if sid and cell and (sid + "|" + cell) in keys and any(k in o for k in ("values", "value", "results", "eps_orders", "charts")):
            out.append(sid + "|" + cell)
        for v in o.values():
            keyed_records(v, keys, out)
    elif isinstance(o, list):
        for v in o:
            keyed_records(v, keys, out)


def scan_table(rel, b, comps, keys, sids, allow=None):
    errs = []
    if rel.endswith(".gz"):
        b = gzip.decompress(b)
    try:
        doc = json.loads(b)
    except Exception:
        return ["unreadable table: " + rel]
    hits = []
    keyed_records(doc, set(keys), hits)
    for h in hits:
        errs.append("value-bearing record under a key of this package: %s in %s" % (h, rel))
    cites = (b"benchmarks/" + NAME.encode()) in b or any(s.encode() in b for s in sids)
    if not cites:
        for m in NUMTOK.finditer(b):
            n = normtok(m.group().decode("ascii"))
            if n and len(n[1]) >= 17 and (n[2], n[1][:17]) in comps:
                if allow is not None and set(comps[(n[2], n[1][:17])]) <= set(allow.get(rel, [])):
                    continue
                errs.append("value of this package printed to more than 16 digits in an uncited table: %s (%s)" % (rel, comps[(n[2], n[1][:17])][0]))
                break
    return errs


def repo_tables():
    pkgdir = os.path.dirname(HERE)
    root = os.path.dirname(pkgdir)
    if os.path.basename(pkgdir) != "benchmarks" or not os.path.isdir(os.path.join(root, "dashboard")):
        return None
    out = {}
    for d in sorted(os.listdir(pkgdir)):
        if d == NAME:
            continue
        full = os.path.join(pkgdir, d)
        for dp, dn, fn in os.walk(full):
            dn.sort()
            for f in sorted(fn):
                rel = os.path.relpath(os.path.join(dp, f), root).replace(os.sep, "/")
                if is_table(rel):
                    out[rel] = os.path.join(dp, f)
    return out


def c_guard(F, ctx):
    r = J(F, "results.json")
    comps = components(r)
    sids = [k.split("|")[0] for k in SPEC["keys"]]
    errs = []
    # self-test: a later table citing this package with its values keeps the guard green; an uncited copy is caught
    any_val = [e for g in graphs(r) for chn, o, e, w in all_entries(g) if Dm(e["re"]) != 0 and sigdigits(e["re"]) >= 17][0]["re"]
    cite = json.dumps({"source": "benchmarks/" + NAME, "copied": [any_val]}).encode()
    need(scan_table("benchmarks/x/results.json", cite, comps, SPEC["keys"], sids) == [], "guard self-test: citing table flagged")
    unc = json.dumps({"copied": [any_val]}).encode()
    need(scan_table("benchmarks/x/results.json", unc, comps, SPEC["keys"], sids) != [], "guard self-test: uncited copy not flagged")
    for rel, b in sorted((ctx.get("extra") or {}).items()):
        errs += scan_table(rel, b, comps, SPEC["keys"], sids)
    if not ctx.get("control"):
        tabs = repo_tables()
        ctx["guard_mode"] = "package only (no repository checkout)" if tabs is None else "repository checkout: %d value tables" % len(tabs)
        for rel, p in sorted((tabs or {}).items()):
            errs += scan_table(rel, open(p, "rb").read(), comps, SPEC["keys"], sids, SPEC["guard_allow"])
    need(not errs, "; ".join(errs[:3]))


# ---------------------------------------------------------------- hygiene
def _j(*p): return "".join(p)


FORBID_SUB = [chr(64), _j("/sha", "red/"), _j("/ho", "me/"), _j("live", "red"), _j("nat", "ive"), _j("par", "ent"),
              _j("co-auth", "ored-by"), _j("http", "://"), _j("https", "://"), _j("tok", "en="), _j("api", "_key")]
FORBID_CASE = [_j("H", "V")]
FORBID_RE = [re.compile(_j(r"(?<![A-Za-z0-9_])(?:W|W1|W2|OUT|PROD|P)", "/")),
             re.compile(_j(r"\b(?:op\d+(?:-v\d+)?|Rev\d+|P\d|[a-z]+", r"-v\d{2})\b")),
             re.compile(_j(r"\bS", r"lot\b"))]


def c_hygiene(F, ctx):
    for n in FILES:
        if n == "MANIFEST.sha256":
            continue
        t = F[n].decode("utf-8")
        tl = t.lower()
        for s in FORBID_SUB:
            need(s.lower() not in tl, "forbidden text in %s (%s)" % (n, s[:3] + "..."))
        for s in FORBID_CASE:
            need(s not in t, "forbidden uppercase tag in " + n)
        for rx in FORBID_RE:
            m = rx.search(t)
            need(m is None, "workspace alias or worker tag in %s (%s)" % (n, m.group()[:2] + "..." if m else ""))


def c_summary(F, ctx):
    s = J(F, "verification_summary.json")
    need(s["schema"] == NAME + "/verification-summary/v1", "summary schema mismatch")
    need([c["name"] for c in s["checks"]] == [n for n, _ in CHECKS], "summary check list mismatch")
    need(all(c["result"] == "pass" for c in s["checks"]), "summary records a failing check")
    need([x["mode"] for x in s["negative_controls"]] == [m for m, _, _, _ in NC], "summary control list mismatch")
    need(all(x["detected"] for x in s["negative_controls"]), "summary records an undetected control")
    need(s["negative_controls_detected"] == [len(NC), len(NC)], "summary control count mismatch")
    for n in PINNED + ["manifest.json"]:
        need(s["files_sha256"].get(n) == sha(F[n]), "summary file digest mismatch: " + n)


CHECKS = [("manifest_and_pins", c_manifest), ("schema", c_schema), ("identity_and_counts", c_identity),
          ("labels_and_disclosures", c_labels), ("findings", c_findings), ("value_digests", c_digests),
          ("value_format", c_format), ("uncertainty_flags", c_unc), ("zero_floors_and_high_poles", c_zero),
          ("constants", c_const), ("chart_transport", c_transport), ("u_abs_rounding", c_rounding),
          ("overlap_registry", c_exceptions), ("repository_guard", c_guard), ("hygiene", c_hygiene),
          ("summary_consistency", c_summary)]


def run_checks(F, extra=None, control=False, verbose=False):
    ctx = {"extra": extra, "control": control}
    res = []
    for n, fn in CHECKS:
        try:
            fn(F, ctx); msg = None
        except Fail as e:
            msg = str(e)
        except Exception as e:  # malformed input is a failure, never a crash
            msg = "error: %s: %s" % (type(e).__name__, e)
        res.append((n, msg))
        if verbose:
            print("%-28s %s" % (n, "pass" if msg is None else "FAIL: " + msg))
    if verbose and "guard_mode" in ctx:
        print("repository guard mode:", ctx["guard_mode"])
    return res


def load_files():
    F = {}
    for n in FILES + ["MANIFEST.sha256"]:
        F[n] = open(os.path.join(HERE, n), "rb").read()
    return F


# ---------------------------------------------------------------- negative controls
def repin(F):
    m = json.loads(F["manifest.json"])
    for n in PINNED:
        m["files_sha256"][n] = sha(F[n])
    F["manifest.json"] = dump(m)
    F["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()
    return F


def ed(F, name, fn, pin=True):
    d = json.loads(F[name]); fn(d); F[name] = dump(d)
    if name == "results.json":
        i = json.loads(F["identity.json"]); i["overlap_exceptions"]["results_sha256"] = sha(F["results.json"]); F["identity.json"] = dump(i)
    return repin(F) if pin else F


def ed_text(F, name, old, new, pin=True):
    t = F[name].decode("utf-8")
    assert old in t, (name, old)
    F[name] = t.replace(old, new, 1).encode("utf-8")
    return repin(F) if pin else F


def resign_values(F):
    r = json.loads(F["results.json"])
    for g in graphs(r):
        SPEC["value_digests"][key(g)] = vdig(g)
    m = json.loads(F["manifest.json"]); m["graph_values_sha256"] = dict(SPEC["value_digests"]); F["manifest.json"] = dump(m)
    return repin(F)


def bump(s, k=1):
    """change the k-th last mantissa digit of a decimal string"""
    neg = s.startswith("-"); t = s.lstrip("-")
    m, sep, ex = t.replace("E", "e").partition("e")
    idx = [i for i, ch in enumerate(m) if ch.isdigit()][-k]
    m = m[:idx] + str((int(m[idx]) + 5) % 10) + m[idx + 1:]
    return ("-" if neg else "") + m + (sep + ex if sep else "")


def first_nonzero(r, n=None, where=("values",)):
    for g in graphs(r):
        if n and g["display_name"] != n:
            continue
        for chn, o, e, w in all_entries(g):
            if w in where and not e["numerical_zero"]:
                return g, chn, o, e
    raise AssertionError("no nonzero entry")


NC = []


def reg(mode, desc, predicted, fn, extra=None):
    NC.append((mode, desc, predicted, (fn, extra)))


G0 = SPEC["order"][0]; G1 = SPEC["order"][-1]


def _val_edit(F, how):
    def f(r):
        g, chn, o, e = first_nonzero(r)
        how(g, chn, o, e)
    return ed(F, "results.json", f)


reg("manifest_tamper", "README.md changed without re-pinning", "manifest_and_pins:MANIFEST digest mismatch: README.md",
    lambda F: ed_text(F, "README.md", "## Credits", "## Credits ", pin=False))
reg("manifest_file_pin_tamper", "manifest files_sha256 of results.json zeroed, MANIFEST re-pinned", "manifest_and_pins:manifest files_sha256 mismatch: results.json",
    lambda F: (lambda m: (m["files_sha256"].__setitem__("results.json", "0" * 64), F.__setitem__("manifest.json", dump(m)),
                          F.__setitem__("MANIFEST.sha256", "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()), F)[-1])(json.loads(F["manifest.json"])))
reg("input_pin_tamper", "one producer input pin changed in manifest.json, re-pinned", "manifest_and_pins:manifest input pin mismatch",
    lambda F: (lambda m: (m["inputs_sha256"].__setitem__(list(m["inputs_sha256"])[0], "f" * 64), F.__setitem__("manifest.json", dump(m)),
                          F.__setitem__("MANIFEST.sha256", "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()), F)[-1])(json.loads(F["manifest.json"])))
reg("base_revision_tamper", "identity base revision changed, re-pinned", "identity_and_counts:identity base revision mismatch",
    lambda F: ed(F, "identity.json", lambda d: d.__setitem__("base_revision", "0" * 40)))
reg("value_digit_flip", "last digit of a nonzero science Re changed, re-pinned", "value_digests:value digest mismatch",
    lambda F: _val_edit(F, lambda g, chn, o, e: e.__setitem__("re", bump(e["re"]))))
reg("value_digit_flip_mid", "16th significant digit of a nonzero science Im changed, re-pinned", "value_digests:value digest mismatch",
    lambda F: _val_edit(F, lambda g, chn, o, e: e.__setitem__("im", bump(e["im"], sigdigits(e["im"]) - 15))))
reg("value_sign_flip", "sign of a nonzero science Re flipped, re-pinned", "value_digests:value digest mismatch",
    lambda F: _val_edit(F, lambda g, chn, o, e: e.__setitem__("re", e["re"][1:] if e["re"].startswith("-") else "-" + e["re"])))
reg("schema_string_tamper", "results schema string changed, re-pinned", "schema:schema string mismatch: results",
    lambda F: ed(F, "results.json", lambda d: d.__setitem__("schema", NAME + "/results/v2")))
reg("schema_key_drop", "results.json loses its standing_labels key, re-pinned", "schema:key set or key order mismatch: results",
    lambda F: ed(F, "results.json", lambda d: d.pop("standing_labels")))
reg("entry_key_drop", "one value entry loses u_rel, re-pinned", "schema:entry keys mismatch",
    lambda F: _val_edit(F, lambda g, chn, o, e: e.pop("u_rel")))
reg("graph_order_swap", "graph records reordered, re-pinned", "identity_and_counts:graph order mismatch",
    lambda F: ed(F, "results.json", lambda d: d["graphs"].reverse()))
reg("stable_id_tamper", "stable id of the first graph changed, re-pinned", "identity_and_counts:graph key mismatch",
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0]["key"].__setitem__("stable_id", "0" * 32)))
reg("cell_tamper", "cell of the last graph changed, re-pinned", "identity_and_counts:graph key mismatch",
    lambda F: ed(F, "results.json", lambda d: d["graphs"][-1]["key"].__setitem__("cell", "gg-two_loop_born-1")))
reg("lines_tamper", "loop-line count of the first graph changed, re-pinned", "identity_and_counts:graph field mismatch: %s lines" % G0,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0].__setitem__("lines", 99)))
reg("chart_tamper", "integral chart of the last graph changed, re-pinned", "identity_and_counts:graph field mismatch: %s integral_chart" % G1,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][-1].__setitem__("integral_chart", "FamNone")))
reg("family_tamper", "integral family of the first graph changed, re-pinned", "identity_and_counts:graph field mismatch: %s integral_family" % G0,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0].__setitem__("integral_family", "M0000000000")))
reg("disposition_tamper", "first graph marked release, re-pinned", "identity_and_counts:disposition mismatch: " + G0,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0].__setitem__("disposition", "release")))
reg("count_after_tamper", "dashboard after-count off by one, re-pinned", "identity_and_counts:dashboard counts mismatch",
    lambda F: ed(F, "identity.json", lambda d: d["dashboard_counts"]["after"].__setitem__("total_complete", d["dashboard_counts"]["after"]["total_complete"] + 1)))
reg("snapshot_tamper", "dashboard snapshot of one cell off by one, re-pinned", "identity_and_counts:dashboard snapshot sum mismatch",
    lambda F: ed(F, "identity.json", lambda d: d["dashboard_snapshot_by_cell"][list(d["dashboard_snapshot_by_cell"])[0]].__setitem__("complete", -1)))
reg("family_census_tamper", "one family public_after off by one in results, re-pinned", "identity_and_counts:family census mismatch",
    lambda F: ed(F, "results.json", lambda d: (lambda x: x.__setitem__("public_after", x["public_after"] + 1))(list(d["family_census"]["by_family"].values())[0])))
reg("dashboard_move_tamper", "catalogue dashboard move target changed, re-pinned", "identity_and_counts:dashboard move list mismatch",
    lambda F: ed(F, "catalogue_entries.json", lambda d: d["dashboard_moves"]["graphs"][0].__setitem__("to", "complete")))
reg("unmet_drop_results", "first failed_or_unmet_first item dropped from results, re-pinned", "labels_and_disclosures:failed_or_unmet_first mismatch: results",
    lambda F: ed(F, "results.json", lambda d: d["failed_or_unmet_first"].pop(0)))
reg("unmet_drop_catalogue", "last failed_or_unmet_first item dropped from the catalogue, re-pinned", "labels_and_disclosures:failed_or_unmet_first mismatch: catalogue",
    lambda F: ed(F, "catalogue_entries.json", lambda d: d["failed_or_unmet_first"].pop()))
reg("readme_unmet_missing", "one failed_or_unmet_first item removed from README, re-pinned", "labels_and_disclosures:README misses failed_or_unmet_first item",
    lambda F: ed_text(F, "README.md", "- " + SPEC["unmet"][1], "- (removed)"))
reg("readme_order", "failed_or_unmet_first section moved after the credits, re-pinned", "labels_and_disclosures:README failed_or_unmet_first is not first",
    lambda F: ed_text(F, "README.md", "\n## failed_or_unmet_first\n", "\n## failed_or_unmet_first_moved\n"))
reg("standing_label_drop", "one standing label dropped from a graph record, re-pinned", "labels_and_disclosures:graph standing labels mismatch",
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0]["labels"].pop(2)))
reg("standing_label_edit", "standing label text edited in results and catalogue, re-pinned", "labels_and_disclosures:standing labels mismatch",
    lambda F: ed(F, "results.json", lambda d: d["standing_labels"].__setitem__(0, d["standing_labels"][0] + " (edited)")))
reg("additional_label_drop", "one additional label dropped from the last graph, re-pinned", "labels_and_disclosures:graph additional labels mismatch: " + G1,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][-1]["additional_labels"].pop(0)))
reg("cert_label_drop", "one certification label dropped from the first graph, re-pinned", "labels_and_disclosures:certification labels mismatch: " + G0,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0]["certification_labels"].pop(0)))
reg("numerator_record_tamper", "clean-room numerator status of the first graph changed, re-pinned", "labels_and_disclosures:clean-room numerator record mismatch: " + G0,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0]["clean_room_numerator"].__setitem__("status", "pass")))
reg("cert_failed_edit", "a certification failed_or_unmet_first item edited, re-pinned", "labels_and_disclosures:certification failed_or_unmet_first mismatch",
    lambda F: ed(F, "results.json", lambda d: (lambda L: L.__setitem__(0, L[0] + " x"))(list(d["certification_failed_or_unmet_first"].values())[0])))
reg("producer_disclosure_drop", "one producer disclosure dropped, re-pinned", "labels_and_disclosures:producer disclosures mismatch",
    lambda F: ed(F, "results.json", lambda d: list(d["producer_disclosures"].values())[0].pop()))
reg("credits_tamper", "producer credit changed, re-pinned", "labels_and_disclosures:credits mismatch",
    lambda F: ed(F, "results.json", lambda d: d["credits"].__setitem__("producer", "unknown")))
reg("verdict_tamper", "verdict changed in results, re-pinned", "labels_and_disclosures:verdict mismatch",
    lambda F: ed(F, "results.json", lambda d: d.__setitem__("verdict", "release")))
reg("bank_shipped", "master bank marked shipped, re-pinned", "labels_and_disclosures:master bank record mismatch",
    lambda F: ed(F, "results.json", lambda d: list(d["master_banks"].values())[0].__setitem__("shipped", True)))
reg("overlap_unexplained_tamper", "zero-overlap record reports one unexplained match, re-pinned", "findings:zero-overlap record mismatch",
    lambda F: ed(F, "results.json", lambda d: d["zero_overlap"].__setitem__("unexplained_matches_ge16_digits", 1)))
reg("findings_tamper", "findings withheld count changed, re-pinned", "findings:findings inventory mismatch",
    lambda F: ed(F, "results.json", lambda d: d["findings"]["a_inventory_scope"].__setitem__("withheld", d["findings"]["a_inventory_scope"]["withheld"] + 1)))
reg("overlap_record_tamper", "zero-overlap record reports one signed match, re-pinned", "findings:zero-overlap record mismatch",
    lambda F: ed(F, "results.json", lambda d: d["zero_overlap"].__setitem__("signed_matches_ge16_digits", 1)))
reg("value_digest_pin_tamper", "manifest graph value digest of the first graph zeroed, re-pinned", "manifest_and_pins:manifest graph value digests mismatch",
    lambda F: (lambda m: (m["graph_values_sha256"].__setitem__(SPEC["keys"][0], "0" * 64), F.__setitem__("manifest.json", dump(m)),
                          F.__setitem__("MANIFEST.sha256", "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()), F)[-1])(json.loads(F["manifest.json"])))
reg("order_missing", "science order eps^-2 dropped from one chart, value digests re-signed", "value_format:science orders mismatch",
    lambda F: resign_values(ed(F, "results.json", lambda d: d["graphs"][0]["values"]["raw|mu2=1"].pop("-2"))))
reg("non_numeric_value", "a value replaced by text, value digests re-signed", "value_format:non-numeric re",
    lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("re", "n/a"))))
reg("value_truncated", "a nonzero value truncated to 12 digits, value digests re-signed", "value_format:value digits below",
    lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("re", ("-" if e["re"].startswith("-") else "") + "%.11e" % abs(float(e["re"]))))))
reg("zero_flag_flip", "numerical_zero flag of a nonzero entry flipped, value digests re-signed", "uncertainty_flags:numerical_zero flag mismatch",
    lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("numerical_zero", True))))
reg("u_rel_tamper", "u_rel of a nonzero entry multiplied by 3, value digests re-signed", "uncertainty_flags:u_rel mismatch",
    lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("u_rel", "%.3e" % (3 * float(e["u_rel"]))))))
reg("transport_break", "raw|mu2=1 eps^0 Re of the last graph shifted in its 30th digit, value digests re-signed", "chart_transport:chart transport violation: %s raw|mu2=1 0 re" % G1,
    lambda F: resign_values(ed(F, "results.json", lambda d: d["graphs"][-1]["values"]["raw|mu2=1"]["0"].__setitem__("re", bump(d["graphs"][-1]["values"]["raw|mu2=1"]["0"]["re"], sigdigits(d["graphs"][-1]["values"]["raw|mu2=1"]["0"]["re"]) - 29)))))
reg("m_t_tamper", "m_t exact string changed, re-pinned", "constants:m_t exact string mismatch",
    lambda F: ed(F, "results.json", lambda d: d.__setitem__("m_t_GeV_exact", "1733/10")))
reg("conventions_tamper", "exp|mu2=1 convention changed, re-pinned", "constants:chart conventions mismatch",
    lambda F: ed(F, "results.json", lambda d: d["conventions"].__setitem__("exp|mu2=1", "S e^{L eps}")))
reg("exception_injected", "one overlap exception record injected into identity.json, re-pinned", "overlap_registry:overlap exception records mismatch",
    lambda F: ed(F, "identity.json", lambda d: d["overlap_exceptions"]["records"].append({"file": "x", "tag": "y"})))
reg("registry_results_pin", "overlap registry results pin zeroed, re-pinned", "overlap_registry:overlap registry results pin mismatch",
    lambda F: repin((lambda i: (i["overlap_exceptions"].__setitem__("results_sha256", "0" * 64), F.__setitem__("identity.json", dump(i)), F)[-1])(json.loads(F["identity.json"]))))
reg("guard_value_bearing_key", "virtual later table carries values under a key of this package", "repository_guard:value-bearing record under a key of this package",
    lambda F: F, extra=lambda F: {"benchmarks/zz-later/results.json": json.dumps({"graphs": [{"key": {"stable_id": SPEC["keys"][0].split("|")[0], "cell": SPEC["keys"][0].split("|")[1]}, "values": {"x": 1}}]}).encode()})
reg("guard_uncited_copy", "virtual later table prints a value of this package to 17+ digits without citation", "repository_guard:value of this package printed to more than 16 digits in an uncited table",
    lambda F: F, extra=lambda F: {"benchmarks/zz-later/results.json.gz": gzip.compress(json.dumps({"v": [first_nonzero(json.loads(F["results.json"]))[3]["re"]]}).encode())})
reg("hygiene_at", "an at-sign added to README, re-pinned", "hygiene:forbidden text in README.md",
    lambda F: ed_text(F, "README.md", "## Credits", "## Credits\n\ncontact " + chr(64) + "x"))
reg("hygiene_path", "a private absolute path added to results, re-pinned", "hygiene:forbidden text in results.json",
    lambda F: ed(F, "results.json", lambda d: d.__setitem__("scope_note", d["scope_note"] + " " + _j("/ho", "me/") + "x")))
reg("hygiene_trailer", "a co-author trailer added to the catalogue, re-pinned", "hygiene:forbidden text in catalogue_entries.json",
    lambda F: ed(F, "catalogue_entries.json", lambda d: d.__setitem__("note", d["note"] + " " + _j("Co-Auth", "ored-By") + ": x")))
reg("hygiene_alias", "a workspace alias added to README, re-pinned", "hygiene:workspace alias or worker tag in README.md",
    lambda F: ed_text(F, "README.md", "## Credits", "## Credits\n\nsee " + _j("PR", "OD/") + "bin"))
reg("hygiene_tag", "a worker tag added to identity, re-pinned", "hygiene:workspace alias or worker tag in identity.json",
    lambda F: ed(F, "identity.json", lambda d: d.__setitem__("key", d["key"] + " " + _j("op", "4-v24"))))
reg("hygiene_word", "a forbidden word added to README, re-pinned", "hygiene:forbidden text in README.md",
    lambda F: ed_text(F, "README.md", "## Credits", "## Credits\n\n" + _j("trans", "par", "ent")))
reg("summary_check_tamper", "summary check list truncated, re-pinned", "summary_consistency:summary check list mismatch",
    lambda F: (lambda s: (s["checks"].pop(), F.__setitem__("verification_summary.json", dump(s)), repin(F))[-1])(json.loads(F["verification_summary.json"])))
reg("summary_digest_tamper", "summary results digest zeroed, re-pinned", "summary_consistency:summary file digest mismatch: results.json",
    lambda F: (lambda s: (s["files_sha256"].__setitem__("results.json", "0" * 64), F.__setitem__("verification_summary.json", dump(s)), repin(F))[-1])(json.loads(F["verification_summary.json"])))

def register_specific():
    if SPEC["closures"]:
        reg("closure_tamper", "closure record edited in identity, re-pinned", "identity_and_counts:closure record mismatch",
            lambda F: ed(F, "identity.json", lambda d: d[list(SPEC["closures"])[0]].__setitem__("note", "edited")))
    if SPEC["eps1"] != SPEC["order"]:
        omitted = [n for n in SPEC["order"] if n not in SPEC["eps1"]][0]
        reg("eps1_for_omitted", "eps^+1 printed for %s, value digests re-signed" % omitted, "value_format:eps^+1 printed for an omitted graph: " + omitted,
            lambda F: resign_values(ed(F, "results.json", lambda d: gby(d, omitted).__setitem__("eps1_beyond_science_orders", {c: gby(d, omitted)["values"][c]["0"] for c in CHARTS}))))
    if SPEC["eps1"]:
        g1 = SPEC["eps1"][0]
        reg("eps1_dropped", "eps^+1 removed from %s, value digests re-signed" % g1, "value_format:eps^+1 missing: " + g1,
            lambda F: resign_values(ed(F, "results.json", lambda d: gby(d, g1).__setitem__("eps1_beyond_science_orders", None))))
    if SPEC["vanishing"]:
        reg("vanishing_nonzero", "eps^-6 Re of the first graph raised above u_abs, value digests re-signed", "zero_floors_and_high_poles:high pole",
            lambda F: resign_values(ed(F, "results.json", lambda d: (lambda e: (e.__setitem__("re", "%.6E" % (Dm(e["u_abs"]) * 10 if Dm(e["u_abs"]) != 0 else Dm("1.0e-40"))), e.__setitem__("numerical_zero", True)))(d["graphs"][0]["vanishing_orders_m8_to_m5"]["exp|mu=mt"]["-6"]))))
    else:
        reg("high_pole_nonzero", "eps^-4 Re of the first graph raised above u_abs, value digests re-signed", "zero_floors_and_high_poles:high pole",
            lambda F: resign_values(ed(F, "results.json", lambda d: (lambda e: (e.__setitem__("re", "1.0e-60"), e.__setitem__("numerical_zero", True)))(d["graphs"][0]["values"]["exp|mu=mt"]["-4"]))))
    if SPEC["rounding"]["mode"] == "outward_ceiling":
        if SPEC["rounding"]["record"].get("producer_mode") == "outward_ceiling":
            reg("u_abs_round_to_nearest", "published u_abs replaced by the round-to-nearest of the exact u_abs everywhere, value digests re-signed",
                "u_abs_rounding:published u_abs is not the outward ceiling",
                lambda F: resign_values(ed(F, "results.json", lambda d: [e.__setitem__("u_abs", "%.*E" % (SPEC["u_abs_digits"] - 1, qn(Dm(e["u_abs_exact_45d"]), ROUND_HALF_EVEN))) for g in d["graphs"] for c, o, e, w in all_entries(g) if Dm(e["u_abs_exact_45d"]) != 0])))
        else:
            reg("u_abs_round_to_nearest", "published u_abs replaced by the producer's round-to-nearest value everywhere, value digests re-signed",
                "u_abs_rounding:published u_abs is not the outward ceiling",
                lambda F: resign_values(ed(F, "results.json", lambda d: [e.__setitem__("u_abs", e["u_abs_producer"]) for g in d["graphs"] for c, o, e, w in all_entries(g)])))
        nd = SPEC["u_abs_digits"]
        reg("u_abs_over_ceiling", "one published u_abs raised by one unit in its last significant digit, value digests re-signed", "u_abs_rounding:published u_abs is not the outward ceiling",
            lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("u_abs", "%.*E" % (nd - 1, Dm(e["u_abs"]) + Dm(1).scaleb(Dm(e["u_abs"]).adjusted() - nd + 1))))))
        reg("u_abs_below_exact", "one published u_abs lowered one unit below its exact value (round-down), value digests re-signed", "u_abs_rounding:published u_abs",
            lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("u_abs", "%.*E" % (nd - 1, qn(Dm(e["u_abs_exact_45d"]), ROUND_FLOOR))))))
        reg("u_abs_exact_tamper", "one exact u_abs lowered by 1%, value digests re-signed", "u_abs_rounding:",
            lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("u_abs_exact_45d", "%.44E" % (Dm(e["u_abs_exact_45d"]) * Dm("0.99"))))))
        if SPEC["rounding"]["record"].get("producer_mode") == "outward_ceiling":
            reg("producer_rounding_tamper", "one producer u_abs replaced by the round-to-nearest of the exact u_abs, value digests re-signed", "u_abs_rounding:producer u_abs is not the outward ceiling",
                lambda F: resign_values(ed(F, "results.json", lambda d: [e.__setitem__("u_abs_producer", "%.*E" % (SPEC["u_abs_digits"] - 1, qn(Dm(e["u_abs_exact_45d"]), ROUND_HALF_EVEN))) for g in d["graphs"] for c, o, e, w in all_entries(g)
                                                                        if Dm(e["u_abs_exact_45d"]) != 0 and qn(Dm(e["u_abs_exact_45d"]), ROUND_HALF_EVEN) != Dm(e["u_abs"])][:1] and None)))
        else:
            reg("producer_rounding_tamper", "one producer u_abs replaced by its ceiling, value digests re-signed", "u_abs_rounding:producer u_abs is not the round-to-nearest",
                lambda F: resign_values(ed(F, "results.json", lambda d: [e.__setitem__("u_abs_producer", e["u_abs"]) for g in d["graphs"] for c, o, e, w in all_entries(g) if e["u_abs"] != e["u_abs_producer"]][:1] and None)))
        if "half_ulp_print" in SPEC["entry_keys"]:
          reg("half_ulp_tamper", "one half-ULP print bound changed, value digests re-signed", "u_abs_rounding:half-ULP print bound mismatch",
            lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("half_ulp_print", "%.2E" % (Dm(e["half_ulp_print"]) * 10)))))
        if SPEC["rounding"].get("ceiling_table"):
            reg("ceiling_table_mismatch", "one released u_abs listed in the certification ceiling table restored to the producer value, value digests re-signed",
                "u_abs_rounding:", lambda F: resign_values(ed(F, "results.json", lambda d: [e.__setitem__("u_abs", e["u_abs_producer"]) for g in d["graphs"] for c, o, e, w in all_entries(g) if e["u_abs"] != e["u_abs_producer"]][:1] and None)))
    for pr in SPEC["pairs"][:1]:
        if pr["kind"] == "orientation":
            reg("orientation_pair_break", "one value of orientation partner %s changed in its last digit, value digests re-signed" % pr["graphs"][1],
                "overlap_registry:orientation pair not bit-identical", lambda F: resign_values(ed(F, "results.json", lambda d: gby(d, pr["graphs"][1])["values"]["exp|mu=mt"]["0"].__setitem__("re", bump(gby(d, pr["graphs"][1])["values"]["exp|mu=mt"]["0"]["re"])))))
        else:
            so = pr.get("separated_orders", ["-1", "0"])[0]
            reg("crossing_pair_merge", "eps^%s Re of crossing partner %s set equal to %s's, value digests re-signed" % (so, pr["graphs"][1], pr["graphs"][0]),
                "overlap_registry:crossing pair not separated", lambda F: resign_values(ed(F, "results.json", lambda d: [gby(d, pr["graphs"][1])["values"][c][so].__setitem__("re", gby(d, pr["graphs"][0])["values"][c][so]["re"]) for c in CHARTS])))
            if "shared_orders" in pr:
                sh_ = pr["shared_orders"][-1]
                reg("crossing_pair_unshare", "eps^%s Re of crossing partner %s changed in its 20th digit, value digests re-signed" % (sh_, pr["graphs"][1]),
                    "overlap_registry:crossing pair eps^%s Re not shared" % sh_, lambda F: resign_values(ed(F, "results.json", lambda d: gby(d, pr["graphs"][1])["values"]["exp|mu=mt"][sh_].__setitem__("re", "%.40E" % (Dm(gby(d, pr["graphs"][1])["values"]["exp|mu=mt"][sh_]["re"]) * (1 + Dm("1e-20")))))))
    if "front" in SPEC["targets"][G0]:
        reg("front_tag_tamper", "front tag of %s changed from %s to D, re-pinned" % (G0, SPEC["targets"][G0]["front"]), "identity_and_counts:graph field mismatch: %s front" % G0,
            lambda F: ed(F, "results.json", lambda d: d["graphs"][0].__setitem__("front", "D")))
    for h in SPEC.get("held", [])[:1]:
        reg("held_graph_published", "held graph %s added to results.json as a copy of the last graph record, re-pinned" % h["display_name"], "identity_and_counts:held graph published: " + h["display_name"],
            lambda F: ed(F, "results.json", lambda d: d["graphs"].append(dict(copy.deepcopy(d["graphs"][-1]), display_name=h["display_name"]))))
        reg("held_graph_id_printed", "stable id of held graph %s written into a catalogue note, re-pinned" % h["display_name"], "identity_and_counts:held graph stable id printed: " + h["display_name"],
            lambda F: ed(F, "catalogue_entries.json", lambda d: d.__setitem__("note", d["note"] + " " + h["stable_id"])))
        reg("held_record_tamper", "held-graph record reason edited in identity.json, re-pinned", "identity_and_counts:held-graph record mismatch",
            lambda F: ed(F, "identity.json", lambda d: d["held_from_release"][0].__setitem__("reason", "edited")))
    if SPEC["pairs"]:
        reg("pair_registry_drop", "one shared-value pair dropped from identity, re-pinned", "overlap_registry:shared-value pair registry mismatch",
            lambda F: ed(F, "identity.json", lambda d: d["shared_value_pairs"].pop()))
    if SPEC["guard_allow"]:
        reg("guard_allow_outside_file", "virtual later table prints an allow-listed shared pole value without citation", "repository_guard:value of this package printed to more than 16 digits in an uncited table",
            lambda F: F, extra=lambda F: {"benchmarks/zz-later/results.json": json.dumps({"v": [gby(json.loads(F["results.json"]), SPEC["guard_allow_first"][0])["values"][SPEC["guard_allow_first"][1]][SPEC["guard_allow_first"][2]][SPEC["guard_allow_first"][3]]]}).encode()})
    if SPEC["coincidences"]:
        reg("coincidence_digits_tamper", "explained-coincidence digit count edited in identity, re-pinned", "overlap_registry:explained coincidence registry mismatch",
            lambda F: ed(F, "identity.json", lambda d: d["explained_coincidences_below_16_digits"][0].__setitem__("digits", 16.2)))
        reg("coincidence_value_shift", "explained-coincidence pole-order Re of %s moved to agree beyond 16 digits, value digests re-signed" % SPEC["coincidences"][0]["graph"],
            "overlap_registry:coincidence",
            lambda F: resign_values(ed(F, "results.json", lambda d: [gby(d, SPEC["coincidences"][0]["graph"])["values"][ptag(t)[0]][ptag(t)[1]].__setitem__("re", "%.40E" % Dm(SPEC["coincidences"][0]["other_value"])) for t in SPEC["coincidences"][0]["tags"]])))


register_specific()


def run_control(base, mode, desc, predicted, fnx):
    fn, extra = fnx
    saved = copy.deepcopy(SPEC["value_digests"])
    try:
        F = fn(dict(base))
        ex = extra(F) if extra else None
        res = run_checks(F, extra=ex, control=True)
    finally:
        SPEC["value_digests"].clear(); SPEC["value_digests"].update(saved)
    fails = ["%s:%s" % (n, m) for n, m in res if m]
    ok = any(f.startswith(predicted) for f in fails)
    return ok, [n for n, m in res if m], fails


def summary(base, ncs, res):
    return {
        "schema": NAME + "/verification-summary/v1",
        "package": "benchmarks/" + NAME,
        "failed_or_unmet_first": SPEC["unmet"],
        "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary)",
        "producer_model": SPEC["producer_model"],
        "reviewer_models": SPEC["reviewer_models"],
        "verdict": SPEC["verdict"],
        "repository_guard": "value-bearing benchmark result tables only (results.json, release-table.json, gzip forms); metadata citations are information only; built-in self-test",
        "checks": [{"name": n, "result": "pass" if m is None else "fail"} for n, m in res],
        "negative_controls_detected": [sum(1 for x in ncs if x["detected"]), len(ncs)],
        "negative_controls": ncs,
        "files_sha256": {n: sha(base[n]) for n in PINNED + ["manifest.json"]},
    }


def main(argv):
    base = load_files() if "--write-summary" not in argv else None
    if "--list" in argv:
        for m, d, p, _ in NC:
            print(m, "-", d, "| predicted:", p)
        return 0
    if "--write-summary" in argv:
        base = {}
        for n in FILES:
            if n != "verification_summary.json":
                base[n] = open(os.path.join(HERE, n), "rb").read()
        res = [(n, None) for n, _ in CHECKS]
        ncs = [{"mode": m, "mutation": d, "predicted": p, "detected": True, "caught_by": []} for m, d, p, _ in NC]
        for rnd in range(4):
            base["verification_summary.json"] = dump(summary(base, ncs, res))
            base["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(base[n]), n) for n in FILES).encode()
            res = run_checks(base)
            if any(m for _, m in res):
                print("not writing: checks failed", [(n, m) for n, m in res if m]); return 1
            new = []
            for m, d, p, fnx in NC:
                ok, caught, fails = run_control(base, m, d, p, fnx)
                new.append({"mode": m, "mutation": d, "predicted": p, "detected": ok, "caught_by": caught})
            if not all(x["detected"] for x in new):
                print("not writing: undetected controls", [x["mode"] for x in new if not x["detected"]]); return 1
            if new == ncs:
                break
            ncs = new
        open(os.path.join(HERE, "verification_summary.json"), "wb").write(base["verification_summary.json"])
        open(os.path.join(HERE, "MANIFEST.sha256"), "wb").write(base["MANIFEST.sha256"])
        print("wrote verification_summary.json and MANIFEST.sha256 (%d checks, %d / %d controls detected)" % (len(res), len(ncs), len(ncs)))
        return 0
    if "--inject" in argv:
        i = argv.index("--inject"); mode = argv[i + 1] if i + 1 < len(argv) else ""
        modes = [c for c in NC if mode == "all" or c[0] == mode]
        if not modes:
            print("unknown negative-control mode: %r" % mode); return 2
        det = 0
        for m, d, p, fnx in modes:
            ok, caught, fails = run_control(base, m, d, p, fnx)
            det += ok
            print("INJECT %-28s %s  predicted=%s  caught_by=%s" % (m, "DETECTED (FAIL as required)" if ok else "NOT DETECTED", p, ",".join(caught)))
        print("negative controls detected: %d / %d" % (det, len(modes)))
        if mode == "all":
            return 0 if det == len(modes) else 1
        return 1 if det == len(modes) else 0
    res = run_checks(base, verbose=True)
    failed = [n for n, m in res if m]
    print("checks passed: %d / %d" % (len(res) - len(failed), len(res)))
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
