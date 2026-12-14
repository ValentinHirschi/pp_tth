#!/usr/bin/env python3
"""Offline verifier of benchmarks/frontD-wave1-10graphs-m0025-m349 (Python 3 standard library only; writes nothing unless --write-summary).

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

SPEC = json.loads('{"name": "frontD-wave1-10graphs-m0025-m349", "base": "0030ebbecce13a12c51bf379f11dcc8faebd7506", "order": ["D5044", "D5117", "D5191", "D5193", "D5350", "D5468", "D5588", "D5612", "D5250", "D5307"], "keys": ["bcdf363c0a5f59df2e92c51a2fca3108|gg-two_loop_born-0", "f3c27c7a13ea55ff8dc5a324e9678474|gg-two_loop_born-0", "2d12ebb0518071438751bfb10c325e88|gg-two_loop_born-0", "cc9a79da7ddcc0f976cc7dae53cb093a|gg-two_loop_born-0", "bb31a813382f8f9fde9bd5b7a292497c|gg-two_loop_born-0", "d9af7c58cb3464db8cf1ff9b44ca5190|gg-two_loop_born-0", "5d9eb08ecf3ddd75825cb90b2948242e|gg-two_loop_born-0", "155bff715ddaa58bee441ddb1c2a7acc|gg-two_loop_born-0", "39f9d946dd22a7fb923c090f814d1f34|gg-two_loop_born-0", "191b76d72471a383ea8e938d9864d6d4|gg-two_loop_born-0"], "targets": {"D5044": {"channel": "gg", "integral_family": "M0025aa4e94", "integral_chart": "FamId", "lines": 5, "master_bank": "M0025aa4e94 RustFlow bank (sha256 3beed49ae28a...); 12 nonzero masters; max master order +2", "inventory_family": "coupled-top-loop-higgs-on-open-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D5117": {"channel": "gg", "integral_family": "M0025aa4e94", "integral_chart": "FamBeam", "lines": 5, "master_bank": "M0025aa4e94_FamBeam RustFlow bank (sha256 3151ac5c7f29...); 12 nonzero masters; max master order +2", "inventory_family": "coupled-top-loop-higgs-on-open-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D5191": {"channel": "gg", "integral_family": "M0025aa4e94", "integral_chart": "FamBeam", "lines": 5, "master_bank": "M0025aa4e94_FamBeam RustFlow bank (sha256 3151ac5c7f29...); 12 nonzero masters; max master order +2", "inventory_family": "coupled-top-loop-higgs-on-open-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D5193": {"channel": "gg", "integral_family": "M0025aa4e94", "integral_chart": "FamId", "lines": 5, "master_bank": "M0025aa4e94 RustFlow bank (sha256 3beed49ae28a...); 12 nonzero masters; max master order +2", "inventory_family": "coupled-top-loop-higgs-on-open-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D5350": {"channel": "gg", "integral_family": "M0025aa4e94", "integral_chart": "FamHeavy", "lines": 5, "master_bank": "M0025aa4e94_FamHeavy RustFlow bank (sha256 6f55f0408a5a...); 12 nonzero masters; max master order +2", "inventory_family": "coupled-top-loop-higgs-on-open-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D5468": {"channel": "gg", "integral_family": "M0025aa4e94", "integral_chart": "FamBeamHeavy", "lines": 5, "master_bank": "M0025aa4e94_FamBeamHeavy RustFlow bank (sha256 5a6caf832e43...); 12 nonzero masters; max master order +2", "inventory_family": "coupled-top-loop-higgs-on-open-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D5588": {"channel": "gg", "integral_family": "M0025aa4e94", "integral_chart": "FamBeamHeavy", "lines": 5, "master_bank": "M0025aa4e94_FamBeamHeavy RustFlow bank (sha256 5a6caf832e43...); 12 nonzero masters; max master order +2", "inventory_family": "coupled-top-loop-higgs-on-open-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D5612": {"channel": "gg", "integral_family": "M0025aa4e94", "integral_chart": "FamHeavy", "lines": 5, "master_bank": "M0025aa4e94_FamHeavy RustFlow bank (sha256 6f55f0408a5a...); 12 nonzero masters; max master order +2", "inventory_family": "coupled-top-loop-higgs-on-open-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D5250": {"channel": "gg", "integral_family": "M349fbd42d0", "integral_chart": "FamId", "lines": 5, "master_bank": "M349fbd42d0 RustFlow bank (sha256 38cfc72d3d22...); 7 nonzero masters; max master order +1", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D5307": {"channel": "gg", "integral_family": "M349fbd42d0", "integral_chart": "FamId", "lines": 5, "master_bank": "M349fbd42d0 RustFlow bank (sha256 38cfc72d3d22...); 7 nonzero masters; max master order +1", "inventory_family": "two-loop-vertex-top-line", "certification": "certification", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}}, "cert_orders": {"D5044": [-4, 1], "D5117": [-4, 1], "D5191": [-4, 1], "D5193": [-4, 1], "D5350": [-4, 1], "D5468": [-4, 1], "D5588": [-4, 1], "D5612": [-4, 1], "D5250": [-4, 1], "D5307": [-4, 1]}, "eps1": ["D5044", "D5117", "D5191", "D5193", "D5350", "D5468", "D5588", "D5612", "D5250", "D5307"], "eps1_status": {"D5044": "released: eps^+1 needs master orders only through +2 (certified window [-4,+3])", "D5117": "released: eps^+1 needs master orders only through +2 (certified window [-4,+3])", "D5191": "released: eps^+1 needs master orders only through +2 (certified window [-4,+3])", "D5193": "released: eps^+1 needs master orders only through +2 (certified window [-4,+3])", "D5350": "released: eps^+1 needs master orders only through +2 (certified window [-4,+3])", "D5468": "released: eps^+1 needs master orders only through +2 (certified window [-4,+3])", "D5588": "released: eps^+1 needs master orders only through +2 (certified window [-4,+3])", "D5612": "released: eps^+1 needs master orders only through +2 (certified window [-4,+3])", "D5250": "released: eps^+1 needs master orders only through +1 (certified window [-4,+3])", "D5307": "released: eps^+1 needs master orders only through +1 (certified window [-4,+3])"}, "standing": ["single numerator exporter: every graph\'s Born-interference words come from one numerator export (no second independent numerator export, no clean-room numerator check for these graphs).", "single-route RustFlow master uncertainty: A/B are two RustFlow regulator fits of the same engine (empirical comparison allowance, verified_digits 10, no rigorous enclosure); analytic cross-checks cover only double tadpoles and tadpole x bubble masters, all other masters rest on RustFlow alone.", "archived500 only: a single archived 500 GeV event (m_t = binary64(173.3) GeV); no other phase-space point. Allowances exclude upstream binary64 kinematic rounding.", "same-checkpoint fresh-prime check: the fresh-prime residues are the stored same-checkpoint RustRed points (primes 900/901), re-derived exactly from the exact reduction rational functions by the certification (no independent IBP reduction).", "greedy ISP basis for M0025aa4e94 (8 graphs: 3 greedy massless-square ISPs, not a reviewed choice); the 2 M349fbd42d0 graphs use the pre-built manifest ISPs unchanged.", "eps^-1 mass-independent UV-pole corroboration: the eps^-1 Re of D5044, D5117, D5191 and D5350 equals that of the published light-quark-loop partners D1042, D1049, D1057 and D1064 to rel 1.2e-16..1.3e-15 (fermion-loop UV pole independent of the quark mass; eps^0 differs as expected); this corroborates sign, normalisation, chart and reduction at eps^-1 for those four graphs only.", "Full SU(3) bare unaveraged signed doubled Born interference 2 sum_{spins,colours} B^* M_G of each individual graph, in GeV^-2, with unit couplings (g_s = y_t = 1), \'t Hooft-Veltman scheme (D_s = D = 4 - 2 eps) and Feynman gauge; gauge dependent; not a channel total; no leading-colour claim.", "Published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1; eps^-8..eps^-5 printed as diagnostic numerical zeros); certified master window eps^-4..eps^+3, master tails beyond eps^+3 uncertified; no published order needs master order +4.", "HEPKit-only provenance: RustRed exact reductions, RustFlow master banks and licensed Symbolica (exact truncated Laurent quotients with exact witnesses, 640-bit contraction in hkc); the hkc and RustFlow binaries carry transitive rug symbols from the Symbolica stack (no direct rug calls, no standalone rug contractor). Master banks not shipped (provenance digests only).", "u_abs is published with outward ceiling rounding: the exact propagated u_abs (the certifications\' exact formulas, recomputed at release in licensed Symbolica 1400-bit Float from the pinned exact Laurent rationals and master banks) is rounded up (ROUND_CEILING) to 6 significant digits, so u_abs >= exact on 100% of chart x order entries; the producer\'s round-to-nearest value is kept as u_abs_producer; central values are bit-identical to the certified producer values."], "label_phrases": [[0, "single numerator exporter"], [1, "single-route RustFlow master uncertainty"], [2, "archived500 only"], [3, "same-checkpoint fresh-prime check"], [6, "Feynman gauge"], [6, "in GeV^-2"], [6, "no leading-colour claim"], [7, "eps^-8..eps^+1"], [7, "eps^-4..eps^+3"], [8, "transitive rug symbols"], [9, "ROUND_CEILING"], [9, "100%"], [9, "bit-identical"], [4, "greedy ISP basis"], [5, "D1042, D1049, D1057 and D1064"]], "additional": {"D5044": ["Integral family M0025aa4e94, export chart FamId, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).", "Masters: RustFlow bank M0025aa4e94 (sha256 3beed49ae28a...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 119 / 119 coefficients).", "u_abs outward ceiling: 9 of 40 chart x order entries raised from the producer\'s round-to-nearest (max producer shortfall 1.60e-06 relative); published u_abs >= exact on 40 / 40.", "ISP basis: greedy ISP basis (3 greedy massless-square ISPs).", "UV pole near-match below 16 digits (certified): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1042 at 15.40 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct."], "D5117": ["Integral family M0025aa4e94, export chart FamBeam, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).", "Masters: RustFlow bank M0025aa4e94_FamBeam (sha256 3151ac5c7f29...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 119 / 119 coefficients).", "u_abs outward ceiling: 11 of 40 chart x order entries raised from the producer\'s round-to-nearest (max producer shortfall 1.44e-06 relative); published u_abs >= exact on 40 / 40.", "ISP basis: greedy ISP basis (3 greedy massless-square ISPs).", "UV pole near-match below 16 digits (certified): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1049 at 14.90 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct."], "D5191": ["Integral family M0025aa4e94, export chart FamBeam, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).", "Masters: RustFlow bank M0025aa4e94_FamBeam (sha256 3151ac5c7f29...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 119 / 119 coefficients).", "u_abs outward ceiling: 20 of 40 chart x order entries raised from the producer\'s round-to-nearest (max producer shortfall 1.98e-06 relative); published u_abs >= exact on 40 / 40.", "ISP basis: greedy ISP basis (3 greedy massless-square ISPs).", "eps^-1 corroboration (certified): eps^-1 Re equals the light-quark-loop partner D1057 to rel 1.23e-16 (mass-independent fermion-loop UV pole); eps^0 differs as expected; the release scan finds the match in 4 files (exp|mu2=1, exp|mu=mt, raw|mu2=1, raw|mu=mt), allow-listed in identity.json."], "D5193": ["Integral family M0025aa4e94, export chart FamId, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).", "Masters: RustFlow bank M0025aa4e94 (sha256 3beed49ae28a...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 119 / 119 coefficients).", "u_abs outward ceiling: 19 of 40 chart x order entries raised from the producer\'s round-to-nearest (max producer shortfall 2.76e-06 relative); published u_abs >= exact on 40 / 40.", "ISP basis: greedy ISP basis (3 greedy massless-square ISPs).", "UV pole near-match below 16 digits (release scan, same mechanism, not listed by the certification): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1059 at 14.72 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct."], "D5350": ["Integral family M0025aa4e94, export chart FamHeavy, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).", "Masters: RustFlow bank M0025aa4e94_FamHeavy (sha256 6f55f0408a5a...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 119 / 119 coefficients).", "u_abs outward ceiling: 7 of 40 chart x order entries raised from the producer\'s round-to-nearest (max producer shortfall 2.23e-06 relative); published u_abs >= exact on 40 / 40.", "ISP basis: greedy ISP basis (3 greedy massless-square ISPs).", "eps^-1 corroboration (certified): eps^-1 Re equals the light-quark-loop partner D1064 to rel 5.34e-16 (mass-independent fermion-loop UV pole); eps^0 differs as expected; the release scan finds the match in 4 files (exp|mu2=1, exp|mu=mt, raw|mu2=1, raw|mu=mt), allow-listed in identity.json."], "D5468": ["Integral family M0025aa4e94, export chart FamBeamHeavy, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).", "Masters: RustFlow bank M0025aa4e94_FamBeamHeavy (sha256 5a6caf832e43...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 119 / 119 coefficients).", "u_abs outward ceiling: 17 of 40 chart x order entries raised from the producer\'s round-to-nearest (max producer shortfall 1.86e-06 relative); published u_abs >= exact on 40 / 40.", "ISP basis: greedy ISP basis (3 greedy massless-square ISPs).", "UV pole near-match below 16 digits (release scan, same mechanism, not listed by the certification): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1074 at 14.78 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct."], "D5588": ["Integral family M0025aa4e94, export chart FamBeamHeavy, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).", "Masters: RustFlow bank M0025aa4e94_FamBeamHeavy (sha256 5a6caf832e43...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 119 / 119 coefficients).", "u_abs outward ceiling: 12 of 40 chart x order entries raised from the producer\'s round-to-nearest (max producer shortfall 1.35e-06 relative); published u_abs >= exact on 40 / 40.", "ISP basis: greedy ISP basis (3 greedy massless-square ISPs).", "UV pole near-match below 16 digits (release scan, same mechanism, not listed by the certification): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1086 at 15.82 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct."], "D5612": ["Integral family M0025aa4e94, export chart FamHeavy, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).", "Masters: RustFlow bank M0025aa4e94_FamHeavy (sha256 6f55f0408a5a...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 119 / 119 coefficients).", "u_abs outward ceiling: 17 of 40 chart x order entries raised from the producer\'s round-to-nearest (max producer shortfall 4.12e-06 relative); published u_abs >= exact on 40 / 40.", "ISP basis: greedy ISP basis (3 greedy massless-square ISPs).", "UV pole near-match below 16 digits (release scan, same mechanism, not listed by the certification): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1091 at 14.53 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct."], "D5250": ["Integral family M349fbd42d0, export chart FamId, 5 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M349fbd42d0 (sha256 38cfc72d3d22...); 7 nonzero master coefficients; R_r(eps) valuations [0]; max master order used +1 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 91 / 91 coefficients).", "u_abs outward ceiling: 11 of 40 chart x order entries raised from the producer\'s round-to-nearest (max producer shortfall 2.37e-06 relative); published u_abs >= exact on 40 / 40.", "ISP basis: pre-built manifest ISPs."], "D5307": ["Integral family M349fbd42d0, export chart FamId, 5 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).", "Masters: RustFlow bank M349fbd42d0 (sha256 38cfc72d3d22...); 7 nonzero master coefficients; R_r(eps) valuations [0]; max master order used +1 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification\'s exact rebuild: 91 / 91 coefficients).", "u_abs outward ceiling: 12 of 40 chart x order entries raised from the producer\'s round-to-nearest (max producer shortfall 3.76e-06 relative); published u_abs >= exact on 40 / 40.", "ISP basis: pre-built manifest ISPs."]}, "graph_phrases": {"D5044": ["max master order used +2", "40 / 40", "greedy ISP basis (3 greedy massless-square ISPs)", "pole near-match below 16 digits"], "D5117": ["max master order used +2", "40 / 40", "greedy ISP basis (3 greedy massless-square ISPs)", "pole near-match below 16 digits"], "D5191": ["max master order used +2", "40 / 40", "greedy ISP basis (3 greedy massless-square ISPs)", "eps^-1 corroboration (certified)"], "D5193": ["max master order used +2", "40 / 40", "greedy ISP basis (3 greedy massless-square ISPs)", "pole near-match below 16 digits"], "D5350": ["max master order used +2", "40 / 40", "greedy ISP basis (3 greedy massless-square ISPs)", "eps^-1 corroboration (certified)"], "D5468": ["max master order used +2", "40 / 40", "greedy ISP basis (3 greedy massless-square ISPs)", "pole near-match below 16 digits"], "D5588": ["max master order used +2", "40 / 40", "greedy ISP basis (3 greedy massless-square ISPs)", "pole near-match below 16 digits"], "D5612": ["max master order used +2", "40 / 40", "greedy ISP basis (3 greedy massless-square ISPs)", "pole near-match below 16 digits"], "D5250": ["max master order used +1", "40 / 40", "pre-built manifest ISPs"], "D5307": ["max master order used +1", "40 / 40", "pre-built manifest ISPs"]}, "cert_labels": {"D5044": ["single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction)", "published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]", "greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice)", "max master order used +2 (R valuation -1); no order beyond +3 required", "masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only", "eps^-1 independently corroborated: equals light-quark-loop partner D1042 (light-dressed-gluon-on-top-line, gg-nl1-443) to rel 4.46e-16 (mass-independent fermion-loop UV pole); eps^0 differs as expected"], "D5117": ["single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction)", "published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]", "greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice)", "max master order used +2 (R valuation -1); no order beyond +3 required", "masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only", "eps^-1 independently corroborated: equals light-quark-loop partner D1049 (light-dressed-gluon-on-top-line, gg-nl1-443) to rel 1.26e-15 (mass-independent fermion-loop UV pole); eps^0 differs as expected"], "D5191": ["single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction)", "published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]", "greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice)", "max master order used +2 (R valuation -1); no order beyond +3 required", "masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only", "eps^-1 independently corroborated: equals light-quark-loop partner D1057 (light-dressed-gluon-on-top-line, gg-nl1-443) to rel 1.23e-16 (mass-independent fermion-loop UV pole); eps^0 differs as expected"], "D5193": ["single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction)", "published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]", "greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice)", "max master order used +2 (R valuation -1); no order beyond +3 required", "masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only"], "D5350": ["single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction)", "published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]", "greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice)", "max master order used +2 (R valuation -1); no order beyond +3 required", "masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only", "eps^-1 independently corroborated: equals light-quark-loop partner D1064 (light-dressed-gluon-on-top-line, gg-nl1-443) to rel 5.34e-16 (mass-independent fermion-loop UV pole); eps^0 differs as expected"], "D5468": ["single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction)", "published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]", "greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice)", "max master order used +2 (R valuation -1); no order beyond +3 required", "masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only"], "D5588": ["single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction)", "published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]", "greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice)", "max master order used +2 (R valuation -1); no order beyond +3 required", "masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only"], "D5612": ["single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction)", "published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]", "greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice)", "max master order used +2 (R valuation -1); no order beyond +3 required", "masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only"], "D5250": ["single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction)", "published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]", "pre-built M349fbd42d0 manifest ISPs (reused unchanged)", "max master order used +1 (R valuation 0); no order beyond +3 required", "masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only"], "D5307": ["single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export)", "single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure)", "archived500 kinematic point only", "fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction)", "published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]", "pre-built M349fbd42d0 manifest ISPs (reused unchanged)", "max master order used +1 (R valuation 0); no order beyond +3 required", "masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only"]}, "numerator": {"D5044": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D5117": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D5191": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D5193": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D5350": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D5468": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D5588": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D5612": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D5250": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}, "D5307": {"check": "none", "status": "single numerator exporter (no second independent numerator export)"}}, "unmet": ["u_abs adjusted at release by outward ceiling rounding: the producer printed u_abs round-to-nearest at 6 significant digits, below the exact propagated u_abs on 135 / 400 chart x order entries (max 4.12e-06 relative; certification: 135/400, max 4.12e-06). The exact u_abs is recomputed from the pinned exact Laurent rationals and master banks with the certifications\' formulas (licensed Symbolica 1400-bit) and published with ROUND_CEILING to 6 digits: u_abs >= exact on 400 / 400 entries; central values bit-identical; verify.py checks it entry by entry.", "Standing labels on every graph: single numerator exporter (no second numerator export, no clean-room numerator check); single-route RustFlow master uncertainty (A/B fits of one engine, empirical, verified_digits 10); archived500 only; same-checkpoint fresh-prime check (stored RustRed points at primes 900/901, no independent IBP reduction); bare per-graph gauge-dependent Born interference; master banks not shipped; transitive rug symbols in the hkc/RustFlow binaries (no direct rug calls).", "greedy ISP basis for the 8 M0025aa4e94 graphs (not a reviewed choice). eps^-1 mass-independent UV-pole corroboration only for D5044, D5117, D5191 and D5350 (partners D1042, D1049, D1057, D1064, rel 1.2e-16..1.3e-15); those matches reach 16 digits by the scanner\'s unit-in-the-16th-digit rule on 112 tokens and are allow-listed per record in identity.json.", "Release-scan finding not in the certification: the eps^-1 Re of the other four M0025aa4e94 graphs D5193, D5468, D5588 and D5612 also agrees with light-quark-loop partners (D1059, D1074, D1086, D1091) at 14.5 to 15.8 significant digits (below 16; same mass-independent fermion-loop UV pole; eps^0 and eps^+1 match nothing at 12 digits). The certification\'s narrower scan (128 components) did not list them; they are registered as explained coincidences below 16 digits.", "Dashboard not updated by this commit (by design): 10 pending moves for the dashboard steward; public two-loop 2,542 / 4,482 = 56.7% after they are applied."], "cert_failed": {"certification": ["Producer u_abs formatting (minor, non-blocking): published u_abs is its own declared formula (K sum|f| sum|rho| (10 alias + |A-B|) + route) rounded to nearest at 6 significant figures, not outward; 135/400 chart x order entries sit below the exact formula by at most 4.12e-06 relative. Non-blocking: every published u_abs is >= 9.99999x the declared propagated master allowance plus route difference (0 outward violations against the declared uncertainty).", "Standing master caveat: RustFlow banks are single-route (A/B are two fits of the same engine; verified_digits 10, empirical). Independently verified analytically here only for double tadpoles (3 per M0025 bank, 1 for M349, <= 1.93e-48) and tadpole x (massless, massive) bubbles (1 per bank, <= 9.4e-49, Feynman-parameter quadrature; confirms 1/(k^2-m^2) sign, d^Dk/(i pi^{D/2}) measure and exp(2 gamma_E eps)). The other 8/12 M0025 and 5/7 M349 masters rest on RustFlow alone. For D5044, D5117, D5191 and D5350 the eps^-1 order is in addition matched to 15-16 digits by the repo light-quark partners D1042, D1049, D1057 and D1064.", "Scope (zero-cold-compile mandate): no RustRed or RustFlow rerun. The fresh-prime residues are the stored same-checkpoint RustRed points (primes 900/901), re-derived here from the exact ff rational functions (0 mismatches). No independent IBP reduction and no second numerator export exist for these 10 graphs (single numerator exporter).", "Standing labels: archived500 point only; greedy ISP basis for M0025aa4e94 (8 graphs); published orders stop at eps^+1 although the master window would allow eps^+2 (M0025) and eps^+3 (M349).", "Metadata notes (non-blocking): hkc series.json P_degree/Q_degree are unreduced (common factor) for 94/110 nonzero master coefficients; the reduced licensed-Symbolica quotient P over Q is the same rational function (exact point values and Q*L == P witnesses agree). Superseded contract-*.json files from earlier bank versions remain beside the current ones in 8 harvest directories. The results file references the current bank SHA, and its contract block is byte-identical to the current contract file.", "Reviewer-process disclosures: (a) the first G0 pass parsed bank strings at mpmath default 15 digits (spurious 2.7e-16 tadpole differences); fixed and rerun at 200 digits. (b) In the first G2 scan the in-worker positive control was malformed and reported False; fixed and rerun, all 64 chunk controls now True with identical hits. (c) Worker CPU of that first scan was not metered; it is bounded by 8 cores x 66 s. The total is under the 1,800 CPU-s cap but may exceed the 400 CPU-s target, and wall time was about 17 min, not under 5 min.", "The repository HEAD moved during review from e224c0f3 to 059a3f16 (external Dashboard v57, a dashboard-only descendant commit at 09:41Z, before both G2 scans). The serving checkout\'s working-tree status stayed 64 lines 83aff241... at start and end. The serving checkout was not modified.", "Environment note: the licensed Symbolica wheel is symbolica-3.0.3.dist-info but symbolica.__version__ reports \'3.0.2\' (is_licensed() == True), as recorded in earlier reviews."]}, "num_failed": {}, "producer_disclosures": {"producer_milestone": ["M5a08cd7164 has 41 of 172 candidate indices through six lines. No seven-line values passed within the CPU budget.", "M477c971056 has 54 of 195 candidate indices through six lines. No seven-line values passed within the CPU budget.", "No completed Front C reductions were available in the two selected families. The existing two-prime full-family probe supplied candidate indices only. Negative ISP indices in that list need basis translation and were excluded from the evaluated banks.", "42 of 52 verified Front D graphs still need masters. No completed M91e9140ee4 reductions were present at the snapshot.", "Most five- and six-line attempts reached their time allocation before both fits finished. Individual rejection reasons and missing indices are recorded. No unblinding claim.", "status partial (the producer milestone covers a wider Front D harvest; the 10 contracted graphs of this package are complete in all four charts)"]}, "provenance": "Producer provenance (GPT 6.3 Astra): HEPKit only. RustRed exact Q(d) reductions (rustred 7142e80e, graphs af92d53d) verified at fresh primes; licensed Symbolica exact truncated Laurent quotients with exact Q*L == P witnesses; RustFlow master banks (rustflow 8e5cb6cf), certified window eps^-4..eps^+3; hkc (sha256 e63a1df32905...) 640-bit licensed Symbolica Float/Complex contraction in four charts. No bespoke C, FLINT, MPFR, libmodibp, PARI/GP or standalone rug code. Release recomputation of the exact u_abs: licensed Symbolica 1400-bit Float.", "credits": {"producer": "GPT 6.3 Astra", "release_packaging": "Claude Opus 5.5", "independent_cross_model_certification": "Claude Opus 5.5 (first-10 Front D certification, fresh context, HEPKit-only)", "clean_room_numerator_checks": "none (single numerator exporter)"}, "credit_models": ["GPT 6.3 Astra", "Claude Opus 5.5"], "producer_model": "GPT 6.3 Astra", "reviewer_models": ["Claude Opus 5.5"], "verdict": "10/10 release-with-label", "auth": "AUTHORIZED for public benchmark release by the independent cross-model HEPKit-only certification of Claude Opus 5.5 (first-10 Front D certification: CERTIFIED release-with-label for 10/10, withheld none; certification content digest 3293a6e305a374b8...), with every mandatory certification label carried per graph and the outward ceiling u_abs applied at release. Graph-only release: no master bank is shipped.", "transformations": ["certification texts that name workspace aliases, the release-steward slot or worker tags are restated with them written out (the repository, the serving checkout, the release steward, the first-10 certification, the predecessor producer run, the certification\'s ceiling table by digest); no other change", "the producer milestone carries workspace scripts, cluster paths and unrelated batch items; its failed_or_unmet_first items are given verbatim, the remaining content is pinned by SHA-256 and content digest in manifest.json", "per-graph producer file locations and process metadata are omitted (the complete producer graph records are pinned by digest in manifest.json)"], "dispositions": {"D5044": "release-with-label", "D5117": "release-with-label", "D5191": "release-with-label", "D5193": "release-with-label", "D5350": "release-with-label", "D5468": "release-with-label", "D5588": "release-with-label", "D5612": "release-with-label", "D5250": "release-with-label", "D5307": "release-with-label", "M0025aa4e94": "not shipped (provenance digest only)", "M0025aa4e94_FamBeam": "not shipped (provenance digest only)", "M0025aa4e94_FamHeavy": "not shipped (provenance digest only)", "M0025aa4e94_FamBeamHeavy": "not shipped (provenance digest only)", "M349fbd42d0": "not shipped (provenance digest only)"}, "master_banks": {"M0025aa4e94": {"file": "masters_M0025aa4e94_rustflow.json", "sha256": "3beed49ae28aa5009a00a1a4d958e57b9ec68d42e9cdb04ea7d230c148e2c428", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D5044", "D5193"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M0025aa4e94_FamBeam": {"file": "masters_M0025aa4e94_FamBeam_rustflow.json", "sha256": "3151ac5c7f29b8eb495103b93101b3d0e19ae2a8354adc1a7729ce25cb3618f2", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D5117", "D5191"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M0025aa4e94_FamHeavy": {"file": "masters_M0025aa4e94_FamHeavy_rustflow.json", "sha256": "6f55f0408a5af62e6d19598215397aaba1a2d53cca2f93b772340ba6e3e3bc69", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D5350", "D5612"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M0025aa4e94_FamBeamHeavy": {"file": "masters_M0025aa4e94_FamBeamHeavy_rustflow.json", "sha256": "5a6caf832e433e936c4639668f0277f7582ea341ad6ba6533af148df2f2f7ad3", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D5468", "D5588"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M349fbd42d0": {"file": "masters_M349fbd42d0_rustflow.json", "sha256": "38cfc72d3d226c9c9391aed143ae53c42b4665b7dbb151004c8d44100623e8b8", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D5250", "D5307"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}}, "label_rule": "Every graph carries all standing labels plus its additional_labels and the certification\'s own labels. All graphs are released with label; none is withheld.", "extra_results": {"u_abs_rounding": {"rule": "outward ceiling: u_abs = ROUND_CEILING(u_abs_exact_45d, 6 significant digits) on every chart x order entry; u_abs_producer (round-to-nearest) kept; central values unchanged", "exact_recomputation": "licensed Symbolica 1400-bit Float from the pinned exact R_r(eps) Laurent rationals (series_sha256) and RustFlow banks (bank_sha256); identical to the certification\'s exact rebuild", "entries": 400, "entries_raised_from_producer": 135, "producer_shortfall_entries": 135, "producer_max_shortfall_rel": 4.117991830571624e-06, "published_shortfall_entries": 0, "certification_reported_shortfalls": "135/400, max 4.12e-06"}, "scope_note": "10 bare single-graph two-loop n_l^0 gg Born interferences of Front D at the archived 500 GeV event: 8 M0025aa4e94 (D5044, D5117, D5191, D5193, D5350, D5468, D5588, D5612) and 2 M349fbd42d0 (D5250, D5307). Public two-loop count 2,532 -> 2,542 / 4,482 (56.7%).", "families": ["M0025aa4e94", "M349fbd42d0"]}, "inputs_sha256": {"producer_results": "bb3a2d8855100e723315839f65070bdb1a67c6a774bf8a1eae24b7911aef99a1", "producer_milestone": "cf3cf29e5d65db6167d2e3763a55bf1fb751a3a18f3770bda335df7ddc369362", "certification": "27904756bcc1caa0b2654cae7698de7b3ade495467595848246a469f616066f0", "release_exact_u_abs_recomputation": "83ec0e8cab3ddfd34c8aa9c5c5bec52b24a6691781484df1ed1f43bc28bb3ff0"}, "inputs_content_sha256": {"producer_milestone": "0356d58af16331037909cc91dca10c8af4ebd2a361e17dc47787b28dccad8402", "certification": "3293a6e305a374b8817f1bebac1f6ac5a137f016b75b669ac7f704b7d1362d98"}, "value_digests": {"bcdf363c0a5f59df2e92c51a2fca3108|gg-two_loop_born-0": "f34d176371d745175e47cb81448f10e2762e082f5436acb6b60568066d16d58e", "f3c27c7a13ea55ff8dc5a324e9678474|gg-two_loop_born-0": "09fc135bb10e3d0726ff434963a7061f578bbe67c6311c88c6b6b55053b5a72c", "2d12ebb0518071438751bfb10c325e88|gg-two_loop_born-0": "a79be82e35101a6aa352ca2abcc684f54cb06dc91a4e6fc00132862f6fe2811f", "cc9a79da7ddcc0f976cc7dae53cb093a|gg-two_loop_born-0": "a86e738e30bf9d1cae4582f19f7642d06134c4fd8145d6f0b807b72ea4c2d783", "bb31a813382f8f9fde9bd5b7a292497c|gg-two_loop_born-0": "2006ea68c3f421a446254de0baa0a64a85e91d994c061a7399c29920b7decbd3", "d9af7c58cb3464db8cf1ff9b44ca5190|gg-two_loop_born-0": "d3adbcb92d155934cb11ad070a5266d2a91f6f2289ad7e1e0de206b38ce2ba4c", "5d9eb08ecf3ddd75825cb90b2948242e|gg-two_loop_born-0": "59082490442f1bea4c693b58a21fed1396275055d0b6503579d6142302598532", "155bff715ddaa58bee441ddb1c2a7acc|gg-two_loop_born-0": "d8af8690556e3b35b3db98e99e30cc4a2f558c4ad186cf69203986d24d4967ab", "39f9d946dd22a7fb923c090f814d1f34|gg-two_loop_born-0": "1a362f92d87cb8cded25853137e87b7bf136365c58241ba536ae439118175439", "191b76d72471a383ea8e938d9864d6d4|gg-two_loop_born-0": "2d09a7760c6b2b23bd73d84380c8e71d4248387bc4b61ee7300c12248bd0679b"}, "record_digests": {"bcdf363c0a5f59df2e92c51a2fca3108|gg-two_loop_born-0": "3286be39af6432ec42cbd7dddd03df8cd42f5bbb4e65dd4c120971abc0ef7953", "f3c27c7a13ea55ff8dc5a324e9678474|gg-two_loop_born-0": "f51f3d27d41a2396e40c6662b0ec5da41ccdc4c14aa1fdbd7a4b22c9268bacbd", "2d12ebb0518071438751bfb10c325e88|gg-two_loop_born-0": "ae7985f829f3d9a7432f26f2c61acb48de60b0ab47b1261f0a0a7242d93a1f5a", "cc9a79da7ddcc0f976cc7dae53cb093a|gg-two_loop_born-0": "d8e9cf8be50f898670df8a2b9e014cf81170be58fda9c3a3d8a6e70223282e72", "bb31a813382f8f9fde9bd5b7a292497c|gg-two_loop_born-0": "27107ee83fae6b0d06cd54eaa47ff90266c976aec511f22dc3d6144b2c20de00", "d9af7c58cb3464db8cf1ff9b44ca5190|gg-two_loop_born-0": "dce999961fe6a51b7e9d36f93f2e83ee5d15a1d448276a1193d7462b87094813", "5d9eb08ecf3ddd75825cb90b2948242e|gg-two_loop_born-0": "e17a234540bd8fdecab5259c4a8baea3986a195e592a670bdc05ec86a6d8a5d0", "155bff715ddaa58bee441ddb1c2a7acc|gg-two_loop_born-0": "0c70a26351ff499491e94532b24ed24f80de80139ceb654ba819628fed95e42e", "39f9d946dd22a7fb923c090f814d1f34|gg-two_loop_born-0": "3b77504f0e905752b26da9a35faf79af6e14fb0424ece4afebc73a71ce7d9652", "191b76d72471a383ea8e938d9864d6d4|gg-two_loop_born-0": "4a411fb4b4eb3d72e35f31a4e73729e20e77d8e7138cebe202d2be4f150db456"}, "counts": {"before": {"dashboard_complete": 2528, "pending_moves": 4, "total_complete": 2532, "total_graphs": 4482, "cells": {"gg-two_loop_born-0": [1610, 3313], "qqbar-two_loop_born-0": [392, 639]}}, "after": {"total_complete": 2542, "total_graphs": 4482, "cells": {"gg-two_loop_born-0": [1620, 3313], "qqbar-two_loop_born-0": [392, 639]}}}, "family_census": {"by_family": {"M0025aa4e94": {"dashboard_n_l0_graphs_of_family": 36, "public_before_this_package": 0, "this_package": 8, "public_after": 8, "open_after": 28}, "M349fbd42d0": {"dashboard_n_l0_graphs_of_family": 52, "public_before_this_package": 0, "this_package": 2, "public_after": 2, "open_after": 50}}, "note": "n_l^0 graphs per integral family in the dashboard tables at the base revision (cells gg-two_loop_born-0 and qqbar-two_loop_born-0), plus the pending package moves of the earlier packages listed in identity.json"}, "closures": {}, "dashboard_move": {"graphs": 10, "from": "not_started", "to": "complete (release with label)", "applies_after": ["benchmarks/m0d83a1568c-famid-le6-close-d1479-d0811", "benchmarks/md553a7978f-le6-first2-qqbar-d355-d371"], "public_two_loop": "2,532 -> 2,542 / 4,482 (56.5% -> 56.7%)", "cells": {"gg-two_loop_born-0": "1,610 -> 1,620 / 3,313"}, "families": {"M0025aa4e94": "0 -> 8 / 36 public (28 open)", "M349fbd42d0": "0 -> 2 / 52 public (50 open)"}, "baseline": "dashboard tables at the base revision (2,528 complete) plus 4 pending moves of 2 earlier packages"}, "findings": {"a_inventory_scope": {"statement": "10 bare single-graph two-loop n_l^0 gg Born interferences of Front D at the archived 500 GeV event: 8 M0025aa4e94 (D5044, D5117, D5191, D5193, D5350, D5468, D5588, D5612) and 2 M349fbd42d0 (D5250, D5307). Public two-loop count 2,532 -> 2,542 / 4,482 (56.7%).", "targets": 10, "released": 10, "withheld": 0, "family_public_before": {"M0025aa4e94": 0, "M349fbd42d0": 0}, "family_public_after": {"M0025aa4e94": 8, "M349fbd42d0": 2}}, "b_certification": {"reviewer": "Claude Opus 5.5", "verdict": "CERTIFIED: release-with-label for 10/10 (D5044, D5117, D5191, D5193, D5350, D5468, D5588, D5612, D5250, D5307); withheld: []", "failed_or_unmet_first_items": 8, "content_sha256": "3293a6e305a374b8817f1bebac1f6ac5a137f016b75b669ac7f704b7d1362d98", "scope": "exact Fraction and licensed Symbolica Laurent rebuild and Q*L == P witnesses, stored fresh-prime residues re-derived, 200-digit four-chart contraction, chart transport, zero floors and high poles, repository-wide overlap scan, loud negative controls; no RustRed or RustFlow rerun"}, "c_master_banks": {"M0025aa4e94": {"file": "masters_M0025aa4e94_rustflow.json", "sha256": "3beed49ae28aa5009a00a1a4d958e57b9ec68d42e9cdb04ea7d230c148e2c428", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D5044", "D5193"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M0025aa4e94_FamBeam": {"file": "masters_M0025aa4e94_FamBeam_rustflow.json", "sha256": "3151ac5c7f29b8eb495103b93101b3d0e19ae2a8354adc1a7729ce25cb3618f2", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D5117", "D5191"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M0025aa4e94_FamHeavy": {"file": "masters_M0025aa4e94_FamHeavy_rustflow.json", "sha256": "6f55f0408a5af62e6d19598215397aaba1a2d53cca2f93b772340ba6e3e3bc69", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D5350", "D5612"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M0025aa4e94_FamBeamHeavy": {"file": "masters_M0025aa4e94_FamBeamHeavy_rustflow.json", "sha256": "5a6caf832e433e936c4639668f0277f7582ea341ad6ba6533af148df2f2f7ad3", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D5468", "D5588"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}, "M349fbd42d0": {"file": "masters_M349fbd42d0_rustflow.json", "sha256": "38cfc72d3d226c9c9391aed143ae53c42b4665b7dbb151004c8d44100623e8b8", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D5250", "D5307"], "certification": "Claude Opus 5.5 (analytic cross-checks of double tadpoles and tadpole x bubbles; the rest RustFlow-only)"}}, "d_clean_room_numerators": "none (single numerator exporter on every graph)", "e_u_abs": {"rule": "outward ceiling: u_abs = ROUND_CEILING(u_abs_exact_45d, 6 significant digits) on every chart x order entry; u_abs_producer (round-to-nearest) kept; central values unchanged", "exact_recomputation": "licensed Symbolica 1400-bit Float from the pinned exact R_r(eps) Laurent rationals (series_sha256) and RustFlow banks (bank_sha256); identical to the certification\'s exact rebuild", "entries": 400, "entries_raised_from_producer": 135, "producer_shortfall_entries": 135, "producer_max_shortfall_rel": 4.117991830571624e-06, "published_shortfall_entries": 0, "certification_reported_shortfalls": "135/400, max 4.12e-06"}, "f_repository_overlap_audit": {"base_revision": "0030ebbecce13a12c51bf379f11dcc8faebd7506", "files_scanned": 6263, "plain_files": 4572, "gzip_files": 1682, "xz_files": 9, "read_errors": 0, "bytes_scanned_decompressed": 2627893687, "components_scanned": 544, "signed_matches_ge16_digits": 112, "unsigned_matches_ge16_digits": 112, "allow_listed_matches_ge16_digits": 112, "unexplained_matches_ge16_digits": 0, "hits_at_12_digits": 708, "hits_at_12_digits_by_order_part": {"eps^-1 re": 708}, "finite_order_hits_at_12_digits": 0, "allow_listed_tags": 8, "explained_coincidence_tags_below_16_digits": 24, "positive_controls": "real control (D1479|exp|mu=mt|0|re (published at defa9fbd)) found 2 times in 2 files; in-worker injections (signed and unsigned, plain, gzip, xz) fire in 8 / 8 workers", "stable_id_metadata_mentions": 38, "value_bearing_stable_id_mentions": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "exception_records": 8, "repository_guard_allow_listed_tables": 0}, "g_shared_value_pairs": [], "h_resources": {"remote_submissions": 0, "cost_chf": "0.00", "release_cores": "8 pinned cores", "release_cpu_cap_s": 4800}}, "overlap_record": {"base_revision": "0030ebbecce13a12c51bf379f11dcc8faebd7506", "files_scanned": 6263, "plain_files": 4572, "gzip_files": 1682, "xz_files": 9, "read_errors": 0, "bytes_scanned_decompressed": 2627893687, "components_scanned": 544, "signed_matches_ge16_digits": 112, "unsigned_matches_ge16_digits": 112, "allow_listed_matches_ge16_digits": 112, "unexplained_matches_ge16_digits": 0, "hits_at_12_digits": 708, "hits_at_12_digits_by_order_part": {"eps^-1 re": 708}, "finite_order_hits_at_12_digits": 0, "allow_listed_tags": 8, "explained_coincidence_tags_below_16_digits": 24, "positive_controls": "real control (D1479|exp|mu=mt|0|re (published at defa9fbd)) found 2 times in 2 files; in-worker injections (signed and unsigned, plain, gzip, xz) fire in 8 / 8 workers", "stable_id_metadata_mentions": 38, "value_bearing_stable_id_mentions": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "exception_records": 8, "repository_guard_allow_listed_tables": 0}, "exception_records": [{"tag": "D5191|exp|mu2=1|-1|re", "graph": "D5191", "chart": "exp|mu2=1", "order": -1, "part": "re", "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "partners": ["D1057"], "hits_at_12_digits": 22, "matches_ge16_digits": 14, "max_agreement_digits": 15.91, "classification": "certified eps^-1 corroboration: mass-independent fermion-loop UV pole shared with the light-quark partner; eps^0 and eps^+1 distinct"}, {"tag": "D5191|exp|mu=mt|-1|re", "graph": "D5191", "chart": "exp|mu=mt", "order": -1, "part": "re", "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "partners": ["D1057"], "hits_at_12_digits": 22, "matches_ge16_digits": 14, "max_agreement_digits": 15.91, "classification": "certified eps^-1 corroboration: mass-independent fermion-loop UV pole shared with the light-quark partner; eps^0 and eps^+1 distinct"}, {"tag": "D5191|raw|mu2=1|-1|re", "graph": "D5191", "chart": "raw|mu2=1", "order": -1, "part": "re", "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "partners": ["D1057"], "hits_at_12_digits": 22, "matches_ge16_digits": 14, "max_agreement_digits": 15.91, "classification": "certified eps^-1 corroboration: mass-independent fermion-loop UV pole shared with the light-quark partner; eps^0 and eps^+1 distinct"}, {"tag": "D5191|raw|mu=mt|-1|re", "graph": "D5191", "chart": "raw|mu=mt", "order": -1, "part": "re", "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "partners": ["D1057"], "hits_at_12_digits": 22, "matches_ge16_digits": 14, "max_agreement_digits": 15.91, "classification": "certified eps^-1 corroboration: mass-independent fermion-loop UV pole shared with the light-quark partner; eps^0 and eps^+1 distinct"}, {"tag": "D5350|exp|mu2=1|-1|re", "graph": "D5350", "chart": "exp|mu2=1", "order": -1, "part": "re", "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "partners": ["D1064"], "hits_at_12_digits": 22, "matches_ge16_digits": 14, "max_agreement_digits": 15.28, "classification": "certified eps^-1 corroboration: mass-independent fermion-loop UV pole shared with the light-quark partner; eps^0 and eps^+1 distinct"}, {"tag": "D5350|exp|mu=mt|-1|re", "graph": "D5350", "chart": "exp|mu=mt", "order": -1, "part": "re", "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "partners": ["D1064"], "hits_at_12_digits": 22, "matches_ge16_digits": 14, "max_agreement_digits": 15.28, "classification": "certified eps^-1 corroboration: mass-independent fermion-loop UV pole shared with the light-quark partner; eps^0 and eps^+1 distinct"}, {"tag": "D5350|raw|mu2=1|-1|re", "graph": "D5350", "chart": "raw|mu2=1", "order": -1, "part": "re", "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "partners": ["D1064"], "hits_at_12_digits": 22, "matches_ge16_digits": 14, "max_agreement_digits": 15.28, "classification": "certified eps^-1 corroboration: mass-independent fermion-loop UV pole shared with the light-quark partner; eps^0 and eps^+1 distinct"}, {"tag": "D5350|raw|mu=mt|-1|re", "graph": "D5350", "chart": "raw|mu=mt", "order": -1, "part": "re", "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "partners": ["D1064"], "hits_at_12_digits": 22, "matches_ge16_digits": 14, "max_agreement_digits": 15.28, "classification": "certified eps^-1 corroboration: mass-independent fermion-loop UV pole shared with the light-quark partner; eps^0 and eps^+1 distinct"}], "exception_sha": "c3f253c34c4e36195dcdaceeba84507a088f947278a36b8319ea21a5152f42f9", "coincidences": [{"graph": "D5044", "tags": ["D5044|exp|mu2=1|-1|re"], "other_value": "8.956135490611706e-09", "other_sign": "same", "digits": 15.4, "partners": ["D1042"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-light-bubble-three-point26/review/independent-review.json", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 23, "source": "certified", "other_orders_distinct": true}, {"graph": "D5044", "tags": ["D5044|exp|mu=mt|-1|re"], "other_value": "8.956135490611706e-09", "other_sign": "same", "digits": 15.4, "partners": ["D1042"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-light-bubble-three-point26/review/independent-review.json", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 23, "source": "certified", "other_orders_distinct": true}, {"graph": "D5044", "tags": ["D5044|raw|mu2=1|-1|re"], "other_value": "8.956135490611706e-09", "other_sign": "same", "digits": 15.4, "partners": ["D1042"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-light-bubble-three-point26/review/independent-review.json", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 23, "source": "certified", "other_orders_distinct": true}, {"graph": "D5044", "tags": ["D5044|raw|mu=mt|-1|re"], "other_value": "8.956135490611706e-09", "other_sign": "same", "digits": 15.4, "partners": ["D1042"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-light-bubble-three-point26/review/independent-review.json", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 23, "source": "certified", "other_orders_distinct": true}, {"graph": "D5117", "tags": ["D5117|exp|mu2=1|-1|re"], "other_value": "5.403931603563484511288222330200000e-9", "other_sign": "same", "digits": 14.9, "partners": ["D1049"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "certified", "other_orders_distinct": true}, {"graph": "D5117", "tags": ["D5117|exp|mu=mt|-1|re"], "other_value": "5.403931603563484511288222330200000e-9", "other_sign": "same", "digits": 14.9, "partners": ["D1049"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "certified", "other_orders_distinct": true}, {"graph": "D5117", "tags": ["D5117|raw|mu2=1|-1|re"], "other_value": "5.403931603563484511288222330200000e-9", "other_sign": "same", "digits": 14.9, "partners": ["D1049"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "certified", "other_orders_distinct": true}, {"graph": "D5117", "tags": ["D5117|raw|mu=mt|-1|re"], "other_value": "5.403931603563484511288222330200000e-9", "other_sign": "same", "digits": 14.9, "partners": ["D1049"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "certified", "other_orders_distinct": true}, {"graph": "D5193", "tags": ["D5193|exp|mu2=1|-1|re"], "other_value": "-1.465338682735493077469771504580000e-8", "other_sign": "same", "digits": 14.72, "partners": ["D1059"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5193", "tags": ["D5193|exp|mu=mt|-1|re"], "other_value": "-1.465338682735493077469771504580000e-8", "other_sign": "same", "digits": 14.72, "partners": ["D1059"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5193", "tags": ["D5193|raw|mu2=1|-1|re"], "other_value": "-1.465338682735493077469771504580000e-8", "other_sign": "same", "digits": 14.72, "partners": ["D1059"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5193", "tags": ["D5193|raw|mu=mt|-1|re"], "other_value": "-1.465338682735493077469771504580000e-8", "other_sign": "same", "digits": 14.72, "partners": ["D1059"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5468", "tags": ["D5468|exp|mu2=1|-1|re"], "other_value": "-1.9497529027697778e-08", "other_sign": "same", "digits": 14.78, "partners": ["D1074"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5468", "tags": ["D5468|exp|mu=mt|-1|re"], "other_value": "-1.9497529027697778e-08", "other_sign": "same", "digits": 14.78, "partners": ["D1074"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5468", "tags": ["D5468|raw|mu2=1|-1|re"], "other_value": "-1.9497529027697778e-08", "other_sign": "same", "digits": 14.78, "partners": ["D1074"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5468", "tags": ["D5468|raw|mu=mt|-1|re"], "other_value": "-1.9497529027697778e-08", "other_sign": "same", "digits": 14.78, "partners": ["D1074"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5588", "tags": ["D5588|exp|mu2=1|-1|re"], "other_value": "6.7927721784380494e-09", "other_sign": "same", "digits": 15.82, "partners": ["D1086"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5588", "tags": ["D5588|exp|mu=mt|-1|re"], "other_value": "6.7927721784380494e-09", "other_sign": "same", "digits": 15.82, "partners": ["D1086"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5588", "tags": ["D5588|raw|mu2=1|-1|re"], "other_value": "6.7927721784380494e-09", "other_sign": "same", "digits": 15.82, "partners": ["D1086"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5588", "tags": ["D5588|raw|mu=mt|-1|re"], "other_value": "6.7927721784380494e-09", "other_sign": "same", "digits": 15.82, "partners": ["D1086"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5612", "tags": ["D5612|exp|mu2=1|-1|re"], "other_value": "6.712309747842283987849381560590000e-9", "other_sign": "same", "digits": 14.53, "partners": ["D1091"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5612", "tags": ["D5612|exp|mu=mt|-1|re"], "other_value": "6.712309747842283987849381560590000e-9", "other_sign": "same", "digits": 14.53, "partners": ["D1091"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5612", "tags": ["D5612|raw|mu2=1|-1|re"], "other_value": "6.712309747842283987849381560590000e-9", "other_sign": "same", "digits": 14.53, "partners": ["D1091"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}, {"graph": "D5612", "tags": ["D5612|raw|mu=mt|-1|re"], "other_value": "6.712309747842283987849381560590000e-9", "other_sign": "same", "digits": 14.53, "partners": ["D1091"], "files": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "hits_at_12_digits": 22, "source": "release scan (same mechanism, not listed by the certification)", "other_orders_distinct": true}], "pairs": [], "guard_allow": {}, "guard_allow_first": null, "results_keys": ["schema", "package", "failed_or_unmet_first", "producer_model", "reviewer_models", "release_steward_model", "credits", "verdict", "release_authorization", "producer_provenance", "certification_failed_or_unmet_first", "numerator_check_failed_or_unmet_first", "producer_disclosures", "public_text_transformations", "dispositions", "master_banks", "scope_note", "families", "cells", "family_census", "key", "point", "m_t_GeV_exact", "quantity", "normalisation", "conventions", "orders", "units", "uncertainty", "u_abs_rounding", "standing_labels", "additional_labels_by_graph", "label_rule", "findings", "zero_overlap", "dashboard_move", "graphs"], "identity_keys": ["schema", "failed_or_unmet_first", "key", "families", "base_revision", "new_graph_count", "family_census", "dashboard_snapshot_by_cell", "dashboard_snapshot_total_complete", "pending_moves_of_previous_packages", "dashboard_counts", "previously_published_keys", "zero_overlap", "graphs", "overlap_exceptions", "explained_coincidences_below_16_digits", "shared_value_pairs"], "catalogue_keys": ["schema", "failed_or_unmet_first", "note", "sources", "disclosed_labels", "labels", "dashboard_moves"], "manifest_keys": ["schema", "producer_model", "reviewer_models", "release_steward_model", "base_revision", "inputs_sha256", "inputs_content_sha256", "inputs_roles", "inputs_note", "graph_values_sha256", "producer_record_sha256", "producer_record_note", "exception_registry_sha256", "files_sha256"], "graph_keys": ["key", "display_name", "channel", "integral_family", "integral_chart", "lines", "master_bank", "inventory_family", "certification", "isolated_leading_coefficient", "disposition", "certified_graph_orders", "labels", "additional_labels", "certification_labels", "clean_room_numerator", "dashboard_move", "values", "eps1_beyond_science_orders", "eps1_status", "vanishing_orders_m8_to_m5", "producer_checks"], "entry_keys": ["re", "im", "u_abs", "u_abs_producer", "u_abs_exact_45d", "route_AB", "numerical_zero", "u_rel"], "value_fields": ["values", "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5"], "science_orders": [-4, 0], "vanishing": true, "high_pole_orders": [-4, -3], "u_abs_digits": 6, "min_value_digits": 185, "transport_rel_tol": "1e-170", "rounding": {"mode": "outward_ceiling", "record": {"rule": "outward ceiling: u_abs = ROUND_CEILING(u_abs_exact_45d, 6 significant digits) on every chart x order entry; u_abs_producer (round-to-nearest) kept; central values unchanged", "exact_recomputation": "licensed Symbolica 1400-bit Float from the pinned exact R_r(eps) Laurent rationals (series_sha256) and RustFlow banks (bank_sha256); identical to the certification\'s exact rebuild", "entries": 400, "entries_raised_from_producer": 135, "producer_shortfall_entries": 135, "producer_max_shortfall_rel": 4.117991830571624e-06, "published_shortfall_entries": 0, "certification_reported_shortfalls": "135/400, max 4.12e-06"}, "producer_shortfalls": {"D5044": {"entries": 9, "max_rel": 1.6044144235964355e-06}, "D5117": {"entries": 11, "max_rel": 1.4392497308459791e-06}, "D5191": {"entries": 20, "max_rel": 1.981309891141544e-06}, "D5193": {"entries": 19, "max_rel": 2.7587949777349117e-06}, "D5350": {"entries": 7, "max_rel": 2.228170414345645e-06}, "D5468": {"entries": 17, "max_rel": 1.8645208297680488e-06}, "D5588": {"entries": 12, "max_rel": 1.3548386794212078e-06}, "D5612": {"entries": 17, "max_rel": 4.117991830571624e-06}, "D5250": {"entries": 11, "max_rel": 2.3741199126031015e-06}, "D5307": {"entries": 12, "max_rel": 3.7564816931433226e-06}}, "ceiling_table": []}, "zero_pattern": {"D5044": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, true], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, true], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, true], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, true], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D5117": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, true], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, true], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, true], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, true], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D5191": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, true], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, true], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, true], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, true], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D5193": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, true], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, true], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, true], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, true], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D5350": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, true], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, true], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, true], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, true], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D5468": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, true], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, true], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, true], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, true], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D5588": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, true], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, true], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, true], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, true], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D5612": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, true], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, true], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, true], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, true], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D5250": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D5307": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]]}, "conventions": {"raw|mu=mt": "S e^{-2 gamma_E eps}", "exp|mu=mt": "S", "raw|mu2=1": "S e^{(2L - 2 gamma_E) eps}", "exp|mu2=1": "S e^{2 L eps}", "L": "ln(1/m_t^2)"}, "normalisation": "X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1)", "quantity": "signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, \'t Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg: physical polarisation sums as in the exporter (calibrated against the public opposite-beam-reference values)", "point": "archived 500 GeV event, m_t = binary64(173.3) GeV", "uncertainty": "u_abs = ROUND_CEILING to 6 significant digits of u_abs_exact_45d, the maximum of the certifications\' exact forms of K sum_k |f_k| sum_r |rho_r| (10 x alias + |A - B| + (|Re A| + |Im A|) 10^-(digits-1)) + |route A - route B| (bank allowances; f_k the chart factors), recomputed at release; u_abs_producer = the producer\'s round-to-nearest 6-digit print of the same quantity; values printed to 185 significant digits, route_AB = |route A - route B|; numerical_zero: max(|re|, |im|) <= u_abs; u_rel = u_abs / max(|re|, |im|)", "orders": "science orders eps^-4..eps^0 in values; eps^+1 in eps1_beyond_science_orders (all graphs); eps^-8..eps^-5 in vanishing_orders_m8_to_m5 as diagnostic numerical zeros; eps^-4 and eps^-3 are numerical zeros for every graph"}')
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
    need(a["targets"] == a["released"] == len(SPEC["order"]) and a["withheld"] == 0, "findings inventory mismatch")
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
            if where == "vanishing" or o in SPEC["high_pole_orders"]:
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
            for chn in CHARTS:
                x, y = Dm(a["values"][chn]["-2"]["re"]), Dm(b["values"][chn]["-2"]["re"])
                need(abs(x - y) <= Dm("1e-30") * abs(x), "crossing pair eps^-2 Re not shared: %s %s" % (pr["graphs"], chn))
                for o in ("-1", "0"):
                    x, y = Dm(a["values"][chn][o]["re"]), Dm(b["values"][chn][o]["re"])
                    u = Dm(a["values"][chn][o]["u_abs"]) + Dm(b["values"][chn][o]["u_abs"])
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
    lambda F: ed(F, "results.json", lambda d: d["findings"]["a_inventory_scope"].__setitem__("withheld", 1)))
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
            lambda F: resign_values(ed(F, "results.json", lambda d: (lambda e: (e.__setitem__("re", "1.0e-40"), e.__setitem__("numerical_zero", True)))(d["graphs"][0]["vanishing_orders_m8_to_m5"]["exp|mu=mt"]["-6"]))))
    else:
        reg("high_pole_nonzero", "eps^-4 Re of the first graph raised above u_abs, value digests re-signed", "zero_floors_and_high_poles:high pole",
            lambda F: resign_values(ed(F, "results.json", lambda d: (lambda e: (e.__setitem__("re", "1.0e-60"), e.__setitem__("numerical_zero", True)))(d["graphs"][0]["values"]["exp|mu=mt"]["-4"]))))
    if SPEC["rounding"]["mode"] == "outward_ceiling":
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
            reg("crossing_pair_merge", "eps^-1 Re of crossing partner %s set equal to %s's, value digests re-signed" % (pr["graphs"][1], pr["graphs"][0]),
                "overlap_registry:crossing pair not separated", lambda F: resign_values(ed(F, "results.json", lambda d: [gby(d, pr["graphs"][1])["values"][c]["-1"].__setitem__("re", gby(d, pr["graphs"][0])["values"][c]["-1"]["re"]) for c in CHARTS])))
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
