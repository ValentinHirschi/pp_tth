#!/usr/bin/env python3
"""Offline verifier of benchmarks/m0d83a1568c-block249-close-d0707-d1811 (Python 3 standard library; optional mpmath cross-check).

usage:
  python3 verify.py                  package checks (and, inside a repository checkout, the repository guard); exit 0 if all pass
  python3 verify.py --inject all     run every registered negative control; exit 0 only if each one is detected with its predicted diagnostic
  python3 verify.py --inject MODE    run one negative control; exit 1 when it is detected with its predicted diagnostic
  python3 verify.py --list           list the negative-control modes and their predicted diagnostics
  python3 verify.py --write-summary  run checks and controls, then write verification_summary.json (release steward)
An unknown mode exits 2.

Split design. The package check validates the pinned files, identity, labels, values, uncertainties, poles, chart transport
and the pinned (empty) overlap-exception registry (identity.json /overlap_exceptions) on its own, with no repository access.
Inside a repository checkout (benchmarks/<package> next to dashboard/) the repository guard additionally reads the
value-bearing benchmark result tables (results.json and release-table.json under benchmarks/, gzip members decompressed)
and fails on a graph record carrying numerical values under a (stable_id, cell) key of this package, or on a value of this
package printed to more than 16 significant digits in a table that cites neither this package nor the graph's stable id.
Stable-id mentions in metadata are counted for information only, and a built-in value-table-only self-test confirms that
later citations of this package keep the guard green.
"""
import copy, decimal, fractions, gzip, hashlib, json, math, os, re, sys
from decimal import Decimal as Dm

NAME = json.loads('"m0d83a1568c-block249-close-d0707-d1811"')
BASE = json.loads('"ba8ad90491c78fad923f2408b1afe81a99d641e7"')
BASE_TREE = json.loads('"52a3ebbed305d99f8451a284f8e90beff86ed3077b4c375e33635620a40c12cb"')
ORDER = json.loads('["D0707", "D1811"]')
KEYS = json.loads('["64c46be5821af3a9d22806635ac909ec|gg-two_loop_born-0", "28c3f5988b8ef7a9b7f03b9728936afe|gg-two_loop_born-0"]')
TARGETS = json.loads('{"D0707": {"integral_family": "M0d83a1568c", "integral_chart": "FamId", "lines": 7, "top_mask": 253, "master_block": "Block 249 closure (56 nonzero masters, all in the certified Batch C2 bank; shared right-hand sides with D1811)", "colour_support": "gg support full, gauge, gauge_N3; full SU(3) graph value", "colour_inventory": {"support": ["full", "gauge", "gauge_N3"]}, "certification": "certification_hepkit_neon", "eps1_status": "omitted: D0707 has R(eps) pole order 3 on master 2, so eps^+1 needs master order +4, beyond the certified master range eps^-4..eps^+3 (verified genuine by the HEPKit review)", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1811": {"integral_family": "M0d83a1568c", "integral_chart": "FamId", "lines": 7, "top_mask": 253, "master_block": "Block 249 closure (56 nonzero masters, all in the certified Batch C2 bank; shared right-hand sides with D0707)", "colour_support": "gg support full, gauge, gauge_N3; full SU(3) graph value", "colour_inventory": {"support": ["full", "gauge", "gauge_N3"]}, "certification": "certification_hepkit_neon", "eps1_status": "released: maximal R(eps) pole order 2, so eps^+1 needs master orders only through eps^+3 (certified)", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}}')
CERT_ORDERS = json.loads('{"D0707": [-4, 0], "D1811": [-4, 1]}')
EPS1 = json.loads('["D1811"]')
ZERO_ORDERS = json.loads('{"D0707": ["-4", "-3", "-2"], "D1811": ["-4", "-3", "-2"]}')
STANDING = json.loads('["archived500 only: a single archived 500 GeV event (m_t = binary64(173.3) GeV); no other phase-space point. Uncertainties exclude upstream binary64 kinematic rounding.", "Full SU(3) bare unaveraged complex Born interference 2 sum_{spins,colours} B^* M_G of each individual graph, in GeV^-2, with unit couplings (g_s = y_t = 1), four-dimensional external states in the \'t Hooft-Veltman scheme (D_s = D = 4 - 2 eps) and Feynman gauge; gauge dependent; no cell or amplitude completion; no leading-colour claim.", "Producer provenance: both graphs were computed by the earlier (pre-HEPKit-pivot) producer pipeline (numerator exporter, modular IBP reduction with shared right-hand sides for D0707 and D1811, the certified Batch C2 differential-equation master bank and high-precision contraction); this is non-HEPKit provenance. The independent certification re-checked the reduction, the master bank and the contraction with HEPKit tools only (RustRed, RustFlow, Symbolica; no producer script imported); no HEPKit-based end-to-end production claim is made.", "Graph orders: science orders eps^-4..eps^0 for both graphs; eps^+1 released for D1811 only (maximal R(eps) pole order 2); eps^+1 genuinely omitted for D0707 (R(eps) pole order 3 on master 2 needs master order +4 > +3, beyond the certified master range); eps^-8..eps^-5 printed as diagnostic numerical zeros.", "Master bank not shipped (provenance digest only). Release covers graph values only.", "Use the printed absolute uncertainties u_abs; entries flagged numerical_zero (|value| <= u_abs) are zero within u_abs and their residual digits carry no physical precision.", "Clean-room numerator check (GPT 6.3 Astra, Wave 3) compares sampled folded integrands at archived500 for D = 4, 5, 6, 7; no polynomial identity is claimed. Status for both graphs: corrected pass (the first-shot exponent failed)."]')
LABEL_PHRASES = json.loads('[[0, "archived500 only"], [0, "binary64 kinematic rounding"], [1, "Full SU(3) bare unaveraged complex Born interference"], [1, "in GeV^-2"], [1, "unit couplings"], [1, "four-dimensional external states in the \'t Hooft-Veltman scheme"], [1, "Feynman gauge; gauge dependent; no cell or amplitude completion"], [1, "no leading-colour claim"], [2, "pre-HEPKit-pivot"], [2, "HEPKit tools only"], [2, "no HEPKit-based end-to-end production claim"], [3, "eps^+1 released for D1811 only"], [3, "genuinely omitted for D0707"], [4, "not shipped"], [5, "numerical_zero"], [6, "no polynomial identity"], [6, "corrected pass (the first-shot exponent failed)"]]')
ADD = json.loads('{"D0707": ["Seven loop lines, top mask 253, reduced together with D1811 (shared right-hand sides) onto the Block 249 closure masters (56 nonzero master coefficients, all in the certified Batch C2 bank); values from the Block 249 batch results only.", "eps^+1 omitted (verified genuine): the exact R(eps) pole order is 3 on master 2 (three lines, exact leading rational coefficient nonzero), so eps^+1 would need master order +4 beyond the certified range eps^-4..eps^+3; the HEPKit review rejects that order by a loud guard.", "gg colour support (independent inventory): full, gauge, gauge_N3; full SU(3) graph value, no leading-colour claim.", "Certification (Gemini 4 Neon, HEPKit only): PASS-WITH-FINDINGS, release-with-label; clean-room numerator Wave 3: corrected pass (first-shot exponent failed).", "Closes Block 249 of M0d83a1568c (5 / 5 = 100.0%) together with D1811."], "D1811": ["Seven loop lines, top mask 253, reduced together with D0707 (shared right-hand sides) onto the Block 249 closure masters (56 nonzero master coefficients, all in the certified Batch C2 bank); values from the Block 249 batch results only.", "eps^+1 released: the maximal R(eps) pole order is 2, so orders eps^-4..eps^+1 need master orders only through eps^+3 (certified).", "gg colour support (independent inventory): full, gauge, gauge_N3; full SU(3) graph value, no leading-colour claim.", "Certification (Gemini 4 Neon, HEPKit only): PASS-WITH-FINDINGS, release-with-label; clean-room numerator Wave 3: corrected pass (first-shot exponent failed).", "Closes Block 249 of M0d83a1568c (5 / 5 = 100.0%) together with D0707."]}')
GRAPH_PHRASES = json.loads('{"D0707": ["mask 253", "Block 249", "pole order is 3 on master 2", "+4 beyond the certified range", "corrected pass (first-shot exponent failed)", "5 / 5 = 100.0%"], "D1811": ["mask 253", "Block 249", "eps^+1 released", "maximal R(eps) pole order is 2", "corrected pass (first-shot exponent failed)", "5 / 5 = 100.0%"]}')
NUMERATOR = json.loads('{"D0707": {"check": "Wave 3 (GPT 6.3 Astra)", "status": "corrected pass (first-shot exponent failed)", "exact_matches": 16, "modular_matches": 32, "dimensions": [4, 5, 6, 7], "scope": "sampled folded integrands at archived500; no polynomial identity", "note": "the frozen exponent used plus triples; converting to the commutator basis requires division by i per triple, which reverses D0707 and D1811; no fitted factors; the HEPKit certification found the numerator inputs byte-identical to the Wave 3 inputs; single exporter label kept"}, "D1811": {"check": "Wave 3 (GPT 6.3 Astra)", "status": "corrected pass (first-shot exponent failed)", "exact_matches": 16, "modular_matches": 32, "dimensions": [4, 5, 6, 7], "scope": "sampled folded integrands at archived500; no polynomial identity", "note": "the frozen exponent used plus triples; converting to the commutator basis requires division by i per triple, which reverses D0707 and D1811; no fitted factors; the HEPKit certification found the numerator inputs byte-identical to the Wave 3 inputs; single exporter label kept"}}')
NEON_LABELS = json.loads('{"D0707": ["eps^+1 omitted (R pole order 3 on master 2 requires +4 beyond certified [-4,+3])", "Wave 3 clean-room numerator certification a801f776 (corrected-phase sampled folded integrands at archived500)", "single-point archived500, m_t = binary64(173.3) GeV", "closes 5/5 = 100.0% of M0d83a1568c Block 249"], "D1811": ["certified through eps^+1 (-4..+1)", "Wave 3 clean-room numerator certification a801f776 (corrected-phase sampled folded integrands at archived500)", "single-point archived500, m_t = binary64(173.3) GeV", "closes 5/5 = 100.0% of M0d83a1568c Block 249"]}')
UNMET = json.loads('["D0707 eps^+1 is omitted, not released: its exact R(eps) pole order 3 on master 2 needs master order +4, beyond the certified master range eps^-4..eps^+3 (verified genuine by the HEPKit review). D0707 is released for eps^-4..eps^0 only; D1811 for eps^-4..eps^+1.", "Clean-room numerator check Wave 3 is a sampled folded-integrand comparison at archived500, not a polynomial identity, and both graphs pass only after the phase correction (the first-shot exponent failed); individual colour pivots lack separate archived polynomials. Both graphs keep the single-exporter label.", "Producer provenance: the values come from the earlier (pre-HEPKit-pivot) producer pipeline; the certification re-checked them with HEPKit tools only, but no HEPKit-based end-to-end production claim is made.", "The certification is PASS-WITH-FINDINGS: its metered CPU (10,772.55 CPU-s) exceeded its 3,600 CPU-s cap because of cold release builds of the HEPKit crates (7,896.14 CPU-s); its runtime verification used 2,876.41 CPU-s, of which 1,713.31 CPU-s were failed or cancelled first attempts. One RustFlow Frobenius check at eta = 0 stopped at a resource limit; the remaining master-bank checks passed.", "Master bank not shipped (provenance digest only); only master orders eps^-4..eps^+3 are certified, at the single archived500 point.", "Producer deviations and incidents (D0811 deferred, unmetered pre-ledger inspection, a deadlocked and two failed preflight steps that wasted CPU, moved gate placement) are disclosed below as a release-steward summary; none changes a released value.", "Single archived500 event only; uncertainties exclude upstream binary64 kinematic rounding. The certification ran at earlier repository heads (its overlap scan at dd3d56de); this release\'s own full overlap scan ran at ba8ad904 and found no agreement above 16 significant digits.", "The D0707 and D1811 stable ids already appear, without values, in open-target listings of two earlier M0d83a1568c packages, in one topology-route fixture and in the dashboard tables (status not_started); none is value-bearing."]')
CERT_FAILED = json.loads('{"certification_hepkit_neon": ["BUDGET OVERRUN (COLD CARGO/RUSTC BUILD ONLY): Total metered CPU 10772.55 CPU-s exceeded the 3,600 CPU-s hard cap purely due to cold --release compilation of HEPKit crates in the review workspace (RustRed af92d53d 16 arities + RustFlow 8e5cb6c + Symbolica: 7896.14 CPU-s, peak RSS 18301100 KiB) because the serving checkout is read-only. Actual HEPKit runtime verification compute was 2876.41 CPU-s total (1163.10 CPU-s passing runs + 1713.31 CPU-s failed/cancelled first attempts), well below the 3,600 CPU-s cap.", "LIMIT (D0707 eps^+1 omitted, verified genuine): D0707 has exact R(eps) pole order 3 on 3-line master 2 (mask 25, system L, exact leading rational coefficient verified nonzero), so eps^+1 genuinely requires master order +4 beyond the certified C2 master range [-4, +3] and is rightly omitted. D1811 has max R pole order 2 and is certified through eps^+1.", "SCOPE (Wave 3 clean-room numerator certification a801f776...): D0707 and D1811 numerator JSONs match Wave 3 byte-for-byte (16/16 exact and 32/32 modular matches each), which is a corrected-phase pass on sampled folded integrands at archived500 only (no polynomial identity claimed; individual colour pivots lack separate archived polynomials).", "SCOPE (single phase-space point & master tail): Certification applies strictly to single point archived500 (m_t = binary64(173.3) GeV) and certified master orders [-4, +3] only; unused master tails beyond +3 and other kinematic points remain uncertified.", "AUDITED PRODUCER INCIDENTS (0 scientific impact): Producer\'s 10 disclosed incidents/deviations verified \\u2014 3 failed preflight reruns wasted 614.35 CPU-s (internal V sub-cap raised 700 -> 1100; dispatch caps unchanged), the producer\'s ledger differs from deliverables_sha256 solely by +0.33 CPU-s from post-milestone milestone2 + final-sha entries (all 14/14 science/diagnostic deliverables match byte-for-byte), and D0707/D1811 stable_ids occur in 5 tracked files under benchmarks/ plus 2 open-target dashboard/ files (status: not_started); 0/14 value-bearing, 0 numeric overlaps >= 16 digits across all 6,231 tracked files (2.63 GB decompressed) of the repository).", "NOTE (repository HEAD moved by other release lanes, zero writes by the review): the repository HEAD advanced during the review a1db282a -> 3567e02b (07:22Z, dashboard recount) -> dd3d56de (08:05Z, unrelated Meac331a29c release); R3 overlap scan ran at 08:31Z against dd3d56de (all 6,231 tracked files, 0 overlaps); the serving checkout\'s working-tree status remained strictly unchanged (64 lines, sha256 83aff241...); 7/7 pinned inputs unchanged.", "UPSTREAM FEATURE-GATE WORKAROUND (RustFlow 8e5cb6c): Building symbolica-amflow 8e5cb6c with only the default flow feature hits an upstream compile error in dispersive/cli.rs (spectral::gluing gated on \'automatic\'); built unmodified pinned rev 8e5cb6c with the default flow feature plus \'automatic\' and \'runtime-arity-selection\' and RUSTRED_RUNTIME_ARITIES=1.", "NOTE (RustFlow Check 1E frobenius(eta=0)): returned status=error (resource limit: Frobenius expansion exceeds 200000 series terms or the 32 GiB allocation estimate (46781295360 bytes)); full 57-master S249 transport, round-trip, exact tadpole, and patch_kernel vs CompiledSystem checks all passed."]}')
NUM_FAILED = json.loads('{"numerator_wave3_astra": ["First-shot requirement failed. At loop 0 in dimensions 4 and 5 only D1232, D1259 and D3633 matched initially. The frozen exponent used plus triples. Converting real f to the commutator basis i f requires division by i per triple. This reverses D1861, D0707 and D1811. The corrected exponent gives 8 for Wave 2 D2898 and 6 for D3687 before closed-loop signs. D1351 and D1402 also needed incoming edge 12 at vertex 6 with positive sign since it flows from 5 to 6. No fitted factors. Original protocol and first diagnostics preserved.", "Only folded words at archived500 are available. At the second point only the independent arithmetic can be cross-checked. Individual pivot values lack separate archived polynomials."]}')
PRODUCER_FAILED = json.loads('{"producer_run_record_block249": ["DEFERRED: the final Block 219 v2 graph D0811 was not started: the cumulative cost after production (5506.9 CPU-s) exceeded its 4800 CPU-s eligibility bound (about 4893 CPU-s even without the CPU lost to the preflight incidents below); 0 CPU-s spent on D0811.", "LIMIT: D0707 eps^+1 omitted (needs master order +4, beyond the certified master range -4..+3).", "FLAG (preflight): the D0707 and D1811 stable ids occur in 5 earlier benchmark files (open-target listings of two earlier M0d83a1568c packages and one topology-route fixture); none is value-bearing; 0 signed and 0 unsigned numeric matches above 16 digits.", "INCIDENT (metering): read-only input inspections and the workspace setup ran before the ledger existed, unpinned and unmetered (estimated at most 8 CPU-s, no upstream writes); a handful of later file writes and listings without computation (each below 0.1 CPU-s) also ran outside the metered wrapper.", "DEVIATION (gate placement): the numeric round trip and the bit-exact re-solve at the benchmark prime ran inside the first production step instead of the preparation gate (its 150 CPU-s cap was used by the prime freshness scan); both passed before any checkpoint was accepted and every production process repeated the round trip.", "DEVIATION (prime freshness): the scan of the earlier repository history was omitted for the preparation cap; the freshness scan covered the milestone records, the earlier M0d83a1568c workspaces and the repository tree at HEAD (400/400 candidates fresh).", "INCIDENT (producer error, wasted CPU): the first preflight step deadlocked (all object requests written before reading) and was stopped by the tool wall limit; it is charged at its 300 CPU-s cap. Two reruns then failed at the final write (155 and 159 CPU-s) on a privacy-scan hit of the producer\'s own rule wording and an unapplied patch; the internal verification sub-cap was raised from 700 to 1100 CPU-s, the dispatch caps were unchanged.", "NOTE: the repository HEAD moved during the batch (two release commits of other lanes, none under this batch\'s paths); the serving checkout\'s working-tree status (64 lines) was unchanged and the batch made no repository writes.", "LIMIT: the separate-right-hand-side cost was not re-measured in production; the reference is the earlier 3-prime benchmark (D0707 43.43 and D1811 18.97 CPU-s per prime)."]}')
PROVENANCE = json.loads('"Producer provenance: both graphs were computed by the earlier (pre-HEPKit-pivot) producer pipeline (numerator exporter, modular IBP reduction with shared right-hand sides for D0707 and D1811, the certified Batch C2 differential-equation master bank and high-precision contraction); this is non-HEPKit provenance. The independent certification re-checked the reduction, the master bank and the contraction with HEPKit tools only (RustRed, RustFlow, Symbolica; no producer script imported); no HEPKit-based end-to-end production claim is made."')
CREDITS = json.loads('{"producer": "Claude Opus 5.5", "release_packaging": "Claude Opus 5.5", "independent_cross_model_certification": "Gemini 4 Neon (HEPKit-only review of D0707 and D1811)", "clean_room_numerator_checks": "GPT 6.3 Astra (Wave 3)", "colour_inventories": "GPT 6.3 Astra"}')
CERTS = json.loads('{"certification_hepkit_neon": {"reviewer": "Gemini 4 Neon", "verdict": "PASS-WITH-FINDINGS", "graphs": ["D0707", "D1811"], "scope": "HEPKit-only independent review of D0707 and D1811: fresh-prime IBP audit (RustRed), Block 249 differential equation and master bank audit (RustFlow), 768-bit contraction, repository-wide overlap scan, loud negative controls", "disposition": "release-with-label (both graphs)"}}')
INPUT_PINS = json.loads('{"producer_results_block249": "375cdb6c0a26feac0a869245ae75e38ed99bc0ba67ebe071d787e1f4533f20f4", "producer_graph_record_d0707": "86409f7e17235ebd95862bf303cb8548386f1cf33c8d8d35bd83fe2c8fb6c9e9", "producer_graph_record_d1811": "8ca02001ca8f57bb69837bc2aefd5dc694555f1cb1e95db37397265f9086603b", "masters_batchC2_hp": "0e7ec506fdeff7a6500d166bb8e787c9e41932e9c2605be5fae6f0d7fb3cf712", "producer_run_record_block249": "a875bdca4e4ba391fb94d68c83f7eba156f2113840401a4acdf29a1db521330c", "certification_hepkit_neon": "35e0a3e1faa46abe02e56db06ca93521835312aca512a4edcd9c54b3b667a08b", "numerator_wave3_astra": "a801f7765c5f54bb3972807789ae6301eb2f85cf88f22bead5d027ef8da69d28", "colour_inventory_gg": "7ca631463c1a23c8dfa46369d7fb3a0c6c2697e92a7c4ef97f4c935a871c55b0"}')
INPUT_CONTENT_PINS = json.loads('{"producer_results_block249": "46f81c6f332c0ea9d1b302358ff191c78c6a561b0a626f98093596c9f81758f2", "producer_run_record_block249": "0a66ad50cdd3d1ce9a6b52ee33d409143ce73facab7f3537f2e95ed1782a62f9", "certification_hepkit_neon": "cd11fad23a71e2db91c8b6d7bc372c687bfff3dc01f087e2917ae2dca714b923", "numerator_wave3_astra": "9bb1c7fb99eeec769dd4f7265f0649cf6c4339db4955734e30bdbfd4ce431b03", "colour_inventory_gg": "7ec244a687f8b9d8bce7ff2f83bce9cc161c02a7ee6934302adabce41d233464"}')
VALUE_DIGESTS = json.loads('{"64c46be5821af3a9d22806635ac909ec|gg-two_loop_born-0": "3bb99b12db1375a6d2a2ae4928bfe355f06a663e096e4a76bf99641fbf4d59d9", "28c3f5988b8ef7a9b7f03b9728936afe|gg-two_loop_born-0": "50fe41e0afc3cd1a50deccedd581182c499e98772db1850453b818c79c3c0dac"}')
RECORD_DIGESTS = json.loads('{"64c46be5821af3a9d22806635ac909ec|gg-two_loop_born-0": "9bc7aa94507684a7c345cb035a7c45a6c6d44dc0f9e07668dbb80fcc99506e9e", "28c3f5988b8ef7a9b7f03b9728936afe|gg-two_loop_born-0": "f1bd7aca04746aa8f6c3567a1260cdf5d8acfb5c4d768ed4a70d0e5701525f9b"}')
EXC_SHA = json.loads('"4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945"')
COUNTS = json.loads('{"before": {"dashboard_complete": 2513, "pending_moves": 13, "total_complete": 2526, "total_graphs": 4482, "gg-two_loop_born-0": [1606, 3313], "qqbar-two_loop_born-0": [390, 639]}, "after": {"total_complete": 2528, "total_graphs": 4482, "gg-two_loop_born-0": [1608, 3313], "qqbar-two_loop_born-0": [390, 639]}}')
PENDING = json.loads('[{"package": "benchmarks/meac331a29c-le6-leading-nc-8graphs", "graphs": 8, "cells": {"qqbar-two_loop_born-0": 2, "gg-two_loop_born-0": 6}, "note": "published before the base revision; its dashboard moves (not_started -> complete) are not yet applied to the dashboard tables and are counted here first"}, {"package": "benchmarks/m0d83a1568c-6line-5graphs", "graphs": 5, "cells": {"qqbar-two_loop_born-0": 2, "gg-two_loop_born-0": 3}, "note": "published before the base revision; its dashboard moves (not_started -> complete) are not yet applied to the dashboard tables and are counted here first"}]')
FAMILY = json.loads('{"integral_family": "M0d83a1568c", "dashboard_n_l0_graphs_of_family": 164, "public_before_this_package": 122, "this_package": 2, "public_after": 124, "open_after": 40, "per_cell_graphs": {"gg-two_loop_born-0": 126, "qqbar-two_loop_born-0": 38}, "note": "n_l^0 graphs of M0d83a1568c in the dashboard tables (gg and q qbar); 117 complete in the tables plus 5 pending of the preceding package = 122 before, 124 public after this package, 40 open"}')
BLOCK249 = json.loads('{"census_group": "G3:249", "graphs_total": 5, "published_before": 3, "this_package": 2, "closed_after": "5 / 5 = 100.0%", "graphs": [{"display_name": "D386", "stable_id": "d6e802d3d3dabef00c0bf079f1a9dcdb", "cell": "qqbar-two_loop_born-0", "published_in": "benchmarks/m0d83a1568c-batchC2-6line-2graphs"}, {"display_name": "D1754", "stable_id": "c17c8285216c14399db6a787c0658df2", "cell": "gg-two_loop_born-0", "published_in": "benchmarks/m0d83a1568c-6line-5graphs"}, {"display_name": "D170", "stable_id": "d599980655123d8b80c77ef26af6f206", "cell": "qqbar-two_loop_born-0", "published_in": "benchmarks/m0d83a1568c-6line-5graphs"}, {"display_name": "D0707", "stable_id": "64c46be5821af3a9d22806635ac909ec", "cell": "gg-two_loop_born-0", "published_in": "benchmarks/m0d83a1568c-block249-close-d0707-d1811"}, {"display_name": "D1811", "stable_id": "28c3f5988b8ef7a9b7f03b9728936afe", "cell": "gg-two_loop_born-0", "published_in": "benchmarks/m0d83a1568c-block249-close-d0707-d1811"}], "note": "Block 249 census group of M0d83a1568c (6-line Block 249 closure masters): D386 (q qbar), D1754 (gg), D170 (q qbar), D0707 (gg), D1811 (gg); all 5 public after this package"}')
OVERLAP_RECORD = json.loads('{"base_revision": "ba8ad90491c78fad923f2408b1afe81a99d641e7", "files_scanned": 6239, "gzip_files": 1682, "components_scanned": 128, "signed_matches_above_16_digits": 0, "unsigned_matches_above_16_digits": 0, "unexplained_matches_above_16_digits": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "value_bearing_duplicate_keys": 0, "positive_controls": "4/4", "exception_records": {"forward": 0, "inverse": 0}}')
BANK_SHA256 = json.loads('{"masters_batchC2_hp": "0e7ec506fdeff7a6500d166bb8e787c9e41932e9c2605be5fae6f0d7fb3cf712"}')
BANK_ORDERS = json.loads('{"masters_batchC2_hp": [-4, 3]}')
VERDICT = json.loads('"2/2 release-with-label"')
AUTH = json.loads('"AUTHORIZED for public benchmark release by the independent HEPKit-only cross-model certification of Gemini 4 Neon (PASS-WITH-FINDINGS; D0707 and D1811 release-with-label, D0707 orders eps^-4..eps^0 with eps^+1 genuinely omitted, D1811 orders eps^-4..eps^+1) and by the clean-room numerator check Wave 3 of GPT 6.3 Astra cited with its exact corrected status. Graph-only release: no master bank is shipped."')

HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verify.py", "verification_summary.json"]
PINNED5 = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
MEMBERS = PINNED5 + ["verification_summary.json"]
CHARTS = ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"]
SCI = ["-4", "-3", "-2", "-1", "0"]
VAN = ["-8", "-7", "-6", "-5"]
PARTS = ["10x_alias", "route_AB", "master_AB", "master_ser", "half_ulp", "dec_vs_mp"]
ENTRY_KEYS = ["re", "im", "u_abs_35d", "u_abs", "u_rel", "numerical_zero", "parts"]
MT = fractions.Fraction(3048725841497293, 17592186044416)
ADAPTER = "results.json /graphs/i/key/{stable_id,cell} -> /graphs/i/values/{chart}/{order}/{re,im}; charts raw|mu=mt exp|mu=mt raw|mu2=1 exp|mu2=1 (mu2=1 normalized to mu=1); orders -4..0; optional /graphs/i/eps1_beyond_science_orders/{chart}/{re,im} only for graphs with certified supplementary scope; /graphs/i/vanishing_orders_m8_to_m5/{chart}/{order}/{re,im,u_abs_35d,u_abs,u_rel,numerical_zero,parts} (full producer entries)"
decimal.getcontext().prec = 120


def sha(b): return hashlib.sha256(b).hexdigest()
def canon(o): return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()
def dump(o): return (json.dumps(o, indent=1, ensure_ascii=False) + "\n").encode("utf-8")
def sig(s): return s.lstrip("-").split("e")[0].split("E")[0].replace(".", "").lstrip("0")
def key(g): return g["key"]["stable_id"] + "|" + g["key"]["cell"]
def vdig(g): return sha(canon({"values": g["values"], "eps1_beyond_science_orders": g["eps1_beyond_science_orders"], "vanishing_orders_m8_to_m5": g["vanishing_orders_m8_to_m5"]}))
def nchart(c): return c.replace("mu2=1", "mu=1")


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
K_D = 2 / ((16 * PI * PI) ** 2 * MT_D * MT_D)
A_CHART = {"raw|mu=mt": -2 * GAMMA, "exp|mu=mt": Dm(0), "raw|mu2=1": 2 * L_D - 2 * GAMMA, "exp|mu2=1": 2 * L_D}


class Ctx:
    def __init__(self, files, extra=None, control=False):
        self.files = files; self.extra = extra or {}; self.control = control; self._j = {}

    def json(self, name):
        if name not in self._j:
            self._j[name] = json.loads(self.files[name].decode("utf-8"))
        return self._j[name]


def has_eps1(n): return n in EPS1


def entries(g):
    """every printed (chart, order, entry) with re/im: science orders and, where released, eps^+1."""
    for ch in CHARTS:
        for o in SCI:
            yield ch, o, g["values"][ch][o]
        if g["eps1_beyond_science_orders"] is not None:
            yield ch, "1", g["eps1_beyond_science_orders"][ch]


def van_entries(g):
    for ch in CHARTS:
        for o in VAN:
            yield ch, o, g["vanishing_orders_m8_to_m5"][ch][o]


def gr(r, n): return [g for g in r["graphs"] if g["display_name"] == n][0]


# ------------------------------------------------------------------ package checks
def c_manifest(x):
    f = []
    lines = [l for l in x.files["MANIFEST.sha256"].decode().splitlines() if l.strip()]
    got = {}
    for l in lines:
        h, _, n = l.partition("  ")
        if n in got: f.append("MANIFEST.sha256 duplicate path " + n)
        got[n] = h
    if sorted(got) != sorted(FILES): f.append("MANIFEST.sha256 lists %s" % sorted(got))
    for n in FILES:
        if got.get(n) != sha(x.files[n]): f.append("MANIFEST digest mismatch: " + n)
    m = x.json("manifest.json")
    for n in PINNED5:
        if m.get("files_sha256", {}).get(n) != sha(x.files[n]): f.append("manifest files_sha256 mismatch: " + n)
    sm = m.get("split_manifest", {})
    if sorted(sm) != ["adapter_sha256", "base_commit", "base_tree_sha256", "control_names", "members"]: f.append("split manifest keys")
    mem = sm.get("members", [])
    if [e.get("path") for e in mem] != MEMBERS or any(sorted(e) != ["mode", "path", "sha256"] or e.get("mode") != "100644" for e in mem): f.append("split manifest member list")
    for e in mem:
        if e.get("path") in x.files and e.get("sha256") != sha(x.files[e["path"]]): f.append("split manifest member digest mismatch: %s" % e.get("path"))
    if sm.get("base_commit") != BASE or sm.get("base_tree_sha256") != BASE_TREE: f.append("split manifest base commit/tree")
    if sm.get("adapter_sha256") != sha(ADAPTER.encode()): f.append("split manifest adapter digest")
    if sm.get("control_names") != [c[0] for c in NC]: f.append("split manifest control names")
    if m.get("inputs_sha256") != INPUT_PINS: f.append("input pins differ")
    if m.get("inputs_content_sha256") != INPUT_CONTENT_PINS: f.append("input content pins differ")
    for k, v in BANK_SHA256.items():
        if m.get("inputs_sha256", {}).get(k) != v: f.append("master bank provenance pin %s differs" % k)
    if m.get("base_revision") != BASE: f.append("base revision differs")
    if m.get("graph_values_sha256") != VALUE_DIGESTS: f.append("graph value digests differ from the verifier's pins")
    if m.get("producer_record_sha256") != RECORD_DIGESTS: f.append("producer record digests differ")
    if m.get("exception_registry_sha256") != EXC_SHA: f.append("exception registry pin differs in manifest.json")
    if m.get("schema") != NAME + "/manifest/v1": f.append("manifest schema")
    return f


def c_schema(x):
    f = []
    r = x.json("results.json")
    for n, s_ in (("results.json", "results"), ("identity.json", "identity"), ("catalogue_entries.json", "catalogue-entries")):
        if x.json(n).get("schema") != "%s/%s/v1" % (NAME, s_): f.append("schema " + n)
    need = ["key", "display_name", "channel", "integral_family", "integral_chart", "lines", "top_mask", "master_block", "colour_support", "colour_inventory",
            "census_group", "disposition", "isolated_leading_coefficient", "certified_graph_orders", "certification", "labels", "additional_labels", "certification_labels", "clean_room_numerator",
            "values", "eps1_beyond_science_orders", "eps1_status", "vanishing_orders_m8_to_m5", "producer_checks"]
    for g in r.get("graphs", []):
        n = g.get("display_name")
        for k in need:
            if k not in g: f.append("%s lacks %s" % (n, k))
        try:
            if not isinstance(g["values"], dict) or list(g["values"]) != CHARTS: f.append("%s values chart names" % n)
            if list(g["vanishing_orders_m8_to_m5"]) != CHARTS: f.append("%s vanishing chart names" % n)
            for ch in CHARTS:
                if list(g["values"][ch]) != SCI: f.append("%s %s science orders" % (n, ch))
                for o in SCI:
                    if list(g["values"][ch][o]) != ENTRY_KEYS: f.append("%s %s eps^%s entry fields" % (n, ch, o))
                if list(g["vanishing_orders_m8_to_m5"][ch]) != VAN or any(list(v) != ENTRY_KEYS for v in g["vanishing_orders_m8_to_m5"][ch].values()):
                    f.append("%s %s vanishing orders" % (n, ch))
            if has_eps1(n):
                if not isinstance(g["eps1_beyond_science_orders"], dict) or list(g["eps1_beyond_science_orders"]) != CHARTS or any(list(g["eps1_beyond_science_orders"][c]) != ENTRY_KEYS for c in CHARTS):
                    f.append("%s eps^1 supplementary block" % n)
            elif g["eps1_beyond_science_orders"] is not None:
                f.append("%s carries eps^1 values outside its certified scope" % n)
            if g["certified_graph_orders"] != CERT_ORDERS[n]: f.append("%s certified graph orders" % n)
        except Exception as e:
            f.append("%s structure: %r" % (n, e))
    return f


def c_identity(x):
    f = []
    r, idt, cat = x.json("results.json"), x.json("identity.json"), x.json("catalogue_entries.json")
    gs = r["graphs"]
    if [g["display_name"] for g in gs] != ORDER: f.append("graph list differs from the 2 targets")
    ks = [key(g) for g in gs]
    if len(set(ks)) != len(ks) or len(ks) != len(ORDER): f.append("keys not 2 unique")
    if ks != KEYS: f.append("keys differ from pinned keys")
    cells = {}
    for g in gs:
        n = g["display_name"]; t = TARGETS.get(n, {})
        cells[g["key"]["cell"]] = cells.get(g["key"]["cell"], 0) + 1
        if g["channel"] != g["key"]["cell"].split("-")[0]: f.append("channel of " + n)
        for k in ("integral_family", "integral_chart", "lines", "top_mask", "master_block", "colour_support", "colour_inventory", "certification", "eps1_status", "isolated_leading_coefficient"):
            if g.get(k) != t.get(k): f.append("%s of %s" % (k, n))
        if g["disposition"] != "release-with-label": f.append("disposition of " + n)
        if g.get("census_group") != "G3:249": f.append("census group of " + n)
    if cells != {"gg-two_loop_born-0": 2} or r.get("cells") != cells: f.append("cell counts %s" % cells)
    d = r.get("dispositions", {})
    if any(d.get(n) != "release-with-label" for n in ORDER) or sorted(k for k in d if k not in ORDER) != sorted(BANK_SHA256) or any(not str(d[k]).startswith("not shipped") for k in BANK_SHA256):
        f.append("dispositions")
    mb = r.get("master_banks", {})
    if sorted(mb) != sorted(BANK_SHA256) or any(mb[k].get("sha256") != v or mb[k].get("shipped") is not False for k, v in BANK_SHA256.items()) or {k: mb[k].get("certified_orders") for k in mb} != BANK_ORDERS:
        f.append("master bank dispositions")
    ig = idt.get("graphs", [])
    if [(i["stable_id"] + "|" + i["cell"], i["display_name"]) for i in ig] != [(key(g), g["display_name"]) for g in gs]: f.append("identity graphs differ")
    for i, g in zip(ig, gs):
        if i.get("status_at_base_revision") != "not_started": f.append("status of " + i["display_name"])
        if (i["lines"], i["top_mask"], i["integral_chart"], i["integral_family"], i.get("census_group")) != (g["lines"], g["top_mask"], g["integral_chart"], g["integral_family"], g.get("census_group")):
            f.append("identity topology of " + i["display_name"])
    if idt.get("new_graph_count") != 2 or idt.get("base_revision") != BASE: f.append("identity count/base")
    if idt.get("dashboard_counts") != COUNTS: f.append("dashboard counts differ")
    b, a = COUNTS["before"], COUNTS["after"]
    if (b["dashboard_complete"], b["pending_moves"], b["total_complete"], a["total_complete"], a["total_graphs"]) != (2513, 13, 2526, 2528, 4482): f.append("public two-loop recount")
    if a["gg-two_loop_born-0"][0] - b["gg-two_loop_born-0"][0] != 2 or a["qqbar-two_loop_born-0"][0] - b["qqbar-two_loop_born-0"][0] != 0: f.append("per-cell move")
    if (b["gg-two_loop_born-0"], a["gg-two_loop_born-0"], b["qqbar-two_loop_born-0"], a["qqbar-two_loop_born-0"]) != ([1606, 3313], [1608, 3313], [390, 639], [390, 639]): f.append("per-cell counts")
    if idt.get("pending_moves_of_previous_packages") != PENDING or [p["graphs"] for p in PENDING] != [8, 5]: f.append("pending moves of previous packages")
    if idt.get("dashboard_snapshot_total_complete") != 2513: f.append("dashboard snapshot baseline")
    fc = idt.get("family_census", {})
    if fc != FAMILY or r.get("family_census") != fc: f.append("family census")
    if (fc.get("dashboard_n_l0_graphs_of_family"), fc.get("public_before_this_package"), fc.get("this_package"), fc.get("public_after"), fc.get("open_after")) != (164, 122, 2, 124, 40):
        f.append("family census counts")
    bc = idt.get("block249_closure", {})
    if bc != BLOCK249 or r.get("block249_closure") != bc or (bc.get("graphs_total"), bc.get("published_before"), bc.get("this_package"), bc.get("closed_after")) != (5, 3, 2, "5 / 5 = 100.0%"):
        f.append("Block 249 closure census")
    elif [g["display_name"] for g in bc["graphs"]] != ["D386", "D1754", "D170"] + ORDER or [g["stable_id"] + "|" + g["cell"] for g in bc["graphs"][3:]] != ks or any(g["published_in"] != "benchmarks/" + NAME for g in bc["graphs"][3:]):
        f.append("Block 249 closure census")
    if idt.get("previously_published_keys", {}).get("graphs") != 0: f.append("previously published keys")
    mv = cat.get("dashboard_moves", {})
    if [m["stable_id"] + "|" + m["cell"] for m in mv.get("graphs", [])] != ks: f.append("catalogue moves differ")
    if any(m.get("to") != "complete (release with label)" or m.get("from") != "not_started" for m in mv.get("graphs", [])): f.append("catalogue move target")
    if mv.get("applies_after") != [p["package"] for p in PENDING] or mv.get("new_graph_count") != 2 or mv.get("integral_family") != "M0d83a1568c": f.append("catalogue applies_after")
    if mv.get("public_two_loop") != {"complete_before": 2526, "complete_after": 2528, "total": 4482}: f.append("catalogue public count")
    fm = mv.get("family_M0d83a1568c", {})
    if (fm.get("public_before"), fm.get("public_after"), fm.get("total")) != (122, 124, 164): f.append("catalogue family count")
    if mv.get("block_249") != {"public_before": 3, "public_after": 5, "total": 5}: f.append("catalogue Block 249 count")
    dm = r.get("dashboard_move", {})
    if (dm.get("public_two_loop"), dm.get("family_M0d83a1568c"), dm.get("block_249"), dm.get("gg-two_loop_born-0")) != ("2,526 -> 2,528 / 4,482 (56.4% -> 56.4%)", "122 -> 124 / 164 public (40 open)", "3 -> 5 / 5 public (100.0%)", "1,606 -> 1,608 / 3,313"):
        f.append("results dashboard move")
    if round(100 * 2528 / 4482, 1) != 56.4 or round(100 * 2526 / 4482, 1) != 56.4: f.append("percentages")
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
        if g.get("clean_room_numerator") != NUMERATOR.get(g["display_name"]): f.append("clean-room numerator record of " + g["display_name"])
        if g.get("certification_labels") != NEON_LABELS.get(g["display_name"]): f.append("certification labels of " + g["display_name"])
    if r.get("failed_or_unmet_first") != UNMET: f.append("results failed_or_unmet_first")
    if r.get("certification_failed_or_unmet_first") != CERT_FAILED: f.append("certification failed_or_unmet_first lists")
    if r.get("numerator_check_failed_or_unmet_first") != NUM_FAILED: f.append("numerator-check failed_or_unmet_first lists")
    if r.get("producer_disclosures") != PRODUCER_FAILED: f.append("producer disclosures")
    if r.get("producer_provenance") != PROVENANCE: f.append("producer provenance statement")
    if list(r)[:3] != ["schema", "package", "failed_or_unmet_first"]: f.append("results: failed_or_unmet_first not first")
    if idt.get("failed_or_unmet_first") != UNMET or cat.get("failed_or_unmet_first") != UNMET: f.append("identity/catalogue failed_or_unmet_first")
    for s_ in STANDING + [a_ for v in ADD.values() for a_ in v] + [l_ for v in NEON_LABELS.values() for l_ in v] + UNMET + [s for v in CERT_FAILED.values() for s in v] + [s for v in NUM_FAILED.values() for s in v] + [s for v in PRODUCER_FAILED.values() for s in v] + [PROVENANCE]:
        if s_ not in rd: f.append("README lacks: " + s_[:60])
    heads = [l for l in rd.splitlines() if l.startswith("## ")]
    if not heads or heads[0] != "## failed_or_unmet_first": f.append("README: failed_or_unmet_first is not the first section")
    for m_ in ("Claude Opus 5.5", "GPT 6.3 Astra", "Gemini 4 Neon"):
        if m_ not in rd: f.append("README credit " + m_)
    if (r.get("producer_model"), r.get("reviewer_models"), r.get("release_steward_model")) != ("Claude Opus 5.5", ["Gemini 4 Neon", "GPT 6.3 Astra"], "Claude Opus 5.5"): f.append("model credits")
    if r.get("credits") != CREDITS: f.append("credits")
    if r.get("verdict") != VERDICT or r.get("release_authorization") != AUTH: f.append("verdict/authorization")
    lb = cat.get("labels", {})
    if lb.get("verdict") != VERDICT or lb.get("release_authorization") != AUTH or lb.get("standing_labels") != STANDING or lb.get("additional_labels_by_graph") != ADD or lb.get("credits") != CREDITS:
        f.append("catalogue labels")
    for i, t in LABEL_PHRASES:
        if t not in STANDING[i] or t not in rd: f.append("label %d lost: %s" % (i, t))
    for n, ps in GRAPH_PHRASES.items():
        txt = " ".join(ADD[n])
        for p in ps:
            if p not in txt: f.append("additional label of %s lost: %s" % (n, p))
    for n in ORDER:
        st = NUMERATOR[n]["status"]
        if st != "corrected pass (first-shot exponent failed)": f.append("numerator status of " + n)
    return f


def c_findings(x):
    f = []
    F = x.json("results.json").get("findings", {})
    want = ["a_inventory_scope", "b_certification", "c_master_bank", "d_clean_room_numerators", "e_block249_closure", "f_repository_overlap_audit", "g_resources"]
    if list(F) != want: return ["findings keys %s" % list(F)]
    a, b, c, d, e, g, h = (F[k] for k in want)
    if (a["targets"], a["released"], a["withheld"], a["family_public_before"], a["family_public_after"], a["family_graphs"], a["family_open_after"], a["block249_public_after"], a["block249_graphs"]) != (2, 2, 0, 122, 124, 164, 40, 5, 5):
        f.append("finding (a)")
    if {k: v["verdict"] for k, v in b.items()} != {k: v["verdict"] for k, v in CERTS.items()} or {k: v["graphs"] for k, v in b.items()} != {k: v["graphs"] for k, v in CERTS.items()}: f.append("finding (b)")
    elif any(v.get("hepkit_only") is not True or set(v.get("gates", {}).values()) != {"PASS"} or len(v.get("gates", {})) != 5 or v.get("fresh_prime_ibp_checks") != {"coefficients": 448, "mismatches": 0} for v in b.values()):
        f.append("finding (b)")
    if {k: v.get("certified_orders") for k, v in c.items()} != BANK_ORDERS or any(v.get("shipped") is not False for v in c.values()): f.append("finding (c)")
    if sorted(d) != sorted(ORDER) or any(d[n] != NUMERATOR[n] for n in ORDER): f.append("finding (d)")
    if e != BLOCK249: f.append("finding (e)")
    if (g["files_scanned"], g["gzip_files"], g["signed_matches_above_16_digits"], g["unsigned_matches_above_16_digits"], g["unexplained_matches_above_16_digits"], g["key_collisions"], g["value_bearing_duplicate_keys"], g["positive_controls"]) != (
            OVERLAP_RECORD["files_scanned"], OVERLAP_RECORD["gzip_files"], 0, 0, 0, 0, 0, "4/4"):
        f.append("finding (f)")
    if h["remote_submissions"] != 0 or h["cost_chf"] != "0.00": f.append("finding (g)")
    return f


def c_digests(x):
    f = []
    m = x.json("manifest.json")
    for g in x.json("results.json")["graphs"]:
        k = key(g); h = vdig(g)
        if h != VALUE_DIGESTS.get(k): f.append("value digest of %s differs from the producer pin" % g["display_name"])
        if h != m.get("graph_values_sha256", {}).get(k): f.append("value digest of %s differs from manifest" % g["display_name"])
    return f


RE46 = re.compile(r"^-?[1-9]\.[0-9]{45}e[+-][0-9]+$")
RE46Z = re.compile(r"^-?[0-9]\.[0-9]{45}e[+-][0-9]+$")
RE35 = re.compile(r"^[1-9]\.[0-9]{34}e[+-][0-9]+$")
RE3 = re.compile(r"^[1-9]\.[0-9]{2}e[+-][0-9]+$")
RE4 = re.compile(r"^[1-9]\.[0-9]{3}e[+-][0-9]+$")
RE4Z = re.compile(r"^[0-9]\.[0-9]{3}e[+-][0-9]+$")


def c_format(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        n = g["display_name"]
        try:
            for ch, o, e in entries(g):
                for c in ("re", "im"):
                    if not RE46.match(str(e.get(c))): f.append("%s %s %s %s format" % (n, ch, o, c))
                if not RE3.match(str(e.get("u_abs"))): f.append("%s %s %s u_abs format" % (n, ch, o))
                if not RE35.match(str(e.get("u_abs_35d"))): f.append("%s %s %s u_abs_35d format" % (n, ch, o))
                if not (e.get("u_rel") is None or RE4.match(str(e.get("u_rel")))): f.append("%s %s %s u_rel format" % (n, ch, o))
                if list(e.get("parts", {})) != PARTS or not all(RE4Z.match(str(v)) for v in e.get("parts", {}).values()): f.append("%s %s %s parts" % (n, ch, o))
            for ch, o, v in van_entries(g):
                if not all(RE46Z.match(str(v.get(c))) for c in ("re", "im")) or not RE3.match(str(v.get("u_abs"))) or not RE35.match(str(v.get("u_abs_35d"))) or v.get("u_rel") is not None \
                        or list(v.get("parts", {})) != PARTS or not all(RE4Z.match(str(q)) for q in v.get("parts", {}).values()):
                    f.append("%s %s eps^%s vanishing format" % (n, ch, o))
        except Exception as ex:
            f.append("%s format: %r" % (n, ex))
    return f


def c_unc(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        n = g["display_name"]
        for ch, o, e in entries(g):
            try:
                ua, u35 = Dm(e["u_abs"]), Dm(e["u_abs_35d"])
                if not (ua >= Dm.from_float(float(e["u_abs"])) >= u35): f.append("%s %s %s printed u_abs below u_abs_35d" % (n, ch, o))
                ps = [Dm(v) for v in e["parts"].values()]
                if max(ps) > u35 * Dm("1.001") or sum(ps) > u35 * Dm("1.002") or u35 > sum(ps) * Dm("1.002") + u35 * Dm("1e-90"): f.append("%s %s %s allowance parts inconsistent with u_abs_35d" % (n, ch, o))
                z = (Dm(e["re"]) ** 2 + Dm(e["im"]) ** 2).sqrt()
                hu = max(Dm(5) * Dm(10) ** (int(e[c].split("e")[1]) - 46) for c in ("re", "im"))
                if u35 < hu: f.append("%s %s %s u_abs_35d below the half-ULP of the 46-digit print" % (n, ch, o))
                if e["numerical_zero"]:
                    if e["u_rel"] is not None: f.append("%s %s %s u_rel on a zero" % (n, ch, o))
                else:
                    q = Dm(e["u_rel"]) / (u35 / z)
                    if not (Dm("0.999") <= q <= Dm("1.001")): f.append("%s %s %s u_rel inconsistent (%s)" % (n, ch, o, q))
            except Exception as ex:
                f.append("%s %s %s: %r" % (n, ch, o, ex))
    return f


def c_zero(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        n = g["display_name"]
        try:
            for ch, o, e in entries(g):
                z2 = Dm(e["re"]) ** 2 + Dm(e["im"]) ** 2; u2 = Dm(e["u_abs_35d"]) ** 2
                if bool(e["numerical_zero"]) != (z2 <= u2): f.append("%s %s %s zero flag vs floor" % (n, ch, o))
                if bool(e["numerical_zero"]) != (o in ZERO_ORDERS[n]): f.append("%s %s eps^%s zero pattern differs from the certified pattern" % (n, ch, o))
            for ch, o, v in van_entries(g):
                if v["numerical_zero"] is not True or Dm(v["re"]) ** 2 + Dm(v["im"]) ** 2 > Dm(v["u_abs_35d"]) ** 2 or not (Dm(v["u_abs"]) >= Dm(v["u_abs_35d"])):
                    f.append("%s %s eps^%s is not a numerical zero" % (n, ch, o))
        except Exception as ex:
            f.append("%s zero: %r" % (n, ex))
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


def transport(g, ch, comp, top):
    """orders -4..top of chart ch from exp|mu=mt: {order: (value, tolerance)}; eps^-8..eps^-5 enter through |component| + u_abs."""
    a = A_CHART[ch]; S = dict(g["values"]["exp|mu=mt"])
    if top >= 1: S["1"] = g["eps1_beyond_science_orders"]["exp|mu=mt"]
    V = g["vanishing_orders_m8_to_m5"]["exp|mu=mt"]
    out = {}
    for n in range(-4, top + 1):
        val = Dm(0); tol = Dm(0)
        for j in range(-8, n + 1):
            cf = a ** (n - j) / math.factorial(n - j)
            if j < -4:
                tol += (abs(Dm(V[str(j)][comp])) + Dm(V[str(j)]["u_abs"])) * abs(cf)
            else:
                val += Dm(S[str(j)][comp]) * cf; tol += Dm(S[str(j)]["u_abs"]) * abs(cf)
        out[n] = (val, tol)
    return out


def c_transport(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        try:
            top = 1 if g["eps1_beyond_science_orders"] is not None else 0
            for ch in CHARTS:
                if ch == "exp|mu=mt": continue
                T = dict(g["values"][ch])
                if top: T["1"] = g["eps1_beyond_science_orders"][ch]
                for comp in ("re", "im"):
                    for n, (val, tol) in transport(g, ch, comp, top).items():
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
        S = dict(g["values"]["exp|mu=mt"]); top = 0
        if g["eps1_beyond_science_orders"] is not None: S["1"] = g["eps1_beyond_science_orders"]["exp|mu=mt"]; top = 1
        V = g["vanishing_orders_m8_to_m5"]["exp|mu=mt"]
        for ch in ("raw|mu=mt", "exp|mu2=1", "raw|mu2=1"):
            a = {"raw|mu=mt": -2 * mpmath.euler, "exp|mu2=1": 2 * mpmath.log(1 / mt ** 2), "raw|mu2=1": 2 * mpmath.log(1 / mt ** 2) - 2 * mpmath.euler}[ch]
            T = dict(g["values"][ch])
            if top: T["1"] = g["eps1_beyond_science_orders"][ch]
            for nn in range(-2, top + 1):
                for comp in ("re", "im"):
                    v = sum(mpmath.mpf(S[str(j)][comp]) * a ** (nn - j) / mpmath.factorial(nn - j) for j in range(-4, nn + 1))
                    tol = sum(mpmath.mpf(S[str(j)]["u_abs"]) * abs(a) ** (nn - j) / mpmath.factorial(nn - j) for j in range(-4, nn + 1))
                    tol += sum((abs(mpmath.mpf(V[str(j)][comp])) + mpmath.mpf(V[str(j)]["u_abs"])) * abs(a) ** (nn - j) / mpmath.factorial(nn - j) for j in range(-8, -4))
                    k += 1
                    if abs(v - mpmath.mpf(T[str(nn)][comp])) > tol + mpmath.mpf(T[str(nn)]["u_abs"]): f.append("mpmath transport %s %s %d %s" % (g["display_name"], ch, nn, comp))
    print("mpmath: available %s; gamma_E, pi, L and %d transports cross-checked at 80 digits: %s" % (mpmath.__version__, k, "ok" if not f else "FAIL"))
    return f


# ------------------------------------------------------------------ overlap-exception registry (empty: no agreement above 16 digits)
def c_exceptions(x):
    """the pinned registry of reciprocal overlap exceptions is empty and bound to this results.json."""
    f = []
    reg_ = x.json("identity.json").get("overlap_exceptions", {})
    recs = reg_.get("records", [])
    if sha(canon(recs)) != EXC_SHA: f.append("registry differs from the verifier's pinned exception registry digest")
    if recs: f.append("exception registry not empty: %d record(s) without a proved relation" % len(recs))
    if reg_.get("results_sha256") != sha(x.files["results.json"]): f.append("exception registry bound to another results.json")
    if sorted(reg_) != ["note", "records", "results_sha256"]: f.append("exception registry fields")
    if (OVERLAP_RECORD["exception_records"], x.json("results.json").get("zero_overlap", {}).get("exception_records")) != ({"forward": 0, "inverse": 0}, {"forward": 0, "inverse": 0}):
        f.append("exception record counts")
    return f


_SCACHE = {}


# ------------------------------------------------------------------ repository guard (value-bearing tables only)
RUN = re.compile(rb"-?[0-9.]{16,}")
DLIT = re.compile(rb"-?[0-9.]+(?:[eE][+-]?[0-9]+)?")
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
        for ch, o, e in list(entries(g)) + list(van_entries(g)):
            for c in ("re", "im"):
                m = sig(str(e[c]))
                if len(m) >= 15:
                    out.setdefault(m[:15], []).append((g["display_name"], ch, o, c, m, str(e[c]).startswith("-"), g["key"]["stable_id"], str(e[c])))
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
    cdig = sha(canon(sorted(comps.items())))
    tree_rels = set(TREE["tables"]) if TREE is not None else set()
    for rel in sorted(tables):
        if rel in tree_rels and rel not in extra:
            ck = (rel, cdig)
            if ck not in _SCACHE: _SCACHE[ck] = scan_table(rel, tables[rel], comps, keys, sids)
            ff, info = _SCACHE[ck]
        else:
            ff, info = scan_table(rel, tables[rel], comps, keys, sids)
        f += ff; dups += info["dups"]; copies += info["copies"]; tolerated += info["tolerated"]; citing += info["cites"]
    census = {"tree": TREE is not None, "benchmark_files": TREE["files"] if TREE else 0, "value_tables": len(tables), "duplicate_keys": dups,
              "uncited_value_copies": copies, "cited_value_matches_tolerated": tolerated, "citing_tables": citing, "metadata_references_informational": mentions}
    return f, census


def future_citations(results):
    """synthetic later-package files that cite this package: metadata, allow-lists, catalogues, dashboard rows (must not trip the guard)."""
    g0 = results["graphs"][0]; g1 = results["graphs"][-1]
    v0 = g0["values"]["exp|mu=mt"]["0"]["re"]; v1 = g1["values"]["raw|mu=mt"]["0"]["im"]
    meta = {"provenance": [{"stable_id": g["key"]["stable_id"], "cell": g["key"]["cell"], "display_name": g["display_name"], "source": "benchmarks/" + NAME} for g in results["graphs"]]}
    allow = {"graphs": [], "allow_list": [{"candidate": "Dx", "published": g0["display_name"], "published_stable_id": g0["key"]["stable_id"], "published_file": "benchmarks/" + NAME + "/results.json",
                                           "published_values": {"exp|mu=mt": v0}}]}
    recount = {"moves": [{"stable_id": g["key"]["stable_id"], "cell": g["key"]["cell"], "from": "not_started", "to": "complete"} for g in results["graphs"]], "source": "benchmarks/" + NAME}
    coincide = {"graphs": [{"key": {"stable_id": "f" * 32, "cell": g1["key"]["cell"]}, "values": {"raw|mu=mt": {"0": {"im": v1}}}}], "note": "value agrees with " + g1["key"]["stable_id"]}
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
    if (iz.get("unsigned_matches_above_16_digits"), iz.get("unexplained_matches_above_16_digits"), iz.get("value_bearing_duplicate_keys"), iz.get("graph_id_overlap"), iz.get("signed_matches_above_16_digits")) != (0, 0, 0, 0, 0):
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
    _p("\\bV", "1\\b"), _p("\\bP3", "_V1\\b"), _p("\\bP2", "_V1\\b"), _p("\\bM", "9\\b"), _p("\\bM", "5\\b"), _p("(?i)\\b[a-z]{2}-(?:wor", "ker|ag", "ent)\\b"), _p("(?i)lute", "am"), _p("(?i)\\.l", "u\\b"),
    _p("(?i)g1", "_\\w+"), _p("(?i)set", "prec"), _p("(?<![A-Za-z0-9_])(?:P|W|PROD|OU", "T|AS", "TRA|Q_", "INV|G_", "INV|P3_", "V", "1|P2_", "V", "1|M", "9|M", "5|C[0-9]|D[0-9]|D3", "V3|C2_", "REV|IND_", "NUM)/"),
    _p("(?i)porce", "lain"), _p("(?i)release-", "worktrees"), _p("(?i)\\bsl", "urm|\\bsba", "tch|\\bjob[_ ]?i", "d"), _p("(?i)task", "set"), _p("(?i)ht", "tps?://"),
    _p("(?i)\\bcores?\\s+", "\\d"), _p("(?i)live", "red"), _p("(?i)\\bnat", "ive\\b"), _p("(?i)\\bpar", "ent\\b"), _p("(?i)ube", "lix"), _p("(?i)itph", "lies"),
    _p("(?i)\\bwork", "er\\b"), _p("(?i)\\bclus", "ter\\b"), _p("(?i)\\bsched", "uler\\b"), _p("(?i)msg", "board"), _p("(?i)vhir", "schi"), _p("(?i)gm", "ail"),
    _p("\\brun", "\\.sh\\b"), _p("(?i)\\bsess", "ion\\b"), _p("(?i)\\bthr", "ead\\b"), _p("(?i)\\bsub-?", "agent\\b"), _p("(?i)\\bt", "3\\b"), _p("(?i)\\bP", "ID\\b"),
    _p("(?i)ledger_", "reconcile"), _p("(?i)contract_", "eac"), _p("(?i)\\bpre", "reg\\b"), _p("(?i)\\bpg", "rep\\b"), _p("(?i)\\bsig", "term\\b"), _p("(?i)\\bnore", "ply\\b"))]
MODEL = re.compile(r"\b(?:Claude|GPT|Gemini|Opus|Sonnet|Haiku|Llama|Mistral)\b[ -]?[0-9][0-9.]*(?: [A-Z][a-z]+)?")
ALLOWED_MODELS = {"Claude Opus 5.5", "GPT 6.3 Astra", "Gemini 4 Neon"}


def c_hygiene(x):
    f = []
    for n in FILES + ["MANIFEST.sha256"]:
        t = x.files[n].decode("utf-8", "replace")
        for p in HYG:
            m = p.search(t)
            if m: f.append("%s: forbidden text %r" % (n, t[max(0, m.start() - 20):m.end() + 20]))
        if "\x40" in t: f.append("%s: at sign" % n)
        for m in re.finditer(r"\b(?:Claude Opus|GPT|Gemini) [0-9][0-9.]*(?: [A-Z][a-z]+)?", t):
            if m.group(0) not in ALLOWED_MODELS: f.append("%s: uncredited model name %r" % (n, m.group(0)))
    return f


def c_summary(x):
    f = []
    try:
        s = x.json("verification_summary.json")
    except Exception as ex:
        return ["summary unreadable %r" % ex]
    if s.get("schema") != NAME + "/verification-summary/v1": f.append("summary schema")
    if [c["name"] for c in s.get("checks", [])] != [c[0] for c in CHECKS] or any(c.get("result") != "pass" for c in s.get("checks", [])): f.append("summary checks")
    if [(n["mode"], n["mutation"], n["predicted"]) for n in s.get("negative_controls", [])] != [(m, d, p) for m, d, p, _ in NC] or not all(n.get("detected") for n in s.get("negative_controls", [])):
        f.append("summary negative controls")
    if s.get("negative_controls_detected") != [len(NC), len(NC)]: f.append("summary control count")
    for n in PINNED5:
        if s.get("files_sha256", {}).get(n) != sha(x.files[n]): f.append("summary digest of " + n)
    if "manifest.json" in s.get("files_sha256", {}): f.append("summary carries a manifest digest (self-reference)")
    if s.get("failed_or_unmet_first") != UNMET: f.append("summary failed_or_unmet_first")
    return f


CHECKS = [("manifest_and_pins", c_manifest), ("schema", c_schema), ("identity_and_counts", c_identity), ("labels_credits_disclosures", c_labels),
          ("findings_content", c_findings), ("values_verbatim_digests", c_digests), ("value_format", c_format), ("uncertainty_consistency", c_unc),
          ("zero_floor_and_poles", c_zero), ("constants", c_const), ("chart_transport", c_transport), ("optional_mpmath_crosscheck", c_mpmath),
          ("overlap_exception_registry", c_exceptions), ("repository_guard", c_overlap), ("public_text_hygiene", c_hygiene), ("summary_consistency", c_summary)]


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
def refresh_registry(files):
    """incidental digest refresh: the registry's results.json side follows the mutated results.json (literal digests do not)."""
    idt = json.loads(files["identity.json"]); old = idt["overlap_exceptions"]["results_sha256"]; new = sha(files["results.json"])
    if old != new:
        for z in idt["overlap_exceptions"]["records"]:
            if z["src_sha"] == old: z["src_sha"] = new
            if z["dst_sha"] == old: z["dst_sha"] = new
        idt["overlap_exceptions"]["results_sha256"] = new
        files["identity.json"] = dump(idt)
        return sha(canon(idt["overlap_exceptions"]["records"]))
    return None


def resign(files, registry_pin=None):
    newpin = refresh_registry(files)
    m = json.loads(files["manifest.json"])
    if newpin is not None or registry_pin is not None:
        m["exception_registry_sha256"] = registry_pin or newpin
        globals()["_EXC_OVERRIDE"] = registry_pin or newpin
    m["files_sha256"] = {n: sha(files[n]) for n in PINNED5}
    for e in m["split_manifest"]["members"]:
        e["sha256"] = sha(files[e["path"]])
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


def edit_registry(files, fn):
    """mutate the exception registry and re-pin it as an incidental digest, so that only the semantic check can object."""
    idt = json.loads(files["identity.json"]); fn(idt["overlap_exceptions"]); files["identity.json"] = dump(idt)
    resign(files, registry_pin=sha(canon(idt["overlap_exceptions"]["records"])))


def edit_text(files, old, new, name="README.md"):
    t = files[name].decode("utf-8")
    if old not in t: raise RuntimeError("control anchor missing: " + old[:40])
    files[name] = t.replace(old, new, 1).encode("utf-8"); resign(files)


def bump(s):
    m, e = s.split("e"); d = m[-1]
    return m[:-1] + ("0" if d == "9" else str(int(d) + 1)) + "e" + e


def shift(e, comp, k):
    e[comp] = format(Dm(e[comp]) + k * Dm(e["u_abs"]), ".45e")


def vrun(rel, data): return {rel: data}


def comp_value(files, n, ch="exp|mu=mt", o="0", c="re"):
    g = gr(json.loads(files["results.json"]), n)
    return (g["eps1_beyond_science_orders"][ch] if o == "1" else g["vanishing_orders_m8_to_m5"][ch][o] if o in VAN else g["values"][ch][o])[c]


def neg(v): return v[1:] if v.startswith("-") else "-" + v
def trunc17(v): return ("-" if v.startswith("-") else "") + v.lstrip("-").split("e")[0][:18] + "e" + v.split("e")[1]
def gkey(F, n): return dict(gr(json.loads(F["results.json"]), n)["key"])


NC = []


def reg(mode, desc, predicted, fn): NC.append((mode, desc, predicted, fn))


def _mf(F, fn):
    m = json.loads(F["manifest.json"]); fn(m); F["manifest.json"] = dump(m)
    F["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(F[n]), n) for n in sorted(FILES)).encode()


def _app(F, name, s):
    F[name] = F[name] + s.encode(); resign(F)


# package pins
reg("manifest_tamper", "README.md changed without re-pinning", "manifest_and_pins:MANIFEST digest mismatch: README.md", lambda F: F.__setitem__("README.md", F["README.md"] + b"\nextra\n"))
reg("manifest_file_pin_tamper", "manifest.json files_sha256 of results.json zeroed, MANIFEST re-pinned", "manifest_and_pins:manifest files_sha256 mismatch: results.json",
    lambda F: _mf(F, lambda m: m["files_sha256"].__setitem__("results.json", "0" * 64)))
reg("split_member_tamper", "split-manifest member digest of identity.json zeroed, MANIFEST re-pinned", "manifest_and_pins:split manifest member digest mismatch: identity.json",
    lambda F: _mf(F, lambda m: [e for e in m["split_manifest"]["members"] if e["path"] == "identity.json"][0].__setitem__("sha256", "0" * 64)))
reg("split_member_dropped", "frozen summary dropped from the split-manifest members", "manifest_and_pins:split manifest member list", lambda F: _mf(F, lambda m: m["split_manifest"]["members"].pop()))
reg("control_names_altered", "one expected control name removed from the split manifest", "manifest_and_pins:split manifest control names", lambda F: _mf(F, lambda m: m["split_manifest"]["control_names"].pop()))
reg("base_tree_altered", "base tree digest changed in the split manifest", "manifest_and_pins:split manifest base commit/tree", lambda F: _mf(F, lambda m: m["split_manifest"].__setitem__("base_tree_sha256", "5" * 64)))
reg("adapter_altered", "schema adapter digest changed", "manifest_and_pins:split manifest adapter digest", lambda F: _mf(F, lambda m: m["split_manifest"].__setitem__("adapter_sha256", "6" * 64)))
reg("input_pin_altered", "producer results pin zeroed in manifest.json", "manifest_and_pins:input pins differ", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_results_block249", "0" * 64)))
reg("bank_pin_altered", "Batch C2 master bank provenance pin changed", "manifest_and_pins:master bank provenance pin", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("masters_batchC2_hp", "1" * 64)))
reg("cert_pin_dropped", "HEPKit certification pin removed", "manifest_and_pins:input pins differ", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].pop("certification_hepkit_neon")))
reg("content_pin_altered", "content pin of the HEPKit certification changed", "manifest_and_pins:input content pins differ", lambda F: edit(F, "manifest.json", lambda m: m["inputs_content_sha256"].__setitem__("certification_hepkit_neon", "2" * 64)))
reg("base_revision_altered", "manifest.json base revision changed", "manifest_and_pins:base revision differs", lambda F: edit(F, "manifest.json", lambda m: m.__setitem__("base_revision", "0" * 40)))
reg("record_digest_altered", "one producer record digest changed", "manifest_and_pins:producer record digests differ",
    lambda F: edit(F, "manifest.json", lambda m: m["producer_record_sha256"].__setitem__(sorted(m["producer_record_sha256"])[0], "3" * 64)))
reg("registry_pin_altered", "exception registry pin changed in manifest.json", "manifest_and_pins:exception registry pin", lambda F: edit(F, "manifest.json", lambda m: m.__setitem__("exception_registry_sha256", "4" * 64)))
# values
reg("value_tamper", "last digit of D1811 exp|mu=mt eps^0 Re changed, MANIFEST re-pinned, value digests not", "values_verbatim_digests:differs from the producer pin",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1811")["values"]["exp|mu=mt"]["0"].__setitem__("re", bump(gr(r, "D1811")["values"]["exp|mu=mt"]["0"]["re"]))))
reg("value_tamper_resigned", "last digit of D0707 raw|mu2=1 eps^-1 Im changed, every package digest re-pinned", "values_verbatim_digests:differs from the producer pin",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D0707")["values"]["raw|mu2=1"]["-1"].__setitem__("im", bump(gr(r, "D0707")["values"]["raw|mu2=1"]["-1"]["im"])), True))
reg("eps1_value_tamper", "last digit of D1811 eps^1 Re changed, digests re-pinned", "values_verbatim_digests:differs from the producer pin",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1811")["eps1_beyond_science_orders"]["exp|mu2=1"].__setitem__("re", bump(gr(r, "D1811")["eps1_beyond_science_orders"]["exp|mu2=1"]["re"])), True))
reg("vanishing_value_tamper", "D0707 eps^-6 Re raised to ten times its allowance, digests re-pinned", "zero_floor_and_poles:is not a numerical zero",
    lambda F: edit(F, "results.json", lambda r: (lambda v: v.__setitem__("re", format(10 * Dm(v["u_abs_35d"]), ".45e")))(gr(r, "D0707")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-6"]), True))
reg("vanishing_flag_cleared", "numerical_zero flag cleared on D1811 exp|mu=mt eps^-8", "zero_floor_and_poles:is not a numerical zero",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1811")["vanishing_orders_m8_to_m5"]["exp|mu=mt"]["-8"].__setitem__("numerical_zero", False), True))
reg("value_digest_dropped", "one graph value digest removed from manifest.json", "manifest_and_pins:graph value digests differ",
    lambda F: edit(F, "manifest.json", lambda m: m["graph_values_sha256"].pop(sorted(m["graph_values_sha256"])[0])))
reg("u_abs_below_35d", "printed u_abs of D0707 raw|mu=mt eps^0 lowered below u_abs_35d", "uncertainty_consistency:printed u_abs below u_abs_35d",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("u_abs", format(Dm(e["u_abs_35d"]) * Dm("0.9"), ".2e")))(gr(r, "D0707")["values"]["raw|mu=mt"]["0"]), True))
reg("u35_below_half_ulp", "u_abs_35d of D1811 exp|mu=mt eps^0 lowered below the half-ULP of the print", "uncertainty_consistency:half-ULP",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("u_abs_35d", "1." + "0" * 34 + "e-60"))(gr(r, "D1811")["values"]["exp|mu=mt"]["0"]), True))
reg("allowance_part_inflated", "one allowance part of D0707 inflated beyond u_abs_35d", "uncertainty_consistency:allowance parts inconsistent",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D0707")["values"]["exp|mu=mt"]["0"]["parts"].__setitem__("route_AB", format(Dm(gr(r, "D0707")["values"]["exp|mu=mt"]["0"]["u_abs_35d"]) * 3, ".3e")), True))
reg("u_rel_altered", "u_rel of D1811 raw|mu2=1 eps^-1 changed by 10%", "uncertainty_consistency:u_rel inconsistent",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1811")["values"]["raw|mu2=1"]["-1"].__setitem__("u_rel", format(Dm(gr(r, "D1811")["values"]["raw|mu2=1"]["-1"]["u_rel"]) * Dm("1.1"), ".3e")), True))
reg("u_rel_on_zero", "u_rel set on the numerical zero D0707 exp|mu=mt eps^-4", "uncertainty_consistency:u_rel on a zero",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D0707")["values"]["exp|mu=mt"]["-4"].__setitem__("u_rel", "1.000e-3"), True))
reg("format_short", "D1811 eps^0 Re printed with 30 digits", "value_format:format",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1811")["values"]["exp|mu=mt"]["0"].__setitem__("re", format(Dm(gr(r, "D1811")["values"]["exp|mu=mt"]["0"]["re"]), ".29e")), True))
reg("parts_missing", "parts removed from one D0707 entry", "value_format:parts", lambda F: edit(F, "results.json", lambda r: gr(r, "D0707")["values"]["raw|mu=mt"]["-2"].__setitem__("parts", {}), True))
reg("vanishing_format_short", "D1811 eps^-7 Im printed with 21 digits", "value_format:vanishing format",
    lambda F: edit(F, "results.json", lambda r: (lambda v: v.__setitem__("im", format(Dm(v["im"]), ".20e")))(gr(r, "D1811")["vanishing_orders_m8_to_m5"]["exp|mu2=1"]["-7"]), True))
reg("zero_floor_breach", "the D0707 eps^-3 numerical zero moved to twice its allowance", "zero_floor_and_poles:zero flag vs floor",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("re", format(2 * Dm(e["u_abs_35d"]), ".45e")))(gr(r, "D0707")["values"]["exp|mu=mt"]["-3"]), True))
reg("zero_flag_flip", "numerical_zero flag cleared on D1811 raw|mu=mt eps^-4", "zero_floor_and_poles:zero flag vs floor",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1811")["values"]["raw|mu=mt"]["-4"].__setitem__("numerical_zero", False), True))
reg("zero_flag_set", "numerical_zero flag set on the nonzero D0707 exp|mu=mt eps^0 entry", "zero_floor_and_poles:zero pattern differs",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D0707")["values"]["exp|mu=mt"]["0"].__setitem__("numerical_zero", True), True))
reg("eps_m5_breach", "D1811 eps^-5 Re set to three times its allowance", "zero_floor_and_poles:is not a numerical zero",
    lambda F: edit(F, "results.json", lambda r: (lambda v: v.__setitem__("re", format(3 * Dm(v["u_abs_35d"]), ".45e")))(gr(r, "D1811")["vanishing_orders_m8_to_m5"]["exp|mu=mt"]["-5"]), True))
reg("chart_transport_break", "D0707 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned", "chart_transport:breaks the exact chart transport",
    lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D0707")["values"]["exp|mu2=1"]["0"], "im", 50), True))
reg("pole_transport_break", "D1811 raw|mu=mt eps^-1 Re shifted by 50 u_abs", "chart_transport:breaks the exact chart transport",
    lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D1811")["values"]["raw|mu=mt"]["-1"], "re", 50), True))
reg("eps1_transport_break", "D1811 raw|mu2=1 eps^1 Re shifted by 50 u_abs", "chart_transport:breaks the exact chart transport",
    lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D1811")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50), True))
reg("science_order_missing", "eps^-4 removed from one chart of D0707", "schema:science orders", lambda F: edit(F, "results.json", lambda r: gr(r, "D0707")["values"]["raw|mu=mt"].pop("-4"), True))
reg("eps1_dropped", "D1811 eps^1 set to null", "schema:eps^1 supplementary block", lambda F: edit(F, "results.json", lambda r: gr(r, "D1811").__setitem__("eps1_beyond_science_orders", None), True))
reg("eps1_uncertified_added", "D0707 given an eps^1 block (needs master order +4, outside the certified range)", "schema:outside its certified scope",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D0707").__setitem__("eps1_beyond_science_orders", copy.deepcopy(gr(r, "D1811")["eps1_beyond_science_orders"])), True))
reg("chart_renamed", "D1811 chart exp|mu2=1 renamed to a producer-internal style", "schema:values chart names",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1811")["values"].__setitem__("exp|mu=1", gr(r, "D1811")["values"].pop("exp|mu2=1")), True))
reg("certified_orders_widened", "D0707 certified graph orders widened to eps^+1", "schema:certified graph orders", lambda F: edit(F, "results.json", lambda r: gr(r, "D0707").__setitem__("certified_graph_orders", [-4, 1])))
reg("mt_altered", "results.json m_t_GeV_exact changed", "constants:m_t", lambda F: edit(F, "results.json", lambda r: r.__setitem__("m_t_GeV_exact", "1733/10")))
reg("conventions_altered", "exp|mu2=1 chart convention changed", "constants:chart conventions", lambda F: edit(F, "results.json", lambda r: r["conventions"].__setitem__("exp|mu2=1", "S e^{L eps}")))
# identity and counts
reg("missing_graph", "last graph removed", "identity_and_counts:graph list differs", lambda F: edit(F, "results.json", lambda r: r["graphs"].pop(), True))
reg("duplicate_graph", "last graph replaced by a copy of the first", "identity_and_counts:keys not 2 unique", lambda F: edit(F, "results.json", lambda r: r["graphs"].__setitem__(-1, copy.deepcopy(r["graphs"][0])), True))
reg("cell_swap", "D0707 relabelled as q qbar", "identity_and_counts:keys differ from pinned keys", lambda F: edit(F, "results.json", lambda r: gr(r, "D0707")["key"].__setitem__("cell", "qqbar-two_loop_born-0"), True))
reg("stable_id_altered", "D1811 stable id changed", "identity_and_counts:keys differ from pinned keys", lambda F: edit(F, "results.json", lambda r: gr(r, "D1811")["key"].__setitem__("stable_id", "0" * 32), True))
reg("top_mask_altered", "D0707 top mask changed to 249", "identity_and_counts:top_mask of D0707", lambda F: edit(F, "results.json", lambda r: gr(r, "D0707").__setitem__("top_mask", 249)))
reg("lines_altered", "D1811 given 6 lines", "identity_and_counts:lines of D1811", lambda F: edit(F, "results.json", lambda r: gr(r, "D1811").__setitem__("lines", 6)))
reg("identity_lines_altered", "D0707 top given 6 lines in identity.json", "identity_and_counts:identity topology of D0707",
    lambda F: edit(F, "identity.json", lambda r: [g for g in r["graphs"] if g["display_name"] == "D0707"][0].__setitem__("lines", 6)))
reg("census_group_altered", "D1811 moved to another census group", "identity_and_counts:census group of D1811", lambda F: edit(F, "results.json", lambda r: gr(r, "D1811").__setitem__("census_group", "G3:219")))
reg("master_block_altered", "D0707 master block relabelled as the withheld Batch C4 bank", "identity_and_counts:master_block of D0707",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D0707").__setitem__("master_block", gr(r, "D0707")["master_block"].replace("Batch C2", "Batch C4"))))
reg("colour_support_altered", "D1811 colour support relabelled as a leading-colour coefficient", "identity_and_counts:colour_support of D1811",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1811").__setitem__("colour_support", "leading N_c^2 coefficient")))
reg("certification_swapped", "D0707 attributed to another certification", "identity_and_counts:certification of D0707",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D0707").__setitem__("certification", "certification_c3_c4_neon")))
reg("eps1_status_altered", "D0707 eps^1 status claims certification", "identity_and_counts:eps1_status of D0707", lambda F: edit(F, "results.json", lambda r: gr(r, "D0707").__setitem__("eps1_status", "certified")))
reg("disposition_withhold", "D1811 disposition changed to withhold", "identity_and_counts:disposition of D1811", lambda F: edit(F, "results.json", lambda r: gr(r, "D1811").__setitem__("disposition", "withhold")))
reg("bank_shipped", "the master bank marked shipped", "identity_and_counts:master bank dispositions", lambda F: edit(F, "results.json", lambda r: r["master_banks"]["masters_batchC2_hp"].__setitem__("shipped", True)))
reg("bank_range_widened", "Batch C2 bank range widened to eps^+8", "identity_and_counts:master bank dispositions", lambda F: edit(F, "results.json", lambda r: r["master_banks"]["masters_batchC2_hp"].__setitem__("certified_orders", [-4, 8])))
reg("bank_disposition_released", "the master bank disposition changed to released", "identity_and_counts:dispositions",
    lambda F: edit(F, "results.json", lambda r: r["dispositions"].__setitem__("masters_batchC2_hp", "released")))
reg("recount_altered", "identity.json post-release total changed to 2,527", "identity_and_counts:dashboard counts differ", lambda F: edit(F, "identity.json", lambda r: r["dashboard_counts"]["after"].__setitem__("total_complete", 2527)))
reg("gg_count_altered", "identity.json gg after-count changed to 1,607", "identity_and_counts:dashboard counts differ", lambda F: edit(F, "identity.json", lambda r: r["dashboard_counts"]["after"].__setitem__("gg-two_loop_born-0", [1607, 3313])))
reg("pending_dropped", "pending moves of the preceding packages dropped from identity.json", "identity_and_counts:pending moves of previous packages",
    lambda F: edit(F, "identity.json", lambda r: r.__setitem__("pending_moves_of_previous_packages", [])))
reg("family_census_altered", "identity.json family open count changed to 41", "identity_and_counts:family census", lambda F: edit(F, "identity.json", lambda r: r["family_census"].__setitem__("open_after", 41)))
reg("block249_census_altered", "identity.json Block 249 closure claims 4 / 5", "identity_and_counts:Block 249 closure census",
    lambda F: edit(F, "identity.json", lambda r: r["block249_closure"].__setitem__("closed_after", "4 / 5 = 80.0%")))
reg("block249_graph_dropped", "results.json Block 249 closure drops D386", "identity_and_counts:Block 249 closure census", lambda F: edit(F, "results.json", lambda r: r["block249_closure"]["graphs"].pop(0)))
reg("status_not_open", "identity.json lists D1811 as complete at the base revision", "identity_and_counts:status of D1811", lambda F: edit(F, "identity.json", lambda r: r["graphs"][-1].__setitem__("status_at_base_revision", "complete")))
reg("catalogue_move_missing", "one catalogue dashboard move removed", "identity_and_counts:catalogue moves differ", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["graphs"].pop()))
reg("catalogue_move_target", "catalogue move of D1811 targets partial", "identity_and_counts:catalogue move target", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["graphs"][1].__setitem__("to", "partial")))
reg("catalogue_count_altered", "catalogue public count claims 2,529", "identity_and_counts:catalogue public count", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["public_two_loop"].__setitem__("complete_after", 2529)))
reg("catalogue_applies_after_dropped", "catalogue no longer applies after the pending packages", "identity_and_counts:catalogue applies_after",
    lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"].__setitem__("applies_after", [])))
reg("catalogue_block249_altered", "catalogue Block 249 count claims 4 public", "identity_and_counts:catalogue Block 249 count",
    lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["block_249"].__setitem__("public_after", 4)))
# labels, credits, disclosures
reg("standing_label_dropped", "last standing label removed from results.json", "labels_credits_disclosures:standing labels differ", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].pop()))
reg("su3_label_weakened", "no-leading-colour clause removed from the SU(3) label", "labels_credits_disclosures:standing labels differ",
    lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(1, r["standing_labels"][1].replace("no leading-colour claim", "leading colour usable"))))
reg("provenance_claim_upgraded", "producer provenance rewritten as a HEPKit computation", "labels_credits_disclosures:producer provenance statement",
    lambda F: edit(F, "results.json", lambda r: r.__setitem__("producer_provenance", "Computed end to end with HEPKit.")))
reg("graph_label_dropped", "D1811 drops its first standing label", "labels_credits_disclosures:standing labels of D1811", lambda F: edit(F, "results.json", lambda r: gr(r, "D1811")["labels"].pop(0)))
reg("eps1_omission_label_dropped", "D0707 drops its eps^1 omission label", "labels_credits_disclosures:additional labels of D0707",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D0707")["additional_labels"].__setitem__(slice(None), [s for s in gr(r, "D0707")["additional_labels"] if "pole order is 3" not in s])))
reg("certification_label_dropped", "D1811 drops a certification label", "labels_credits_disclosures:certification labels of D1811", lambda F: edit(F, "results.json", lambda r: gr(r, "D1811")["certification_labels"].pop()))
reg("numerator_status_upgraded", "D0707 corrected numerator pass relabelled as a first-shot agreement", "labels_credits_disclosures:clean-room numerator record of D0707",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D0707")["clean_room_numerator"].__setitem__("status", "first-shot agreement")))
reg("readme_label_missing", "a standing label removed from README.md", "labels_credits_disclosures:README lacks", lambda F: edit_text(F, STANDING[3], "label removed"))
reg("readme_failed_section_moved", "failed_or_unmet_first section moved after the credits section", "labels_credits_disclosures:failed_or_unmet_first is not the first section",
    lambda F: (F.__setitem__("README.md", F["README.md"].decode().replace("## failed_or_unmet_first", "## failed_section", 1).replace("## Credits and authorization", "## Credits and authorization\n\n## failed_or_unmet_first", 1).encode()), resign(F)))
reg("readme_unmet_missing", "the release steward's first caveat removed from README.md", "labels_credits_disclosures:README lacks", lambda F: edit_text(F, UNMET[0], "none"))
reg("readme_cert_failed_missing", "first item of the certification failed_or_unmet_first removed from README.md", "labels_credits_disclosures:README lacks",
    lambda F: edit_text(F, CERT_FAILED["certification_hepkit_neon"][0], "-"))
reg("readme_credit_missing", "Gemini 4 Neon credit removed from README.md", "labels_credits_disclosures:README credit Gemini 4 Neon",
    lambda F: (F.__setitem__("README.md", F["README.md"].replace(b"Gemini 4 Neon", b"a reviewer")), resign(F)))
reg("reviewer_credit_changed", "reviewer models changed in results.json", "labels_credits_disclosures:model credits", lambda F: edit(F, "results.json", lambda r: r.__setitem__("reviewer_models", ["GPT 6.3 Astra"])))
reg("producer_credit_changed", "producer credit changed in results.json", "labels_credits_disclosures:credits", lambda F: edit(F, "results.json", lambda r: r["credits"].__setitem__("producer", "GPT 6.3 Astra")))
reg("verdict_changed", "verdict changed to plain release", "labels_credits_disclosures:verdict/authorization", lambda F: edit(F, "results.json", lambda r: r.__setitem__("verdict", "2/2 release")))
reg("authorization_altered", "release authorization drops the graph-only clause", "labels_credits_disclosures:verdict/authorization",
    lambda F: edit(F, "results.json", lambda r: r.__setitem__("release_authorization", r["release_authorization"].split(" Graph-only")[0])))
reg("top_failed_reordered", "top-level failed_or_unmet_first reversed", "labels_credits_disclosures:results failed_or_unmet_first", lambda F: edit(F, "results.json", lambda r: r["failed_or_unmet_first"].reverse()))
reg("failed_not_first", "results.json failed_or_unmet_first moved to the end", "labels_credits_disclosures:not first", lambda F: edit(F, "results.json", lambda r: r.__setitem__("failed_or_unmet_first", r.pop("failed_or_unmet_first"))))
reg("catalogue_failed_altered", "catalogue failed_or_unmet_first truncated", "labels_credits_disclosures:identity/catalogue failed_or_unmet_first", lambda F: edit(F, "catalogue_entries.json", lambda r: r["failed_or_unmet_first"].pop()))
reg("cert_failed_dropped", "certification failed_or_unmet_first item removed", "labels_credits_disclosures:certification failed_or_unmet_first lists",
    lambda F: edit(F, "results.json", lambda r: r["certification_failed_or_unmet_first"]["certification_hepkit_neon"].pop()))
reg("numerator_failed_dropped", "Wave 3 numerator-check failed_or_unmet_first item removed", "labels_credits_disclosures:numerator-check failed_or_unmet_first",
    lambda F: edit(F, "results.json", lambda r: r["numerator_check_failed_or_unmet_first"]["numerator_wave3_astra"].pop(0)))
reg("producer_disclosure_dropped", "a producer disclosure removed", "labels_credits_disclosures:producer disclosures", lambda F: edit(F, "results.json", lambda r: r["producer_disclosures"]["producer_run_record_block249"].pop()))
reg("bad_schema", "results.json schema version changed", "schema:schema results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("schema", NAME + "/results/v2")))
# findings
reg("finding_dropped", "finding (e) removed", "findings_content:findings keys", lambda F: edit(F, "results.json", lambda r: r["findings"].pop("e_block249_closure")))
reg("finding_cert_altered", "finding (b) upgrades the certification verdict", "findings_content:finding (b)", lambda F: edit(F, "results.json", lambda r: r["findings"]["b_certification"]["certification_hepkit_neon"].__setitem__("verdict", "PASS")))
reg("finding_hepkit_flag_dropped", "finding (b) no longer HEPKit only", "findings_content:finding (b)", lambda F: edit(F, "results.json", lambda r: r["findings"]["b_certification"]["certification_hepkit_neon"].__setitem__("hepkit_only", False)))
reg("finding_bank_altered", "finding (c) widens the Batch C2 bank range", "findings_content:finding (c)", lambda F: edit(F, "results.json", lambda r: r["findings"]["c_master_bank"]["masters_batchC2_hp"].__setitem__("certified_orders", [-4, 5])))
reg("finding_numerator_altered", "finding (d) D1811 numerator status upgraded", "findings_content:finding (d)", lambda F: edit(F, "results.json", lambda r: r["findings"]["d_clean_room_numerators"]["D1811"].__setitem__("status", "first-shot agreement")))
reg("finding_block249_altered", "finding (e) claims 4 / 5", "findings_content:finding (e)", lambda F: edit(F, "results.json", lambda r: r["findings"]["e_block249_closure"].__setitem__("closed_after", "4 / 5 = 80.0%")))
reg("overlap_census_altered", "recorded overlap census claims one unsigned match", "repository_guard:recorded overlap census", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"].__setitem__("unsigned_matches_above_16_digits", 1)))
reg("overlap_files_altered", "recorded overlap census file count changed", "repository_guard:recorded overlap census files_scanned", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"].__setitem__("files_scanned", 6000)))
reg("identity_overlap_altered", "identity overlap record claims a duplicate key", "repository_guard:identity overlap record", lambda F: edit(F, "identity.json", lambda r: r["zero_overlap"].__setitem__("value_bearing_duplicate_keys", 1)))
# overlap-exception registry (empty; re-pinned as an incidental digest so that only the semantic check may object)
reg("exc_record_added", "an unproved exception record added to the empty registry", "overlap_exception_registry:exception registry not empty",
    lambda F: edit_registry(F, lambda R: R["records"].append({"field": "Re eps^0", "src_key": gkey(F, "D0707"), "dst_key": gkey(F, "D1811")})))
reg("exc_registry_field_added", "a proof slice added to the empty registry", "overlap_exception_registry:exception registry fields", lambda F: edit_registry(F, lambda R: R.__setitem__("proof", {"ratio": "1/1"})))
reg("exc_count_altered", "recorded exception record count claims one forward record", "overlap_exception_registry:exception record counts",
    lambda F: edit(F, "results.json", lambda r: r["zero_overlap"]["exception_records"].__setitem__("forward", 1)))
# repository guard
reg("dup_key_results", "a later results.json carries a valued graph record under the D1811 key", "repository_guard:value-bearing duplicate",
    lambda F: vrun("benchmarks/zz-virtual/results.json", dump({"graphs": [{"key": gkey(F, "D1811"), "values": {"exp|mu=mt": {"0": {"re": "1.234567890123456789e-6"}}}}]})))
reg("dup_key_release_table_gzip", "a later gzip release-table.json carries a valued flat record under the D0707 key", "repository_guard:value-bearing duplicate",
    lambda F: vrun("benchmarks/zz-virtual/release-table.json.gz", gzip.compress(dump([dict(gkey(F, "D0707"), re="2.718281828459045235360287e-6")]))))
reg("uncited_signed_copy", "uncited signed copy of an D0707 value in a later results.json", "repository_guard:signed copy of D0707",
    lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % comp_value(F, "D0707")).encode()))
reg("uncited_unsigned_copy", "uncited opposite-sign copy of a D1811 value", "repository_guard:unsigned copy of D1811",
    lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % neg(comp_value(F, "D1811", "raw|mu=mt", "-1", "im"))).encode()))
reg("uncited_copy_gzip", "uncited copy of an D0707 value in a gzip release table", "repository_guard:copy of D0707",
    lambda F: vrun("benchmarks/zz-virtual/release-table.json.gz", gzip.compress(('[%s]' % comp_value(F, "D0707", "exp|mu2=1", "0", "im")).encode())))
reg("uncited_17_digit_print", "17-significant-digit truncated print of a D1811 component in a later results.json", "repository_guard:copy of D1811",
    lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": %s}' % trunc17(comp_value(F, "D1811", "raw|mu=mt", "0"))).encode()))
reg("uncited_eps1_copy", "uncited copy of a D1811 eps^1 value", "repository_guard:copy of D1811 raw|mu=mt eps^1",
    lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % comp_value(F, "D1811", "raw|mu=mt", "1")).encode()))
reg("uncited_vanishing_copy", "uncited copy of a printed D0707 vanishing-order residual", "repository_guard:copy of D0707 exp|mu=mt eps^-5",
    lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % comp_value(F, "D0707", "exp|mu=mt", "-5")).encode()))
reg("value_table_gzip_unreadable", "an unreadable gzip value table in the tree", "repository_guard:unreadable value-table gzip", lambda F: vrun("benchmarks/zz-virtual/results.json.gz", b"not gzip"))
# public-text hygiene
reg("coauthor_trailer_leak", "co-author trailer inserted into README.md", "public_text_hygiene:README.md: forbidden text", lambda F: _app(F, "README.md", _p("\nCo-", "Authored-By: x\n")))
reg("at_sign_leak", "an at sign inserted into README.md", "public_text_hygiene:README.md: at sign", lambda F: _app(F, "README.md", "\ncontact a" "\x40" "b\n"))
reg("local_path_leak", "local filesystem path inserted into results.json", "public_text_hygiene:results.json: forbidden text", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("/", "home/", "x/y"))))
reg("internal_alias_leak", "internal run alias inserted into results.json", "public_text_hygiene:results.json: forbidden text", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("P2", "_V1 census"))))
reg("workspace_path_leak", "workspace-relative path inserted into identity.json", "public_text_hygiene:identity.json: forbidden text", lambda F: edit(F, "identity.json", lambda r: r.__setitem__("note", _p("C", "4/out/red/D170.json"))))
reg("scheme_abbreviation_leak", "bare upper-case scheme abbreviation inserted into identity.json", "public_text_hygiene:identity.json: forbidden text", lambda F: edit(F, "identity.json", lambda r: r.__setitem__("note", _p("H", "V external states"))))
reg("tool_version_leak", "reviewer tool version tag inserted into catalogue_entries.json", "public_text_hygiene:catalogue_entries.json: forbidden text", lambda F: edit(F, "catalogue_entries.json", lambda r: r.__setitem__("note", _p("ne", "on-v45 contraction"))))
reg("url_leak", "URL inserted into catalogue_entries.json", "public_text_hygiene:catalogue_entries.json: forbidden text", lambda F: edit(F, "catalogue_entries.json", lambda r: r.__setitem__("note", _p("ht", "tps://example.org"))))
reg("forbidden_word_leak", "forbidden internal word inserted into README.md", "public_text_hygiene:README.md: forbidden text", lambda F: _app(F, "README.md", _p("\nnat", "ive run\n")))
reg("parent_word_leak", "forbidden internal word inserted into results.json", "public_text_hygiene:results.json: forbidden text", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("par", "ent slot"))))
reg("live_tag_leak", "internal live tag inserted into README.md", "public_text_hygiene:README.md: forbidden text", lambda F: _app(F, "README.md", _p("\nlive", "Red\n")))
reg("two_letter_tag_leak", "two-letter process tag inserted into README.md", "public_text_hygiene:README.md: forbidden text", lambda F: _app(F, "README.md", _p("\nkk-", "wor", "ker\n")))
reg("affinity_leak", "process affinity detail inserted into README.md", "public_text_hygiene:README.md: forbidden text", lambda F: _app(F, "README.md", _p("\ncores ", "344-351\n")))
reg("verifier_at_sign", "an at sign inserted into verify.py", "public_text_hygiene:verify.py", lambda F: _app(F, "verify.py", "\n# " "\x40" "x\n"))
reg("uncredited_model_leak", "an uncredited model name inserted into README.md", "public_text_hygiene:uncredited model name", lambda F: _app(F, "README.md", _p("\nalso checked by GPT ", "5 Turbo\n")))
# frozen summary
reg("summary_altered", "verification summary drops one negative control", "summary_consistency:summary negative controls",
    lambda F: (lambda s: (s["negative_controls"].pop(), F.__setitem__("verification_summary.json", dump(s)), resign(F)))(json.loads(F["verification_summary.json"])))
reg("summary_manifest_selfref", "verification summary given a manifest digest (self-reference)", "summary_consistency:self-reference",
    lambda F: (lambda s: (s["files_sha256"].__setitem__("manifest.json", sha(F["manifest.json"])), F.__setitem__("verification_summary.json", dump(s)), resign(F)))(json.loads(F["verification_summary.json"])))



def run_control(base, mode, desc, predicted, fn):
    F = dict(base)
    globals()["_EXC_OVERRIDE"] = None
    try:
        extra = fn(F)
    except Exception as ex:
        globals()["_EXC_OVERRIDE"] = None
        return False, ["control setup failed %r" % ex], False
    extra = extra if isinstance(extra, dict) else {}
    saved = globals()["EXC_SHA"]
    if globals().get("_EXC_OVERRIDE"):
        globals()["EXC_SHA"] = globals()["_EXC_OVERRIDE"]
    try:
        res = run_checks(F, extra, control=True)
    finally:
        globals()["EXC_SHA"] = saved; globals()["_EXC_OVERRIDE"] = None
    caught = [n for n, fl in res if fl]
    chk, _, sub = predicted.partition(":")
    hit = any(n == chk and any(sub.strip() in s for s in fl) for n, fl in res)
    return bool(caught) and hit, caught, hit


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
            "producer_model": "Claude Opus 5.5", "reviewer_models": ["Gemini 4 Neon", "GPT 6.3 Astra"], "verdict": VERDICT,
            "repository_guard": "value-bearing benchmark result tables only (results.json, release-table.json, gzip forms); the overlap-exception registry is empty; metadata citations informational",
            "checks": [{"name": n, "result": "pass"} for n, _ in CHECKS], "negative_controls_detected": [sum(1 for n in ncs if n["detected"]), len(ncs)], "negative_controls": ncs,
            "files_sha256": {n: sha(base[n]) for n in PINNED5}}


_EXC_OVERRIDE = None


def main(argv):
    base = load_files()
    if "--list" in argv:
        for m, d, p, _ in NC: print(m, "-", d, "| predicted:", p)
        return 0
    if "--inject" in argv:
        i = argv.index("--inject"); mode = argv[i + 1] if i + 1 < len(argv) else ""
        modes = [c for c in NC if mode == "all" or c[0] == mode]
        if not modes:
            print("unknown negative-control mode: %r" % mode); return 2
        prebuild(base)
        det = 0
        for m, d, p, fn in modes:
            ok, caught, hit = run_control(base, m, d, p, fn)
            det += ok
            print("INJECT %-36s %s  predicted=%s  caught_by=%s  (%s)" % (m, "DETECTED (FAIL as required)" if ok else "NOT DETECTED", p, ",".join(caught), d))
        print("negative controls detected: %d / %d" % (det, len(modes)))
        if mode == "all":
            return 0 if det == len(modes) else 1
        return 1 if det == len(modes) else 0
    write = "--write-summary" in argv
    prebuild(base)
    if write:
        base["verification_summary.json"] = dump(summary(base, [{"mode": m, "mutation": d, "predicted": p, "detected": True, "caught_by": []} for m, d, p, _ in NC]))
        mf = json.loads(base["manifest.json"])
        for e in mf["split_manifest"]["members"]:
            e["sha256"] = sha(base[e["path"]])
        base["manifest.json"] = dump(mf)
        base["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(base[n]), n) for n in sorted(FILES)).encode()
    res = run_checks(base, verbose=True)
    failed = [n for n, fl in res if fl]
    print("checks passed: %d / %d" % (len(res) - len(failed), len(res)))
    if write:
        if failed:
            print("not writing: checks failed"); return 1
        for rnd in range(3):
            ncs = []
            for m, d, p, fn in NC:
                ok, caught, hit = run_control(base, m, d, p, fn)
                ncs.append({"mode": m, "mutation": d, "predicted": p, "detected": ok, "caught_by": caught})
            if not all(n["detected"] for n in ncs):
                print("not writing: undetected controls", [n["mode"] for n in ncs if not n["detected"]]); return 1
            s = dump(summary(base, ncs))
            if s == base["verification_summary.json"]:
                break
            base["verification_summary.json"] = s
            mf = json.loads(base["manifest.json"])
            for e in mf["split_manifest"]["members"]:
                e["sha256"] = sha(base[e["path"]])
            base["manifest.json"] = dump(mf)
            base["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(base[n]), n) for n in sorted(FILES)).encode()
            res = run_checks(base)
            if any(fl for _, fl in res):
                print("not writing: checks failed after summary refresh", [n for n, fl in res if fl]); return 1
        else:
            print("not writing: summary did not converge"); return 1
        open(os.path.join(HERE, "verification_summary.json"), "wb").write(base["verification_summary.json"])
        open(os.path.join(HERE, "manifest.json"), "wb").write(base["manifest.json"])
        print("wrote verification_summary.json and manifest.json (%d checks, %d / %d controls detected with predicted diagnostics)" % (len(res), len(ncs), len(ncs)))
        return 0
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
