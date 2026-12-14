#!/usr/bin/env python3
"""Offline verifier for benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs (Python 3 standard library only;
an optional mpmath cross-check runs when mpmath happens to be importable and is skipped otherwise).

usage:
  python3 -B verify.py                 verify the package (exit 0 on success, 1 on any failure)
  python3 -B verify.py --inject MODE   apply one negative control in memory; the run must FAIL (exit 1)
  python3 -B verify.py --inject all    run every negative control; exit 0 only if every one is detected
  python3 -B verify.py --list-injects  list the negative-control modes
  python3 -B verify.py --write-summary write verification_summary.json (release steward only)

Nothing is written except by --write-summary. The package directory may be read-only. When the package
sits inside the repository's benchmarks/ directory, the overlap guard also scans every other file under
benchmarks/ and dashboard/ (gzip members included): no signed or unsigned match above 16 significant digits
may occur (the reviewed allow-list is empty), and the stable ids of the 5 graphs may appear only in the
recorded metadata files. A standalone copy checks the pinned keys and the recorded census instead.
The complete 105-master bank of the producer is withheld; this package publishes graph values only.
"""
import gzip
import hashlib
import json
import os
import re
import sys
from decimal import Decimal as D, localcontext, getcontext
from pathlib import Path

HERE = Path(os.path.dirname(os.path.abspath(__file__)))
PACKAGE = "benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs"
PREFIX = "m8fe7e9b8b1-crossed-5line-famheavy-5graphs"
TREE_DIRS = ["benchmarks", "dashboard"]
SCHEMAS = {
    "results.json": PREFIX + "/results/v1",
    "identity.json": PREFIX + "/identity/v1",
    "catalogue_entries.json": PREFIX + "/catalogue-entries/v1",
    "manifest.json": PREFIX + "/manifest/v1",
    "verification_summary.json": PREFIX + "/verification-summary/v1",
}
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json",
         "verify.py", "verification_summary.json"]
PINNED_BY_MANIFEST_JSON = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
TEXT_FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json"]
LABELLED_JSON = ["results.json", "identity.json", "manifest.json", "catalogue_entries.json"]
CHARTS = ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"]
# producer chart keys (assembled from pieces so that this file does not contain the lower-case tag literally)
_X = "h" "v"
PRODUCER_CHART = {"raw|mu=mt": "raw|mu=mt", "exp|mu=mt": _X + "|mu=mt", "raw|mu2=1": "raw|mu=1", "exp|mu2=1": _X + "|mu=1"}
ORDERS = [-8, -7, -6, -5, -4, -3, -2, -1, 0]
SCIENCE = [-4, -3, -2, -1, 0]
VANISHING = [-8, -7, -6, -5]
FAMILY = "M8fe7e9b8b1"
CHART = "FamHeavy"
PRODUCER = "Claude Opus 5.5"
REVIEWER = "GPT 6.3 Astra"
VERDICT = "RELEASE FIVE GRAPHS WITH LABELS / WITHHOLD FULL MASTER BANK"
MT_NUM, MT_DEN = 3048725841497293, 17592186044416           # binary64(173.3) GeV, exact
GAMMA_E_50 = "0.57721566490153286060651209008240243104215933593992"
NEAR_MAX = 16          # an agreement in more than 16 significant digits is a match
PREC = 120
HEX32 = re.compile(r"^[0-9a-f]{32}$")
HEX64 = re.compile(r"^[0-9a-f]{64}$")
SIG46 = re.compile(r"^-?[1-9]\.[0-9]{45}e[+-]?[0-9]+$")
ZERO46 = re.compile(r"^-?0\.0{45}e[+-]?[0-9]+$")
# public-text hygiene: internal paths, contact data, internal task tags, internal aliases and the bare scheme abbreviation
# (patterns are assembled from pieces so that this file does not contain them literally)
HYGIENE = [re.compile(p) for p in (
    "/" "shared", "/" "home/", "/" "common/", "/" "scratch", "/" "tmp/", "\\x40", "(?i)co-" "authored",
    "(?i)\\b(?:astra|neon|op[0-9a-z]*)-" "v[0-9]", "\\bo" "pH" "H\\b", "(?i)libmod" "ibp", "\\bH" "V\\b", "(?i)\\bh" "v\\b",
    "\\bM8" "S1\\b", "\\bM8" "B5\\b", "\\bFH" "V2\\b", "\\bB" "B2\\b", "(?i)g1_" "flow",
    "(?<![A-Za-z0-9_])(?:P|W|PROD|OUT|ASTRA|M8C|M" "5|C1|B3)" "/", "(?i)porce" "lain", "(?i)release-" "worktrees",
    "(?i)\\bslu" "rm|\\bsba" "tch|\\bjob[_ ]?" "id", "(?i)task" "set", "(?i)https?:" "//", "(?i)\\bcores?\\s+" "\\d",
    "(?i)live" "red", "(?i)\\bnat" "ive\\b", "(?i)\\bpar" "ent\\b", "(?i)ubel" "ix", "(?i)itph" "lies",
    "(?i)\\bwork" "er\\b", "(?i)\\bclus" "ter\\b", "(?i)\\bsched" "uler\\b", "(?i)nati" "ve-campaign", "(?i)post-" "maintenance",
    "(?i)msg" "board", "(?i)vhir" "schi", "(?i)gm" "ail")]

# ---- pinned constants (written by the release steward from the pinned producer and certification records)
BASE_REVISION = json.loads('"ac012795cc58c83cf4c6a89b0a62b4d76f71c81b"')
INPUT_PINS = json.loads('{"producer_results": "aa43c0145f5b47a994779a74efaf807983872408a77ef4f69efabfbd6fdc182d", "producer_masters": "65d820621a35de07c3a91a47bfa5c81a2f3b2799ce3751021bf0a9f1f7ce1b03", "producer_milestone": "9e4441345f65082aa7b2a215855b86f9b1c60d4c1063196a37e3c093d18b6f60", "review_release": "dcdb4d6440cda5619362174e1904437cd65b2f1f511d705a0729e57d381d5314", "review_milestone": "ecc5936207de8bf41e62042634694d701de41e53aeae6e2fd469a139d75ff668"}')
INPUT_CONTENT_PINS = json.loads('{"producer_results": "020a8690c7b8d575368af35a33dae9cb60a74b99a710ec5ca77512ac61e47935", "producer_masters": null, "producer_milestone": "1432fbb3c6237a6d17585225f8203861b3945737c928a414ceef32cd5c35d8bc", "review_release": "ca8856a44885bc2eb58867d9cf9920067a8d86333cc147289e11e9326cc6e1af", "review_milestone": "995d022712b5468e280711c50854f9f4a77a94e0d54087f97c6b20c98a312205"}')
INPUT_ROLES = json.loads('{"producer_results": "producer results file results_m8fe7_crossed_5line.json (5 graphs); values copied verbatim; not shipped", "producer_masters": "producer complete 105-master bank masters_m8fe7_crossed_5line_hp.json: WITHHELD, pinned for provenance only, not shipped and not certified for reuse", "producer_milestone": "producer run record m8fe7e9b8b1-crossed-5line-archived500.json; not shipped", "review_release": "independent cross-model certification release record release.json (GPT 6.3 Astra); not shipped", "review_milestone": "review record of the independent certification (GPT 6.3 Astra); not shipped"}')
RESULTS_KEYS = json.loads('["schema", "package", "failed_or_unmet_first", "producer_model", "reviewer_model", "release_steward_model", "credits", "verdict", "verdict_note", "release_authorization", "review_records", "review_failed_or_unmet_first", "producer_failed_or_unmet_first", "producer_results_failed_or_unmet_first", "release_steward_failed_or_unmet_first", "dispositions", "disclosed_labels", "scope", "family", "integral_chart", "cells", "family_census", "crossed_5line_census", "key", "point", "m_t_GeV_exact", "quantity", "normalisation", "conventions", "chart_names", "producer_chart_labels", "orders", "units", "uncertainty", "standing_labels", "bank_labels", "standing_notes", "label_rule", "additional_labels_by_graph", "scope_note", "public_text_transformations", "findings", "allow_list", "zero_overlap", "dashboard_move", "producer_summary", "graphs"]')
GRAPH_KEYS = json.loads('["key", "display_name", "channel", "integral_family", "integral_chart", "inventory_family", "lines", "top_mask", "five_line_masks", "system", "words", "nonzero_master_coefficients", "masters_used", "new_5line_masters_used", "failing_bank_masters_in_reduction", "exact_zero", "disposition", "labels", "additional_labels", "independent_review", "exporter_numerator_checks", "modular_verification", "dashboard_move", "values", "eps1_supplementary", "producer_checks"]')
ORDER = json.loads('["D660", "D314", "D365", "D5381", "D5500"]')
CELLS = json.loads('{"qqbar-two_loop_born-0": 3, "gg-two_loop_born-0": 2}')
STABLE_IDS = json.loads('{"D660": ["96f445836b6a19913a9909ccc0bd9704", "qqbar-two_loop_born-0"], "D314": ["469a75779ffb735c669c6d44fddb89f7", "qqbar-two_loop_born-0"], "D365": ["2addccf07a855e108c4777fe733fe48b", "qqbar-two_loop_born-0"], "D5381": ["40c8e1b02b8f640dcdec18289ea38bce", "gg-two_loop_born-0"], "D5500": ["9610a24a3ac2b8d9e5a3255dd7f7ad1a", "gg-two_loop_born-0"]}')
TOPS = json.loads('{"D660": [6, 252, [220], "H220", 263], "D314": [6, 245, [117, 181, 241], "H241", 844], "D365": [6, 237, [205], "H205", 294], "D5381": [6, 252, [220], "H220", 263], "D5500": [6, 252, [220], "H220", 263]}')
COUNTS = json.loads('{"before": {"total_complete": 2486, "total_graphs": 4482, "gg-two_loop_born-0": [1575, 3313], "qqbar-two_loop_born-0": [381, 639]}, "after": {"total_complete": 2491, "total_graphs": 4482, "gg-two_loop_born-0": [1577, 3313], "qqbar-two_loop_born-0": [384, 639]}}')
PENDING = json.loads('[["benchmarks/m8fe7e9b8b1-batchA-crossed17", 17, 0], ["benchmarks/m0d83a1568c-batchC2-6line-2graphs", 2, 0], ["benchmarks/m8fe7e9b8b1-batchA-crossed-final18", 18, 0], ["benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs", 3, 0], ["benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs", 6, 0], ["benchmarks/m0d83a1568c-famheavy-5line-20graphs", 20, 0]]')
SNAPSHOT_TOTAL = json.loads('2420')
FAMILY_CENSUS = json.loads('{"dashboard_n_l0_graphs_of_family": 140, "per_cell": {"gg-two_loop_born-0": {"graphs": 98, "public_before": 56, "public_after": 58, "open_after": 40}, "qqbar-two_loop_born-0": {"graphs": 42, "public_before": 19, "public_after": 22, "open_after": 20}}, "public_before_this_package": 75, "this_package": 5, "public_after": 80, "open_after": 60, "note": "75 of the 140 n_l^0 graphs of M8fe7e9b8b1 were public before this package (batch A 66, batch B2 3, batch B1 6); this package adds the 5 crossed FamHeavy graphs on 5-line masters (qqbar D660, D314, D365; gg D5381, D5500); 80 are public after it and 60 remain open"}')
CROSSED_CENSUS = json.loads('{"targets": 25, "qqbar": 9, "gg": 16, "by_chart": {"FamHeavy": 15, "FamBeam": 5, "FamBeamHeavy": 5}, "by_chart_channel": {"FamHeavy|gg": 10, "FamBeam|gg": 3, "FamBeamHeavy|gg": 3, "FamHeavy|qqbar": 5, "FamBeam|qqbar": 2, "FamBeamHeavy|qqbar": 2}, "harvested": ["D660", "D314", "D365", "D5381", "D5500"], "not_harvested": ["D591", "D592", "D603", "D587", "D578", "D598", "D2736", "D3626", "D3656", "D1276", "D2989", "D3162", "D3253", "D1225", "D1359", "D1387", "D1393", "D1372", "D1398", "D1368"], "public_before": 0, "public_after": 5, "open_after": 20, "famheavy": {"targets": 15, "qqbar_targets": 5, "gg_targets": 10, "public_after": 5, "qqbar_public_after": 3, "gg_public_after": 2}, "systems_solved": ["H205", "H211", "H220", "H241"], "note": "the producer census lists 25 open crossed 5-line graphs of M8fe7e9b8b1 (FamHeavy 15, FamBeam 5, FamBeamHeavy 5; qqbar 9, gg 16); 5 FamHeavy graphs were harvested and are released here (5 / 25; FamHeavy 5 / 15: qqbar 3 / 5, gg 2 / 10); the FamBeam and FamBeamHeavy A5 blocks were not built and 20 targets remain open"}')
STANDING_LABELS = json.loads('["Individual gauge-dependent bare n_l^0 two-loop graphs in Feynman gauge at archived500 only. Six propagators with at most five-line masters. No amplitude, gauge-invariant sum or full campaign claim.", "Signed complex twice Born interference summed over spin and colour, unaveraged, unit couplings, inverse square GeV, D_s = D = 4 - 2 eps, binary64 top mass 173.3 GeV.", "raw and exponential conventions at mu=mt and mu squared=1 GeV squared. The producer\'s lower-case exponential-measure chart tag is published as exp (exp|mu=mt, exp|mu2=1), and raw|mu=1 as raw|mu2=1. Orders -4 through 0 are primary, -8 through -5 are zero checks, +1 is supplementary.", "Empirical absolute uncertainties exclude upstream kinematic rounding. Numerical-zero components have no significant printed-digit guarantee. No graph is an algebraic zero.", "Single numerator exporter. Independent verification begins at the exported rational words. No second numerator implementation.", "Graph-only authorization covers the five pinned values and their full stated allowances. The bank is withheld as a unit. The four failing coefficients contribute at most 1.43e-67 of any graph allowance even without cancellations.", "Post-preregistration H241 alias widening and M8C 50-digit exception must accompany release. D5500 carries the 7/8 pivot-0 exception."]')
BANK_LABELS = json.loads('["Master bank withheld: the producer\'s complete 105-master bank is withheld as a unit (not shipped, not certified for reuse); the 5 graph values are released with their full stated allowances, which cover the 4 failing coefficients of masters 12 and 24 (impact <= 1.43e-67 of any graph allowance); unrestricted reuse above eps^+3 remains withheld."]')
DISCLOSED_LABELS = json.loads('["Complete 105-master bank WITHHELD: the producer\'s complete 105-master bank (masters_m8fe7_crossed_5line_hp.json, SHA-256 65d820621a35de07c3a91a47bfa5c81a2f3b2799ce3751021bf0a9f1f7ce1b03) is not shipped and is not certified for reuse; its digest is pinned for provenance only. Masters 12 and 24 have analytically vanishing orders eps^-4 and eps^-3 whose stored residuals exceed the widened allowances by 852.66x and 372.86x (maximum graph impact <= 1.43e-67 of any graph allowance even without cancellations). All 17 new 5-line masters pass eps^-4..eps^+3 with serialization (maximum ratio 0.0562x); the common verified range across all 105 masters is eps^-2..eps^+3; unrestricted reuse above eps^+3 remains withheld.", "Single numerator exporter: the 5 numerators come from the repository\'s single numerator exporter, and the independent reduction starts from its exported words (no second numerator implementation). D5500 detects 7/8 exporter controls (the structural null colour pivot-0 control changes 0 words; all 7/7 applicable controls fire). 0/136 nonzero components exceed 0.5 ULP at 160 digits; worst graph modulus ratio 0.089929x; 0 zero-floor violations; 0 allow-list entries (0 cross-ID overlaps across 3,997 files in the certification scan).", "H241 calibration and M8C note: the post-preregistration H241 alias widening (measured/model 11.958x) is insufficient for the analytically vanishing eps^-4 and eps^-3 poles of masters 12 and 24 (zero 352-bit reset contamination detected); 5 comparisons against M8C (the certified crossed <=4-line master banks of batch A) miss the original 50-digit criterion while satisfying the M8C allowances."]')
STANDING_NOTES = json.loads('["Chart labels: the producer\'s lower-case exponential-measure chart keys are renamed to exp|mu=mt and exp|mu2=1, and raw|mu=1 to raw|mu2=1; the numbers are copied verbatim (the verifier re-keys them to the producer chart names and checks the producer digest).", "Orders: eps^-4..eps^0 are the science orders; eps^-8..eps^-5 are vanishing checks (all numerical zeros, as are eps^-4 and eps^-3); eps^1 is supplementary and available in all 4 charts for all 5 graphs. The leading nonzero order is eps^-2 for D660, D365, D5381 and D5500 and eps^-1 for D314.", "Masters 12 and 24 in the reductions: D314 (H241) uses both at R leading order 0 and D660, D5381, D5500 (H220) at R leading order -1; D365 (H205) uses neither. Their 4 failing stored coefficients contribute at most 1.43e-67 of any graph allowance even without cancellations.", "Shared H220 host: D660 (qqbar), D5381 and D5500 (gg) share the 6-line top mask 252 and the 5-line mask 220 with 263 exported words each; their values differ (0 internal matches above 16 digits between graphs of this package).", "Credits: producer and release packaging Claude Opus 5.5; independent cross-model certification GPT 6.3 Astra."]')
ADDITIONAL_LABELS = json.loads('{"D660": [], "D314": [], "D365": [], "D5381": [], "D5500": ["7/8 controls, 7/7 applicable. First carrying colour pivot 1."]}')
LABEL_RULE = json.loads('"Every graph carries the 7 standing labels of the certification and the bank label; D5500 carries its additional exporter-control label; the 3 disclosed labels apply to the whole package and are carried verbatim in README.md, results.json, identity.json, manifest.json and catalogue_entries.json."')
AUTHORIZATION = json.loads('"Independent cross-model certification (GPT 6.3 Astra): RELEASE FIVE GRAPHS WITH LABELS / WITHHOLD FULL MASTER BANK. Graph-only authorization: the five pinned graph values (D660, D314, D365, D5381, D5500) with their full stated allowances are released with labels; the producer\'s complete 105-master bank is withheld as a unit."')
SCOPE_NOTE = json.loads('"Scope note: this package publishes 5 crossed FamHeavy n_l^0 graphs of M8fe7e9b8b1 on 5-line masters: qqbar D660, D314 and D365 (qqbar-two_loop_born-0) and gg D5381 and D5500 (gg-two_loop_born-0), 5 of the 25 open crossed 5-line targets of the producer census (FamHeavy 5 / 15; the FamBeam and FamBeamHeavy blocks were not built). 80 of the 140 n_l^0 graphs of M8fe7e9b8b1 are public after this package and 60 remain open. Public two-loop count: 2,486 -> 2,491 / 4,482 (55.6%). Graph values only: the complete 105-master bank is withheld."')
FAILED_LISTS = json.loads('{"review_failed_or_unmet_first": ["Withhold the complete 105-master bank for -4 through +3. Masters 12 and 24 fail at -4 and -3 even after H241 calibration and serialization.", "The original 50-digit M8C clause fails on five system comparisons involving four distinct indices. All fit the M8C allowances.", "H241 measured/model 11.95818884 exceeds 10. This diagnostic became report-only after the run. The numeric threshold was absent from preregistration.", "D5500 detects 7/8 exporter controls. Pivot 0 changes zero words. Pivot 1 changes 263 words and its carrying-colour controls fire."], "producer_failed_or_unmet_first": ["UNMET (G3 scope): 5 of 25 crossed 5-line graphs harvested (3 of 9 qqbar, 2 of 16 gg); not harvested: qqbar D591, D592, D603, D587, D578, D598; gg D2736, D3626, D3656, D1276, D2989, D3162, D3253, D1225, D1359, D1387, D1393, D1372, D1398, D1368 (production stop 8,800 CPU-s: see remaining_graphs)", "G3 results: exporter gates: C2 > 1e-13 []; controls not 8/8 [\'D5500\']", "G4: exporter built-in controls 7/8 (not 8/8) for D5500: undetected [\'wrong colour factor (first colour-pivot density x 9/8)\']; pivot 0 changes 0 words (first carrying pivot 1) -> no-op, 7/7 applicable detected", "UNMET (G1 scope): FamBeam and FamBeamHeavy crossed A5 blocks were not built (budget went first to the FamHeavy qqbar systems in the preregistered order). Systems B211, B227, B242, X211, X227, X242 and their graphs remain open.", "UNMET: D592 (qqbar) skipped under the preregistered admission rule (H227 flows plus red/ver projected about 1,440 CPU-s, which did not fit). Its reduction was stopped and is in the ledger.", "UNMET: D591 (qqbar) reduction paused at 25 of about 60 primes to give D314 (earlier in the qqbar order) the budget. Resuming it (about 600 CPU-s for red and ver) does not fit under the 8,800 production stop. Its exporter and checkpoint are kept.", "DEVIATION: the vs_M8C clause \'digits >= 50\' was infeasible (the M8C bank\'s own alias minimum is 47.9 d). The gate actually applied was ratio to the M8C allowance <= 1 and digits >= M8C own alias digits - 1. The count below 50 is still reported per system.", "DEVIATION: the alias20 calibration gate (ratio <= 10) was not preregistered and is now report-only. Each system\'s 40-point alias bounds are inflated by log10(max(1, ratio)): 0.93 / 0.26 / 1.08 / 0.34 d for H220 / H205 / H241 / H211. Before this change H241 (ratio 11.96) failed that gate.", "LEDGER REPAIRS: red-D592 and red-D591 were stopped by signal and their time records were lost. Ledger cpu_s were entered manually as upper bounds (37.0 and 680.0). Three steps were admitted while the meter was crashed on the malformed red-D592 line; all would have passed admission. The producer\'s run wrapper now refuses to admit a step unless the meter returns OK.", "NOTES: D5500 exporter has 7/8 controls (the documented pivot-0 no-op). D314 has 1 benchmark census listing mention (name only, not value-bearing; 0 value overlaps). Pre-prereg pilot block FamHeavy 87 (calibration) is the only work done before the prereg. The mpmath import location was pinned in the producer\'s flow script to avoid a slow package-store search."], "producer_results_failed_or_unmet_first": ["harvest: 5 of 25 crossed 5-line targets (3 qqbar + 2 gg); not harvested: D1225, D1276, D1359, D1368, D1372, D1387, D1393, D1398, D2736, D2989, D3162, D3253, D3626, D3656, D578, D587, D591, D592, D598, D603", "exporter gates: C2 > 1e-13 []; controls not 8/8 [\'D5500\']"], "release_steward_failed_or_unmet_first": ["Release steward overlap note (non-matches, disclosed): the full pre-commit scan of all 6,199 tracked files at ac012795 (1,682 gzip members, 0 unreadable) found 0 signed and 0 unsigned matches above 16 significant digits, 0 graph-ID overlap, 0 key collisions and 0 value-bearing records (14 stable-id metadata references: 4 under benchmarks/, 10 in dashboard tables). The largest agreement elsewhere is 16 significant digits (204 digit runs in 17 files): leading-pole coefficients (Re eps^-2 of D660, D365, D5381, D5500; Re and Im eps^-1 of D314) agree with binary64-printed values of other benchmarks in at most 16 digits, below the 17-digit match threshold.", "Release steward scope note: the in-package verifier\'s in-tree overlap guard scans benchmarks/ and dashboard/ rather than every tracked file; the certification scan ran at base revision 1cdc0f1e (3,997 files) with a delta scan of the fast-forward to ac012795; the full scan of every tracked file at ac012795 above was run by the release steward before the commit.", "Release steward wording note: the requested disclosed-label figure \'<= 0.0562x\' for the 17 new 5-line masters is published as \'maximum ratio 0.0562x\' because the recorded maximum serialization ratio is 0.056218 (just above 0.0562, far below 1); every other quoted figure (852.66x, 372.86x, <= 1.43e-67, 0.089929x, 11.958x) is a rounding or bound that holds as stated.", "Release steward bank note: the withheld 105-master bank digest is verified for provenance only (unchanged before and after the release); no master values are shipped, and the package certifies graph values only."]}')
TOP_FAILED_KEYS = json.loads('["review_failed_or_unmet_first", "producer_failed_or_unmet_first", "producer_results_failed_or_unmet_first", "release_steward_failed_or_unmet_first"]')
REVIEW_RECORDS = json.loads('[["independent cross-model certification release record (GPT 6.3 Astra)", "RELEASE FIVE GRAPHS WITH LABELS / WITHHOLD FULL MASTER BANK", "5 release-with-label, 0 plain release, 0 withhold; complete 105-master bank withheld as a unit; 0 allow-list entries"]]')
CREDITS = json.loads('{"producer": "Claude Opus 5.5", "release_packaging": "Claude Opus 5.5", "independent_cross_model_certification": "GPT 6.3 Astra"}')
FINDING_KEYS = json.loads('["a_inventory_and_scope", "b_master_bank_withheld", "c_algebra_and_exporter", "d_contractions_160_digits", "e_negative_controls", "f_overlap_audit", "g_process_and_resources"]')
F_PIN = json.loads('{"a": [5, 25, 5, 20, 140, 75, 80, 60], "h": [2486.362475, 8560.2]}')
BANK_RECORD = json.loads('{"disposition": "withhold", "full_bank_certified_range": null, "verified_common_orders": [-2, 3], "exceptions_minus4_minus3": [12, 24], "remaining_103_verified_orders": [-4, 3], "new_17_verified_orders": [-4, 3], "above_plus3": "Uncertified. No unrestricted reuse. DFT replay at higher orders is not independent accuracy evidence.", "counts": {"total": 105, "flowed": 88, "verbatim": 17, "new_five_line": 17}, "failures": [[12, -4, 852.6565903649227], [12, -3, 372.8601116678352], [24, -4, 852.6565903649227], [24, -3, 372.8601116678352]], "proof": "Shifting k by l for line 6, or using k directly for line 7, factors both 12 and 24 into a unit-mass tadpole times an equal-mass bubble of momentum squared mH^2. Their product is exp(2 gamma_E e) Gamma(1+e)^2 2F1(1,e;3/2;mH^2/4) / ((1-e)e^2). The numerator is analytic at zero. Both higher poles vanish exactly. The stored A magnitudes 3.55446427e-120 and 9.15263040e-121 exceed the respective widened limits. Do not silently zero or widen the pinned bank.", "analytic_max_error": 2.473815697266706e-172, "method": "Independent review GMP fixed-point Taylor kernel with new crossed boundary, three infinity classes including b and bq overlap, grouped denominators, lower-half-plane path. Clockwise projection of -2 eps and additional -4 eps on affected H205 and H220 closure. Eight staggered samples per radius 2^-47 and 2^-49 at 832 and 864 bits. Richardson cancellation of radius^8 using (65536 smaller - larger)/65535. Spread measured before extrapolation.", "ratio_rule": "Triples give maximum, index, order. Strict uses 10 times alias plus recorded A20 versus B20 route error. Total adds 1e-99 times the component absolute sum for 101-digit records or 1e-60 for inherited records. Unwidened removes the system calibration from total. Compare A40 separately from the B20 diagnostic, for new records.", "all": {"spread": [2.18433120426841e-106, 31, 3], "strict": [2.6737773589724727e+23, 24, 3], "total": [852.6565903649227, 24, -4], "unwidened": [10196.228524398864, 24, -4]}, "new": {"spread": [5.538291820816318e-107, 102, 3], "strict": [6945480.487480799, 90, -1], "total": [0.05621820705952438, 96, -3], "unwidened": [0.3888433393252732, 107, -4]}, "H241": {"spread": [1.6319360718961946e-109, 28, 3], "strict": [2.6737773589724727e+23, 24, 3], "total": [852.6565903649227, 24, -4], "unwidened": [10196.228524398864, 24, -4]}, "calibration": {"H220": {"calibration": [8.411588772687475, 78, 0], "inflation": 0.9248780326640542, "roots_max": 1.1756807174328855e-187, "max_alias_log_residual": 0.004993202296418531, "dft_max": [4.491703818877795e-101, 38, 8], "dft_allow": [0.030972749300625046, 78, 2], "unexpected": []}, "H205": {"calibration": [1.7979565008974725, 13, 0], "inflation": 0.25477918036232694, "roots_max": 1.1756807174328855e-187, "max_alias_log_residual": 0.004996944757294841, "dft_max": [4.474976166240235e-101, 96, 10], "dft_allow": [0.0392361010691662, 54, 0], "unexpected": []}, "H241": {"calibration": [11.958188841342384, 24, 0], "inflation": 1.0776654074304588, "roots_max": 1.1756807174328855e-187, "max_alias_log_residual": 0.004993976680793821, "dft_max": [4.799089000966761e-101, 50, 3], "dft_allow": [0.047990887408977535, 50, 3], "unexpected": []}, "H211": {"calibration": [2.192567619422554, 72, 0], "inflation": 0.3409529960126463, "roots_max": 1.1756807174328855e-187, "max_alias_log_residual": 0.004966033146416748, "dft_max": [3.696747864772046e-101, 26, 10], "dft_allow": [0.029736813482953553, 99, 1], "unexpected": []}}, "precision": {"H220": {"AB_digits_min": 172.1839988627238, "B20_max": 4.669497493827178e-101, "root_delta": 1.1756807174328855e-187, "reset352_max": 2.542421835045888e-95, "unprinted_strict_max": [1.2761960633904574, 78, 2], "max_vs_ode": 2.401871300427765e-94}, "H205": {"AB_digits_min": 172.5331120245318, "B20_max": 4.4698404707028104e-101, "root_delta": 1.1756807174328855e-187, "reset352_max": 3.497920481765064e-95, "unprinted_strict_max": [0.19751186392139072, 25, 2], "max_vs_ode": 2.401871300427765e-94}, "H241": {"AB_digits_min": 177.177257993234, "B20_max": 4.669497493827178e-101, "root_delta": 1.1756807174328855e-187, "reset352_max": 3.497920481765064e-95, "unprinted_strict_max": [23433.197903968514, 24, 2], "max_vs_ode": 4.1782280328197154e-107}, "H211": {"AB_digits_min": 173.83758876143818, "B20_max": 3.617249773758973e-101, "root_delta": 1.1756807174328855e-187, "reset352_max": 3.497920481765064e-95, "unprinted_strict_max": [0.07904825831172133, 18, 0], "max_vs_ode": 3.812000899560738e-107}}, "reset352_detected": false, "unserialized_DFT_excess": [[78, 2, 1.2761960633904574], [12, -4, 852.6565903649227], [12, -3, 372.8601116678352], [12, -2, 2536.222679863669], [12, -1, 1234.4320991796255], [12, 0, 7712.5629715536115], [12, 1, 3946.727885321105], [12, 2, 23433.197903968514], [12, 3, 12788.518348704758], [24, -4, 852.6565903649227], [24, -3, 372.8601116678352], [24, -2, 2536.222679863669], [24, -1, 1234.4320991796255], [24, 0, 7712.5629715536115], [24, 1, 3946.727885321105], [24, 2, 23433.197903968514], [24, 3, 12788.518348704758]], "cross_system_min_digits": 178.52088183924613, "M8C": {"independent_max_ratio": 0.04982815295525254, "shared_max_ratio": 0.03815127128549281, "below_50": [["H220", 31, 48.19595180922877, 0.003163509286958244], ["H220", 68, 47.87384675617322, 0.003162669588890134], ["H220", 69, 48.4007847626646, 0.003162674572852087], ["H205", 31, 48.19595180922877, 0.003163509286958244], ["H205", 63, 48.22213963734395, 0.0031610096941435553]]}}')
ALGEBRA = json.loads('{"union_rows": 110, "zero_row": 5, "monic_minimal_rows": 109, "exact_divisions": 1033, "le4_entries_identical": 576, "method": "Exact polynomial products and unit gcd of quotients. Independent unpruned C++ sparse elimination with full-width Montgomery carry and crossed Gram matrix, independent of the producer\'s compiled modular IBP library.", "primes": [18446744073703839503, 18446744073705751691], "A5_masks": [87, 103, 117, 151, 167, 181, 205, 211, 220, 241], "A5_comparisons": 906, "A5_mismatches": 0, "graph_slices": 10, "graph_mismatches": 0, "graph_eps": ["-107/11777", "83/11587"], "words": 1927}')
CONTRACTIONS = json.loads('{"dps": 160, "entries_per_bank": 200, "ulp": {"stored": {"nonzero": 136, "nonzero_excess": 0, "max_nonzero_ulp": 0.4995462534236354, "numerical_zero": 264, "zero_excess": 100, "max_floor": 0.002705819023991172}, "ode": {"nonzero": 136, "nonzero_excess": 0, "max_nonzero_ulp": 0.4995462534236354, "numerical_zero": 264, "zero_excess": 176, "max_floor": 0.002705819023991172}}, "zero_floor_failures": 0, "component": 0.08992859697675129, "modulus": 0.08992867526352498, "tight": 0.09000899024769696, "transport": 0.05610605978539969, "transport_absolute_roundoff": 2.4905045504780275e-165, "rule": "Exact rational Laurent division. R includes i, yielding positive 2/((16 pi^2)^2 mt^2) on the real rational coefficients. Exponential transport by exp(-4 log(mt) eps) and raw conversion exp(-2 gamma_E eps). Printed transport uses both source and destination allowances."}')
REVIEW_CONTROLS = json.loads('{"NC1_2x_master96_minus3": 1.9437817929404757, "NC2_flip_log_minus_s12_master94_relative_shift": 2.8023295186519417, "NC3_flipped_numerator_nonzero_residual_counts": [20, 26, 20, 20, 20, 20, 26, 20, 20, 20], "NC4_half_scale_exponent_ratio": 2.4562532948212516e+44}')
REVIEW_OVERLAP = json.loads('{"files": 3997, "gzip_expanded": 1139, "same_id_value_records": 0, "mentions": 15, "cross_id_matches": 0, "allow_list": [], "criterion": "All nonzero printed components including small residuals. Absolute magnitudes, relative discrepancy below 1e-16, decimal and scientific notation including sign reversals.", "classification": "Candidate D314 in routes and census only. Two raw_BM2 records named D314 use 983bf3b4472a0fe93adba95cc5fc3b7c, a different stable ID. D365 name collisions also have a different ID. Candidate D5381 and D5500 occur only in a gzip routing fixture (graph topology, no values). No D660 record.", "manifest_sha256": "b695cac2dab8190c2ba080baf440c2176ad9ee0b0f5b76492c399bdec1b4ae1c"}')
REVIEW_GRAPHS = json.loads('{"D660": {"affected_master_R_leading_orders": {"12": -1, "24": -1}, "exporter_and_propagation": {"max_ratio": {"all": 6.180933059736268e-48, "failed": 1.4149090885725171e-70, "worst": 0.07504098518850896}, "controls": 8, "words": 263, "C1": 0, "C2": 7.735808625095864e-16}, "independent": {"component": 0.07488854574783223, "modulus": 0.07498523356461415, "tight": 0.07504098518850896, "algebra": 1.093777706947904e-165, "transport": 0.02832575304769178, "wrongscale": 2.185118964141697e+44, "ulp_counts": {"zero1_over0": 16, "zero1_over1": 36, "zero0_over0": 28}}, "stored": {"component": 0.07488854574783223, "modulus": 0.07498523356461415, "tight": 0.07504098518850896, "algebra": 5.426657103235053e-166, "transport": 0.02832575304769178, "wrongscale": 2.185118964141697e+44, "ulp_counts": {"zero1_over0": 20, "zero1_over1": 32, "zero0_over0": 28}}}, "D314": {"affected_master_R_leading_orders": {"12": 0, "24": 0}, "exporter_and_propagation": {"max_ratio": {"all": 7.270638944661087e-48, "failed": 1.4258394387377912e-67, "worst": 0.07338292350717181}, "controls": 8, "words": 844, "C1": 0, "C2": 1.3461748484210946e-15}, "independent": {"component": 0.07307363613662951, "modulus": 0.07324976667991413, "tight": 0.07338292350717181, "algebra": 2.4905045504780275e-165, "transport": 0.05610605978539969, "wrongscale": 1.6993853105810121e+44, "ulp_counts": {"zero1_over0": 24, "zero1_over1": 32, "zero0_over0": 24}}, "stored": {"component": 0.07307363613662951, "modulus": 0.07324976667991413, "tight": 0.07338292350717181, "algebra": 2.274183734857094e-165, "transport": 0.05610605978539969, "wrongscale": 1.6993853105810121e+44, "ulp_counts": {"zero1_over0": 48, "zero1_over1": 8, "zero0_over0": 24}}}, "D365": {"affected_master_R_leading_orders": {}, "exporter_and_propagation": {"max_ratio": {"all": 1.7050805748015351e-47, "failed": 0.0, "worst": 0.09000899024769696}, "controls": 8, "words": 294, "C1": 0, "C2": 3.285793108898406e-14}, "independent": {"component": 0.08992859697675129, "modulus": 0.08992867526352498, "tight": 0.09000899024769696, "algebra": 3.139451727709663e-166, "transport": 0.04935421016351733, "wrongscale": 1.660963664385224e+44, "ulp_counts": {"zero1_over0": 16, "zero1_over1": 36, "zero0_over0": 28}}, "stored": {"component": 0.08992859697675129, "modulus": 0.08992867526352498, "tight": 0.09000899024769696, "algebra": 5.426667453752188e-166, "transport": 0.04935421016351733, "wrongscale": 1.660963664385224e+44, "ulp_counts": {"zero1_over0": 16, "zero1_over1": 36, "zero0_over0": 28}}}, "D5381": {"affected_master_R_leading_orders": {"12": -1, "24": -1}, "exporter_and_propagation": {"max_ratio": {"all": 1.0737236837823057e-47, "failed": 6.093102666525954e-70, "worst": 0.08943083882965697}, "controls": 8, "words": 263, "C1": 0, "C2": 1.1412561638179685e-15}, "independent": {"component": 0.08912551898542088, "modulus": 0.08928489369835017, "tight": 0.08943083882965697, "algebra": 5.426657103235053e-166, "transport": 0.04118842464597184, "wrongscale": 1.7534513034831688e+44, "ulp_counts": {"zero1_over0": 16, "zero1_over1": 36, "zero0_over0": 28}}, "stored": {"component": 0.08912551898542088, "modulus": 0.08928489369835017, "tight": 0.08943083882965697, "algebra": 5.46888853473952e-166, "transport": 0.04118842464597184, "wrongscale": 1.7534513034831688e+44, "ulp_counts": {"zero1_over0": 40, "zero1_over1": 12, "zero0_over0": 28}}}, "D5500": {"affected_master_R_leading_orders": {"12": -1, "24": -1}, "exporter_and_propagation": {"max_ratio": {"all": 5.507396985745918e-48, "failed": 7.040493701670666e-71, "worst": 0.07901896028545369}, "controls": 7, "words": 263, "C1": 0, "C2": 2.2635130250500227e-15}, "independent": {"component": 0.0786855541851358, "modulus": 0.07868834515442254, "tight": 0.07901896028545369, "algebra": 2.170662841294021e-165, "transport": 0.05156019651738979, "wrongscale": 2.4562532948212516e+44, "ulp_counts": {"zero1_over0": 16, "zero1_over1": 36, "zero0_over0": 28}}, "stored": {"component": 0.0786855541851358, "modulus": 0.07868834515442254, "tight": 0.07901896028545369, "algebra": 1.0853314206470105e-165, "transport": 0.05156019651738979, "wrongscale": 2.4562532948212516e+44, "ulp_counts": {"zero1_over0": 40, "zero1_over1": 12, "zero0_over0": 28}}}}')
EXPORTER = json.loads('{"D660": {"C1_mismatches": 0, "C1_samples": 3, "C1_graph_failures": 0, "C2_max_scaled_error": 7.735808625095864e-16, "negative_controls_attempted": 8, "negative_controls_detected": 8, "threads": 1, "exporter_complete": true, "words": 263}, "D314": {"C1_mismatches": 0, "C1_samples": 3, "C1_graph_failures": 0, "C2_max_scaled_error": 1.3461748484210946e-15, "negative_controls_attempted": 8, "negative_controls_detected": 8, "threads": 1, "exporter_complete": true, "words": 844}, "D365": {"C1_mismatches": 0, "C1_samples": 3, "C1_graph_failures": 0, "C2_max_scaled_error": 3.285793108898406e-14, "negative_controls_attempted": 8, "negative_controls_detected": 8, "threads": 1, "exporter_complete": true, "words": 294}, "D5381": {"C1_mismatches": 0, "C1_samples": 3, "C1_graph_failures": 0, "C2_max_scaled_error": 1.1412561638179685e-15, "negative_controls_attempted": 8, "negative_controls_detected": 8, "threads": 1, "exporter_complete": true, "words": 263}, "D5500": {"C1_mismatches": 0, "C1_samples": 3, "C1_graph_failures": 0, "C2_max_scaled_error": 2.2635130250500227e-15, "negative_controls_attempted": 8, "negative_controls_detected": 7, "threads": 1, "exporter_complete": true, "words": 263}}')
FAILING_MASTERS = json.loads('{"D660": {"masters": [12, 24], "R_leading_orders": {"12": -1, "24": -1}, "max_graph_allowance_impact": 1.4149090885725171e-70}, "D314": {"masters": [12, 24], "R_leading_orders": {"12": 0, "24": 0}, "max_graph_allowance_impact": 1.4258394387377912e-67}, "D365": {"masters": [], "R_leading_orders": {}, "max_graph_allowance_impact": 0.0}, "D5381": {"masters": [12, 24], "R_leading_orders": {"12": -1, "24": -1}, "max_graph_allowance_impact": 6.093102666525954e-70}, "D5500": {"masters": [12, 24], "R_leading_orders": {"12": -1, "24": -1}, "max_graph_allowance_impact": 7.040493701670666e-71}}')
LEADING_ORDERS = json.loads('{"D660": [-2], "D314": [-1], "D365": [-2], "D5381": [-2], "D5500": [-2]}')
PUBLISHED_DIGESTS = json.loads('{"96f445836b6a19913a9909ccc0bd9704|qqbar-two_loop_born-0": "2118c973a0d5a210d8529a19f61f58aa3f746e713c59f92faf26be0997c0941b", "469a75779ffb735c669c6d44fddb89f7|qqbar-two_loop_born-0": "89f4320ea097931fd82c7d9672f692a7c652c1d21148cd4c926a41eda615dd6c", "2addccf07a855e108c4777fe733fe48b|qqbar-two_loop_born-0": "e88dbf6fc3f66a489d77354eaefa01bb39781ff7057199344f475ee06e67b9d1", "40c8e1b02b8f640dcdec18289ea38bce|gg-two_loop_born-0": "0e3736295933a78aa272ada46ad5497bb88bf63676928323f770465f821f8989", "9610a24a3ac2b8d9e5a3255dd7f7ad1a|gg-two_loop_born-0": "c7c56bd31c2aecc85d9ca2fa226e8b4f2f10ff099b86cf81967957a4c87ccf3d"}')
PRODUCER_DIGESTS = json.loads('{"96f445836b6a19913a9909ccc0bd9704|qqbar-two_loop_born-0": "0dae85792ee196fb887986d7c64d9221d307ed9536c8cba03e4eba1928761bfc", "469a75779ffb735c669c6d44fddb89f7|qqbar-two_loop_born-0": "b3d888ba91ecf1871eebbeba67bbafed68ed7dd05f515b58e4bccc09baedbe58", "2addccf07a855e108c4777fe733fe48b|qqbar-two_loop_born-0": "3c2b0e874fe375bca113ca82c8226966c4242f2f2d0633e4d4ce18e16a6514db", "40c8e1b02b8f640dcdec18289ea38bce|gg-two_loop_born-0": "2dae6eb3b175cf8776930d450a74b16b39133dbc0781bb4d1158eb271b0bf6a2", "9610a24a3ac2b8d9e5a3255dd7f7ad1a|gg-two_loop_born-0": "23c293a997ea0c9edd7cadfadfb540fac7dfeb5a54e9f95cbbace07ae458257e"}')
PREVIOUS_PACKAGES = json.loads('["m8fe7e9b8b1-batchA-22graphs", "m8fe7e9b8b1-batchA-final9-famid", "m8fe7e9b8b1-batchA-crossed17", "m8fe7e9b8b1-batchA-crossed-final18", "m8fe7e9b8b1-batchB2-5line-3graphs", "m8fe7e9b8b1-batchB1-5line-6graphs"]')
PREVIOUS_KEYS = json.loads('[["00be68924160314e9968afc211d38d43", "gg-two_loop_born-0"], ["01111a923b13276d02a696b8f9876ec6", "gg-two_loop_born-0"], ["04491bdcfb1acca871455ed0fa73220d", "gg-two_loop_born-0"], ["08c1afb56ee50a6de6363e194f9e8c4a", "gg-two_loop_born-0"], ["0d5fcfe929e8095171c49ce8385f3bca", "gg-two_loop_born-0"], ["0e47c273b3f6a0a4bd650bb19387e74b", "qqbar-two_loop_born-0"], ["0e846c14b2df063635611eb65587afbb", "gg-two_loop_born-0"], ["171deac72e964e9cccd1e3888f58f361", "gg-two_loop_born-0"], ["1885e48acefeafa65d0b17626e1d9343", "gg-two_loop_born-0"], ["1a4ae7df2c770bc5d9e6dae91ab633ae", "gg-two_loop_born-0"], ["1a770237fde102ae970480b97a951131", "qqbar-two_loop_born-0"], ["1be31f3189dc9ee3987fccfd9535ab18", "gg-two_loop_born-0"], ["24358ba8869e043aa8d9531da1943e57", "gg-two_loop_born-0"], ["24d8005359eb4de00dddc4365d123f3d", "gg-two_loop_born-0"], ["26e7042efd035b1c47b67d75eac32a17", "gg-two_loop_born-0"], ["2c3f1ea7013ca00754dd8fbbf51c9d34", "gg-two_loop_born-0"], ["36fcfad3610e7f8fc90f9dc9afc97afc", "gg-two_loop_born-0"], ["372776e6b6c34852b244134b376cfda5", "qqbar-two_loop_born-0"], ["3ec52c4d31d0719d3310417e007e79ea", "gg-two_loop_born-0"], ["43b4574d9b9537f8aedc5ae469a01f77", "gg-two_loop_born-0"], ["43eb040d46806fb33597d610ec58ee3a", "qqbar-two_loop_born-0"], ["45aa743b5782685a45c566619cff6c3f", "gg-two_loop_born-0"], ["48150c150a428766dc513532e21fa1dd", "qqbar-two_loop_born-0"], ["4c492169975ca00ebd335f95c86be13d", "qqbar-two_loop_born-0"], ["5481901913d3fda1b040fcf92c353a5c", "gg-two_loop_born-0"], ["55dac56fcc855f0f8a939b534a6c65d2", "qqbar-two_loop_born-0"], ["5a4b9d2cbe8661791e209b40f7741544", "qqbar-two_loop_born-0"], ["5b406c7d5fbff2b5f2efc40f9371811c", "gg-two_loop_born-0"], ["602cac75f1603c7e3462496a5a0384cb", "gg-two_loop_born-0"], ["66d232f8c21ced6d12091e965db696fc", "qqbar-two_loop_born-0"], ["69d6a5e46f42aa61b751ae9b3f9325d2", "gg-two_loop_born-0"], ["6a55206008a13f349e8c1896884b7dbd", "gg-two_loop_born-0"], ["6a8682bc75e11e950af1bb261f179c3a", "gg-two_loop_born-0"], ["6e2327d31efc5ad9bcfdca7927f02f3a", "gg-two_loop_born-0"], ["73002dc6d69710b103c1c15b13597d60", "qqbar-two_loop_born-0"], ["756e301b96f4b235afc45efa456dfc20", "gg-two_loop_born-0"], ["7af5d401f19658bb040eb271b6ff71f4", "gg-two_loop_born-0"], ["7f170aac7bc29e557ba5d7f02e9c9c74", "gg-two_loop_born-0"], ["8091510675166ecad8791ff42cb79177", "gg-two_loop_born-0"], ["80c7e1a152ff2b59340efe8b42f5e100", "gg-two_loop_born-0"], ["821399414838a721bdea02fb29dc17f8", "gg-two_loop_born-0"], ["8385d479df8481c7e979e0a2d5b568e6", "gg-two_loop_born-0"], ["881265a91cad18b5cdd979e7d5f11a08", "gg-two_loop_born-0"], ["92fe18e5d2db46126bd8f180520ff43f", "gg-two_loop_born-0"], ["9b07fe8b7d14bf6a0a675bb86e13504b", "gg-two_loop_born-0"], ["9c90691038567708b7a89fada721c165", "gg-two_loop_born-0"], ["9e2336ee0de6cefb18eef67f9f079752", "gg-two_loop_born-0"], ["9fed3bfa50710ed704a6383f36778048", "gg-two_loop_born-0"], ["a6096d4770a41f93d5ebf2da51ab7434", "gg-two_loop_born-0"], ["a804e0a8862e808365261a149230a586", "qqbar-two_loop_born-0"], ["abec0646d9a642364ec9eaf8be99544f", "gg-two_loop_born-0"], ["afdc671d077932f9c0822b7cfc760e12", "gg-two_loop_born-0"], ["b027c4082dc5d441acf007f3e38433a4", "qqbar-two_loop_born-0"], ["b3ec3e0421c5442b1d935fcf18a465f2", "qqbar-two_loop_born-0"], ["b4c45f839c57b04940fd917ef26f8b00", "qqbar-two_loop_born-0"], ["b80ee385b29b9fc00edc4110cfa30bd9", "gg-two_loop_born-0"], ["c0ed4906f40eb59e99b727ca8bc8a7bf", "gg-two_loop_born-0"], ["c469b468d54ae5243cf508aff489d7a9", "gg-two_loop_born-0"], ["c5e095d0ee566078078b9b9144cc965b", "qqbar-two_loop_born-0"], ["cd061fdad08ffb022634c986ada6de7f", "gg-two_loop_born-0"], ["ceda5475c88a4d631a0f0ad399ea7ffc", "gg-two_loop_born-0"], ["d4a8b8d41bdc8cb37884903945aa38ce", "qqbar-two_loop_born-0"], ["d98dd3ca77c7691ee10d085503ca8da1", "qqbar-two_loop_born-0"], ["dc9830cee3a3c13ea674da7f9aed896f", "gg-two_loop_born-0"], ["df81138ff4887f81d0604e01aecad028", "qqbar-two_loop_born-0"], ["e254016a304c10f1e15d29e21b751240", "gg-two_loop_born-0"], ["e299e8b5e064c5402bc9dce62d37254f", "gg-two_loop_born-0"], ["e8684caa3f396ee0a21c6ad358fd4c0d", "gg-two_loop_born-0"], ["e968f71272622422a9b3614780a2b4af", "gg-two_loop_born-0"], ["f1f3925e1229c6f74287e65b15cea62a", "gg-two_loop_born-0"], ["f23f2225692afe8a433f57b163abd7b5", "qqbar-two_loop_born-0"], ["f5c0b06f2ef9642d4416f8d92dbf42ac", "gg-two_loop_born-0"], ["f7495afe6737a1103a17a142b39b0cc5", "gg-two_loop_born-0"], ["f8a3e59416fb47dcc0170c298e22b31b", "gg-two_loop_born-0"], ["fe75820a3dbd62f4c88fd264fae36459", "gg-two_loop_born-0"]]')
ALLOW_LIST = json.loads('[]')
OVERLAP_KEYS = json.loads('["signed_matches_above_16_digits", "unsigned_matches_above_16_digits", "unexplained_matches_above_16_digits", "graph_id_overlap", "dashboard_key_collisions", "gzip_unreadable", "published_value_bearing_records", "internal_matches_above_16_digits_between_graphs", "allow_list_entries", "max_common_significant_digits_elsewhere"]')
OVERLAP_NUMBERS = json.loads('[0, 0, 0, 0, 0, 0, 0, 0, 0, 16]')
CATALOGUE_OVERLAP = json.loads('{"scope": "every tracked file of the repository at the base revision (benchmarks/, dashboard/ and all other directories; gzip members decompressed); run by the release steward before the commit", "base_revision": "ac012795cc58c83cf4c6a89b0a62b4d76f71c81b", "files_scanned": 6199, "gzip_files": 1682, "components": 312, "rule": "every Re and Im component with at least 15 significant digits of every printed entry (eps^-8..eps^1, 4 charts, numerical zeros included) of the 5 graphs is compared with every digit run of 16 or more characters [0-9.] (sign kept, dots removed, leading zeros stripped) whose first 15 significant digits agree; an agreement in more than 16 significant digits is a match (signed: same sign; unsigned: opposite sign); the allow-list is empty, so every match would block the release", "match_threshold_significant_digits": 17, "signed_matches_above_16_digits": 0, "unsigned_matches_above_16_digits": 0, "unexplained_matches_above_16_digits": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "gzip_unreadable": 0, "published_value_bearing_records": 0, "internal_matches_above_16_digits_between_graphs": 0, "allow_list_entries": 0, "max_common_significant_digits_elsewhere": 16, "near_coincidences_15_to_16_digits": {"digit_runs": 204, "files": 17, "note": "all are agreements of the leading nonzero pole coefficients (Re eps^-2 of D660, D365, D5381, D5500; Re and Im eps^-1 of D314) with binary64-printed values of other benchmarks in at most 16 significant digits; none reaches the 17-digit match threshold"}, "previously_published_family_keys": 75, "stable_id_metadata_references": {"benchmarks": {"benchmarks/gg-factorized-top-current (gzip routing fixture)": 2, "benchmarks/qqbar-heavy-bubble-chains/fixtures/routes-single-heavy.json.gz": 1, "benchmarks/qqbar-heavy-bubble-chains/results.json": 1}, "dashboard": {"dashboard/data.json": 5, "dashboard/remaining/gg-two_loop_born-0-items.jsonl": 2, "dashboard/remaining/qqbar-two_loop_born-0-items.jsonl": 3}}, "stable_id_metadata_note": "the 5 stable ids occur 14 times without values: 4 under benchmarks/ (a gzip routing fixture of graph topologies naming D5381 and D5500, a qqbar routing fixture and a census listing naming D314) and 10 in the dashboard tables (status not_started); 0 value-bearing records"}')
METADATA_REFS = json.loads('{"benchmarks": {"benchmarks/gg-factorized-top-current (gzip routing fixture)": 2, "benchmarks/qqbar-heavy-bubble-chains/fixtures/routes-single-heavy.json.gz": 1, "benchmarks/qqbar-heavy-bubble-chains/results.json": 1}, "dashboard": {"dashboard/data.json": 5, "dashboard/remaining/gg-two_loop_born-0-items.jsonl": 2, "dashboard/remaining/qqbar-two_loop_born-0-items.jsonl": 3}}')
SUMMARY_SCOPE = json.loads('"5 n_l^0 graphs (3 qqbar-two_loop_born-0: D660, D314, D365; 2 gg-two_loop_born-0: D5381, D5500) of family M8fe7e9b8b1 in the crossed FamHeavy chart on 5-line masters, archived 500 GeV point, key (stable_id, cell), 4 charts x eps^-8..eps^0 (180 entries) + eps^1 (20, supplementary); graph values only, the complete 105-master bank is withheld"')



class Fail(Exception):
    pass


def sha(b):
    return hashlib.sha256(b).hexdigest()


def canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()


def graph_block(g):
    """The published numbers of one graph."""
    return {"values": g["values"], "eps1_supplementary": g["eps1_supplementary"]}


def producer_block(g):
    """The same numbers under the producer's chart keys (numbers are copied verbatim; only keys are renamed)."""
    return {"values": {PRODUCER_CHART[c]: g["values"][c] for c in CHARTS},
            "eps1_supplementary": {PRODUCER_CHART[c]: g["eps1_supplementary"][c] for c in CHARTS}}


def sigdigits(s):
    return s.lstrip("-").split("e")[0].replace(".", "").lstrip("0")


def lcp(a, b):
    k, n = 0, min(len(a), len(b))
    while k < n and a[k] == b[k]:
        k += 1
    return k


def popcount(n):
    return bin(n).count("1")


def all_failed():
    return [x for k in TOP_FAILED_KEYS for x in FAILED_LISTS[k]]


# ---------------------------------------------------------------- constants
def gamma_euler(prec):
    """Brent-McMillan (algorithm B1): gamma = A/B with A_0 = -ln n, error O(exp(-4n))."""
    with localcontext() as c:
        c.prec = prec + 20
        n = int(prec * 2.3026 / 4) + 10
        a = -D(n).ln()
        b = D(1)
        A, B = a, b
        k = 1
        while True:
            b = b * n * n / (k * k)
            a = (a * n * n / k + b) / k
            A += a
            B += b
            if b < D(10) ** (-(prec + 15)) * B and k > n:
                break
            k += 1
        return +(A / B)


_CONST = {}


def chart_constants():
    if not _CONST:
        with localcontext() as c:
            c.prec = PREC
            gE = gamma_euler(PREC)
            mt = D(MT_NUM) / D(MT_DEN)
            L = -2 * mt.ln()                             # ln(1/m_t^2)
            _CONST["v"] = ({"raw|mu=mt": -2 * gE, "exp|mu=mt": D(0), "raw|mu2=1": 2 * L - 2 * gE, "exp|mu2=1": 2 * L}, gE, L, mt)
    return _CONST["v"]


# ---------------------------------------------------------------- checks
class Ctx:
    def __init__(self, files, write_mode=False, control=False, extra=None):
        self.files = files
        self.write_mode = write_mode
        self.control = control
        self.extra = extra or {}          # virtual repository files (negative controls of the overlap guard)
        self.j = {}
        self.results = {}

    def json(self, name):
        if name not in self.j:
            if name not in self.files:
                raise Fail("missing file %s" % name)
            try:
                self.j[name] = json.loads(self.files[name].decode("utf-8"))
            except Exception as e:
                raise Fail("%s does not parse: %s" % (name, e))
        return self.j[name]


def entries(g):
    """Every printed complex entry: 4 charts x eps^-8..eps^0 plus the supplementary eps^1."""
    for ch in CHARTS:
        for o in ORDERS:
            yield ch, o, g["values"][ch][str(o)]
        yield ch, 1, g["eps1_supplementary"][ch]


def c_manifest(ctx):
    fails, compared = [], 0
    files = ctx.files
    if "MANIFEST.sha256" in files and not ctx.write_mode:
        listed = {}
        for line in files["MANIFEST.sha256"].decode("utf-8").splitlines():
            m = re.match(r"^([0-9a-f]{64})  (\S+)$", line)
            if not m:
                fails.append("bad MANIFEST line %r" % line)
                continue
            listed[m.group(2)] = m.group(1)
        if sorted(listed) != sorted(FILES):
            fails.append("MANIFEST lists %s, expected %s" % (sorted(listed), sorted(FILES)))
        for p, h in listed.items():
            compared += 1
            if p not in files:
                fails.append("MANIFEST names missing file %s" % p)
            elif sha(files[p]) != h:
                fails.append("sha256 mismatch for %s" % p)
    elif not ctx.write_mode:
        fails.append("MANIFEST.sha256 missing")
    man = ctx.json("manifest.json")
    for p in PINNED_BY_MANIFEST_JSON:
        compared += 1
        if p not in files or man.get("files_sha256", {}).get(p) != sha(files[p]):
            fails.append("manifest.json files_sha256 mismatch for %s" % p)
    compared += 5
    if man.get("inputs_sha256") != INPUT_PINS or len(INPUT_PINS) != 5 or not all(HEX64.match(v) for v in INPUT_PINS.values()):
        fails.append("manifest.json input pins differ from the 5 pinned producer and review inputs")
    if man.get("inputs_content_sha256") != INPUT_CONTENT_PINS:
        fails.append("manifest.json input content pins differ")
    if (man.get("producer_model"), man.get("reviewer_model"), man.get("release_steward_model"), man.get("base_revision")) != (PRODUCER, REVIEWER, PRODUCER, BASE_REVISION):
        fails.append("manifest.json credits or base revision changed")
    if man.get("inputs_roles") != INPUT_ROLES or "withheld" not in INPUT_ROLES.get("producer_masters", "").lower():
        fails.append("manifest.json input roles changed (the master bank pin is provenance only)")
    if man.get("shipped_files") != sorted(FILES + ["MANIFEST.sha256"]) or len(man.get("shipped_files", [])) != 8:
        fails.append("manifest.json shipped file list is not the 8-file layout")
    return fails, compared, {"manifest_lines": len(FILES), "manifest_json_file_pins": len(PINNED_BY_MANIFEST_JSON),
                             "input_pins": len(INPUT_PINS), "input_content_pins": sum(1 for v in INPUT_CONTENT_PINS.values() if v)}


def c_schema(ctx):
    fails, compared = [], 0
    for name, sch in SCHEMAS.items():
        if ctx.write_mode and name == "verification_summary.json":
            continue
        compared += 1
        if ctx.json(name).get("schema") != sch:
            fails.append("%s schema is %r, expected %r" % (name, ctx.json(name).get("schema"), sch))
    r = ctx.json("results.json")
    for k in RESULTS_KEYS:
        compared += 1
        if k not in r:
            fails.append("results.json lacks %s" % k)
    compared += 1
    if list(r)[:3] != ["schema", "package", "failed_or_unmet_first"]:
        fails.append("results.json does not put failed_or_unmet_first first after schema and package")
    for g in r.get("graphs", []):
        name = g.get("display_name")
        for k in GRAPH_KEYS:
            compared += 1
            if k not in g:
                fails.append("graph %s lacks %s" % (name, k))
        for part in ("values", "eps1_supplementary"):
            compared += 1
            if not isinstance(g.get(part), dict) or sorted(g[part]) != sorted(CHARTS):
                fails.append("graph %s %s charts are not the 4 public charts" % (name, part))
        for ch in CHARTS:
            compared += 1
            if sorted(g.get("values", {}).get(ch, {}), key=int) != [str(o) for o in ORDERS]:
                fails.append("graph %s chart %s orders are not eps^-8..eps^0" % (name, ch))
    return fails, compared, {"json_files": len(SCHEMAS) - (1 if ctx.write_mode else 0), "charts": CHARTS,
                             "kept_orders": "eps^-8..eps^-5 (vanishing checks), eps^-4..eps^0 (science), eps^1 (supplementary, all 5 graphs)"}


def c_identity(ctx):
    fails, compared = [], 0
    r, idn, cat = ctx.json("results.json"), ctx.json("identity.json"), ctx.json("catalogue_entries.json")
    gs = r["graphs"]
    keys = [(g["key"]["stable_id"], g["key"]["cell"]) for g in gs]
    compared += 2
    if len(gs) != len(ORDER):
        fails.append("graph count %d != %d" % (len(gs), len(ORDER)))
    if [g["display_name"] for g in gs] != ORDER:
        fails.append("graph order/names %s differ from the certified list" % [g["display_name"] for g in gs])
    by_cell = {}
    for g in gs:
        sid, cell, name = g["key"]["stable_id"], g["key"]["cell"], g["display_name"]
        by_cell[cell] = by_cell.get(cell, 0) + 1
        compared += 8
        if not HEX32.match(sid):
            fails.append("stable_id %r is not 32 hex" % sid)
        if STABLE_IDS.get(name) != [sid, cell]:
            fails.append("graph %s key (%s, %s) is not the certified key" % (name, sid, cell))
        if g.get("integral_family") != FAMILY or g.get("integral_chart") != CHART:
            fails.append("graph %s family/chart %r/%r" % (name, g.get("integral_family"), g.get("integral_chart")))
        if TOPS.get(name) != [g.get("lines"), g.get("top_mask"), g.get("five_line_masks"), g.get("system"), g.get("words")]:
            fails.append("graph %s top lines/mask/5-line masks/system/words changed" % name)
        if not isinstance(g.get("top_mask"), int) or popcount(g["top_mask"]) != g.get("lines") or g.get("lines") != 6:
            fails.append("graph %s top mask %r does not have %r = 6 lines" % (name, g.get("top_mask"), g.get("lines")))
        if not all(isinstance(m, int) and popcount(m) == 5 and (m & g["top_mask"]) == m for m in g.get("five_line_masks", [None])):
            fails.append("graph %s 5-line masks %r are not 5-line sub-sectors of the top" % (name, g.get("five_line_masks")))
        if g.get("channel") != cell.split("-")[0]:
            fails.append("graph %s channel %r" % (name, g.get("channel")))
        if g.get("exact_zero") is not False:
            fails.append("graph %s exact_zero is not false" % name)
    compared += 1
    if by_cell != CELLS:
        fails.append("per-cell counts %s != %s" % (by_cell, CELLS))
    compared += 2
    if len(set(keys)) != len(keys):
        fails.append("duplicate (stable_id, cell) keys: %d" % (len(keys) - len(set(keys))))
    names = [(g["display_name"], g["key"]["cell"]) for g in gs]
    if len(set(names)) != len(names):
        fails.append("duplicate (display_name, cell)")
    ikeys = [(x["stable_id"], x["cell"]) for x in idn.get("graphs", [])]
    mkeys = [(x["stable_id"], x["cell"]) for x in cat.get("dashboard_moves", {}).get("graphs", [])]
    compared += 2
    if sorted(ikeys) != sorted(keys):
        fails.append("identity.json keys differ from results.json")
    if sorted(mkeys) != sorted(keys):
        fails.append("catalogue_entries.json dashboard moves differ from results.json")
    for x in idn.get("graphs", []):
        compared += 1
        if x.get("status_at_base_revision") != "not_started":
            fails.append("%s status at base revision is %r" % (x.get("display_name"), x.get("status_at_base_revision")))
    for x in cat.get("dashboard_moves", {}).get("graphs", []):
        compared += 1
        if x.get("from") != "not_started" or x.get("to") != "complete (release with label)":
            fails.append("bad dashboard move for %s" % x.get("display_name"))
    compared += 3
    if idn.get("dashboard_counts") != COUNTS:
        fails.append("identity.json dashboard_counts %s != %s" % (idn.get("dashboard_counts"), COUNTS))
    b, a = COUNTS["before"], COUNTS["after"]
    if (b["total_complete"], a["total_complete"], a["total_graphs"]) != (2486, 2491, 4482) or "%.1f%%" % (100.0 * a["total_complete"] / a["total_graphs"]) != "55.6%":
        fails.append("pinned recount is not 2,486 -> 2,491 / 4,482 = 55.6%")
    if b["total_complete"] + len(set(keys)) != a["total_complete"]:
        fails.append("total recount %d + %d != %d" % (b["total_complete"], len(set(keys)), a["total_complete"]))
    for cell, n in by_cell.items():
        compared += 1
        if b[cell][0] + n != a[cell][0]:
            fails.append("cell recount %s" % cell)
    pend = idn.get("pending_moves_of_previous_packages", [])
    compared += 3
    if [[p.get("package"), p.get("graphs"), p.get("overlap_with_this_package")] for p in pend] != PENDING:
        fails.append("pending packages %s" % [p.get("package") for p in pend])
    if sum(p[1] for p in PENDING) + idn.get("dashboard_snapshot_total_complete", 0) != b["total_complete"] or idn.get("dashboard_snapshot_total_complete") != SNAPSHOT_TOTAL:
        fails.append("dashboard snapshot + pending moves != pre-release count")
    if cat.get("dashboard_moves", {}).get("applies_after") != [p[0] for p in PENDING]:
        fails.append("catalogue_entries.json applies_after differs from the pending packages")
    compared += 3
    if idn.get("family_census") != FAMILY_CENSUS or r.get("family_census") != FAMILY_CENSUS:
        fails.append("family census changed")
    if (FAMILY_CENSUS["public_before_this_package"] + len(ORDER), FAMILY_CENSUS["public_after"], FAMILY_CENSUS["open_after"],
            FAMILY_CENSUS["dashboard_n_l0_graphs_of_family"]) != (80, 80, 60, 140):
        fails.append("family census arithmetic changed (75 + 5 = 80 / 140, 60 open)")
    cc = CROSSED_CENSUS
    if idn.get("crossed_5line_census") != cc or r.get("crossed_5line_census") != cc or cc["targets"] != 25 or \
            sorted(cc["harvested"]) != sorted(ORDER) or len(cc["not_harvested"]) != 20 or len(set(cc["not_harvested"]) & set(ORDER)) or \
            cc["famheavy"]["targets"] != 15 or cc["famheavy"]["public_after"] != 5:
        fails.append("crossed 5-line census changed (25 targets, 5 harvested, 20 not harvested)")
    d = r.get("dispositions", {})
    compared += 1
    if d != {"release-with-label": len(ORDER), "release": 0, "withhold": 0, "master_bank": "withhold"}:
        fails.append("dispositions %s" % d)
    for g in gs:
        compared += 1
        if g.get("disposition") != "release-with-label":
            fails.append("graph %s disposition %r" % (g["display_name"], g.get("disposition")))
    return fails, compared, {"graphs": len(gs), "per_cell": by_cell, "duplicates": len(keys) - len(set(keys)),
                             "public_two_loop_counts": "%d -> %d / %d (%.1f%%)" % (b["total_complete"], a["total_complete"], a["total_graphs"], 100.0 * a["total_complete"] / a["total_graphs"]),
                             "gg-two_loop_born-0": "%d -> %d / %d" % (b["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][1]),
                             "qqbar-two_loop_born-0": "%d -> %d / %d" % (b["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][1]),
                             "family_M8fe7e9b8b1_public": "75 -> 80 / 140 (60 open)", "crossed_5line": "5 / 25 harvested and released (FamHeavy 5 / 15)"}


def c_labels(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    readme = ctx.files.get("README.md", b"").decode("utf-8")
    cat = ctx.json("catalogue_entries.json")
    compared += 11
    if len(STANDING_LABELS) != 7 or r.get("standing_labels") != STANDING_LABELS:
        fails.append("results.json standing_labels differ from the 7 certified labels")
    if r.get("bank_labels") != BANK_LABELS or len(BANK_LABELS) != 1:
        fails.append("results.json bank labels differ")
    if r.get("standing_notes") != STANDING_NOTES:
        fails.append("results.json standing notes differ")
    if r.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
        fails.append("results.json additional_labels_by_graph differ from the certification")
    if r.get("label_rule") != LABEL_RULE or r.get("release_authorization") != AUTHORIZATION or r.get("scope_note") != SCOPE_NOTE:
        fails.append("results.json rule, authorization or scope note changed")
    for k, v in FAILED_LISTS.items():
        if r.get(k) != v:
            fails.append("results.json %s differs from the pinned record" % k)
    if r.get("failed_or_unmet_first") != all_failed():
        fails.append("results.json failed_or_unmet_first is not review + producer + producer results + release steward items")
    if [[x.get("record"), x.get("verdict"), x.get("authorization")] for x in r.get("review_records", [])] != REVIEW_RECORDS:
        fails.append("results.json review records changed")
    if (r.get("producer_model"), r.get("reviewer_model"), r.get("release_steward_model"), r.get("verdict")) != (PRODUCER, REVIEWER, PRODUCER, VERDICT):
        fails.append("results.json credits or verdict changed")
    if r.get("credits") != CREDITS:
        fails.append("results.json credits record changed")
    if sorted(r.get("findings", {})) != sorted(FINDING_KEYS):
        fails.append("results.json findings keys %s" % sorted(r.get("findings", {})))
    # the mandatory disclosed labels: verbatim in README.md, results.json, identity.json, manifest.json and catalogue_entries.json
    compared += 2
    if len(DISCLOSED_LABELS) != 3 or any(not isinstance(x, str) or len(x) < 80 for x in DISCLOSED_LABELS):
        fails.append("disclosed labels are not the 3 mandatory texts")
    for name in LABELLED_JSON:
        compared += 1
        if ctx.json(name).get("disclosed_labels") != DISCLOSED_LABELS:
            fails.append("%s disclosed_labels differ from the 3 mandatory texts" % name)
    for t in DISCLOSED_LABELS:
        compared += 1
        if t not in readme:
            fails.append("README.md lacks disclosed label %r" % t[:50])
    for g in r["graphs"]:
        compared += 2
        if g.get("labels") != STANDING_LABELS + BANK_LABELS:
            fails.append("graph %s does not carry the 7 standing labels and the bank label" % g.get("display_name"))
        if g.get("additional_labels") != ADDITIONAL_LABELS.get(g.get("display_name")):
            fails.append("graph %s additional labels differ from the certification" % g.get("display_name"))
    lab = cat.get("labels", {})
    compared += 5
    if lab.get("standing_labels") != STANDING_LABELS or lab.get("standing_notes") != STANDING_NOTES or lab.get("bank_labels") != BANK_LABELS:
        fails.append("catalogue_entries.json standing labels, notes or bank labels differ")
    if lab.get("additional_labels_by_graph") != ADDITIONAL_LABELS or lab.get("label_rule") != LABEL_RULE:
        fails.append("catalogue_entries.json per-graph labels or rule differ")
    if any(lab.get(k) != v for k, v in FAILED_LISTS.items()) or lab.get("failed_or_unmet_first") != all_failed():
        fails.append("catalogue_entries.json failed_or_unmet_first lists differ")
    if lab.get("cross_id_overlap") != CATALOGUE_OVERLAP:
        fails.append("catalogue_entries.json overlap record differs")
    if len(cat.get("sources", [])) != 7:
        fails.append("catalogue_entries.json sources")
    compared += 2
    idn, man = ctx.json("identity.json"), ctx.json("manifest.json")
    if idn.get("failed_or_unmet_first") != all_failed() or man.get("failed_or_unmet_first") != all_failed():
        fails.append("identity.json or manifest.json failed_or_unmet_first differs")
    if list(idn)[:2] != ["schema", "failed_or_unmet_first"] or list(man)[:2] != ["schema", "failed_or_unmet_first"]:
        fails.append("identity.json or manifest.json does not put failed_or_unmet_first first")
    docs = [("results.json", json.dumps(r, ensure_ascii=False)), ("README.md", readme), ("catalogue_entries.json", json.dumps(cat, ensure_ascii=False))]
    if not ctx.write_mode:
        s = ctx.json("verification_summary.json")
        docs.append(("verification_summary.json", json.dumps(s, ensure_ascii=False)))
        compared += 5
        if s.get("standing_labels") != STANDING_LABELS or s.get("bank_labels") != BANK_LABELS or s.get("disclosed_labels") != DISCLOSED_LABELS:
            fails.append("verification_summary.json standing, bank or disclosed labels differ")
        if s.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
            fails.append("verification_summary.json additional labels differ")
        if s.get("standing_notes") != STANDING_NOTES or s.get("scope_note") != SCOPE_NOTE:
            fails.append("verification_summary.json standing notes or scope note differ")
        if any(s.get(k) != v for k, v in FAILED_LISTS.items()):
            fails.append("verification_summary.json failed_or_unmet_first lists differ")
        if s.get("failed_or_unmet_first") != all_failed() or list(s)[:2] != ["schema", "failed_or_unmet_first"]:
            fails.append("verification_summary.json failed_or_unmet_first differs or is not first")
    texts = STANDING_LABELS + BANK_LABELS + DISCLOSED_LABELS + STANDING_NOTES + [LABEL_RULE, AUTHORIZATION, SCOPE_NOTE] + all_failed()
    for name, text in docs:
        for t in texts:
            compared += 1
            if t not in text:
                fails.append("%s lacks pinned text %r" % (name, t[:50]))
        for gname, labs in ADDITIONAL_LABELS.items():
            for t in labs:
                compared += 1
                if t not in text:
                    fails.append("%s lacks additional label of %s" % (name, gname))
        for who in (PRODUCER, REVIEWER, VERDICT):
            compared += 1
            if who not in text:
                fails.append("%s lacks %r" % (name, who))
    # README: section order (failed_or_unmet_first first) and per-graph sections
    compared += 3
    i_failed, i_dis, i_q = readme.find("## failed_or_unmet_first"), readme.find("## Disclosed labels"), readme.find("## Quantity and charts")
    if not (0 < i_failed < i_dis < i_q) or readme.find("\n## ") != i_failed - 1:
        fails.append("README.md does not open with the failed_or_unmet_first section followed by the disclosed labels")
    if any(x not in readme[i_failed:i_dis] for x in all_failed()):
        fails.append("README.md failed_or_unmet_first section lacks an item")
    if any(t not in readme[i_dis:i_q] for t in DISCLOSED_LABELS):
        fails.append("README.md disclosed-labels section lacks a label")
    for gname in ORDER:
        labs = ADDITIONAL_LABELS.get(gname, [])
        m = re.search(r"^#### %s\b(.*?)(?=^#### |^## |\Z)" % re.escape(gname), readme, re.S | re.M)
        compared += 1 + len(labs)
        if not m:
            fails.append("README.md lacks the section of %s" % gname)
            continue
        for t in labs:
            if t not in m.group(1):
                fails.append("README.md section %s lacks additional label %r" % (gname, t[:50]))
    for k in FINDING_KEYS:
        compared += 1
        if ("(%s)" % k[0]) not in readme:
            fails.append("README.md lacks finding (%s)" % k[0])
    return fails, compared, {"standing_labels": len(STANDING_LABELS), "bank_labels": len(BANK_LABELS), "disclosed_labels": len(DISCLOSED_LABELS),
                             "standing_notes": len(STANDING_NOTES), "additional_labels": sum(len(v) for v in ADDITIONAL_LABELS.values()),
                             "failed_or_unmet_first_items": {k: len(v) for k, v in FAILED_LISTS.items()},
                             "producer": PRODUCER, "reviewer": REVIEWER, "verdict": VERDICT, "findings": len(FINDING_KEYS)}


def c_findings(ctx):
    """The certification numbers that the disclosed labels quote, re-derived from the pinned review record."""
    fails, compared = [], 0
    r = ctx.json("results.json")
    f = r.get("findings", {})
    a, b, c, d, e, g7, h = (f.get(k, {}) for k in FINDING_KEYS)
    bank = BANK_RECORD
    compared += 12
    if [a.get(k) for k in ("covers_graphs", "crossed_5line_targets", "crossed_5line_harvested", "crossed_5line_not_harvested", "family_graphs", "family_public_before", "family_public_after", "family_open_after")] != F_PIN["a"]:
        fails.append("finding (a) inventory changed")
    if b.get("bank") != bank or b.get("bank_labels") != BANK_LABELS or b.get("disposition") != "withhold" or b.get("shipped") is not False:
        fails.append("finding (b) master bank record changed or bank not withheld")
    fl = {(x[0], x[1]): x[2] for x in bank["failures"]}
    if sorted(fl) != [(12, -4), (12, -3), (24, -4), (24, -3)] or "%.2f" % fl[(12, -4)] != "852.66" or "%.2f" % fl[(12, -3)] != "372.86" or \
            fl[(24, -4)] != fl[(12, -4)] or fl[(24, -3)] != fl[(12, -3)]:
        fails.append("bank failures are not masters 12 and 24 at eps^-4 / eps^-3 with 852.66x / 372.86x")
    if bank["verified_common_orders"] != [-2, 3] or bank["new_17_verified_orders"] != [-4, 3] or bank["remaining_103_verified_orders"] != [-4, 3] or \
            bank["counts"] != {"total": 105, "flowed": 88, "verbatim": 17, "new_five_line": 17} or bank["full_bank_certified_range"] is not None:
        fails.append("bank verified ranges or counts changed")
    if not (bank["new"]["total"][0] < 1) or "%.4f" % bank["new"]["total"][0] != "0.0562":
        fails.append("new 5-line masters maximum serialization ratio is not 0.0562 (below 1)")
    worst_failed = max(REVIEW_GRAPHS[n]["exporter_and_propagation"]["max_ratio"]["failed"] for n in ORDER)
    if not worst_failed <= 1.43e-67 or "%.2e" % worst_failed != "1.43e-67":
        fails.append("maximum graph impact of the failing bank coefficients is not <= 1.43e-67")
    cal = bank["calibration"]["H241"]["calibration"][0]
    if "%.3f" % cal != "11.958" or bank["reset352_detected"] is not False:
        fails.append("H241 calibration 11.958x or 352-bit reset record changed")
    m8c = bank["M8C"]["below_50"]
    if len(m8c) != 5 or not all(x[2] < 50 and x[3] <= 1 for x in m8c) or len({x[1] for x in m8c}) != 4:
        fails.append("M8C record is not 5 comparisons (4 distinct indices) below 50 digits within the M8C allowances")
    if c.get("algebra") != ALGEBRA or ALGEBRA["A5_mismatches"] != 0 or ALGEBRA["graph_mismatches"] != 0:
        fails.append("finding (c) algebra record changed")
    ctrl = {n: REVIEW_GRAPHS[n]["exporter_and_propagation"]["controls"] for n in ORDER}
    if c.get("exporter_controls_by_graph") != ctrl or [n for n in ORDER if ctrl[n] != 8] != ["D5500"] or ctrl["D5500"] != 7 or \
            c.get("single_numerator_implementation") is not True or c.get("D5500_applicable_controls") != [7, 7]:
        fails.append("finding (c) exporter controls changed (D5500 7/8, 7/7 applicable; all others 8/8)")
    ulp = CONTRACTIONS["ulp"]["stored"]
    if d.get("contractions") != CONTRACTIONS or ulp["nonzero"] != 136 or ulp["nonzero_excess"] != 0 or CONTRACTIONS["zero_floor_failures"] != 0 or \
            not ulp["max_nonzero_ulp"] < 0.5:
        fails.append("finding (d) contraction record changed (0 / 136 nonzero components above 0.5 ULP, 0 zero-floor failures)")
    mod = max(REVIEW_GRAPHS[n]["independent"]["modulus"] for n in ORDER)
    compared += 4
    if "%.6f" % mod != "0.089929" or "%.6f" % CONTRACTIONS["modulus"] != "0.089929":
        fails.append("worst graph modulus ratio is not 0.089929")
    if e.get("review_controls") != REVIEW_CONTROLS or e.get("producer_controls_all_fire") is not True or \
            not (REVIEW_CONTROLS["NC1_2x_master96_minus3"] > 1 and REVIEW_CONTROLS["NC2_flip_log_minus_s12_master94_relative_shift"] > 1 and
                 min(REVIEW_CONTROLS["NC3_flipped_numerator_nonzero_residual_counts"]) > 0 and REVIEW_CONTROLS["NC4_half_scale_exponent_ratio"] > 1):
        fails.append("finding (e) negative controls changed")
    if g7.get("review_overlap") != REVIEW_OVERLAP or REVIEW_OVERLAP["files"] != 3997 or REVIEW_OVERLAP["cross_id_matches"] != 0 or \
            REVIEW_OVERLAP["allow_list"] != [] or REVIEW_OVERLAP["same_id_value_records"] != 0 or g7.get("release_steward_scan") != CATALOGUE_OVERLAP:
        fails.append("finding (f) overlap record changed (0 overlaps across 3,997 files, empty allow-list)")
    if h.get("remote_runs") != 0 or h.get("cost_chf") != "0.00" or h.get("review_cpu_s") != F_PIN["h"][0] or h.get("producer_cpu_s") != F_PIN["h"][1]:
        fails.append("finding (g) resources changed")
    # every figure quoted by the disclosed labels equals the figure derived above from the certification record
    quoted = [(0, "%.2fx" % fl[(12, -4)]), (0, "%.2fx" % fl[(12, -3)]), (0, "<= %.2e" % worst_failed), (0, "maximum ratio %.4fx" % bank["new"]["total"][0]),
              (0, "eps^%d..eps^+%d" % tuple(bank["verified_common_orders"])), (0, "105-master"), (0, "WITHHELD"),
              (1, "%d/8" % ctrl["D5500"]), (1, "0/%d" % ulp["nonzero"]), (1, "%.6fx" % mod), (1, "0 zero-floor"), (1, "0 allow-list"),
              (1, "{:,} files".format(REVIEW_OVERLAP["files"])), (2, "%.3fx" % cal), (2, "%d comparisons" % len(m8c))]
    for i, t in quoted:
        compared += 1
        if t not in DISCLOSED_LABELS[i]:
            fails.append("disclosed label %d does not quote %r from the certification record" % (i + 1, t))
    # per-graph records against the review record
    gb = {g["display_name"]: g for g in r["graphs"]}
    for n in ORDER:
        g = gb.get(n, {})
        compared += 3
        if g.get("independent_review") != REVIEW_GRAPHS[n]:
            fails.append("graph %s independent review record differs from the certification" % n)
        if g.get("exporter_numerator_checks") != EXPORTER[n] or EXPORTER[n]["negative_controls_detected"] != ctrl[n] or EXPORTER[n]["C1_mismatches"] != 0 or \
                not EXPORTER[n]["C2_max_scaled_error"] <= 1e-13 or EXPORTER[n]["words"] != REVIEW_GRAPHS[n]["exporter_and_propagation"]["words"]:
            fails.append("graph %s exporter record differs from the certification" % n)
        if g.get("failing_bank_masters_in_reduction") != FAILING_MASTERS[n]:
            fails.append("graph %s failing-bank-master record changed" % n)
    return fails, compared, {"bank_failures": [[x[0], x[1], "%.2f" % x[2]] for x in bank["failures"]], "worst_failed_impact": "%.2e" % worst_failed,
                             "H241_calibration": "%.3f" % cal, "worst_modulus_ratio": "%.6f" % mod, "nonzero_ulp_excess": "0 / 136",
                             "D5500_exporter_controls": "7/8 (7/7 applicable)"}


def c_reviewer(ctx):
    """Every reviewer ratio below 1, and the reviewer's component counts reproduced from the published numbers."""
    fails, compared = [], 0
    r = ctx.json("results.json")
    worst = {}
    with localcontext() as cx:
        cx.prec = PREC
        for g in r["graphs"]:
            n = g["display_name"]
            rv = g["independent_review"]
            for side in ("independent", "stored"):
                for k in ("component", "modulus", "tight", "transport"):
                    compared += 1
                    v = rv[side][k]
                    worst[k] = max(worst.get(k, 0), v)
                    if not (0 <= v < 1):
                        fails.append("graph %s %s %s ratio %r not below 1" % (n, side, k, v))
                compared += 1
                if not (rv[side]["wrongscale"] > 1e40):
                    fails.append("graph %s %s wrong-scale control did not fire" % (n, side))
            ep = rv["exporter_and_propagation"]["max_ratio"]
            compared += 2
            if not (ep["all"] < 1e-40 and ep["failed"] <= 1.43e-67 and ep["worst"] < 1):
                fails.append("graph %s propagated master ratios %s" % (n, ep))
            if bool(FAILING_MASTERS[n]["masters"]) != (ep["failed"] > 0) or bool(FAILING_MASTERS[n]["masters"]) != bool(rv["affected_master_R_leading_orders"]):
                fails.append("graph %s failing-master usage inconsistent with its propagated ratio" % n)
            compared += 1
            if sorted(FAILING_MASTERS[n]["masters"]) != sorted(m for m in (12, 24) if m in g["masters_used"]):
                fails.append("graph %s failing masters do not match masters_used" % n)
            # component-level numerical zeros: |component| <= u_abs_35d
            z = nz = 0
            for ch, o, e in entries(g):
                u = D(e["u_abs_35d"])
                for comp in ("re", "im"):
                    if abs(D(e[comp])) <= u:
                        z += 1
                    else:
                        nz += 1
            uc = rv["stored"]["ulp_counts"]
            compared += 2
            if z != uc["zero1_over0"] + uc["zero1_over1"] or nz != uc["zero0_over0"]:
                fails.append("graph %s component census %d zero / %d nonzero differs from the reviewer %s" % (n, z, nz, uc))
            if rv["independent"]["ulp_counts"]["zero0_over0"] != nz:
                fails.append("graph %s independent nonzero census differs" % n)
    tot_nz = sum(g["independent_review"]["stored"]["ulp_counts"]["zero0_over0"] for g in r["graphs"])
    tot_z = sum(g["independent_review"]["stored"]["ulp_counts"]["zero1_over0"] + g["independent_review"]["stored"]["ulp_counts"]["zero1_over1"] for g in r["graphs"])
    compared += 1
    if (tot_nz, tot_z) != (136, 264):
        fails.append("component census %d nonzero / %d zero is not 136 / 264" % (tot_nz, tot_z))
    return fails, compared, {"worst_ratios": {k: "%.6f" % v for k, v in sorted(worst.items())}, "nonzero_components": tot_nz, "numerical_zero_components": tot_z}


def c_digests(ctx):
    fails, compared = [], 0
    man = ctx.json("manifest.json")
    pub, prd = man.get("graph_values_sha256", {}), man.get("producer_values_sha256", {})
    seen = set()
    for g in ctx.json("results.json")["graphs"]:
        k = g["key"]["stable_id"] + "|" + g["key"]["cell"]
        seen.add(k)
        dv, dp = sha(canon(graph_block(g))), sha(canon(producer_block(g)))
        compared += 4
        if pub.get(k) != dv:
            fails.append("values digest mismatch for %s" % g["display_name"])
        if PUBLISHED_DIGESTS.get(k) != dv:
            fails.append("values of %s differ from the pinned published digest" % g["display_name"])
        if prd.get(k) != dp:
            fails.append("producer-key digest mismatch for %s" % g["display_name"])
        if PRODUCER_DIGESTS.get(k) != dp:
            fails.append("values of %s re-keyed to the producer charts differ from the producer results file (pinned digest)" % g["display_name"])
    compared += 1
    if set(pub) != seen or set(PUBLISHED_DIGESTS) != seen or set(prd) != seen or set(PRODUCER_DIGESTS) != seen:
        fails.append("manifest.json digests name other keys than results.json")
    return fails, compared, {"graph_digests": len(pub), "producer_digests": len(prd),
                             "rule": "sha256 of compact sorted ASCII JSON of {values, eps1_supplementary}; the producer digest re-keys the 4 public charts to the producer chart names and equals the digest of the producer results file's {values, eps1_supplementary}"}


def c_format(ctx):
    fails, compared, zeros, n = [], 0, 0, 0
    for g in ctx.json("results.json")["graphs"]:
        for ch, o, e in entries(g):
            n += 1
            for key in ("re", "im"):
                compared += 1
                s = e.get(key)
                if isinstance(s, str) and ZERO46.match(s):
                    zeros += 1
                    continue
                if not isinstance(s, str) or not SIG46.match(s):
                    fails.append("%s %s eps^%d %s is not a 46-digit decimal: %r" % (g["display_name"], ch, o, key, s))
            for key in ("u_abs_35d", "u_abs", "u_rel", "numerical_zero", "parts"):
                compared += 1
                if key not in e:
                    fails.append("%s %s eps^%d lacks %s" % (g["display_name"], ch, o, key))
    return fails, compared, {"entries": n, "exact_zero_components": zeros,
                             "rule": "re, im with 46 significant digits (exact zeros print as 0.000...e-N); u_abs_35d, u_abs, u_rel, numerical_zero, parts present"}


def c_unc(ctx):
    fails, compared, n = [], 0, 0
    worst_rel = D(0)
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            for ch, o, e in entries(g):
                n += 1
                tag = "%s %s eps^%d" % (g["display_name"], ch, o)
                u35, up = D(e["u_abs_35d"]), e["u_abs"]
                compared += 3
                if not (D(up) >= D.from_float(float(up)) >= u35 > 0):
                    fails.append("%s printed u_abs %s not an outward rounding of %s" % (tag, up, e["u_abs_35d"]))
                parts = sum((D(p) for p in e["parts"].values()), D(0))
                if parts > u35 * D("1.0005"):
                    fails.append("%s parts sum %s exceeds u_abs_35d %s beyond print rounding" % (tag, parts, u35))
                z = (D(e["re"]) ** 2 + D(e["im"]) ** 2).sqrt()
                if e["numerical_zero"]:
                    if e["u_rel"] is not None:
                        fails.append("%s numerical zero carries u_rel" % tag)
                else:
                    q = u35 / z
                    rel = abs(D(e["u_rel"]) - q) / q
                    worst_rel = max(worst_rel, rel)
                    if rel > D("5e-4"):
                        fails.append("%s u_rel %s inconsistent with u_abs_35d/|z| = %.3e" % (tag, e["u_rel"], q))
    return fails, compared, {"entries": n, "rule": "Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d) > 0; sum of printed parts <= u_abs_35d within 4-digit print rounding; u_rel = u_abs_35d/|z| within print rounding",
                             "worst_u_rel_print_deviation": format(worst_rel, ".3e")}


def c_zero(ctx):
    fails, compared, zeros = [], 0, 0
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            for ch, o, e in entries(g):
                z2 = D(e["re"]) ** 2 + D(e["im"]) ** 2
                u = D(e["u_abs_35d"])
                compared += 1
                if e["numerical_zero"] != (z2 <= u * u):
                    fails.append("%s %s eps^%d numerical_zero=%s but |z|^2 %s u^2" % (g["display_name"], ch, o, e["numerical_zero"], "<=" if z2 <= u * u else ">"))
                if e["numerical_zero"]:
                    zeros += 1
                    compared += 1
                    if not (D(e["u_abs"]) ** 2 >= z2):
                        fails.append("%s %s eps^%d printed u_abs below |z| on a numerical zero" % (g["display_name"], ch, o))
    return fails, compared, {"numerical_zero_entries": zeros, "rule": "numerical_zero <=> re^2 + im^2 <= u_abs_35d^2 (exact Decimal); on zeros u_abs^2 >= re^2 + im^2"}


def c_vanish(ctx):
    fails, compared = [], 0
    worst = D(0)
    lead = {}
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            for ch in CHARTS:
                for o in VANISHING + [-4, -3]:
                    e = g["values"][ch][str(o)]
                    compared += 1
                    if not e["numerical_zero"]:
                        fails.append("%s %s eps^%d is not a numerical zero" % (g["display_name"], ch, o))
                    worst = max(worst, (D(e["re"]) ** 2 + D(e["im"]) ** 2).sqrt() / D(e["u_abs_35d"]))
                lead.setdefault(g["display_name"], set()).add(min(o for o in SCIENCE if not g["values"][ch][str(o)]["numerical_zero"]))
    compared += 1
    if {k: sorted(v) for k, v in lead.items()} != LEADING_ORDERS:
        fails.append("leading nonzero orders %s differ from the recorded %s" % (lead, LEADING_ORDERS))
    return fails, compared, {"entries": len(ORDER) * 4 * 6, "max_abs_over_u": format(worst, ".3e"), "leading_nonzero_order": LEADING_ORDERS,
                             "rule": "eps^-8..eps^-3 are numerical zeros (|z| <= u_abs_35d) in all 4 charts for all 5 graphs; the leading nonzero order is eps^-2 (D314: eps^-1)"}


def c_const(ctx):
    fails = []
    F, gE, L, mt = chart_constants()
    with localcontext() as c:
        c.prec = PREC
        if abs(gE - D(GAMMA_E_50)) > D("1e-49"):
            fails.append("gamma_E computed %s disagrees with the 50-digit reference" % str(gE)[:60])
        if D.from_float(173.3) != mt:
            fails.append("binary64(173.3) != %d/%d" % (MT_NUM, MT_DEN))
        if ctx.json("results.json").get("m_t_GeV_exact") != "%d/%d" % (MT_NUM, MT_DEN):
            fails.append("results.json m_t_GeV_exact changed")
    return fails, 3, {"gamma_E_digits_checked": 50, "L": "ln(1/m_t^2) = " + format(L, ".30e"),
                      "m_t": "%d/%d = binary64(173.3)" % (MT_NUM, MT_DEN), "decimal_precision": PREC}


def c_transport(ctx):
    fails, compared, identities = [], 0, 0
    F, gE, L, mt = chart_constants()
    worst = D(0)
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            known = {}
            for ch in CHARTS:
                known[ch] = {o: g["values"][ch][str(o)] for o in ORDERS}
                known[ch][1] = g["eps1_supplementary"][ch]
            for a in CHARTS:
                for b in CHARTS:
                    if a == b:
                        continue
                    dc = F[b] - F[a]
                    gk = [D(1)]
                    for k in range(1, 12):
                        gk.append(gk[-1] * dc / k)
                    for n in ORDERS + [1]:
                        tgt = known[b][n]
                        identities += 1
                        for comp in ("re", "im"):
                            t = D(0)
                            tol = D(tgt["u_abs_35d"])
                            for k in range(0, n + 9):
                                j = n - k
                                t += gk[k] * D(known[a][j][comp])
                                tol += abs(gk[k]) * D(known[a][j]["u_abs_35d"])
                            dev = abs(t - D(tgt[comp]))
                            compared += 1
                            if dev > tol:
                                fails.append("%s %s -> %s eps^%d %s: |transported - published| = %.3e > %.3e" % (g["display_name"], a, b, n, comp, dev, tol))
                            if tol:
                                worst = max(worst, dev / tol)
    return fails, compared, {"graphs": len(ORDER), "ordered_chart_pairs": 12, "complex_identities": identities, "target_orders": "eps^-8..eps^1",
                             "worst_deviation_over_allowance": format(worst, ".3e"),
                             "rule": "series of exp((c_b - c_a) eps) times chart a equals chart b order by order; c(raw|mu=mt) = -2 gamma_E, c(exp|mu=mt) = 0, c(raw|mu2=1) = 2L - 2 gamma_E, c(exp|mu2=1) = 2L, L = ln(1/m_t^2); allowance = u(b) + sum_k |g_k| u(a); 120-digit Decimal"}


def c_mpmath(ctx):
    """Optional: independent mpmath recomputation of gamma_E, L and one chart-transport factor (skipped without mpmath)."""
    try:
        import mpmath
    except Exception:
        return [], 0, {"mpmath": "not importable; optional cross-check skipped (the standard-library checks are authoritative)"}
    fails = []
    F, gE, L, mt = chart_constants()
    mpmath.mp.dps = 110
    with localcontext() as c:
        c.prec = PREC
        if abs(D(mpmath.nstr(mpmath.euler, 105)) - gE) > D("1e-100"):
            fails.append("mpmath gamma_E disagrees with the Brent-McMillan value")
        L2 = -2 * mpmath.log(mpmath.mpf(MT_NUM) / MT_DEN)
        if abs(D(mpmath.nstr(L2, 105)) - L) > D("1e-100"):
            fails.append("mpmath L disagrees with the Decimal value")
        x = mpmath.exp(2 * L2 * mpmath.mpf("0.001"))
        y = sum((2 * L) ** k * D("0.001") ** k / D(mpmath.nstr(mpmath.factorial(k), 30)) for k in range(0, 40))
        if abs(D(mpmath.nstr(x, 100)) - y) > D("1e-95"):
            fails.append("mpmath transport factor disagrees")
    return fails, 3, {"mpmath": "version %s; gamma_E, L = ln(1/m_t^2) and exp(2 L eps) at eps = 1/1000 agree to 1e-95" % mpmath.__version__}


# ---------------------------------------------------------------- overlap guard
_TREE = {}


def our_components(results):
    out = []
    for g in results["graphs"]:
        for ch, o, e in entries(g):
            for comp in ("re", "im"):
                m = sigdigits(e[comp])
                if len(m) >= 15:
                    out.append((g["display_name"], ch, str(o), comp, m, e[comp].startswith("-"), bool(e["numerical_zero"])))
    return out


def public_path(rel):
    """Public display name of a repository file (file names carrying internal tags are shown by their package directory)."""
    if any(p.search(rel) for p in HYGIENE):
        parts = rel.split("/")
        return "/".join(parts[:2]) + " (%srouting fixture)" % ("gzip " if rel.endswith(".gz") else "")
    return rel


def scan_bytes(rel, b, prefixes):
    """Return (signed matches, unsigned matches, max digits below threshold, near count)."""
    run = re.compile(rb"-?[0-9.]{16,}")
    signed, unsigned, maxc, near = [], [], 0, 0
    for m in run.finditer(b):
        raw = m.group(0).decode()
        neg = raw.startswith("-")
        t = raw.lstrip("-").replace(".", "").lstrip("0")
        if len(t) < 15 or t[:15] not in prefixes:
            continue
        best, bl = 0, []
        for x in prefixes[t[:15]]:
            c = lcp(t, x[4])
            if c > best:
                best, bl = c, [x]
            elif c == best:
                bl.append(x)
        if best > NEAR_MAX:
            for x in bl:
                rec = "%s:%s:%s:eps^%s:%s:%d digits" % (public_path(rel), x[0], x[1], x[2], x[3], best)
                (signed if x[5] == neg else unsigned).append(rec)
        else:
            maxc = max(maxc, best)
            near += 1
    return signed, unsigned, maxc, near


def tree_files():
    """Files of benchmarks/ and dashboard/ other than this package (in-tree only): ({rel: bytes}, unreadable); None for a standalone copy."""
    bench = Path(os.path.dirname(str(HERE)))
    root = Path(os.path.dirname(str(bench)))
    if bench.name != "benchmarks" or not all((bench / p / "catalogue_entries.json").is_file() for p in PREVIOUS_PACKAGES):
        return None
    out, unreadable = {}, 0
    own = HERE.resolve()
    for top in TREE_DIRS:
        for dirpath, dirnames, filenames in os.walk(str(root / top)):
            dirnames.sort()
            rp = str(Path(dirpath).resolve())
            if rp == str(own) or rp.startswith(str(own) + os.sep):
                dirnames[:] = []
                continue
            for fn in sorted(filenames):
                p = Path(dirpath) / fn
                try:
                    out[os.path.relpath(str(p), str(root)).replace(os.sep, "/")] = p.read_bytes()
                except OSError:
                    unreadable += 1
    return out, unreadable


def overlap_scan(results, files, keys):
    prefixes = {}
    for x in our_components(results):
        prefixes.setdefault(x[4][:15], []).append(x)
    sids = sorted({k[0] for k in keys})
    signed, unsigned, maxc, near, coll, gz_bad, n = [], [], 0, 0, 0, 0, 0
    mentions = {}
    for rel in sorted(files):
        b = files[rel]
        n += 1
        if rel.endswith(".gz"):
            try:
                b = gzip.decompress(b)
            except Exception:
                gz_bad += 1
                continue
        if rel.endswith("catalogue_entries.json"):
            try:
                mv = json.loads(b.decode("utf-8")).get("dashboard_moves", {}).get("graphs", [])
                coll += sum(1 for x in mv if isinstance(x, dict) and (x.get("stable_id"), x.get("cell")) in keys)
            except Exception:
                pass
        k = sum(b.count(s.encode()) for s in sids)
        if k:
            mentions[public_path(rel)] = mentions.get(public_path(rel), 0) + k
        s, u, m, nr = scan_bytes(rel, b, prefixes)
        signed += s
        unsigned += u
        maxc = max(maxc, m)
        near += nr
    return {"files_scanned": n, "gzip_unreadable": gz_bad, "signed_matches_above_16_digits": len(signed), "signed": signed[:20],
            "unsigned_matches_above_16_digits": len(unsigned), "unsigned": unsigned[:20],
            "max_common_significant_digits_elsewhere": maxc, "near_coincidences_15_to_16_digits": near, "dashboard_key_collisions": coll,
            "stable_id_mentions": mentions}


def c_overlap(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in r["graphs"]}
    prev = {tuple(k) for k in PREVIOUS_KEYS}
    compared += 2
    if keys & prev or len(prev) != 75 or len(PREVIOUS_PACKAGES) != 6:
        fails.append("graph-ID overlap: a graph of this package is already published by an M8fe7e9b8b1 package")
    if ALLOW_LIST != [] or r.get("allow_list") != []:
        fails.append("allow-list is not empty")
    comps = sorted([x for x in our_components(r) if not x[6]], key=lambda x: x[4])
    internal = 0
    for i in range(len(comps)):
        j = i + 1
        while j < len(comps) and lcp(comps[i][4], comps[j][4]) > NEAR_MAX:
            if comps[i][0] != comps[j][0]:
                internal += 1
            j += 1
    compared += 1
    if internal:
        fails.append("%d non-zero components are shared (> 16 digits) between graphs of this package" % internal)
    z = r.get("zero_overlap", {})
    rec = [z.get(k) for k in OVERLAP_KEYS]
    compared += 4
    if rec != OVERLAP_NUMBERS:
        fails.append("recorded overlap census %s differs from the pinned census" % rec)
    if z.get("files_scanned", 0) < 6000 or z != CATALOGUE_OVERLAP:
        fails.append("recorded overlap census covers too few files or differs from the catalogue record")
    if z.get("match_threshold_significant_digits") != NEAR_MAX + 1:
        fails.append("recorded match threshold changed")
    if z.get("stable_id_metadata_references") != METADATA_REFS or sum(METADATA_REFS["benchmarks"].values()) != 4:
        fails.append("recorded metadata references are not the 4 non-value references under benchmarks/")
    measured = {"previously_published_keys_disjoint": not (keys & prev), "previously_published_keys": len(prev),
                "internal_matches_above_16_digits": internal, "recorded_census": dict(zip(OVERLAP_KEYS, rec))}
    if "v" not in _TREE:
        _TREE["v"] = tree_files()
    tf = _TREE["v"]
    in_tree = False
    if ctx.extra:
        tree = overlap_scan(r, dict(ctx.extra), keys)
    elif tf is None:
        measured["tree_scan"] = "not available (standalone copy); pinned keys and recorded census checked"
        return fails, compared, measured
    elif ctx.control:
        measured["tree_scan"] = "in-tree scan run once per process outside negative controls"
        return fails, compared, measured
    else:
        if tf[1]:
            fails.append("in-tree scan: %d unreadable files" % tf[1])
        if "base" not in _TREE:
            _TREE["base"] = overlap_scan(r, tf[0], keys)
        tree = _TREE["base"]
        in_tree = True
    measured["tree_scan"] = {k: v for k, v in tree.items() if k != "stable_id_mentions"}
    compared += 5
    if tree["signed_matches_above_16_digits"]:
        fails.append("overlap guard: %d signed matches above 16 digits, e.g. %s" % (tree["signed_matches_above_16_digits"], tree["signed"][:3]))
    if tree["unsigned_matches_above_16_digits"]:
        fails.append("overlap guard: %d unsigned matches above 16 digits (empty allow-list), e.g. %s" % (tree["unsigned_matches_above_16_digits"], tree["unsigned"][:3]))
    if tree["dashboard_key_collisions"] or tree["gzip_unreadable"]:
        fails.append("overlap guard: %d key collisions, %d unreadable gzip members" % (tree["dashboard_key_collisions"], tree["gzip_unreadable"]))
    if tree["max_common_significant_digits_elsewhere"] > NEAR_MAX:
        fails.append("overlap guard: a number agrees in %d digits" % tree["max_common_significant_digits_elsewhere"])
    # stable ids may appear without values only in the recorded benchmark files (exact counts) and in dashboard tables
    bad = [f for f, c in tree["stable_id_mentions"].items() if not f.startswith("dashboard/") and METADATA_REFS["benchmarks"].get(f) != c]
    if bad or (in_tree and any(f not in tree["stable_id_mentions"] for f in METADATA_REFS["benchmarks"])):
        fails.append("overlap guard: stable ids appear in unrecorded or changed benchmark files %s" % bad[:5])
    return fails, compared, measured


def c_hygiene(ctx):
    fails, compared = [], 0
    for name in TEXT_FILES + ([] if ctx.write_mode else ["verification_summary.json"]):
        t = ctx.files.get(name, b"").decode("utf-8")
        for p in HYGIENE:
            compared += 1
            m = p.search(t)
            if m:
                fails.append("%s contains internal or private text near %r" % (name, t[max(0, m.start() - 20):m.end() + 20]))
    compared += 1
    if "\x40" in ctx.files.get("verify.py", b"").decode("utf-8"):
        fails.append("verify.py contains an at-sign")
    return fails, compared, {"files": len(TEXT_FILES) + (0 if ctx.write_mode else 1), "patterns": len(HYGIENE)}


def c_summary(ctx):
    if ctx.write_mode or ctx.control:
        return [], 0, {"skipped": "write mode or negative control"}
    s = ctx.json("verification_summary.json")
    fails, compared = [], 0
    for name, res in ctx.results.items():
        if name in ("manifest_and_pins", "schema", "labels_credits_disclosures", "overlap_guard", "public_text_hygiene",
                    "optional_mpmath_crosscheck", "summary_consistency"):
            continue
        compared += 1
        if s.get("checks", {}).get(name) != res:
            fails.append("verification_summary.json check %s differs from this run" % name)
    compared += 2
    if [(n["mode"], n["detected"]) for n in s.get("negative_controls", [])] != [(m, True) for m in INJECTS]:
        fails.append("verification_summary.json negative controls differ from the %d modes of this verifier" % len(INJECTS))
    if s.get("findings") != ctx.json("results.json").get("findings"):
        fails.append("verification_summary.json findings differ from results.json")
    return fails, compared, {"compared_checks": compared}


CHECKS = [
    ("manifest_and_pins", c_manifest),
    ("schema", c_schema),
    ("identity_and_counts", c_identity),
    ("labels_credits_disclosures", c_labels),
    ("findings_content", c_findings),
    ("reviewer_ratios_and_census", c_reviewer),
    ("values_verbatim_digests", c_digests),
    ("value_format", c_format),
    ("outward_rounded_uncertainty", c_unc),
    ("zero_floor", c_zero),
    ("vanishing_orders_m8_to_m3", c_vanish),
    ("constants", c_const),
    ("chart_transport", c_transport),
    ("optional_mpmath_crosscheck", c_mpmath),
    ("overlap_guard", c_overlap),
    ("public_text_hygiene", c_hygiene),
    ("summary_consistency", c_summary),
]


def run_checks(files, write_mode=False, control=False, extra=None):
    ctx = Ctx(files, write_mode, control, extra)
    failed = []
    for name, fn in CHECKS:
        try:
            fails, compared, measured = fn(ctx)
        except Fail as e:
            fails, compared, measured = [str(e)], 0, {}
        except (KeyError, TypeError, ValueError, AttributeError, IndexError, ArithmeticError) as e:
            fails, compared, measured = ["%s: %r" % (type(e).__name__, e)], 0, {}
        ctx.results[name] = {"pass": not fails, "compared": compared, "measured": measured}
        if fails:
            failed.append((name, fails))
    return ctx.results, failed


# ---------------------------------------------------------------- negative controls
def load_files():
    out = {}
    for p in FILES + ["MANIFEST.sha256"]:
        f = HERE / p
        if f.exists():
            out[p] = f.read_bytes()
    return out


def dump(obj):
    return (json.dumps(obj, indent=1, ensure_ascii=False) + "\n").encode("utf-8")


def resign(files, values=True):
    """Re-pin after a mutation so that only the semantic check under test can catch it."""
    man = json.loads(files["manifest.json"])
    if values:
        r = json.loads(files["results.json"])
        man["graph_values_sha256"] = {g["key"]["stable_id"] + "|" + g["key"]["cell"]: sha(canon(graph_block(g))) for g in r["graphs"]}
        man["producer_values_sha256"] = {g["key"]["stable_id"] + "|" + g["key"]["cell"]: sha(canon(producer_block(g))) for g in r["graphs"]}
    man["files_sha256"] = {p: sha(files[p]) for p in PINNED_BY_MANIFEST_JSON}
    files["manifest.json"] = dump(man)
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES) if p in files).encode()


def edit_json(files, name, fn, values=True):
    d = json.loads(files[name])
    fn(d)
    files[name] = dump(d)
    resign(files, values)


def edit_results(files, fn, values=True):
    edit_json(files, "results.json", fn, values)


def edit_readme(files, old, new, after=None):
    t = files["README.md"].decode("utf-8")
    i = t.index(after) if after else 0
    if old not in t[i:]:
        raise KeyError(old[:40])
    t = t[:i] + t[i:].replace(old, new, 1)
    files["README.md"] = t.encode("utf-8")
    resign(files)


def graph(r, name):
    for g in r["graphs"]:
        if g["display_name"] == name:
            return g
    raise KeyError(name)


def bump_last_digit(s):
    mant, ex = s.split("e")
    last = int(mant[-1])
    return mant[:-1] + str((last + 1) % 10 if last != 9 else 8) + "e" + ex


def minus_one_ulp(s):
    mant, ex = s.split("e")
    digits = mant.replace(".", "")
    t = str(int(digits) - 1).rjust(len(digits), "0")
    return t[0] + "." + t[1:] + "e" + ex


def shift(e, comp, k):
    e[comp] = format(D(e[comp]) + k * D(e["u_abs_35d"]), ".45e")


def ent(r, name, ch="exp|mu=mt", o="0"):
    g = graph(r, name)
    return g["eps1_supplementary"][ch] if o == "1" else g["values"][ch][o]


def value(files, name, ch="exp|mu=mt", o="0", comp="re"):
    return ent(json.loads(files["results.json"]), name, ch, o)[comp]


def vfile(path, text):
    return {path: text.encode() if isinstance(text, str) else text}


INJECTS = {}


def inject(mode, desc, fn):
    """Register a negative control (explicit registration; no decorator syntax)."""
    INJECTS[mode] = (fn, desc)


def _set_top(name, fn):
    return lambda files: edit_results(files, lambda r: fn(r), values=False)


# -- pins and manifest
inject("manifest_tamper", "README.md changed without re-pinning", lambda f: f.__setitem__("README.md", f["README.md"] + b"\n"))


def _nc_file_pin(files):
    man = json.loads(files["manifest.json"])
    man["files_sha256"]["results.json"] = "0" * 64
    files["manifest.json"] = dump(man)
    files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES) if p in files).encode()


inject("manifest_file_pin_tamper", "manifest.json files_sha256 of results.json zeroed, MANIFEST re-pinned", _nc_file_pin)
def _nc_manifest_line(files):
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = b"".join(l for l in files["MANIFEST.sha256"].splitlines(True) if b"verify.py" not in l)
    else:                                   # write mode (MANIFEST.sha256 not yet written): unpin verify.py in manifest.json instead
        man = json.loads(files["manifest.json"])
        man["files_sha256"].pop("verify.py")
        files["manifest.json"] = dump(man)


inject("manifest_line_dropped", "MANIFEST.sha256 line of verify.py removed (write mode: verify.py pin removed from manifest.json)", _nc_manifest_line)
inject("input_pin_altered", "producer results input pin zeroed in manifest.json, MANIFEST re-pinned",
       lambda f: edit_json(f, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_results", "0" * 64), values=False))
inject("review_pin_dropped", "certification release-record pin removed from manifest.json",
       lambda f: edit_json(f, "manifest.json", lambda m: m["inputs_sha256"].pop("review_release"), values=False))
inject("bank_pin_altered", "withheld master-bank provenance pin changed in manifest.json",
       lambda f: edit_json(f, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_masters", "1" * 64), values=False))
inject("bank_role_reusable", "master-bank input role changed from withheld to reusable",
       lambda f: edit_json(f, "manifest.json", lambda m: m["inputs_roles"].__setitem__("producer_masters", "certified master bank, reusable"), values=False))
inject("content_pin_altered", "content pin of the producer results changed",
       lambda f: edit_json(f, "manifest.json", lambda m: m["inputs_content_sha256"].__setitem__("producer_results", "1" * 64), values=False))
inject("base_revision_altered", "manifest.json base revision changed",
       lambda f: edit_json(f, "manifest.json", lambda m: m.__setitem__("base_revision", "1cdc0f1e8477cc25c2f7c2f21e794e07e6a7748c"), values=False))
inject("shipped_files_altered", "manifest.json shipped file list extended by the withheld bank",
       lambda f: edit_json(f, "manifest.json", lambda m: m.__setitem__("shipped_files", m["shipped_files"] + ["masters.json"]), values=False))
inject("manifest_credit_changed", "manifest.json reviewer model changed",
       lambda f: edit_json(f, "manifest.json", lambda m: m.__setitem__("reviewer_model", "Claude Opus 5.5"), values=False))

# -- values and digests
inject("value_tamper", "last digit of one D660 Re changed, MANIFEST re-pinned, value digests not",
       lambda f: edit_results(f, lambda r: ent(r, "D660", "raw|mu=mt", "0").__setitem__("re", bump_last_digit(ent(r, "D660", "raw|mu=mt", "0")["re"])), values=False))
inject("value_tamper_resigned", "last digit of one D314 Re changed and every digest re-pinned (producer digests pinned in the verifier)",
       lambda f: edit_results(f, lambda r: ent(r, "D314", "exp|mu=mt", "-1").__setitem__("re", bump_last_digit(ent(r, "D314", "exp|mu=mt", "-1")["re"]))))
inject("value_tamper_resigned_gg", "last digit of one D5500 Im changed and every digest re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D5500", "raw|mu2=1", "-2").__setitem__("im", bump_last_digit(ent(r, "D5500", "raw|mu2=1", "-2")["im"]))))
inject("eps1_value_tamper", "last digit of one D365 eps^1 Re changed, digests re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D365", "exp|mu2=1", "1").__setitem__("re", bump_last_digit(ent(r, "D365", "exp|mu2=1", "1")["re"]))))
inject("vanishing_value_tamper", "one D5381 eps^-6 component replaced by a nonzero print, digests re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D5381", "raw|mu=mt", "-6").__setitem__("re", "1.000000000000000000000000000000000000000000000e-100")))


def _nc_swap_charts(files):
    def fn(r):
        g = graph(r, "D660")
        g["values"]["raw|mu=mt"], g["values"]["exp|mu=mt"] = g["values"]["exp|mu=mt"], g["values"]["raw|mu=mt"]
    edit_results(files, fn)


inject("charts_swapped", "D660 raw|mu=mt and exp|mu=mt swapped, digests re-pinned", _nc_swap_charts)
inject("graph_digest_dropped", "one graph values digest removed from manifest.json",
       lambda f: edit_json(f, "manifest.json", lambda m: m["graph_values_sha256"].pop(sorted(m["graph_values_sha256"])[0]), values=False))
inject("producer_digest_altered", "one producer-key digest altered in manifest.json",
       lambda f: edit_json(f, "manifest.json", lambda m: m["producer_values_sha256"].__setitem__(sorted(m["producer_values_sha256"])[1], "2" * 64), values=False))

# -- format and uncertainty
inject("format_short", "one D314 Re printed with 45 significant digits, digests re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D314", "raw|mu=mt", "0").__setitem__("re", ent(r, "D314", "raw|mu=mt", "0")["re"].split("e")[0][:-1] + "e" + ent(r, "D314", "raw|mu=mt", "0")["re"].split("e")[1])))
inject("parts_missing", "parts dropped from one D365 entry, digests re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D365", "exp|mu=mt", "-1").pop("parts")))
inject("u_abs_minus_1ulp", "printed u_abs of one D660 entry lowered by one printed ULP, digests re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D660", "raw|mu=mt", "0").__setitem__("u_abs", minus_one_ulp(ent(r, "D660", "raw|mu=mt", "0")["u_abs"]))))
inject("u_abs_35d_raised", "u_abs_35d of one D5381 entry raised above its printed u_abs, digests re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D5381", "exp|mu2=1", "0").__setitem__("u_abs_35d", format(D(ent(r, "D5381", "exp|mu2=1", "0")["u_abs"]) * 2, ".34e"))))
inject("allowance_parts_inflated", "one D5500 uncertainty part inflated beyond u_abs_35d, digests re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D5500", "exp|mu=mt", "0")["parts"].__setitem__("half_ulp", "1.000e-40")))
inject("u_rel_altered", "u_rel of one D314 entry multiplied by 2, digests re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D314", "raw|mu2=1", "-1").__setitem__("u_rel", format(D(ent(r, "D314", "raw|mu2=1", "-1")["u_rel"]) * 2, ".3e"))))
inject("u_rel_on_zero", "u_rel set on a D365 numerical zero, digests re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D365", "raw|mu=mt", "-4").__setitem__("u_rel", "1.000e-3")))

# -- zero floor and vanishing orders
inject("zero_floor_breach", "a D314 numerical-zero component moved to 2 u_abs_35d, digests re-pinned",
       lambda f: edit_results(f, lambda r: shift(ent(r, "D314", "exp|mu=mt", "-2"), "re", 2)))
inject("zero_floor_breach_gg", "a D5381 eps^-3 component moved to 2 u_abs_35d, digests re-pinned",
       lambda f: edit_results(f, lambda r: shift(ent(r, "D5381", "raw|mu2=1", "-3"), "im", 2)))
inject("zero_flag_flip", "numerical_zero cleared on a D660 eps^-4 entry, digests re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D660", "exp|mu=mt", "-4").__setitem__("numerical_zero", False)))
inject("zero_flag_set", "numerical_zero set on a nonzero D365 eps^0 entry, digests re-pinned",
       lambda f: edit_results(f, lambda r: ent(r, "D365", "exp|mu=mt", "0").__setitem__("numerical_zero", True)))
inject("eps_m8_breach", "D5500 eps^-8 moved to 3 u_abs_35d, digests re-pinned",
       lambda f: edit_results(f, lambda r: shift(ent(r, "D5500", "exp|mu2=1", "-8"), "re", 3)))
inject("leading_order_altered", "recorded leading order of D314 altered in results.json and verifier constants untouched",
       lambda f: edit_results(f, lambda r: [ent(r, "D314", ch, "-2").__setitem__("re", format(D(ent(r, "D314", ch, "-2")["u_abs_35d"]) * 5, ".45e")) or ent(r, "D314", ch, "-2").__setitem__("numerical_zero", False) for ch in CHARTS]))

# -- transport
inject("chart_transport_break", "D660 exp|mu2=1 eps^0 Re shifted by 3 u_abs_35d, digests re-pinned",
       lambda f: edit_results(f, lambda r: shift(ent(r, "D660", "exp|mu2=1", "0"), "re", 3)))
inject("gg_transport_break", "D5500 raw|mu=mt eps^-1 Im shifted by 3 u_abs_35d, digests re-pinned",
       lambda f: edit_results(f, lambda r: shift(ent(r, "D5500", "raw|mu=mt", "-1"), "im", 3)))
inject("eps1_transport_break", "D314 exp|mu=mt eps^1 Re shifted by 3 u_abs_35d, digests re-pinned",
       lambda f: edit_results(f, lambda r: shift(ent(r, "D314", "exp|mu=mt", "1"), "re", 3)))
inject("leading_pole_transport_break", "D365 raw|mu2=1 eps^-2 Re shifted by 3 u_abs_35d, digests re-pinned",
       lambda f: edit_results(f, lambda r: shift(ent(r, "D365", "raw|mu2=1", "-2"), "re", 3)))
inject("mt_altered", "m_t_GeV_exact changed in results.json", _set_top("", lambda r: r.__setitem__("m_t_GeV_exact", "1733/10")))

# -- identity and counts
inject("missing_graph", "D5381 removed from results.json", lambda f: edit_results(f, lambda r: r["graphs"].pop(3)))


def _nc_dup(files):
    def fn(r):
        r["graphs"].append(json.loads(json.dumps(r["graphs"][0])))
    edit_results(files, fn)


inject("duplicate_graph", "D660 duplicated in results.json", _nc_dup)
inject("cell_swapped", "D365 cell changed to gg-two_loop_born-0", _set_top("", lambda r: graph(r, "D365")["key"].__setitem__("cell", "gg-two_loop_born-0")))
inject("stable_id_altered", "D5500 stable id changed", _set_top("", lambda r: graph(r, "D5500")["key"].__setitem__("stable_id", "0" * 32)))
inject("top_mask_altered", "D314 top mask changed", _set_top("", lambda r: graph(r, "D314").__setitem__("top_mask", 244)))
inject("five_line_mask_altered", "D365 5-line mask changed to a 4-line mask", _set_top("", lambda r: graph(r, "D365").__setitem__("five_line_masks", [204])))
inject("system_altered", "D660 flow system changed", _set_top("", lambda r: graph(r, "D660").__setitem__("system", "H205")))
inject("chart_altered", "D5381 integral chart changed to FamBeam", _set_top("", lambda r: graph(r, "D5381").__setitem__("integral_chart", "FamBeam")))
inject("exact_zero_flag", "D314 exact_zero set", _set_top("", lambda r: graph(r, "D314").__setitem__("exact_zero", True)))
inject("disposition_withhold", "D5500 disposition changed to withhold", _set_top("", lambda r: graph(r, "D5500").__setitem__("disposition", "withhold")))
inject("dispositions_altered", "bank disposition changed to release", _set_top("", lambda r: r["dispositions"].__setitem__("master_bank", "release-with-label")))
inject("recount_altered", "identity.json after-count changed to 2,492",
       lambda f: edit_json(f, "identity.json", lambda d: d["dashboard_counts"]["after"].__setitem__("total_complete", 2492), values=False))
inject("pending_package_dropped", "last pending package removed from identity.json",
       lambda f: edit_json(f, "identity.json", lambda d: d["pending_moves_of_previous_packages"].pop(), values=False))
inject("snapshot_altered", "dashboard snapshot total changed in identity.json",
       lambda f: edit_json(f, "identity.json", lambda d: d.__setitem__("dashboard_snapshot_total_complete", 2421), values=False))
inject("family_census_altered", "family census public_after changed",
       lambda f: edit_json(f, "identity.json", lambda d: d["family_census"].__setitem__("public_after", 81), values=False))
inject("crossed_census_altered", "crossed census not_harvested list shortened",
       _set_top("", lambda r: r["crossed_5line_census"]["not_harvested"].pop()))
inject("status_not_open", "D660 status at base revision changed to complete",
       lambda f: edit_json(f, "identity.json", lambda d: d["graphs"][0].__setitem__("status_at_base_revision", "complete"), values=False))
inject("dashboard_move_altered", "a dashboard move target changed",
       lambda f: edit_json(f, "catalogue_entries.json", lambda d: d["dashboard_moves"]["graphs"][0].__setitem__("to", "complete"), values=False))
inject("catalogue_move_missing", "a dashboard move removed from catalogue_entries.json",
       lambda f: edit_json(f, "catalogue_entries.json", lambda d: d["dashboard_moves"]["graphs"].pop(), values=False))
inject("applies_after_altered", "applies_after list of the dashboard moves reordered",
       lambda f: edit_json(f, "catalogue_entries.json", lambda d: d["dashboard_moves"]["applies_after"].reverse(), values=False))

# -- labels, credits, disclosures
inject("standing_label_altered", "one standing label edited in results.json",
       _set_top("", lambda r: r["standing_labels"].__setitem__(0, r["standing_labels"][0].replace("Feynman gauge", "Landau gauge"))))
inject("missing_standing_label", "last standing label removed in results.json", _set_top("", lambda r: r["standing_labels"].pop()))
inject("graph_label_dropped", "the bank label dropped from D314 labels", _set_top("", lambda r: graph(r, "D314")["labels"].pop()))
inject("additional_label_dropped", "D5500 additional label removed", _set_top("", lambda r: graph(r, "D5500").__setitem__("additional_labels", [])))
inject("bank_label_dropped", "results.json bank label removed", _set_top("", lambda r: r.__setitem__("bank_labels", [])))
inject("standing_note_dropped", "first standing note removed in results.json", _set_top("", lambda r: r["standing_notes"].pop(0)))
inject("disclosed_label_altered_results", "bank disclosed label edited in results.json",
       _set_top("", lambda r: r["disclosed_labels"].__setitem__(0, r["disclosed_labels"][0].replace("852.66x", "8.53x"))))
inject("disclosed_label_dropped_identity", "exporter disclosed label removed from identity.json",
       lambda f: edit_json(f, "identity.json", lambda d: d["disclosed_labels"].pop(1), values=False))
inject("disclosed_label_dropped_manifest", "H241/M8C disclosed label removed from manifest.json",
       lambda f: edit_json(f, "manifest.json", lambda d: d["disclosed_labels"].pop(2), values=False))
inject("disclosed_label_dropped_catalogue", "disclosed labels removed from catalogue_entries.json",
       lambda f: edit_json(f, "catalogue_entries.json", lambda d: d.__setitem__("disclosed_labels", []), values=False))
inject("readme_disclosed_label_missing", "bank disclosed label removed from README.md",
       lambda f: edit_readme(f, "WITHHELD", "withheld-ish"))
inject("readme_label_missing", "a standing label removed from README.md", lambda f: edit_readme(f, "No amplitude, gauge-invariant sum", "No amplitude claim"))
inject("readme_bank_label_missing", "bank wording removed from README.md bank section",
       lambda f: edit_readme(f, "unrestricted reuse above", "reuse above", after="## Master bank"))
inject("readme_additional_label_missing", "D5500 label removed from its README.md section",
       lambda f: edit_readme(f, "First carrying colour pivot 1.", "", after="#### D5500"))
inject("readme_graph_section_missing", "D365 README.md section heading renamed", lambda f: edit_readme(f, "#### D365", "#### graph"))
inject("readme_failed_section_moved", "README.md failed_or_unmet_first section moved after the quantity section",
       lambda f: edit_readme(f, "## failed_or_unmet_first", "## Failed items"))
inject("readme_failed_item_missing", "one producer failed_or_unmet_first item removed from README.md",
       lambda f: edit_readme(f, "LEDGER REPAIRS", "Ledger notes"))
inject("readme_finding_missing", "finding (f) marker removed from README.md", lambda f: edit_readme(f, "(f)", "(F)"))
inject("readme_scope_missing", "scope note removed from README.md", lambda f: edit_readme(f, "Scope note:", "Scope:"))
inject("catalogue_labels_altered", "catalogue_entries.json standing notes dropped",
       lambda f: edit_json(f, "catalogue_entries.json", lambda d: d["labels"].__setitem__("standing_notes", []), values=False))
inject("catalogue_failed_altered", "catalogue_entries.json review failed list emptied",
       lambda f: edit_json(f, "catalogue_entries.json", lambda d: d["labels"].__setitem__("review_failed_or_unmet_first", []), values=False))
inject("catalogue_overlap_altered", "catalogue_entries.json overlap record altered",
       lambda f: edit_json(f, "catalogue_entries.json", lambda d: d["labels"]["cross_id_overlap"].__setitem__("files_scanned", 3997), values=False))
inject("catalogue_sources_dropped", "one catalogue source removed",
       lambda f: edit_json(f, "catalogue_entries.json", lambda d: d["sources"].pop(), values=False))
inject("review_failed_dropped", "first certification failed_or_unmet_first item removed in results.json",
       _set_top("", lambda r: r["review_failed_or_unmet_first"].pop(0)))
inject("producer_failed_dropped", "one producer run-record item removed in results.json",
       _set_top("", lambda r: r["producer_failed_or_unmet_first"].pop()))
inject("producer_results_failed_dropped", "producer results-file item removed in results.json",
       _set_top("", lambda r: r["producer_results_failed_or_unmet_first"].pop()))
inject("steward_failed_dropped", "release steward item removed in results.json",
       _set_top("", lambda r: r["release_steward_failed_or_unmet_first"].pop()))
inject("top_failed_reordered", "top-level failed_or_unmet_first reversed in results.json", _set_top("", lambda r: r["failed_or_unmet_first"].reverse()))


def _nc_failed_not_first(files):
    def fn(r):
        x = r.pop("failed_or_unmet_first")
        r["failed_or_unmet_first"] = x
    edit_results(files, fn, values=False)


inject("results_failed_not_first", "results.json failed_or_unmet_first moved to the end", _nc_failed_not_first)


def _nc_identity_failed_not_first(files):
    def fn(d):
        x = d.pop("failed_or_unmet_first")
        d["failed_or_unmet_first"] = x
    edit_json(files, "identity.json", fn, values=False)


inject("identity_failed_not_first", "identity.json failed_or_unmet_first moved to the end", _nc_identity_failed_not_first)
inject("manifest_failed_altered", "manifest.json failed_or_unmet_first truncated",
       lambda f: edit_json(f, "manifest.json", lambda d: d["failed_or_unmet_first"].pop(), values=False))
inject("reviewer_credit_missing", "reviewer model removed from results.json", _set_top("", lambda r: r.__setitem__("reviewer_model", "")))
inject("reviewer_credit_changed", "reviewer model changed in results.json", _set_top("", lambda r: r.__setitem__("reviewer_model", "Gemini 4 Neon")))
inject("producer_credit_changed", "producer model changed in results.json", _set_top("", lambda r: r.__setitem__("producer_model", "GPT 6.3 Astra")))
inject("credits_record_altered", "credits record changed in results.json", _set_top("", lambda r: r["credits"].__setitem__("release_packaging", "GPT 6.3 Astra")))
inject("verdict_changed", "verdict changed to plain release", _set_top("", lambda r: r.__setitem__("verdict", "RELEASE")))
inject("authorization_altered", "release authorization edited", _set_top("", lambda r: r.__setitem__("release_authorization", r["release_authorization"] + " and the bank")))
inject("review_record_altered", "review record verdict changed", _set_top("", lambda r: r["review_records"][0].__setitem__("verdict", "PASS")))
inject("bad_schema", "identity.json schema changed", lambda f: edit_json(f, "identity.json", lambda d: d.__setitem__("schema", "x"), values=False))
inject("finding_dropped", "finding (e) removed from results.json", _set_top("", lambda r: r["findings"].pop(FINDING_KEYS[4])))

# -- findings content
inject("bank_failure_ratio_altered", "bank failure 852.66x lowered in the findings",
       _set_top("", lambda r: r["findings"][FINDING_KEYS[1]]["bank"]["failures"][0].__setitem__(2, 8.5)))
inject("bank_marked_shipped", "finding (b) marks the bank as shipped", _set_top("", lambda r: r["findings"][FINDING_KEYS[1]].__setitem__("shipped", True)))
inject("bank_range_widened", "bank verified common range widened to -4..+3",
       _set_top("", lambda r: r["findings"][FINDING_KEYS[1]]["bank"].__setitem__("verified_common_orders", [-4, 3])))
inject("calibration_altered", "H241 calibration changed in the findings",
       _set_top("", lambda r: r["findings"][FINDING_KEYS[1]]["bank"]["calibration"]["H241"]["calibration"].__setitem__(0, 9.0)))
inject("m8c_record_altered", "one M8C comparison removed from the findings",
       _set_top("", lambda r: r["findings"][FINDING_KEYS[1]]["bank"]["M8C"]["below_50"].pop()))
inject("algebra_mismatch", "algebra record reports a mismatch",
       _set_top("", lambda r: r["findings"][FINDING_KEYS[2]]["algebra"].__setitem__("A5_mismatches", 1)))
inject("exporter_controls_altered", "D5500 exporter controls recorded as 8/8 in the findings",
       _set_top("", lambda r: r["findings"][FINDING_KEYS[2]]["exporter_controls_by_graph"].__setitem__("D5500", 8)))
inject("ulp_excess_altered", "nonzero ULP excess set to 1 in the findings",
       _set_top("", lambda r: r["findings"][FINDING_KEYS[3]]["contractions"]["ulp"]["stored"].__setitem__("nonzero_excess", 1)))
inject("review_overlap_altered", "certification overlap census altered (allow-list entry added)",
       _set_top("", lambda r: r["findings"][FINDING_KEYS[5]]["review_overlap"].__setitem__("allow_list", ["x"])))
inject("review_controls_altered", "certification negative-control record altered",
       _set_top("", lambda r: r["findings"][FINDING_KEYS[4]]["review_controls"].__setitem__("NC4_half_scale_exponent_ratio", 0.5)))
inject("resources_altered", "remote runs set to 1", _set_top("", lambda r: r["findings"][FINDING_KEYS[6]].__setitem__("remote_runs", 1)))
inject("graph_review_record_altered", "D660 independent modulus ratio altered",
       _set_top("", lambda r: graph(r, "D660")["independent_review"]["independent"].__setitem__("modulus", 0.08)))
inject("graph_exporter_record_altered", "D365 exporter C1 mismatches set to 1",
       _set_top("", lambda r: graph(r, "D365")["exporter_numerator_checks"].__setitem__("C1_mismatches", 1)))
inject("failing_masters_dropped", "D314 failing-bank-master record emptied",
       _set_top("", lambda r: graph(r, "D314")["failing_bank_masters_in_reduction"].__setitem__("masters", [])))

# -- reviewer ratios and component census (checked from the published numbers)
inject("reviewer_ratio_breach", "D5381 stored tight ratio set to 1.2 in results.json",
       _set_top("", lambda r: graph(r, "D5381")["independent_review"]["stored"].__setitem__("tight", 1.2)))
inject("wrongscale_control_silent", "D5500 wrong-scale control ratio set to 0.5",
       _set_top("", lambda r: graph(r, "D5500")["independent_review"]["independent"].__setitem__("wrongscale", 0.5)))
inject("component_census_altered", "D365 stored ULP census shifted by one component",
       _set_top("", lambda r: graph(r, "D365")["independent_review"]["stored"]["ulp_counts"].__setitem__("zero0_over0", 27)))
inject("masters_used_altered", "master 24 removed from D660 masters_used",
       _set_top("", lambda r: graph(r, "D660").__setitem__("masters_used", [m for m in graph(r, "D660")["masters_used"] if m != 24])))

# -- overlap guard
inject("overlap_census_altered", "recorded overlap census reports 1 signed match",
       _set_top("", lambda r: r["zero_overlap"].__setitem__("signed_matches_above_16_digits", 1)))
inject("overlap_metadata_refs_altered", "recorded metadata references changed",
       _set_top("", lambda r: r["zero_overlap"]["stable_id_metadata_references"]["benchmarks"].__setitem__("benchmarks/x.json", 1)))
inject("allow_list_added", "a non-empty allow-list inserted into results.json", _set_top("", lambda r: r.__setitem__("allow_list", [{"file": "x"}])))


def _nc_signed(files):
    v = value(files, "D660", "raw|mu=mt", "0")
    return vfile("benchmarks/x-virtual/results.json", '{"v": "%s"}' % v)


inject("overlap_signed_virtual", "virtual repository file carrying the D660 raw|mu=mt eps^0 Re (signed match)", _nc_signed)


def _nc_unsigned(files):
    v = value(files, "D5500", "exp|mu=mt", "-1", "im")
    v = v[1:] if v.startswith("-") else "-" + v
    return vfile("benchmarks/x-virtual/results.json", '{"v": "%s"}' % v)


inject("overlap_unsigned_virtual", "virtual repository file carrying the D5500 Im(eps^-1) with flipped sign (unsigned match)", _nc_unsigned)


def _nc_gz(files):
    v = value(files, "D314", "exp|mu2=1", "1")
    return vfile("benchmarks/x-virtual/fixtures/data.json.gz", gzip.compress(('{"v": "%s"}' % v).encode()))


inject("overlap_gzip_virtual", "virtual gzip member carrying a D314 eps^1 value", _nc_gz)


def _nc_17(files):
    v = value(files, "D365", "raw|mu2=1", "-2")
    mant, ex = v.lstrip("-").split("e")
    return vfile("benchmarks/x-virtual/results.json", '{"v": "%s%se%s"}' % ("-" if v.startswith("-") else "", mant[:18], ex))


inject("overlap_17_digit_virtual", "virtual file carrying a D365 value truncated to 17 significant digits", _nc_17)


def _nc_key(files):
    r = json.loads(files["results.json"])
    g = graph(r, "D5381")
    return vfile("benchmarks/x-virtual/catalogue_entries.json", json.dumps({"dashboard_moves": {"graphs": [{"stable_id": g["key"]["stable_id"], "cell": g["key"]["cell"]}]}}))


inject("overlap_key_collision_virtual", "virtual catalogue moving D5381 again (key collision)", _nc_key)


def _nc_mention(files):
    r = json.loads(files["results.json"])
    return vfile("benchmarks/x-virtual/notes.json", '{"id": "%s"}' % graph(r, "D365")["key"]["stable_id"])


inject("overlap_unrecorded_mention_virtual", "virtual benchmark file mentioning the D365 stable id", _nc_mention)
inject("overlap_bad_gzip_virtual", "virtual unreadable gzip member", lambda f: vfile("benchmarks/x-virtual/fixtures/bad.json.gz", b"not gzip"))

# -- hygiene
inject("coauthor_trailer_leak", "co-author trailer inserted into README.md",
       lambda f: (f.__setitem__("README.md", f["README.md"] + ("\nCo-" "Authored-By: someone\n").encode()), resign(f)))
inject("email_leak", "e-mail address inserted into README.md",
       lambda f: (f.__setitem__("README.md", f["README.md"] + ("\ncontact: a" "\x40" "b.org\n").encode()), resign(f)))
inject("internal_run_tag_leak", "internal reviewer task tag inserted into README.md",
       lambda f: (f.__setitem__("README.md", f["README.md"] + ("\nReviewed under task astra" "-v52.\n").encode()), resign(f)))
inject("internal_alias_leak", "internal batch alias inserted into results.json", _set_top("", lambda r: r.__setitem__("point", r["point"] + " (as M8" "S1)")))
inject("local_path_leak", "local filesystem path inserted into results.json", _set_top("", lambda r: r.__setitem__("point", r["point"] + " (see /" "home/x/run)")))
inject("scheme_abbreviation_leak", "bare upper-case scheme abbreviation inserted into identity.json",
       lambda f: edit_json(f, "identity.json", lambda d: d.__setitem__("key", d["key"] + " (H" "V)"), values=False))
inject("chart_tag_leak", "producer lower-case chart tag inserted into catalogue_entries.json",
       lambda f: edit_json(f, "catalogue_entries.json", lambda d: d.__setitem__("note", d["note"] + " (" + _X + "|mu=mt)"), values=False))
inject("route_word_leak", "internal routing word inserted into catalogue_entries.json",
       lambda f: edit_json(f, "catalogue_entries.json", lambda d: d.__setitem__("note", d["note"] + " (nat" "ive routing)"), values=False))
inject("queue_word_leak", "queue-system word inserted into manifest.json",
       lambda f: edit_json(f, "manifest.json", lambda d: d.__setitem__("inputs_note", d["inputs_note"] + " via the slu" "rm queue"), values=False))
inject("url_leak", "URL inserted into catalogue_entries.json",
       lambda f: edit_json(f, "catalogue_entries.json", lambda d: d.__setitem__("note", d["note"] + " https:" "//example.org"), values=False))
inject("verify_at_sign", "at-sign inserted into verify.py (re-pinned)",
       lambda f: (f.__setitem__("verify.py", f["verify.py"] + b"\n# \x40x\n"), resign(f)))


# ---------------------------------------------------------------- driver
def run_control(mode, base, write_mode=False):
    files = dict(base)
    extra = INJECTS[mode][0](files)
    _, failed = run_checks(files, write_mode=write_mode, control=True, extra=extra if isinstance(extra, dict) else None)
    return failed


def controls(base, write_mode=False):
    out = []
    for mode in INJECTS:
        failed = run_control(mode, base, write_mode)
        out.append({"mode": mode, "mutation": INJECTS[mode][1], "detected": bool(failed), "caught_by": [n for n, _ in failed]})
    return out


def summary(results, ncs):
    r = json.loads(load_files()["results.json"])
    return {
        "schema": SCHEMAS["verification_summary.json"],
        "failed_or_unmet_first": all_failed(),
        "package": PACKAGE,
        **FAILED_LISTS,
        "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary; optional mpmath cross-check)",
        "scope": SUMMARY_SCOPE,
        "producer_model": PRODUCER,
        "reviewer_model": REVIEWER,
        "credits": CREDITS,
        "verdict": VERDICT,
        "dispositions": {"release-with-label": len(ORDER), "release": 0, "withhold": 0, "master_bank": "withhold"},
        "post_dashboard_counts": [COUNTS["after"]["total_complete"], COUNTS["after"]["total_graphs"]],
        "disclosed_labels": DISCLOSED_LABELS,
        "standing_labels": STANDING_LABELS,
        "bank_labels": BANK_LABELS,
        "standing_notes": STANDING_NOTES,
        "label_rule": LABEL_RULE,
        "release_authorization": AUTHORIZATION,
        "additional_labels_by_graph": ADDITIONAL_LABELS,
        "scope_note": SCOPE_NOTE,
        "findings": r["findings"],
        "checks": results,
        "negative_controls": ncs,
    }


def main(argv):
    if "--list-injects" in argv:
        for k, (_, d) in INJECTS.items():
            print("%-40s %s" % (k, d))
        return 0
    getcontext().prec = PREC
    base = load_files()
    if "--inject" in argv:
        i = argv.index("--inject")
        mode = argv[i + 1] if i + 1 < len(argv) else ""
        if mode == "all":
            bad = 0
            for nc in controls(base):
                ok = nc["detected"]
                bad += not ok
                print("INJECT %-40s %s  caught by: %s" % (nc["mode"], "DETECTED (FAIL as required)" if ok else "NOT DETECTED", ", ".join(nc["caught_by"]) or "-"))
            print("ALL %d NEGATIVE CONTROLS DETECTED" % len(INJECTS) if not bad else "%d NEGATIVE CONTROLS NOT DETECTED" % bad)
            return 0 if not bad else 1
        if mode not in INJECTS:
            print("unknown inject mode %r; use --list-injects" % mode, file=sys.stderr)
            return 2
        failed = run_control(mode, base)
        for name, fails in failed:
            for f in fails[:3]:
                print("FAIL [%s] %s" % (name, f))
        if failed:
            print("VERIFICATION FAILED under --inject %s (%s): %d check(s) failed -- negative control detected" % (mode, INJECTS[mode][1], len(failed)))
            return 1
        print("INJECT %s NOT DETECTED: verification passed on tampered data" % mode)
        return 0
    write = "--write-summary" in argv
    if write:
        base.pop("MANIFEST.sha256", None)   # in memory only: MANIFEST.sha256 is rewritten after the summary
    results, failed = run_checks(base, write_mode=write)
    ncs = controls(base, write)
    undetected = [n["mode"] for n in ncs if not n["detected"]]
    for name, res in results.items():
        print("%-30s %s  compared=%d" % (name, "PASS" if res["pass"] else "FAIL", res["compared"]))
    ts = results.get("overlap_guard", {}).get("measured", {}).get("tree_scan")
    if ts is not None:
        print("overlap tree scan: %s" % (json.dumps(ts, sort_keys=True) if isinstance(ts, dict) else ts))
    print("mpmath: %s" % results.get("optional_mpmath_crosscheck", {}).get("measured", {}).get("mpmath"))
    for name, fails in failed:
        for f in fails[:10]:
            print("FAIL [%s] %s" % (name, f))
    print("negative controls: %d/%d detected" % (len(ncs) - len(undetected), len(ncs)))
    if undetected:
        print("undetected: %s" % undetected)
    if failed or undetected:
        print("VERIFICATION FAILED")
        return 1
    if write:
        (HERE / "verification_summary.json").write_bytes(dump(summary(results, ncs)))
        print("wrote verification_summary.json")
        return 0
    print("ALL CHECKS PASSED: %d checks, 5 graphs (3 qqbar + 2 gg; M8fe7e9b8b1 crossed FamHeavy on 5-line masters), 7 standing labels + bank label (bank withheld) + 3 disclosed labels + standing notes + per-graph labels + failed_or_unmet_first lists, overlap guard (empty allow-list), %d negative controls detected" % (len(results), len(ncs)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
