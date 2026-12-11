# g g n_l⁰ four-gluon-vertex one-loop products: D3630, D3634, D3651, D3658

This package holds per-graph values of **4 graphs**: two-loop graphs of g g → t t̄ H (n_l⁰, cell `gg-two_loop_born-0`), each a product of two one-loop factors. One factor is a finite [g t g] triangle that contains the **four-gluon vertex** (classes T41 and T42), the other a stage-3 partner factor (T01–T04):

| Graph | Stable id | Factors |
| --- | --- | --- |
| D3630 | `f6c6e50d567240fb44327b8c84a5c26a` | T42 × T03 |
| D3634 | `796940162f2c84e3c468378297e03eca` | T41 × T04 |
| D3651 | `814010d88329cb65a92d3a69beb15068` | T42 × T01 |
| D3658 | `bd9a4f98826b69ff1539605c8d5a7256` | T41 × T02 |

The conventions, events and blocks are those of the stage-3 packages ([`../gg-nl0-one-loop-products-stage3-batchA-A2`](../gg-nl0-one-loop-products-stage3-batchA-A2/README.md), [`../gg-nl0-one-loop-products-stage3-batchB1`](../gg-nl0-one-loop-products-stage3-batchB1/README.md)):
- f_G in GeV⁻², 't Hooft–Veltman scheme, D = 4 − 2ε, Feynman gauge, g_s = |g_Htt| = 1, no renormalisation, no IR subtraction; a single graph is not gauge invariant;
- all 8 blocks: μ² = m_t² (`mt`) and 1 GeV² (`1`), polarisation references `helicity` and `helicity_ref_top`, measures `raw` and `exp`;
- both events: the archived 500 GeV point (m_t = 173.3 GeV) and the authors' 1 TeV point (m_t = 175 GeV);
- graph orders **ε⁻⁴…ε⁰**. ε¹ is not delivered (see below).

The four-gluon vertex enters as its three colour × Lorentz structures, carried separately through the numerators and colour tensors. Every released number comes from Rust: TIRust and NinjaRS for the library orders, RustFlow AMF and a standalone Rust Feynman-parameter quadrature (`feynquad`) for the O(ε) terms of the T41/T42 triangles. Python only assembled the records.

```bash
python3 -B -I benchmarks/gg-nl0-gggg-one-loop-products/verify.py     # 14 checks, 12 negative controls, a few seconds
cd benchmarks/gg-nl0-gggg-one-loop-products && python3 -B -I verify.py     # the same, from inside the package
```

The verifier needs Python 3.8+ and nothing else. It reads this directory and one public file of the repository, the stage-2 events (`benchmarks/gg-nl0-one-loop-products-stage2/fixtures/events.json`, pinned by sha256). Exit code 0 means:
- every check passed;
- every negative control failed for its stated reason;
- `results.json` was regenerated identically.

## Failures first

- **ε¹ is not delivered.** Graph order ε¹ would need the O(ε²) terms of the four-gluon triangles and the O(ε) terms of the partner factors. The stage-3 range is ε⁻⁴…ε¹, so the release table proposes the dashboard status **`partial-with-label`** for all 4 graphs. That matches the batch-B1 graphs released with one order withheld. The dashboard steward decides.
- **Under its literal pre-registered rule the review gives withhold for all 4 graphs.** The reviewer's Ward-identity check A1 (replace one gluon polarisation by its momentum) missed its pre-registered threshold of 10⁻¹²: it measured 1.4e-12…5.6e-12. The cause is in the pre-registration: the ratio as registered is not dimensionless, because replacing ε by p multiplies by |p| ≈ 250–500 GeV. Divided by the replaced gluon energy, the ratio is ≤ 1.12e-14 per GeV. On the same measure the negative controls fail strongly: flipping the four-gluon vertex gives 1274, and dropping one of its three structures gives 305. The reviewer recorded this as **deviation R1** and recommended release with label. The coordinator **approved** R1, and every graph carries the R1 label.
- **The producer's pre-registered rule Q2 failed for 3 of 20 O(ε) moment comparisons**, all at 1 TeV. Q2 compares the two O(ε) routes of the T41/T42 triangles, the Rust quadrature (FQ, central) and RustFlow AMF. The worst entry is 1.43× the combined stated error; the failing rows differ by ≤ 2.2e-13 in absolute terms (m_t = 1 units). The difference is part of u (component `oeps_FQ_vs_AMF`, propagated through the graph). The reviewer's independent pySecDec value of the scalar triangle at O(ε) agrees with AMF to 6.8e-16 and with FQ to 3.7e-14 (T41, 1 TeV). Over both triangles at both events these become 7.1e-16 and 1.5e-13. Every graph carries the Q2 label.
- **The producer's pre-registered rule P6 (±1 ulp stability) failed at the archived event.** The limits were 10⁻¹³ G for TIRust and 10⁻¹² G for NinjaRS. Measured: TIRust 1.2e-13 G on D3658; NinjaRS 9.8e-11 G on D3658 and 1.9e-11 G on D3634. The producer did not re-tune. It added the deviation to u (component `ulp`) and kept route T, with exactly snapped invariants, as the central value. The ulp term is the largest u component in 24 of 320 entries; the largest u is 4.3e-11 G (D3658, archived). D3634 and D3658 carry the P6 label.
- **Step-1 input parsing (`float_roundtrip`).** The producer's step-1 crate (orders ε⁻⁴…ε⁻¹) parsed the event JSON without `float_roundtrip`, so the momenta could be 1 ulp off. Step 2 (crate2, feynquad) fixed this, and this package ships the step-2 values. The two steps differ by ≤ 1.9e-13 G at ε⁻¹. The step-1 values are shipped for the record but **not released**.
- **CPU accounting is partial.** The producer's first step-1 cargo build (offline, about 1 minute wall) was **not run under rusage**; every other producer run is rusage-measured, 8195 CPU-s in step 2. The reviewer did not measure 6 incremental cargo builds and 2 debug runs (estimated ≤ 0.05 CPU-h). Its pySecDec workers count only if their parent reaped them (upper bound 0.22 CPU-h).
- **Other open items, disclosed by the records:**
  - the producer's analytic check Q3 of the quadrature covers a (0, m, m) triangle, not the actual four-gluon triangles. The reviewer's pySecDec route checks those directly;
  - the producer's unsnapped-path expectation under P6 was met for the B1 control graphs but not observed for these 4 graphs;
  - TIRust's reduce path with its own snap refuses some B1-control triangles. It is not used for any value;
  - the reviewer's engine controls (released batch-A graphs D2728, D2739, D4967) reach ε⁻⁴…ε⁻¹ only. These substitute for the B1 controls D1335/D1347, which its engine cannot build;
  - pySecDec's own error estimates are optimistic, so the comparison tolerance is dominated by the producer's u and 10⁻¹² G;
  - the reviewer's post-data changes are logged and change no value.
- **Privacy.** Both producer records contain build-cache paths that carry a user name. They ship only as redacted extracts. The pre-registrations, the reviewer's comparison file and its pySecDec file contain account labels or worker-directory names, and ship as redacted copies, each naming the sha256 of its original. No source code ships (see *Provenance*).

## Release table

These are the review's `release_table` labels. The coordinator's decision: release all 4 with these labels, deviation R1 approved.

| Graph | Stable id | Factors | Status | Labels | Orders | Dashboard (proposed) |
| --- | --- | --- | --- | --- | --- | --- |
| D3630 | `f6c6e50d567240fb44327b8c84a5c26a` | T42 × T03 | release with label | Q2; R1 | ε⁻⁴…ε⁰ | partial-with-label |
| D3634 | `796940162f2c84e3c468378297e03eca` | T41 × T04 | release with label | Q2; P6 NinjaRS <= 1.9e-11 G at archived; R1 | ε⁻⁴…ε⁰ | partial-with-label |
| D3651 | `814010d88329cb65a92d3a69beb15068` | T42 × T01 | release with label | Q2; R1 | ε⁻⁴…ε⁰ | partial-with-label |
| D3658 | `bd9a4f98826b69ff1539605c8d5a7256` | T41 × T02 | release with label | Q2; P6 TIRust 1.2e-13 G + NinjaRS 9.8e-11 G at archived; R1 | ε⁻⁴…ε⁰ | partial-with-label |

All 4 graphs were `not_started` in `gg-two_loop_born-0` before this release. None of the four names or stable ids occurs in any other dashboard cell, so there is no display-name or stable-id collision (`fixtures/identity.json`).

The full labels follow, as in the review, with the account label replaced by "the producer":
1. "producer rule Q2 missed its pre-registered threshold (O(eps) route agreement FQ vs AMF, 1 TeV, up to 1.43x combined u on 3 moments, |diff| <= 2.2e-13 absolute); the independent pySecDec O(eps) value agrees with AMF to 6.8e-16 and with the producer's central values within u at every graph value" (D3630, D3634, D3651, D3658)
2. "reviewer deviation R1 (coordinator decision): the reviewer's own Ward check A1 missed its pre-registered unnormalised 1e-12 threshold (1.4e-12..5.6e-12; dimensionless <= 1.1e-14)" (D3630, D3634, D3651, D3658)
3. "producer rule P6 (+-1 ulp sensitivity) missed its pre-registered threshold: NinjaRS up to 1.9e-11 G (archived); added to u by the producer; route T (snapped) is central" (D3634)
4. "producer rule P6 (+-1 ulp sensitivity) missed its pre-registered threshold: TIRust 1.2e-13 G (archived), NinjaRS up to 9.8e-11 G (archived); added to u by the producer; route T (snapped) is central" (D3658)

## Values and uncertainty

- **Central value:** route T (TIRust supplied tensors, exactly snapped invariants) for factor orders −2…0, plus the O(ε) moments of the four-gluon triangle from FQ. The graph's ε⁰ is F_gggg[0] F_partner[0] + F_gggg[1] F_partner[−1]. This is route `T|FQ` of `fixtures/producer/step2/graphs-final-<event>.json`, which ships byte-exact. `fixtures/release-values.json` carries the same numbers per graph, event and block, each with value, u and the u components; the verifier checks all 320 entries against the Rust output and the record.
- **u** = |T − N| (NinjaRS) + |FQ − AMF| (O(ε) route difference) + max ±1-ulp deviation (T and N variants) + 10⁻¹² G, with G the largest |f_G| of the block. Each alternative is propagated by recomputing the whole graph. The verifier recomputes every u and every component exactly from the shipped Rust output.
- **structural zeros:** graph orders ε⁻⁴…ε⁻² are exactly 0. The four-gluon triangle is finite and the partner leads at ε⁻¹; both libraries and pySecDec give exact zeros there.

| Graph | Event | max \|f_G\| (GeV⁻²) | max u / G |
| --- | --- | --- | --- |
| D3630 | archived | 1.205e-06 | 2.8e-12 |
| D3630 | 1TeV | 1.906e-06 | 1.1e-12 |
| D3634 | archived | 7.289e-07 | 1.1e-11 |
| D3634 | 1TeV | 1.872e-06 | 1.1e-12 |
| D3651 | archived | 4.648e-07 | 1.5e-12 |
| D3651 | 1TeV | 2.499e-07 | 1.0e-12 |
| D3658 | archived | 1.556e-07 | 4.3e-11 |
| D3658 | 1TeV | 1.522e-07 | 1.0e-12 |

Sample values for block `mt|helicity|raw` (μ = m_t, polarisation reference opposite beam, raw measure), in GeV⁻²:

| Graph | Event | ε⁻¹ | ε⁰ | u(ε⁰) |
| --- | --- | --- | --- | --- |
| D3630 | archived | 1.7984697958400096e-08 -5.4071534412499698e-08 i | 3.2713777472580152e-08 +4.1360901496134918e-08 i | 1.58e-19 |
| D3630 | 1TeV | 4.1963036664984110e-09 +7.3958371140943419e-09 i | -3.9195800784369230e-08 +1.4844870536914495e-08 i | 4.55e-20 |
| D3634 | archived | -2.5494934541214921e-08 +2.4015268978669067e-08 i | -1.0655463524059217e-08 -1.2171788414864346e-08 i | 7.04e-20 |
| D3634 | 1TeV | 1.4344097426263544e-08 +9.8221442145969385e-09 i | -8.8993476879481232e-08 +7.5741670094128546e-08 i | 1.30e-19 |
| D3651 | archived | -8.3030408532740360e-09 -2.1542386739435569e-08 i | 6.2017196068316809e-08 -4.2106522815000630e-08 i | 8.53e-20 |
| D3651 | 1TeV | -2.7667281058724168e-09 +3.2241342155062994e-10 i | 7.4213467357203162e-09 -1.5988577160892263e-08 i | 1.81e-20 |
| D3658 | archived | 3.8784568117143880e-09 -9.6181957386475661e-10 i | -1.9503247134599493e-09 +3.7579399677180507e-08 i | 9.40e-20 |
| D3658 | 1TeV | -5.0725318502881953e-09 +1.8045279943546643e-09 i | 1.1384763338380260e-08 -3.2657798339824492e-08 i | 3.54e-20 |

## Independent review

The reviewer is **Claude Opus 5.5 (claude-opus-5-5)** on an independent account, working as an implementation sub-agent.
- **Independence.** The pre-registration was written O_EXCL at 09:23:56Z, before the reviewer opened any of the producer's values (`fixtures/review/PREREG.redacted.md`). The reviewer froze its own values (sha256 logged) before opening the producer's records. It used neither the producer's code nor its directory. Its own pure-Rust engine shares no code with the producer or with the batch-A routes.
- **O(ε) triangles.** pySecDec 1.6.6 computed the scalar C0 and the rank-1 integrals of the [g t g] triangle with the on-shell leg set symbolically. The measure was calibrated on the Γ(ε) bubble, whose ε¹ coefficient γ²/2 + π²/12 is reproduced.
- **Result: 576/576 values agree** under the pre-registered comparison C, agree iff |reviewer − producer| ≤ T = max(3 u, 3 e_reviewer, 10⁻¹² G): 320 step-2 values at ε⁻⁴…ε⁰ plus 256 step-1 values at ε⁻⁴…ε⁻¹. The producer's u alone covers every difference (max |Δ|/u = 0.55). Max |Δ| / G = 1.5e-12; max |Δ| / T = 0.18. The verifier recomputes all 576 rows from the reviewer's frozen value files and finds them identical to the reviewer's comparison file.
- **Negative controls** (ratio |X − producer| / T, required ≥ 100):
  - N1, the four-gluon vertex flipped: ≥ 1.5e+10 at ε⁰ and ≥ 5.3e+09 at ε⁻¹;
  - N2, one structure dropped: ≥ 5.2e+09 at ε⁰ and ≥ 9.7e+08 at ε⁻¹;
  - N3a, the O(ε) moments × (1 + 10⁻⁴): ≥ 1.1e+05 at ε⁰; ε⁻¹ is unaffected, as it should be;
  - N3b, the O(ε) moments set to zero: ≥ 1.1e+09 at ε⁰.
- **Further checks:**
  - library T vs N: ≤ 3.9e-13 relative;
  - pySecDec at ε⁰ against both libraries: ≤ 4.7e-14;
  - four-gluon Bose symmetry over all 24 permutations: exact;
  - gauge network against its closed form: 3.1e-16;
  - engine controls against the released batch-A graphs D2728, D2739 and D4967: at most 2.5e-04 of the tolerance.
- **Audit of the producer's disclosures.** The Q2 miss is a tiny FQ effect inside u. The P6 sensitivity is genuine and covered by u. The Q3 scope is covered by pySecDec. The step-1 `float_roundtrip` issue is harmless: step 1 agrees with the reviewer at all 256 values.

The review's verdict, findings and audit texts are in `fixtures/records/independent-review.json`.

## Provenance and redaction

- **Producer.** The Rust output files the producer's records cite ship byte-exact under `fixtures/producer/`. The verifier checks each against the sha256 the record cites:
  - step 2: `graphs-final`, `amf-v2`, `fq-v2`, `q1-v2`, `q2`;
  - step 1: `graphs-main`.
- **Producer pre-registration.** It ships as a redacted copy.
- **Producer sources.** The Rust sources (crate, crate2, feynquad, amf-driver) and the record scripts are not shipped. Their sha256 are in the record extracts.
- **Reviewer.** The reviewer's frozen value files (`final2/values-<event>.json`), `FROZEN.sha256` and `tests.json` ship byte-exact and match the review record's hashes.
- **Reviewer redacted copies.** The comparison file, the pySecDec values and the pre-registration ship as redacted copies.
- **Reviewer sources.** The engine and drivers are not shipped: two driver scripts carry private paths. Their sha256 are in the review extract.
- **Records.** `fixtures/records/` holds the producer's step-1 and step-2 records and the review as public extracts: the whole record, every string passed through a fixed **redaction** rule, with the full record's sha256. The rule maps private paths (including build-cache paths) and worker directories to placeholders, and account labels to roles ("the producer", "the reviewer"). It is stated in each extract and in `fixtures/provenance.json`.

## Files

| File | Content |
| --- | --- |
| `fixtures/release-values.json` | released values: per graph, event and block, value, u and u components at ε⁻⁴…ε⁰ |
| `fixtures/release-table.json` | 4 graphs: stable id, factors, status, labels (the review's), orders, dashboard before and proposed |
| `fixtures/identity.json` | dashboard rows of the 4 graphs at the parent commit; collision search |
| `fixtures/producer/` | the producer's cited Rust output, byte-exact (step 1 and step 2), and its pre-registration (redacted) |
| `fixtures/review/` | the reviewer's frozen values, `FROZEN.sha256`, `tests.json` (byte-exact); comparison file, pySecDec values, pre-registration (redacted) |
| `fixtures/records/*.json` | public extracts of the producer's step-1 and step-2 records and of the review |
| `fixtures/provenance.json` | record pins, shipped files and their citations, redaction rule, sha256 of every fixture's content |
| `verify.py`, `results.json` | standard-library verifier and its regenerated output |
| `catalogue-entry.json` | source rows for the dashboard catalogue (applied by the dashboard steward) |
| `MANIFEST.sha256` | sha256 of every package file except `results.json` |

## Checks and negative controls

The 14 checks are listed in `verify.py`'s docstring. The 12 negative controls each change one input in memory:
- one released value;
- one u;
- the ±1-ulp variant routes of one graph-event;
- one structural zero;
- m_t at 1 TeV;
- one reviewer value, in every reviewer route;
- the AMF scalar triangle at O(ε);
- the R1 label;
- the P6 label;
- two stable ids;
- one byte of a producer file;
- a private path in a record.

Each must make its stated check fail for exactly the stated item, and `results.json` records how.
