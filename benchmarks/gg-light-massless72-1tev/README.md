# gg-light-massless72-1tev

Bare two-loop x Born interference **2<B|M_G>** of the 72 gg two-loop graphs with one massless light-quark loop
(n_l = 1) of `benchmarks/gg-light-massless72`, evaluated at the stored 1 TeV point
`benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json` (binary64 inputs converted exactly), plus four
calibration anchors that are reported but never counted or added. Inputs: 12 files of commit
`503a5c3bd3480669aef17515ed349cea353e9dd1`. Scope limits and failed predictions: `ADDENDUM.md`.

> **Single graphs, gauge and reference dependent.** Each row is one Feynman-gauge graph with a chosen gluon
> polarisation reference. Rows are not addable; **no channel total is given** and none may be formed from these
> files. No gauge-invariance claim is made. At eps^0, mu = m_t, raw, the printed top-minus-beam shift relative to
> |2Re_beam| reaches 9.24 (D0385); for D0069 it is -1.89. D0837/D0838 vanish only in the beam reference. Values are
> bare (no UV renormalisation, no IR subtraction).

## What is computed
- 2<B|M_G>: 16 helicities and SU(3) colours summed (not averaged); n_l = 1 (per flavour), n_h = 1; g_s = g_Htt = 1;
  T_F = 1/2; (16 pi^2)^-2 included; HV, D = 4 - 2 eps; Feynman gauge; GeV^-2; 2Re and 2Im per order.
- Event: s = 10^6 GeV^2, m_t = 175.00000000000017 GeV (stored binary64). The stored momenta are binary64 roundings and
  are not exactly on shell; they are used as stored. mu = m_t means **mu^2 = 30625 GeV^2 exactly** (not m_t^2).
- 8 charts: {beam, top} reference x {mu^2 = 30625, mu^2 = 1} x {raw, exp = exp(+2 gamma_E eps) raw}; timelike sheet
  (-s - i0)^(-2 eps) = s^(-2 eps) exp(+2 pi i eps). Loop sign, symmetry and projector conventions are inherited from the
  shipped reduction of the parent benchmark; no new diagram derivation.
- **Headline orders eps^-4..eps^1** in `results/values-1tev.json`. eps^2 is computed but kept in
  `quarantine/eps2-1tev.json`: no amplitude-level eps^2 reference exists, it is never a headline value.

## Accounting (72 distinct IDs + 4 anchors)
| partition class | n | leading order (all 8 charts) |
|---|---|---|
| kernels_in_principle | 46 | eps^-3 (planar D0069-71, D0073-75, D0128-135) or eps^-2 |
| partial_kernels (T1) | 18 | eps^-3 (D0124-127) or eps^-2 |
| beam_only (D0837, D0838) | 2 | beam: exactly 0 at every order; top: eps^-2 |
| structural_colour (exact SU(N) zero) | 6 | exactly 0 (D0374, D0377, D0380, D0383, D0387, D0390) |
| anchors, outside the counts | 4 | D0064, D0067: eps^-2; D0311, D0313: beam 0, top eps^-2 |

Zero handling: `exact_zero` cells are zero by the exact reduction and exact zero weights, not by a tolerance. The six
colour zeros have no gg binding; they are discharged by the exact SU(N) colour computation (gate S) and checked to be
stored as exact zeros (G7). Order groups over the 54 planar graphs: 18 at eps^-3, 36 at eps^-2; all 10 self-energy graphs
at eps^-2; eps^-4 is exactly zero everywhere (`tables/leading-orders.tsv`).

## Method (native)
Rust; dependencies exactly `Cargo.lock` (Symbolica/Numerica/Graphica git rev 4b15efef with GMP/MPFR, serde_json);
gzip inflate and SHA-256 in the crate; no external solver, no Python. One exact form-factor bank per gg side (37 sides)
from the shipped Laporta reduction (grouped, shared by all graphs; no per-graph solve), every master mapped exactly onto
three closed-form series (97/97). Spin-colour Born projection weights are shared by all graphs. Exact SU(N) colour:
trace algebra over Q(i) Laurent polynomials in N. MPFR at 256 bits, rerun at 384 bits. In the physics computation (timings excluded) binary64
occurs only in (a) exact ingestion of binary64 inputs, (b) diagnostics with three decimal places in scientific
notation, (c) construction of tamper X14; the Borwein
zeta depth is an integer formula with an exact GMP proof of its bound.

## Gates (32; `results/checks-1tev.json`, `calibration/archived500.json`)
Measured values of this build (internal precision differences unless stated; they are not accuracy statements):
| gate | measured |
|---|---|
| E0 12 inputs, size + sha256 before parsing; E1 event and scale identity; E2 72 = 46+18+2+6, anchors disjoint | pass |
| E3 76 x 8 charts, headline -4..1; E4 quarantine rows = headline rows, 8 charts, 5-field cells (no exception) | pass |
| B1 Born vs one-loop fixture: total / per helicity by label / beam vs top | 2.1e-15 / 8.9e-15 / 2.3e-17 |
| B2 Born Ward e1->p1, e2->p2 (both references) | <= 3.3e-26 |
| R1 f parts real-only, d parts imaginary-only (exact); R2 W_f real, W_d imaginary | pass; <= 3.6e-78 |
| R3 Euclidean interference real; R4 leading 2Im / 2Re; R5 2Im(L+1) = 2 pi 2Re(L) | 3.2e-76; 4.9e-75; 1.3e-73 |
| Z predicted zero sets and order groups (76 x 8); T q-only beam zero / top non-zero | 0 violations |
| W Ward C4b (27 planar sides), C4a (6 SE sides incl. D0064), exact; drop-D0373 / drop-D0064 controls break | pass |
| W2 own-side Ward witness: W is blind to the sign of 9 planar sides (D0069, D0124, D0125, D0385, D0386, D0909, D0914, D0918, D0919); D0373 own non-zero | pass |
| F 24 sides with a d part form 12 exact pairs | pass |
| S exact SU(N): 6 zero, 66 non-zero = Gell-Mann at N=3; S2 76 routes once each, inseparable = D0311, D0313, D0837, D0838 | pass |
| I rotation / boost; P 256 vs 384 bit; IP zero rows and split headline/eps^2 scales | 1.4e-74; 2.1e-75; 1.343e-74 headline, 2.625e-74 eps^2 |
| G6 components vs per-helicity (historic scope); G7 direct per-helicity contraction before pruning, 560 direct bound rows and 48 S-discharged rows across seven orders, zero rows absolute | 2.4e-75; 3.282e-75 headline, 9.673e-75 eps^2 (zero rows 0) |
| C1 masters vs table; C2 form factors eps^-4..1 (legacy denominators) / C2H headline orders only (headline denominators); Q2 eps^2 form factors | 2.9e-61; 1.1e-32 / 2.0e-32; 2.1e-32 |
| C3 500 GeV: 76 graphs x 8 charts x eps^-4..1 vs the producer's binary64 table (7296 numbers) | 2Re 3.0e-14, 2Im 3.2e-14 |
| C3 Born vs event500, D0064/D0067 beam 2Re vs union at mu=mt, raw and exp, -4..0 | 7.6e-16; 1.5e-15 |

## Uncertainty and labels
- Cell `[2Re, 2Im, flag, abs_err_2Re, abs_err_2Im]`, 19 significant digits for nonzero central values (decimal
  rounding of the 256-bit value). abs_err = |256-bit - 384-bit| is arithmetic only and far below the print rounding. Flags:
  `exact_zero`, `computed`, `2Im_structural_zero` (leading 2Im printed as its structural 0 after R4; the last field
  then gives the computed |2Im|, a residual, not an uncertainty).
- **No guaranteed digits and no independent 1 TeV accuracy.** There is no independent 1 TeV two-loop reference. The
  500 GeV calibration measures agreement of the same method with the producer's binary64 table, per graph-chart
  scale: planar 3.735e-15, self-energy 2.968e-15, anchors 3.038e-15, q-only/anchors in the top reference 3.153e-14 /
  3.134e-14. These measurements are limited by binary64 rounding of the table; correlated calibration cannot bound a
  new-event systematic.
- `sensitivity` (per row): `fixture_rounding_of_event_rel` = max over 8 charts and orders -4..1 of max(|d2Re|,|d2Im|)
  / graph-chart scale with the one-loop fixture's rounding of the same event (max 7.6e-14); `mu2_mt_binary64_sq_vs_30625_rel`
  = same over the 4 mu = m_t charts with mu^2 = (m_t binary64)^2 (max 3.9e-15). Representation choices, not errors.
- `reference_shift_top_minus_beam_mu=mt_raw` per order: [d2Re, d2Im, d2Re/|2Re_beam| or null when 2Re_beam = 0], raw
  measure, mu^2 = 30625, 5 significant digits for nonzero differences and 4 for nonzero ratios. Reference vectors: opposite beam and top p3 (see `src/kin.rs`). The
  other three scale/measure shifts are derivable from the chart values and are not shipped. Anchors are excluded from
  all counts.

## Reproduce
Inputs: the 12 paths of `inputs/MANIFEST.json` from a checkout or `git archive` of the commit (byte hashes enforced;
nothing else is read). The release root is sha256(`MANIFEST.sha256`) and must come from the release record.
```
mkdir REPO && git archive --format=tar 503a5c3bd3480669aef17515ed349cea353e9dd1 <12 paths> | tar -x -C REPO
scripts/reproduce.sh REPO RELEASE_ROOT [NEW_DIR]   # launcher + environment presence check, offline --locked build, verify, run, compare
```
Binary (always through the Symbolica launcher; exits 2 on usage error; after the basic usage check it exits 7 if
SYMBOLICA_LICENSE is absent or blank; the `scripts/reproduce.sh` preflight exits 2 instead):
`run --repo R --outdir NEW` (0 / 3), `calibrate --repo R` (0 / 6), `tampers --repo R --out NEW_TAMPERS_JSON --timing-out NEW_TIMING_JSON`
(two distinct new files; 0 / 4), `verify --repo R --package PKG --expect-root SHA256` (0 / 5). `verify` checks the external root, an exactly sorted
unique manifest equal to the files present (`target/` excluded), modes and sizes from `inclusion-map.json`, then
recomputes all deliverables byte for byte, all 32 gates, calibration, and replays the tamper suite byte for byte.
`scripts/compare.sh PKG NEW_DIR [NEW_TAMPERS]` (PKG the absolute package path, e.g. `"$PWD"` in the package
directory) is an independent sha256-only comparator against `FROZEN-OUTPUTS.sha256`. Tamper suite: 27 cases, each with an exact frozen failed-gate list and exact gate count
(`results/tampers.json`; timings separately in `results/tamper-timing.json`). Measured costs: `REPRODUCTION.json`.

## Appendix: provenance, attribution and dependencies
This appendix records facts established from the repository history and local metadata. It is not a licence, grants
or changes no rights and is not a legal opinion. No LICENSE, COPYING or NOTICE file exists in this package or in the
repository tree at the input commit, and `Cargo.toml` has no `license` field (`publish = false`). Redistribution rights
for this derivative are not established by this package or its hashes; that determination rests with the repository
owner.

### A1 What is shipped, what is only referenced
- **Shipped (36 files):** Rust source `src/*.rs` (11), `Cargo.toml`, `Cargo.lock`, `scripts/reproduce.sh`,
  `scripts/compare.sh`, the input pins `inputs/*.json`, computed outputs (`results/`, `tables/`, `quarantine/`,
  `calibration/`), documentation (`README.md`, `ADDENDUM.md`, `prereg/PREREGISTRATION.md`, `REPRODUCTION.json`,
  `timing-run.json`) and the manifests (`MANIFEST.sha256`, `inclusion-map.json`, `FROZEN-OUTPUTS.sha256`).
- **Original work of this project:** all Rust source, both scripts and all documentation were written for this
  benchmark within the pp_tth project and reviewed before inclusion. `src/gz.rs` is a gzip/DEFLATE decoder written
  from RFC 1951/1952 and `src/sha.rs` a SHA-256 written from FIPS 180-4. A line comparison (whitespace-normalised
  lines of at least 30 characters) against all 1770 tracked `.rs`, `.py` and `.sh` files of the repository at
  `2715ff41a7316fb71d896c9b59633a7d144f0e88` finds no copied code other than generic `use`/`derive` lines and the
  standard SHA-256 constants of FIPS 180-4; none of the 36 files equals a tracked repository blob. The crate
  re-implements in Rust the conventions of the parent benchmark's Python reference (`benchmarks/gg-light-massless72/
  *.py`); no matching normalised lines of at least 30 characters were found in those files. No third-party source file is included.
- **Derived from repository data:** `inputs/partition.json` and `inputs/anchors.json` hold the 72 + 4 graph identifiers
  of the parent census (all present in `census.json`) with their class labels; `inputs/MANIFEST.json` holds paths,
  modes, sizes, hashes, commit and a note. The computed outputs are produced by this crate from the 12 inputs; besides the new numbers
  they echo input metadata (commit, schema strings, graph IDs, counts) and, in the checks report, the fixture Born sum
  compared by gate B1. The event momenta are not reproduced.
- **Generated metadata:** `Cargo.lock` is Cargo's resolution record (names, versions, sources, checksums); it contains
  no dependency source.
- **Referenced only, not shipped:** the 12 repository inputs (A2), all Rust dependencies (A4), the repository launcher
  `benchmarks/with-symbolica`, the Rust toolchain, and the external release root.

### A2 Repository inputs (12)
All 12 are read by path with size and sha256 enforced from commit `503a5c3bd3480669aef17515ed349cea353e9dd1`; the
bytes are identical at `2715ff41a7316fb71d896c9b59633a7d144f0e88`. Each was created in the pp_tth repository's own
history (introducing commit below) under one and the same committing identity, some commits recording an AI
coding-assistant co-author trailer; no other author is recorded for them. Cite the files at the commit.

| key | path | bytes | sha256 | introduced in | used for |
|---|---|---|---|---|---|
| census | `benchmarks/gg-light-massless72/fixtures/census.json` | 25021 | `eeadcf203cc58e34b679ffbca59eb95f1b9f58701fda825e4c941a1922624944` | e53bf43 (2026-12-10) | graph census of the parent benchmark (E2) |
| event500 | `benchmarks/gg-light-massless72/fixtures/event.json` | 867 | `171256d20c69aba7322276150a144ca35efac594b01ee1a7b4c1c97e1011a0d8` | e53bf43 (2026-12-10) | archived 500 GeV event (calibration) |
| form_factors | `benchmarks/gg-light-massless72/fixtures/form-factors.json.gz` | 31850 | `143f574eb2e9bfbbfdb64d18baa34c9913c69d154ddef08fb924042945e45bee` | e53bf43 (2026-12-10) | shipped form-factor reduction of the parent |
| longitudinal | `benchmarks/gg-light-massless72/fixtures/longitudinal-series.json` | 22393 | `b20b51bcc050f4cb7dfa59279835a9e705e45dd11105d89f4609a13cc5bebebb` | e53bf43 (2026-12-10) | longitudinal series of the parent (Ward checks) |
| masters | `benchmarks/gg-light-massless72/fixtures/masters.json` | 48407 | `0fd878f125bd621fcbbfcf4fd7a3b68fabf966a3c38ab7df7ca31fa4184e570a` | e53bf43 (2026-12-10) | closed-form masters table (C1) |
| nf_campaign | `reduction/fixtures/two-loop-nf-campaign.json` | 19943 | `8b332d872dd736d68df2c1edca2123bcc0b9c9b268e1c5003ef1fd7145b20ee3` | 118fdde (2026-12-07), changed 5babdb1 (2026-12-07) | schema and gg graph count echoed in the checks report |
| oneloop1tev | `one_loop_squared/fixtures/squared_amplitudes_1tev.json` | 93212 | `c7c0c696638d85c5226296a9c67e2ca5f5ec9ce9bd08f18f5cc9d6e922ca2a7d` | 06cd07a (2026-12-08) | Born spin-colour sums, helicity labels and stored momenta (fixture rounding of the event) only (B1, sensitivity) |
| point1tev | `benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json` | 628 | `12dc7cab48c4503f71704a456d2b8dc247d90baf7f985b815b3c431f66e0ffa7` | f2ffd52 (2026-12-09) | the 1 TeV event (E1, all 1 TeV values) |
| reduction | `benchmarks/gg-light-massless72/fixtures/reduction.json.gz` | 8760 | `b9e9f3235cfb27a0284fb466e21dfa2adc0428c0424e6bdbafd8914ead813674` | e53bf43 (2026-12-10) | Laporta reduction of the parent |
| routes | `benchmarks/gg-light-massless72/fixtures/routes.json.gz` | 6543 | `25e84917d76edeec42aa8ed707cd4e6e1809588031398c02e9fe320cae4e9542` | e53bf43 (2026-12-10) | colour routes (S, S2) |
| short_light_union | `benchmarks/two-loop-gg-short-light-union.json.gz` | 7073 | `77a0906b71aaec82519e6883b9eb15db861d1d8433e30a5aac32ce5df6af32ac` | 93f1103 (2026-12-08) | public D0064/D0067 values at 500 GeV (C3 only) |
| values500 | `benchmarks/gg-light-massless72/fixtures/values.json.gz` | 47226 | `e6dc8fd859a25a45fbd6860047207592d8b3b3023faae2390df49a9769434feb` | e53bf43 (2026-12-10) | producer 500 GeV values (C3 calibration only) |

Parent benchmark: `benchmarks/gg-light-massless72` (500 GeV values, reduction, masters and conventions of these
72 graphs). The 1 TeV point fixture records its source as `benchmarks/public-full-calculator.json`
`cli_request.anchor` "(Buccioni et al. Eq. (8.2) event, sqrt(s)=1 TeV)". `squared_amplitudes_1tev.json` records that
its one-loop scalar functions are the authors' AMFlow masters from their public ancillary code (`one_loop_amflow`,
repository `Philipp-Alexander-Kreer/TTH`, tree `13118efec74c5bfc81fba7c3df6194fea185f748`), conditioned in pp_tth;
this package uses only its Born sums, helicity labels and stored momenta (the complete JSON is read and
parsed), not those masters.

### A3 Literature
The stored binary64 event represents the kinematic point of Buccioni, Kreer, Liu and Tancredi, arXiv:2312.10015,
doi:10.1007/JHEP03(2024)093, Eq. (8.1). The fixture label Eq. (8.2) refers to their renormalised one-loop
interference. Our bare two-loop graph normalisation is defined above. No paper coefficients are shipped.

### A4 Build dependencies (locked, not shipped)
Direct: `symbolica` (git `https://github.com/symbolica-dev/symbolica`, rev
`4b15efef7baa286e41eddf02f72b1088eed0a26b`, features `integer-gmp`, `float-mpfr`) and `serde_json` 1 (`float_roundtrip`);
`numerica` and `graphica` are patched to the same git revision. `Cargo.lock` (lockfile version 4) pins 104
third-party packages (3 from that git revision, the rest from crates.io with checksums), including transitive and
target-conditional entries. Declared licences below are copied from each package's own `Cargo.toml` (`license` or
`license-file`) as found offline in the local Cargo registry cache (crates.io-normalised manifests) and in the local
checkout of the Symbolica revision; they were not checked against upstream and the package grants nothing.
`gmp-mpfr-sys` builds the GMP and MPFR C libraries from sources it carries. "unknown" = metadata not available locally.
- MIT OR Apache-2.0: ahash 0.8.17, append-only-vec 0.1.10, bumpalo 3.20.4, cfg-if 1.0.5, crossbeam-deque 0.8.8, crossbeam-epoch 0.9.21, crossbeam-utils 0.8.23, directories 6.0.0, dirs-sys 0.5.0, dyn-clone 1.0.20, either 1.19.0, getrandom 0.3.4, getrandom 0.4.4, inventory 0.3.25, itertools 0.14.0, itoa 1.0.19, js-sys 0.3.107, lazy_static 1.5.1, libc 0.2.191, log 0.4.35, num-complex 0.4.6, num-traits 0.2.19, once_cell 1.21.4, paste 1.0.15, ppv-lite86 0.2.21, proc-macro2 1.0.107, quote 1.0.47, rand 0.9.5, rand_chacha 0.9.0, rand_core 0.9.5, rayon 1.12.0, rayon-core 1.13.0, regex-automata 0.4.19, regex-syntax 0.8.12, rustversion 1.0.23, serde 1.0.230, serde_core 1.0.230, serde_derive 1.0.230, serde_json 1.0.157, smallvec 1.16.6, static_assertions 1.1.0, syn 2.0.119, syn 3.0.10, thiserror 2.0.21, thiserror-impl 2.0.21, thread_local 1.1.10, wasm-bindgen 0.2.130, wasm-bindgen-macro 0.2.130, wasm-bindgen-macro-support 0.2.130, wasm-bindgen-shared 0.2.130, windows-link 0.2.1, windows-sys 0.61.2
- MIT: bytes 1.12.2, data-encoding 2.11.1, ed25519-compact 2.6.1, graphica 3.0.1 (git), libm 0.2.16, libredox 0.1.25, matchers 0.2.0, nu-ansi-term 0.50.3, numerica 3.0.2 (git), redox_users 0.5.3, sharded-slab 0.1.7, tinyjson 2.5.1, tracing 0.1.44, tracing-attributes 0.1.32, tracing-core 0.1.37, tracing-log 0.2.0, tracing-subscriber 0.3.23, valuable 0.1.1, xprec 0.2.4, zmij 1.0.23
- Zlib OR Apache-2.0 OR MIT: bytemuck 1.25.2, safe_arch 0.7.4, safe_arch 1.2.0, wide 0.7.33, wide 1.7.1
- Unlicense OR MIT: aho-corasick 1.1.5, byteorder 1.5.1, memchr 2.8.4
- Apache-2.0: approx 0.5.1, simba 0.9.1
- Apache-2.0 OR MIT: autocfg 1.5.2, pin-project-lite 0.2.19
- Apache-2.0 WITH LLVM-exception OR Apache-2.0 OR MIT: wasip2 1.0.4+wasi-0.2.12, wit-bindgen 0.57.1
- BSD-2-Clause OR Apache-2.0 OR MIT: zerocopy 0.8.66, zerocopy-derive 0.8.66
- BSD-3-Clause: alloc-no-stdlib 2.0.4, alloc-stdlib 0.2.4
- LGPL-3.0+: gmp-mpfr-sys 1.7.1, rug 1.30.0
- MIT/Apache-2.0: az 1.3.0, version_check 0.9.5
- MPL-2.0: colored 3.1.1, option-ext 0.2.0
- (MIT OR Apache-2.0) AND Unicode-3.0: unicode-ident 1.0.27
- Apache-2.0 OR GPL-2.0-only: self_cell 1.3.0
- BSD-3-Clause AND MIT: brotli 8.0.4
- BSD-3-Clause/MIT: brotli-decompressor 5.0.3
- MIT OR Apache-2.0 OR LGPL-2.1-or-later: r-efi 5.3.0
- MPL-2.0+: smartstring 1.0.1
- license-file License.md ("Symbolica Source-Available License 1.0"): symbolica 3.0.2 (git)
- unknown: r-efi 7.2.0

Prerequisites to reproduce (not part of the package): a Rust toolchain (recorded: cargo 1.99.0, rustc 1.99.1); an
offline Cargo registry/git cache holding every `Cargo.lock` entry (relative to the repository root `Cargo.lock` at
`2715ff41`, the new entries are ahash 0.8.17, autocfg 1.5.2, getrandom 0.4.4, r-efi 7.2.0, serde/serde_core/
serde_derive 1.0.230, tracing-attributes 0.1.32, tracing-core 0.1.37); the repository launcher with a valid Symbolica
licence; a checkout or `git archive` of the input commit; the release root from the release record. If the package
directory is read-only, set `CARGO_TARGET_DIR` to a writable directory outside it (`reproduce.sh` defaults to
`target/` in the package; `verify` ignores a top-level `target/`).

### A5 Licence gate, exactly
After the basic usage check (exit 2), `run`, `calibrate`, `tampers` and `verify` check only that the environment
variable `SYMBOLICA_LICENSE` is set and non-empty after trimming (`src/main.rs`, `main`); otherwise they exit 7.
`scripts/reproduce.sh` tests nonzero length without trimming through the launcher and its preflight exits 2. Neither validates the key: this is a presence check, not a licence check. Use of
Symbolica requires a valid Symbolica licence under Symbolica's own terms; do not set a placeholder value to pass the
check. The sibling `benchmarks/nl1-1tev-hard-one-loop-cross` queries `LicenseManager::is_licensed()` instead; this
package's source was left unchanged.

### A6 Scope reminders
G6 dumps components for the historic scope only (70 bindings, the two mu = m_t raw charts, headline orders), so G6 is
partial; G7 covers 560 direct bound rows and 48 S-discharged rows across seven orders, IP 1824 rows (I: two
transforms x 76 x 8; P: 76 x 8) with separate headline and eps^2 scales. The failed predictions N3, N4, X1 and X24 remain failed
(`ADDENDUM.md`). The release root is external; eps^2 stays quarantined.
