# nl1q44: live exact-event q36 + fast mixed8 (contract pp-tth-nl1-v1), DIAGNOSTIC

**Status: permanently diagnostic.** Every packet has `"status":"diagnostic"`, and its first issue says why. The
crate runs internal consistency gates on every event, but no independent admission exists:

- no independent derivation of the q36 coefficients K;
- no independent physical check of the scalar triangle C0 at eps^+1;
- the precision and quadrature uncertainties are model estimates, not certified bounds;
- the mixed8 fast shear chart is reviewed for supported interior events only (no endpoint, coalescing-cut or
  arbitrary-boost coverage); ill-conditioned charts are refused, never extrapolated.

Passing gates does not upgrade the status. Failing gates are listed as issues, and the packet is still emitted
complete.

The crate covers the n_l^1 bare two-loop qqbar -> t tbar H roles **q36** (36 IDs) and **mixed8** (8 IDs). That is
44 of the 87 IDs of the channel. The two roles are disjoint. They share one event preparation and the Born witness.

## Layout and build

The crate lives at `benchmarks/qqbar-nl1-livered/q44/nl1q44`. It is one member of the Cargo workspace
`benchmarks/qqbar-nl1-livered/q44` (one `Cargo.toml`, one `Cargo.lock`), together with its kernels `../m8fast`
(production mixed8: `chart.rs`, `kernel.rs`), `../c0p1` (shear-chart primitives used by m8fast), `../m8hpc` (physics
types, Born, numerators, assembly types and the slow comparison kernel) and `../group-check` (group-level check
through the published core `../../core`). Build inside a checkout of this repository: three committed tables are
compiled in place, by repository-relative path, and the core is a path dependency.

| file | used as |
|---|---|
| `benchmarks/qqbar-light-s-channel36/src/alg.rs` | exact algebra module (`#[path]` in `src/lib.rs`) |
| `benchmarks/qqbar-incoming-nonabelian/coeffs.json` | coefficient table (`include_bytes!`, SHA-256 checked at setup) |
| `benchmarks/qqbar-light-gluon-polarization14/forms.json` | form table (`include_bytes!`, SHA-256 checked at setup) |
| `benchmarks/qqbar-nl1-livered/core` | published `qqlive-core` (group-check only) |

Build and test (release profile only, offline, locked):

```
cd benchmarks/qqbar-nl1-livered/q44
cargo test  --release --offline --locked --workspace --no-run -j2   # libraries, binaries, test executables
cargo build --release --offline --locked --workspace -j2            # adds the group-check binary
cargo test  --release --offline --locked --workspace -j2 -- --include-ignored --test-threads=1
```

The test run covers `m8hpc` (branch-cut unit tests of `src/num.rs`) and `nl1q44` (`tests/all.rs` = contract,
fast44 and end-to-end modules; the ignored end-to-end tests run full two-loop evaluations). Targets without tests
are marked `test = false` and `doctest = false`, so no extra test executables are built. The workspace release
profile sets `debug = false`, `incremental = false` and `strip = true` (file size only).

`nl1q44-group-check EVENT_FILE...` runs `nl1q44::group_q36_mixed8` in process inside the `q36_mixed8` slot of the
published core combiner `qqlive_core::groups::evaluate_groups` and checks each line with
`qqlive_core::packet::parse_for_event`. The core validates the slot completely before it calls the next slot, so
the expected result is an error in slot `topline8_topside6` (absent here by design); swapped and single-line
outputs must be refused in slot `q36_mixed8`.

Dependencies:

- Symbolica / numerica / graphica at git revision `394f6e16d97823ac3920e95a5537741a26622dcd` (workspace patch);
- the published core pins its own numerica revision `4b15efef7baa286e41eddf02f72b1088eed0a26b`, so two numerica
  builds are expected in one workspace build; the core sources are used unchanged;
- serde_json (features `float_roundtrip` and `arbitrary_precision`, unified for the core) and sha2.

Native code enters only transitively, and is disclosed here: `gmp-mpfr-sys` (GMP, MPFR, MPC) through `rug`,
because Symbolica's `integer-gmp` and `float-mpfr` features are enabled. This crate does not call GMP directly. A
Symbolica licence must be available to the build and run environment as Symbolica requires; this package ships no
licence key and makes no licence claim of its own (no licence file is added; the repository's terms apply).
`Cargo.lock` was resolved offline from a cached registry; a fresh machine needs the same crate versions and the
pinned git revisions available to Cargo.

Run with a single math thread, for example `RAYON_NUM_THREADS=1`, pinned to one core. Timings depend on the
machine; `nl1q44-control run` and the CLI report wall time, thread CPU time and peak RSS per event.

## API

```rust
pub fn evaluate(input: &str) -> Result<String, String>          // two LF lines: q36, then mixed8
pub fn evaluate_with(en: &Engine, input: &str) -> Result<String, String>  // reusable context (Engine::production())
pub fn group_q36_mixed8(input: &str) -> Result<String, String>  // explicit qqlive-core group adapter (same bytes)
pub fn evaluate_bundle(input: &str) -> Result<Bundle, String>   // both packets from one shared evaluation
pub fn evaluate_q36(input: &str) -> Result<String, String>      // single q36 JSON object (same evaluation)
pub fn evaluate_mixed8(input: &str) -> Result<String, String>   // single mixed8 JSON object (same evaluation)
pub fn evaluate_detailed(input: &str) -> Result<(Bundle, live::Evaluation), String>  // + gates, residuals, budgets
pub fn strict::split_bundle(out: &str, event_sha256: Option<&str>) -> Result<[String; 2], String>
```

`input` is the complete event line, LF included, at most 4096 bytes:
`NL1v1 s t13 t14 t23 t24 orientation\n`. The rules for this line are:

- The five invariants are exact reduced rationals `NUM/DEN` in units of m_t^2. DEN must be positive, and integers
  need the `/1`.
- t_ij = (p_i - p_j)^2. The legs are p1 = q and p2 = qbar (incoming), p3 = t, p4 = tbar and p5 = H (outgoing).
- `orientation` is `1` or `-1`, and equals sign det[p1;p2;p3;p4].
- The constants are m_t = 1733/10 GeV and m_H = 125 GeV. h = 1562500/3003289 is used exactly.

Invalid input is refused before any setup.

`group_q36_mixed8` has the callback type `fn(&str) -> Result<String, String>`. It returns exactly the two lines that
the qqlive-core group slot `q36_mixed8` requires:

- ASCII, final LF, no CR;
- no blank or extra lines;
- q36 first, then mixed8.

Each line is one compact packet with exactly the keys
`schema,event_sha256,role,ids,method,status,issues,coeffs`, in that order. `coeffs` holds five
`[Re, Im, errRe, errIm]` decimal strings for eps^-4..eps^0. They are the GROUP SUM of complex bare 2<B|M2>:

- unaveraged, in HV, with unit g_s and a unit Htt vertex;
- (16 pi^2)^-2 included;
- in GeV^-2, per n_l, with n_h = 1, the exp measure and mu = m_t.

An unavailable uncertainty is `null`.

Before any packet is returned, `strict::check_packet` and `strict::split_bundle` check it. The checks are:

- strict decimal grammar, so no NaN or Inf;
- nonnegative uncertainties;
- keys in contract order, with no duplicates;
- the contract ID roster;
- the permanent-limitation first issue;
- the two-line shape.

A malformed value is a runtime error, never an output.

CLI: `nl1q44 < event`. It prints the two lines to stdout. stderr gets the failed gates, a JSON report (gates with
residuals, separate uncertainty budgets, stage timings), and the wall, thread and process CPU time and peak RSS.
Exit codes:

- 0: success (packets diagnostic);
- 2: invalid input, including stdin over 4096 bytes;
- 3: runtime failure.

## Method

- **Exact event.** Every dot product is an exact rational built from (s, t13, t14, t23, t24, h). The guards are
  exact: positive energies, nonzero top transverse momentum, nonplanarity (y4^2 > 0), threshold, and nonzero Born
  denominators.
- **q36.** The Born overlaps are exact rational traces. The 24 grouped units use the exact coefficient algebra of the
  two committed tables. Each unit is `2<B|B_side>/(16pi^2)^2 K(eps) exp(2eps(ln(mt^2/s)+i pi)) e^{2 gE eps}`.
- **mixed8 (production).** `m8fast::kernel::FastKernel` on the same explicit momenta and the same m8hpc physics and
  assembly; both triangle orientations from one real shear chart (orientation B by the exact Feynman-parameter
  permutation x0 <-> x1), exact one-coordinate primitives, nested tanh-sinh at level J = 7 and J - 1 = 6 from one
  pass, heavy bubble by real-axis tanh-sinh with exact -i0 logarithms, 320 bits. The (p, J) = (320, 7) setting is the
  registered fallback: the fast kernel's frozen selector passed no candidate (UNMET, kept, stated in every packet).
- **mixed8 (slow control `slow-production` only).** The `m8hpc` kernel works on explicit CM momenta, built from
  the exact squared components; only square roots are rounded, at m_prec + 128 bits. Its physics is HV, Feynman gauge, contracted analytic traces, and light
  bubble x [heavy bubble + top-loop triangles in both orientations]. The integration is deformed Gauss-Legendre over
  Feynman parameters. A second grid provides the quadrature estimate.
- **Uncertainty per part**, with each budget reported separately in the report:
  - quadrature/resolution: 2 |level J - level J-1| (fast) or |base - alternative grid| (slow control), mixed8 only;
  - precision model: 2^-(p-32) x n_units x sum|unit| for q36, 2^-(p-40) x sum|parts| for mixed8;
  - the exact quantization residual of the printed 34-digit value.

  The sum is rounded outward to 3 significant digits. Parts below the near-zero floor carry at least |value|.
  Derived structural zeros carry 0.

## Gates (per event; failures become issues, status stays diagnostic)

| gate | bound |
|---|---|
| q36 own-order bookkeeping: \|all36 - sum of 24 units\| / \|all36\|, per order and part (bookkeeping only) | 1e-100 |
| q36 derived exact-zero pattern (K_{-4} = 0 in every unit -> eps^-4, Im eps^-3 exact zeros) | exact |
| event realization: s, t13, t14, t23, t24, five shells and conservation recomputed from the kernel's momenta | 1e-90 (relative to s) |
| event realization: sign det[p1..p4] = orientation | exact |
| Born witness: q36 exact overlap vs mixed8 numeric trace | 1e-90 |
| kernel invariants s, u | 1e-90 |
| mixed8 kernel gates: structural zeros, analytic eps^-2 Re and Im, triangle UV, heavy H0 and Im H1, contour violations | as in source |
| mixed8 quadrature per order and part, relative to max(\|part\|, near-zero floor) | 1e-12 |
| mixed8 conditioning, complex and per part | 2^(p-120) |
| mixed8 no unexpected near-zero component (only Im eps^-2 is analytically zero) | none |

## Settings (all predeclared in `live::EngineCfg`)

| label | q36 bits | mixed8 engine | role |
|---|---|---|---|
| production | 448 | fast, 320 bits, J = 7 (J - 1 = 6 resolution) | default; registered (320, 7) fallback, selector UNMET |
| reference320 | 320 | fast, 320 bits, J = 7 | kept outcome: q36 own-order 1e-100 gate out of reach |
| control-prec | 640 | fast, 448 bits, J = 8 | precision and level control |
| control-prec-p | 640 | fast, 448 bits, J = 7 | precision only (same nodes as production) |
| control-256 | 256 | fast, 256 bits, J = 7 | kept failure (the five 1e-90/1e-100 gates, see Controls) |
| slow-production | 448 | slow m8hpc, 320 bits, grids (384, 512) / (256, 384) | legacy slow integral on identical momenta, comparison only |

Additional mixed8 gates of the fast engine: the kernel gates are applied to level J and separately to level J - 1;
both levels must be complete and finite; the resolution 2 |J - (J-1)| is gated at 1e-12 per order and part; the
shear chart linearity residual replaces the contour-violation count. A kernel or chart refusal is a runtime error
(exit 3), never a packet. Panics are contained and returned as `Err`.

## Controls

`nl1q44-control`. Events are passed as `LABEL=PATH`, and only labels are printed. Every run prints a binding record
with the sha256 of the running executable. The exit code is nonzero on any unexpected outcome.

```
nl1q44-control run production A=a.nl1 B=b.nl1 C=c.nl1 A=a.nl1            # setup once, changed events, repeat identity
nl1q44-control run control-256 --expect-fail "Born witness q36 exact vs mixed8 numeric;event realization: invariants, shells, conservation;mixed8 kernel invariant s;mixed8 kernel invariant u;q36 own-order unit sum equals all36" A=a.nl1
nl1q44-control run reference320 --expect-fail "q36 own-order unit sum equals all36" A=a.nl1
nl1q44-control compare production control-prec A=a.nl1                     # unrounded |cand - ctrl| <= cand uncertainty
nl1q44-control compare production control-prec-p A=a.nl1                   # same nodes: also |cand - ctrl| <= cand precision model
nl1q44-control compare --both production slow-production A=a.nl1           # slow kernel, same momenta (see below)
nl1q44-control lines saved-a.jsonl saved-b.jsonl                           # printed role lines, |a - b| <= errA + errB
nl1q44-control flip production A=a.nl1                                     # orientation-flip invariance
nl1q44-control mutate production DropC1 A=a.nl1                            # injected kernel defect must be detected
nl1q44-control analytic production A=a.nl1                                 # eps^-2 vs exact-Born analytic value
```

`compare --both` with equal q36 precision (production vs slow-production) passes only if every role, order and part
agrees within err(candidate) + err(control), the candidate passes every gate, the q36 packets agree in every field
exactly (each field reported separately) with `method` equal once the documented settings tag
`Settings <EngineCfg::describe()>.` is isolated, and the mixed8 packets agree exactly in schema, event_sha256, role,
ids and status (`method` and `issues` name the kernel and settings by design). Whole-packet q36 byte identity is
still printed but cannot hold, because `method` names the settings.

Expected outcomes: production passes every gate on the contract examples; control-256 fails exactly the five gates
listed above (their bounds lie below 256-bit resolution); reference320 fails exactly the q36 own-order gate; the
four kernel mutations are detected by comparison with the unmutated evaluation (no internal gate detects them).

## Known limitations

- Diagnostic only; see the top of this file. These checks are not independent:
  - The q36 unit-sum gate only checks bookkeeping.
  - The Born witness compares totals, not side weights, signs or reductions.
  - Orientation flip compares values only.
- Exposed examples only. A and B are the contract examples, and C is the 1000 GeV integration example (orientation
  -1), all in `../../core/tests/events`. None of them is an untouched test event.
- Open comparison items outside this package: an archived 500 GeV per-role comparison recorded a miss at mixed8
  eps^-2 Im (nonzero archived imaginary residual with zero reported bound, analytically zero leading imaginary part,
  historical MISS retained). The tiny nonzero value is the archived reference, not this package's output: it was
  stored with a reported uncertainty of exactly zero, the archived comparison recorded the miss against it, and the
  residual's origin is unresolved. The leading eps^-2 coefficient is real, so its imaginary part is zero analytically; the fast mixed8
  packets of this package report that component as 0 within their error estimate. An earlier packet from a different
  producer carried a separate tiny residual of opposite sign; it is not the fast packet. None of this rescores the
  historical miss, and a zero bound does not establish that the archived value is exact. Separately, the fast
  kernel's (p, J) selector passed no candidate (production uses the registered (320, 7) fallback). Both items remain
  unresolved.
- Kernel mutations are detected only by comparison with an unmutated evaluation, not by an internal gate.
- Not covered here: the remaining 43 IDs, the one-loop square, and the independent pole, UV and hard-function
  comparisons. A channel result needs all of them.
- Kernel branch handling: `m8hpc::num::C::log_lower` now maps Im = -0 with Re < 0 to -i pi. It previously gave -3 i
  pi, and a unit test covers it.
- The 256-bit settings fail the gates whose bounds (1e-90, 1e-100) lie below 256-bit resolution: the Born witness,
  the event-realization invariants, the kernel invariants s and u, and the q36 own-order gate. That failure is kept
  as a control.
