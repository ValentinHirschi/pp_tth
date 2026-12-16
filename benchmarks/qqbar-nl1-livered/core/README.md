# qqlive-core

Shared Rust core for the light-quark-loop (n_l^1) two-loop benchmark of **q qbar -> t tbar H** under the
`pp-tth-nl1-v1` interface. It takes a phase-space point, checks and realizes it exactly, and combines the
results of the eight role producers into one exact sum. It computes **no amplitude** itself.

What it provides:

- **Event intake (primary input).** One line `NL1v1 s t13 t14 t23 t24 orientation` with exact reduced
  rationals in units of mt^2. Masses are fixed exactly: mt = 1733/10 GeV, mH = 125 GeV,
  h = mH^2/mt^2 = 1562500/3003289. Any physical point is accepted (above threshold, non-planar, real
  momenta). Nothing is looked up. The event identity is the SHA-256 of the complete line.
- **Exact realization.** Every momentum component is c*sqrt(r) with exact rationals. On-shell conditions,
  momentum conservation, the invariants and the orientation are verified exactly. The binary64 momenta are
  proven nearest-even roundings, and the rounded momenta are re-checked exactly.
- **Five-vector import.** Reads actual four-vectors in GeV in any frame and returns an NL1v1 line. It
  rationalizes binary64 input exactly, keeps the masses fixed, reports projection and rounding shifts, and
  rejects large residuals or an ambiguous orientation. The reverse direction (`to-vectors`) is provided too.
- **Role packets.** A strict parser and renderer for `pp-tth-nl1-v1` packets: exact key set, roster IDs and
  stable hashes, five `[Re, Im, errRe, errIm]` decimal-string tuples for eps^-4..eps^0.
- **Exact combination.** Packets are summed as exact rationals with their signs. Uncertainties add linearly,
  and an unavailable uncertainty stays unavailable: it is never set to zero. Packet status fields are claims
  and are never adopted as validation.
- **Group callbacks.** A synchronous library entry that takes the six group producers as plain
  `fn(&str) -> Result<String, String>` callbacks and enforces roles, IDs, order, the event and the line
  format.

## Build and test

Requires Rust >= 1.96 and the dependencies pinned in `Cargo.lock` (fetched by Cargo).

```sh
cargo build --release --locked
cargo test --release --locked -- --test-threads=1
```

`tests/SELECTION.txt` lists the test selection. The integration tests use only the bundled events
`tests/events/{A,B,C,D,E}.nl1`, momenta the crate realizes itself, and test-fixture callbacks whose decimals
are hashes, not physics.

## Command line

```text
qqlive-core realize                                    < EVENT     realization report (JSON)
qqlive-core from-vectors [--tol X] [--denominator N] [--line-only] < VECTORS
qqlive-core to-vectors                                 < EVENT     certified binary64 momenta (vector text)
qqlive-core check-packet EVENT_FILE PACKET_FILE                    validate one role packet
qqlive-core sum EVENT_FILE PACKET_FILE...                          exact sum of all eight role packets
qqlive-core fresh                                                  the frozen fresh test events
qqlive-core time [--require-single-cpu] FIRST SECOND               one-process realization timing
```

Results go to stdout, diagnostics to stderr. The exit status is 0 on success and 2 on any invalid input or
failure. Options are strict: unknown, repeated or incomplete options are errors.

Example round trip:

```sh
qqlive-core to-vectors < tests/events/A.nl1 > a.p5
qqlive-core from-vectors --line-only < a.p5          # an NL1v1 line within ~1e-16 of A (not A itself)
qqlive-core from-vectors < a.p5                      # full report: residuals, shifts, orientation check
```

## Library

```rust
// primary: exact NL1v1 line
qqlive_core::evaluate(line: &str) -> Result<String, String>                 // realization report JSON
qqlive_core::event::parse_line(line)?;  qqlive_core::realize::realize(&ev)? // typed momenta and checks

// five four-vectors (GeV) -> NL1v1
qqlive_core::from_vectors(text: &str) -> Result<String, String>             // JSON report, default options
qqlive_core::vectors::from_vectors(text, &VectorOptions { tol, denominator })  // typed: line, event, report
qqlive_core::to_vectors(line: &str) -> Result<String, String>

// role packets
qqlive_core::packet::render_packet(event_sha256, role, method, status, issues, coeffs)
qqlive_core::check_packet(line, packet) -> Result<String, String>
qqlive_core::sum(line, &packets /* &[&str], all 8 roles */) -> Result<String, String>

// six group callbacks, in process
let cb = qqlive_core::GroupCallbacks { q36_mixed8, topline8_topside6, q11, triangle6, penta4, crossline8 };
qqlive_core::evaluate_groups(line, &cb) -> Result<String, String>          // JSON
qqlive_core::groups::evaluate_groups(line, &cb) -> Result<GroupSum, String> // typed exact sums
```

A role producer depends on this crate, realizes the event, computes its group and emits its packet with
`render_packet`. Its own `evaluate(input: &str) -> Result<String, String>` returns that packet, as the
interface requires.

## Documentation

- [`docs/conventions.md`](docs/conventions.md): event line, kinematics, frame, signs, orientation, masses.
- [`docs/vector-input.md`](docs/vector-input.md): the five-vector format, checks, tolerances and report.
- [`docs/group-callbacks.md`](docs/group-callbacks.md): the six-callback entry, its enforcement and result.
- `data/contract.json`: the bundled interface contract (SHA-256
  `5fb8a336089cc8abd758fc9afd93e99992bc4580165d79787efc68f2a3b347b5`, checked at every load).

## Scope and limits

- No amplitudes, group values or double-virtual results are computed here. Timings measured for this crate
  cover only its own plumbing.
- Status fields in packets are unauthenticated payload claims. Results report them and never treat them as
  validation. `sum` reports `complete_validated_by_payload_claims` when every packet claims `validated`.
  That status is a claim and not a validation.
- Group callbacks are untrusted. The duplicate-function-pointer check and the SYNTHETIC label refusal are
  best-effort guards, not provenance checks.
- Realization needs every nonzero component and invariant in the normal binary64 range. Points outside it are
  refused with an error. See `docs/conventions.md`.
- Dependencies: `numerica` (Symbolica project, pinned git revision; arbitrary precision through `rug`, so
  GMP/MPFR are linked transitively), `sha2`, `serde_json` (`arbitrary_precision`). The crate itself uses
  no GMP or MPFR directly.
