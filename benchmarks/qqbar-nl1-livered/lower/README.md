# qqlive-lower

One-core, arbitrary-event evaluator of the n_l^1 lower-order pieces of the two-loop
**q qbar -> t tbar H** amplitude at fixed exact masses (mt = 1733/10 GeV, mH = 125 GeV), exp chart at
mu = mt: signed bare pole predictions, UV additions, minimal Becher-Neubert IR subtraction, the n_l^1
one-loop squares (bare and UV-renormalized), the finite hard cross, Born normalizations, uncertainties and
provenance. It does **not** compute the bare two-loop amplitude; the full finite two-loop hard interference
needs that separately. Status is always `diagnostic` (see Limitations).

The crate sits in the repository at `benchmarks/qqbar-nl1-livered/lower` and depends on the repository's
`pp-tth` library by the relative path `../../..`. The elementary subcrate `elementary/` (`qqbar-elementary`)
supplies the tadpole/two-point one-loop masters through eps^+2 in process.

## Build and test

Requires Rust >= 1.96 and the dependencies pinned in `Cargo.lock` (registry and git sources as listed
there). Native Symbolica/RustFlow code is used at run time; obtain and configure a Symbolica licence
according to Symbolica's own terms if your use requires one (this package makes no licence assumption).

```sh
cd benchmarks/qqbar-nl1-livered/lower
cargo build --release --locked              # add --offline with a warm registry/git cache
cargo test  --release --locked --workspace -- --test-threads=1
```

`--workspace` runs both suites (this crate and `elementary/`) in the single unified feature
configuration of the build. Outputs are in Cargo's target directory (`target/release/qqlive-lower`,
`target/release/qqbar-elementary`) unless `CARGO_TARGET_DIR` says otherwise.

## Run

```sh
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1
printf 'NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n' | taskset -c 0 target/release/qqlive-lower > out.json
# several events in one process (setup once): strict outputs, separate controls, timing
taskset -c 0 target/release/qqlive-lower --sequence NEWDIR < events.nl1
# historical one-loop calibration against the committed nearby2 table
taskset -c 0 target/release/qqlive-lower --calibrate NEWDIR
```

Options: `--heavy-direct` (closed-top masters by direct RustFlow AMF instead of the transport gather).
There is no option to read master cells from outside: the epsilon-shear demand of every event is always
generated in process. Any unknown, repeated or extra argument is refused.

Exit codes: 0 success; 2 invalid arguments or input (nothing evaluated); 1 refused or failed evaluation,
failed control in `--sequence`, or I/O error. On a refusal nothing is printed on stdout; the reason is on
stderr. Stage timing (JSON) is printed on stderr.

## Library

```rust
let json: String = qqlive_lower::evaluate(line)?;          // interface entry: fn evaluate(&str) -> Result<String, String>
let ctx = qqlive_lower::Context::new()?;                    // prepare once (per thread), verify provenance
let a = ctx.evaluate(line_a)?;                              // then any number of changed events
let (b, stages, computed, event) = ctx.evaluate_detailed(line_b)?;   // + stage timing and retained state
let v = qqlive_lower::controls::controls(&event, &computed)?;       // separate validation controls
```

`Context` holds no event values. The prepared setup (bank parse and key binding, process compilation,
colour algebra, elementary quadrature nodes) lives in thread-local / process-wide storage and is reused
by every `Context` on that thread; `Context` is therefore not `Send`.

## Input

One ASCII line `NL1v1 s t13 t14 t23 t24 orientation` with exactly one LF, single spaces, five reduced
canonical `NUM/DEN` (DEN > 0, including `/1`) in units of mt^2, orientation `1` or `-1`. Events below
threshold, with a non-negative Gram determinant of (p1..p4), or otherwise unphysical are refused. The event
identity is the SHA-256 of the complete line. Momenta are realized from the exact invariants at 256 bits and
rounded to binary64; the exact chart is re-checked.

## Output (`qqlive-lower/1`)

One JSON object on one line: `schema`, `event_sha256`, `role` (`lower`), `status` (`diagnostic`),
`method`, `issues`, `conventions`, `born`, `one_loop_projections_bare_2<B|X>` (`gauge_G`, `heavy_H_n_h`:
eps^-2..eps^1), `bare_pole_prediction` (`T_total`, `T_l`, `T_l_n_h`), `uv_addition` (`n_l`, `n_l_n_h`),
`bn_ir`, `one_loop_square_n_l1` (`bare`, `uv_renormalized`), `hard_cross_finite`, `uncertainties`,
`provenance`. Complex entries are `[Re, Im, errRe, errIm]`, real entries `[value, err]`, all decimal
strings (shortest round-trip binary64); orders eps^-4..eps^0 unless stated. The output never contains
`null`, NaN or Inf: an unavailable entry refuses the evaluation. The first 15 keys are the fields of the
earlier `sr23-qq-lower/1` object; `provenance` is new.

Units and normalization: values in GeV^-2; g_s = |g_Htt| = 1; (16 pi^2)^-1 per loop included;
unaveraged colour and helicity sums (HV, D = 4 - 2 eps, 16 four-dimensional helicities); signed complex
projections 2<B|X> = 2 sum_h sum_c conj(B_c) Gram_cc X_c; exp chart ((4 pi)^eps e^(-gamma_E eps) stripped
per loop, (mu^2)^eps with mu = mt); coefficient of n_l^1 at n_h = 1 (the `n_l_n_h` entries are the
n_l n_h parts); on-shell top mass, Yukawa and fields, decoupled top. Bare pole prediction
T = BN_l - UV_l - UV_lh; its eps^0 entries are finite parts of these additive pieces only.

## Method

Exact intake and realization -> one-loop masters: the 33 ordered q qbar scalar masters are transported
along a certified real mass ray from the committed public bank
(`benchmarks/qqbar-native-amf-8192/results/scalar_bank.json`, eps^-2..eps^1) to the event chart with
measured errors (the bank is a transport boundary only, no event values are read). Where the transport
leaves cells of the A^+1 demand (epsilon shear; at all tested events the +2 cells of columns 0..7 and 10),
the elementary subcrate computes exactly those cells for the same exact line: tanh-sinh quadrature of the
Feynman-parameter log moments at 256/352 bits, validated per column against the exact Gamma form or Gauss
hypergeometric continuations through +2 and closed forms at -1/0. The cells pass a strict parser and
acceptance rules (event hash, ordered key-list hash, per-column key binding, exact chart, exact demand,
-1..+1 overlap with the transported values, structural eps^-2 zero). Closed-top masters are gathered from
the same transport. Then Born and internal-mass derivative, native grouped spin/colour projection,
analytic massless bubble, TwoLoopUvScheme UV additions, own Becher-Neubert light poles and finite
subtraction, squares and the hard cross. Every output order is evaluated with two different fills of
orders beyond the demand; any dependence refuses the evaluation.

## Provenance

At `Context::new` and for every event: SHA-256 of every embedded public data file must equal the
committed file hash (bank, family table, nearby2 calibration tables); the native projection's master order
hash must equal the bank's ordered key list hash, to which the elementary subcrate is bound column by
column (canonical key string and SHA-256 for columns 0..=10). The `provenance` output block records these
hashes, the supply object hash, the heavy route and the transport digits.

## Uncertainties

Linear worst-case model per order, not a certified interval: transported master errors (measured), heavy
closed-top master errors with a 10^-digits relative floor, elementary cell errors, 16-ulp roundoff, and
64 x the realization chart offset. **Uncertainty fields are not bit-reproducible**: repeated evaluation of
the same event (same process or fresh process) can change error strings at the 1e-13..1e-10 relative
level; values are bit-identical in all observed repeats. Do not hash error fields for identity checks.

## Controls (`--sequence`, `controls::controls`)

Mutation tests (dropped pieces, wrong branch, derivative sign, slot swaps, conjugation), absolute
Born-normalized tests, common phase, structural zeros and realization residuals, master demand and supply
record (C6), parity (opposite orientation), and the historical nearby2 one-loop calibration
(`--calibrate`). Controls are outside the output contract and are written separately.

## Dependencies

Direct: `pp-tth` (repository root, path), `qqbar-elementary` (path), symbolica 3.0.2 (git 4b15efef;
features integer-gmp, float-mpfr, serde, bincode), symbolica-amflow (RustFlow git 8e5cb6cf), serde_json
1.0.157 (float_roundtrip), sha2 0.10.9. No direct GMP use. Inherited transitive native libraries:
GMP/MPFR/MPC through `rug`/`gmp-mpfr-sys` (used by numerica, symbolica, RustFlow and pp-tth), plus the
gammaloop `feynkit-*`, `spenso`, `idenso` crates and their dependencies via pp-tth; see `Cargo.lock`.

Feature unification: the standalone elementary crate had requested serde_json `arbitrary_precision`.
In one Cargo build that feature would switch `serde_json::Number` for every crate, including pp-tth's f64
data parsing. The elementary crate only formats and parses decimal strings, so the workspace requests
`float_roundtrip` for all members, and numerica with exactly `integer-gmp`/`float-mpfr`; both test suites
are run in this unified configuration.

## Limitations and red flags

* `status` is never `validated`: no independent one-loop library comparison is attached, the +2 elementary
  cells rest on the elementary crate's own internal checks (no second system), and the error model is not
  certified.
* Uncertainty fields are not bit-reproducible (above).
* Only demands inside elementary columns 0..=10 and orders <= +2 can be supplied; any other demand shape
  refuses the event (observed demands were always the same nine +2 cells).
* Projections, Born, BN and light pieces use binary64 momenta realized from the exact line (mt rounded to
  binary64); masters and closed-top invariants use the exact chart.
* Fixed masses only; exp chart at mu = mt only; n_l^1 only.
