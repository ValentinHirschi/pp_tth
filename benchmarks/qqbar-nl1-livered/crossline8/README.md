# crossline8 (diagnostic)

Rust library and CLI evaluating the **crossline8** group of two-loop graphs in `q qbar -> t tbar H` at order
`n_l^1`, at any exact physical NL1v1 phase-space point:

| graph | stable id |
|---|---|
| D113 | 8610e30e182b55f8ed8f05a5162604ab |
| D114 | 251e2bf9346589b29b707169096d6701 |
| D115 | 989c7a7e6b33f3c889b86f241d3dee13 |
| D116 | 961b5651e6daebd678e330b99b75dbf5 |
| D119 | 24f674765cfae34027514723ac2c0d93 |
| D120 | be40f0e0a8ccd56a9ed0163aa0c4b611 |
| D121 | d4b1d06260d1755039d2ee72b389b7bb |
| D122 | 0de6c018fc47d6ae389c2dc6a7a33e45 |

Each graph is a one-loop box (one top line) whose gluon propagator carries a massless quark bubble. The group is a
**gauge-dependent subset** (Feynman-gauge bookkeeping), not a physical observable on its own. It is one input of the
`qqbar-nl1-livered` assembly and is meaningful only together with the other roles and the lower-order pieces.

## Status

The output `status` is always `diagnostic`. The crate contains no independent matched comparison, and its
uncertainties are estimates, not bounds. `issues` always states this. It also lists every internal check that
failed (section *Checks*) and any use of non-production settings.

## Quantity

The output is the signed, colour-applied group sum of the complex bare interference `2<B|M2>`:

- HV scheme, Feynman gauge.
- Unit `g_s` and unit `Htt` vertex.
- Spins and colours summed, not averaged.
- Per light flavour, with `n_h = 1`.
- The factor `(16 pi^2)^-2` is included. Units are GeV^-2.
- Coefficients `eps^-4 .. eps^0` are given in the chart `exp|mu=mt`, which is
  `raw(mu^2 = 1 GeV^2) x exp(eps * 2 (ln mt^2 + gamma_E))`.
- Fixed masses: `mt = 1733/10` GeV and `mH^2/mt^2 = 1562500/3003289`.

The `eps^-4` coefficient is analytically zero (bubble `1/eps` times at most a double soft-collinear pole). On the
production series engine it is an **exact structural zero**: the explicit pole depth of every (rank, subtraction
face) term of every piece and setting stops at `eps^-3`, so no term reaches `eps^-4`. The value and the error are then
exactly `0`, `method` says `eps^-4 exact structural zero (no term reaches it; error 0)`, and the diagnostic `eps^-4`
names the lowest reachable order. If any term could reach `eps^-4`, the raw value is printed instead (never replaced
by zero), and a structurally unreachable but nonzero value is a runtime failure. On the circle control route the raw
value is printed as computed, and its coverage by the quoted error is checked (check `Z`).

## Input (stdin)

```
NL1v1 s t13 t14 t23 t24 orientation
```

The input is one ASCII line ending in LF.

- **Invariants:** given in units of `mt^2`, as exact reduced `NUM/DEN` with `DEN > 0`, for example `-13/3` or `9/1`.
  The numerator and the denominator are each at most 120 decimal digits.
- **Definitions:** `s = (p1+p2)^2` and `tij = (pi-pj)^2`.
- **Momenta:** `p1 = q` and `p2 = qbar` are incoming. `p3 = t`, `p4 = tbar` and `p5 = H` are outgoing.
- **Orientation:** `sign det[p1;p2;p3;p4]` with rows `(E,x,y,z)`. It is `1` or `-1`.

The input is refused with exit code 2 in all of these cases:

- non-canonical tokens: unreduced, `+` sign, leading zeros, `-0`
- CR, TAB or extra lines
- a point at or below threshold
- a non-positive beam product or transverse momentum
- a non-positive Higgs energy
- a non-negative Gram determinant, meaning a planar or unphysical point

Thresholds and planar limits are refused, not approached.

## Output (stdout)

The output is one JSON object with exactly these keys, in order:

`schema` (`pp-tth-nl1-v1`), `event_sha256` (SHA-256 of the full input line including the LF), `role`
(`crossline8`), `ids`, `method`, `status`, `issues`, `coeffs`.

`coeffs` holds five `[Re, Im, errRe, errIm]` decimal strings for `eps^-4 .. eps^0`. With a single setting the errors
are `null`, G5 and Z are skipped, and `method` and `issues` say so (`err = null`, `checks G1-G4`).

The official API (`evaluate`, the `crossline8` binary) always uses the production settings on the physical `-i0`
branch, and `status` is always `diagnostic`. The `+i0` wrong-branch control exists only through `Options::conj_i0`
(and `conj` in `crossline8-check`). A control report names it in `method`
(`contour deformation (+i0 WRONG-BRANCH CONTROL: ...)`) and in `issues` (`wrong-branch control: ...`), so a detached
control packet cannot pass for a causal result.

Errors go to stderr. The exit code is 2 for invalid input and 1 for a runtime failure. A runtime failure includes:

- a non-finite coefficient, or a non-finite or negative error (signed negative centres are valid)
- a non-finite intermediate
- an internal panic, which is caught

## Library

```rust
let json: Result<String, String> = crossline8::evaluate("NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n");
let report = crossline8::evaluate_with(line, &crossline8::Options::production())?;  // full Report
let control = crossline8::evaluate_with(line, &crossline8::Options::circle_production())?;  // circle control
```

Each `Setting` has an `engine` field: `Engine::Series` (production) or `Engine::Circle` (the earlier eps-circle
kernel, unchanged and kept as a control). Struct-update literals such as `Setting { n: 48, ..C_SET }` keep working.
`K` and `rho` are not used by the series engine, but they are still validated. Any report that is not the exact
production setting (including `circle_production`) lists `non-production settings or control hook in use` in
`issues`. Its coefficients and `method` are otherwise those of the circle route.

The event-independent setup runs once per process (`OnceLock`): it checks the census digest, decompresses the census
and parses the eight routes. `Report` also carries:

- per-setting, per-graph and per-piece Laurent series (metric part and every Ward-reduced piece)
- the circle-extraction tails (circle route) or the per-order summation-rounding floors (series route)
- every check with its value and threshold
- the error budget split into its four parts
- colours and diagnostics

`Options` refuses all of the following:

- zero settings, or more than two
- duplicate tags
- `n` outside `2..=512`
- `K` outside `16..=128`
- `rho` outside `(0, 0.25]`
- `lam` outside `(0, 64]`

## Build and run (inside the repository)

The census is the repository's tracked file
`benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz`. It is included by relative path at compile
time and verified at run time by its SHA-256 (`430f08aa...aa9`). The crate therefore builds only at its place in
the repository tree, and keeps no second copy of the file.

```
cargo build --release --offline --locked
target/release/crossline8 < event.nl1
target/release/crossline8-check production [circle] [conj] < e  # contract + per-piece evidence
target/release/crossline8-check report 48 32 [K RHO] [circle] [conj] < e # custom settings (diagnostic controls)
target/release/crossline8-check single 48 [K RHO] [circle] [conj] < e    # one setting: errors null, G5/Z skipped
target/release/crossline8-check boxes 64 [series] < event.nl1   # maximal scalar box controls (circle default)
target/release/crossline8-check sequence a.nl1 b.nl1 a.nl1      # one process: setup once, timings, repeat parity
target/release/crossline8-check spawn BIN event.nl1 out.json    # cold isolated CLI run with child usage
cargo test --release --offline --locked
```

`crossline8-check` parses its arguments strictly: a malformed, partial or extra argument is a usage error (exit 64),
never a fallback to other settings. `conj`, if given, must be last, with `circle` just before it.

### Dependencies

The direct dependencies are `numerica` (Symbolica project, pinned git revision), `sha2` and `flate2`. They are
locked in `Cargo.lock`. An offline build needs these git and registry sources in the local Cargo cache.

`numerica` pulls in `rug`/`gmp-mpfr-sys` transitively, which means GMP and MPFR are compiled from source. The crate
itself makes no direct GMP calls.

## Method

1. **Exact kinematics.**
   - The Gram matrix `p_i.p_j` is exact (rational).
   - Every Feynman-parameter matrix `Y_ij = m_i^2 + m_j^2 - (q_i - q_j)^2` is exact. So are the Born and tree
     denominators and the soft-pole invariants. Each is rounded once to binary64.
   - On-shell and lightlike zeros are therefore exact. No cleaning and no shell projection is done.
   - A nonzero entry below `1e-9` of the largest one is kept and reported as an issue.
   - The Dirac traces use momenta realised at 256 bits and rounded once. The realisation is checked against the
     exact Gram matrix (relative error below `1e-12`) and against the requested orientation.
   - Traces, Gamma functions (Lanczos), quadrature and accumulation run in binary64.
2. **Integrals.**
   - Feynman-parameter sector decomposition with contour deformation, on the `-i0` (causal) branch.
   - The dressed propagator has power `1+eps` (metric part). The Ward-reduced longitudinal part (power `2+eps`)
     gives triangle and bubble pieces.
   - The bubble factor `b'(eps)` is exact.
   - Quadrature is Gauss-Legendre with a quintic node map.
   - **Series engine (production).** The eps dependence is analytic. Point-independent factors are exact Laurent
     series: `Gamma(n + c eps)` (zeta recurrences, explicit poles), `1/(a+1+b eps)`, the `D^p` binomials, `b'(eps)`
     and the prefactor. Per point only entire factors remain (`exp(eps E)` and the numerator polynomial in `D`),
     carried as Taylor recurrences to length `M = 2 + explicit pole depth + 1`. There is no eps sampling, so no
     circle aliasing or truncation leakage. Each subtraction face is evaluated once on its own `n^(nv-|w|)` grid,
     and its node weights are contracted exactly (`W/(a+1+b eps) - H(eps)`). Unsupported exponent or pole patterns,
     non-finite values and Taylor-length overflow are errors, never a silent switch of engine.
   - **Circle engine (control).** Laurent coefficients come from `K` points on an eps circle of radius `rho`.
3. **Family sharing.** Members whose kinematic matrices are exactly equal up to a line permutation share one
   decomposition, contour, `F`, `U` and Jacobian per point.
4. **Settings.** Production uses the central setting `C = n80 lam8 series` and the error setting
   `Q64 = n64 lam8 series`. `Options::circle_production()` gives `C = n80 K24 rho0.1 lam8` and
   `Q64 = n64 K24 rho0.1 lam8` on the circle engine.
5. **Uncertainty.** This is an estimate, given per `Re` and `Im` and per order. `T(.)` denotes transport into the
   chart, colour-weighted with `|col|`. The error is the sum of four parts:
   - `T(|C - Q64|)` per graph.
   - Series: `T(summation-rounding floor)`, which is `64u` times the per-order sum of `|terms|` (faces included).
     Circle: `T(extraction floor)`. For each piece and setting, the tail is `max_{m=K-8..K-5} |c_m| rho^m`, taken
     from the same circle values. The floor is `tail * rho^-n`. It covers circle aliasing and per-value roundoff.
   - `64u` times the sum over pieces of `|chart coefficient|`. This covers cancellation between pieces.
   - `64u |value|`.
6. **Colour.** Explicit Gell-Mann sums must equal the exact Fierz colour for every graph, and partner graphs must
   have equal colour.

## Checks (reported, never used to alter values)

| check | test | threshold |
|---|---|---|
| G1 | colour-applied metric `eps^-3` against the analytic soft pole, per graph | `<= 1e-8` relative |
| G2 | `|eps^-4| / |eps^-3|`, per graph and setting | `<= 1e-9` |
| G3 | Ward zeros of the longitudinal part: `eps^-3`, plus `eps^-2` for soft type A | `<= 1e-8 |metric eps^-2|` |
| G4 | closed-form bubble pieces against the kernel | `<= 1e-7` |
| G5 | group `|C - Q64|` | `<= 1e-5` of the order scale (`1e-4` at `eps^0`) |
| Z | group `eps^-4` (analytic zero) within `3 err` for both `Re` and `Im` | ratio `<= 3` |
| G6 | contour validity per setting (series): wrong-sign `Im F` max ratio on interior and face points | `<= 1e-12` |

On the series engine an exact structural `eps^-4` zero makes G2 and Z trivially `0`. They then carry no numerical
information. The per-family G6 diagnostics also report `min |F|/scale`, `max |arg U|` and the explicit pole depth.

Reduced settings were observed to fail G1, G3 and G5 at the tested points (not a universal property), so they are
diagnostic controls only.

## Controls (`crossline8-check boxes N`)

The integer-power scalar box of every distinct maximal box family goes through the same kernel. It is compared with
analytic poles in three cases:

- **On shell (EZ box 7).** The `eps^-2` coefficient is `3/2 B`, with `B = 1/(s02 (s13 - M))`. The pass flag requires
  `eps^-2 <= 1e-8` and `eps^-1 <= 1e-6`.
- **Off shell.** The top mass^2 on the box line is multiplied by `1 + 1e-3` (EZ box 8). The lead ratio to box 7 must
  be `2/3`, which shows that the kernel does not snap back onto the shell. Its `eps^-1` converges slowly with `N`
  (about `3e-5` relative at `N = 96`). The strict internal `1e-6` flag therefore reports `all_pass=false`, and that is
  expected. The lead ratio is the discriminating quantity.
- **`+i0` (wrong branch).** These maximal scalar boxes have no absorptive part at the tested physical points. The
  `+i0` branch is therefore **not** detectable at box level: the negative control is vacuous there and reports
  `pass=false`. Branch sensitivity is shown on the full group instead: `report ... conj` against the same settings
  without it, and the test `branch_sensitivity_group`. That test also asserts the metadata: `-i0` only in the
  physical method, the `+i0` wrong-branch label in the control's method, issues and `i0_branch` diagnostic.

These controls check scalar poles only, through `eps^-1`. They do not validate the dressed tensor finite parts.

## Timing

`crossline8-check sequence` measures each step from input to serialised contract JSON (`evaluate_with` plus
`to_json`). For every step it records:

- monotonic wall time
- process CPU time (user + system), taken from `getrusage`
- peak RSS, from `/proc/self/status` `VmHWM`
- CPU affinity before and after the step

On the measurement host, `getrusage` reported `ru_maxrss = 0` for these binaries. `VmHWM` is therefore the RSS figure
to use.

Setup and input reading are separate steps. Repeat parity compares the contract bytes, so clocks are excluded.
`spawn` measures a cold isolated CLI process: child wall time, child CPU and stdout bytes.

Builds are not timed. Non-Linux platforms report the measurement as unsupported, and those commands exit with 1.

These timings were measured on one pinned core (nice 10, one math thread, affinity unchanged), with `production`
including the error setting. They are host-specific.

| step | series (production) | circle (`circle_production`) |
|---|---|---|
| setup (once per process) | 0.004 s | 0.004 s |
| first event A (setup done) | 27.9 s wall, 27.6 s CPU | 190.7 s wall, 188.4 s CPU |
| changed event B, warm | 28.1 s wall, 27.8 s CPU | 193.6 s wall, 190.2 s CPU |
| cold isolated CLI, A | 27.8 s wall, 27.6 s CPU | |
| peak RSS (`VmHWM`) | about 4.9 MiB | about 4.9 MiB |

The speedup is about `6.8x` on the changed event. The series profile is split per setting: `C` takes about 7.7 s of
geometry and 9.8 s of accumulation, and `Q64` about 4.0 s and 5.0 s.

## Provenance and rights

The integration kernel (`graph`, `dirac`, `secdec`, `poles`, `cx`) derives from the project's earlier route-A
dressed-box implementation. The exact-input layer, the error model and the checks were added for this crate. No
license is declared, and use follows the terms of the repository this crate is part of.

## Limitations

- This is a gauge-dependent subset. Its absolute normalisation and sign conventions are those listed under
  *Quantity*.
- The uncertainty is an estimate. No independent sector solver, permutation, precision ladder or library arm is part
  of the crate.
- The box controls are scalar only, through `eps^-1`.
- Only physical non-planar points are accepted.
- The series error drops the circle tail. Its quadrature part is the two-setting difference, as on the circle route.
  It was tested against an `n112` single setting at one point only.
