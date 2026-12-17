# hepkit-q11

Status: **diagnostic**. Every output line carries `"status":"diagnostic"`. The method has not been validated
against an independent same-event computation of the eleven words.

This crate implements the q11 role of the `pp-tth-nl1-v1` contract. It sums the eleven factorisable two-loop graphs
D042 D045 D048 D125 D126 D127 D129 D143 D148 D155 D158 of q qbar -> t tbar H as one group. These graphs have a closed
massless quark loop (n_l = 1) on the s-channel gluon, combined with the one-loop top current.

License: none is specified. This candidate makes no license grant.

## Build and use

    cargo build --release --offline --locked      # without --offline if the git dependency is not cached
    cargo test --release --offline --locked -- --test-threads=1     # tests/failure.rs and tests/checked.rs need it
    echo 'NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1' | target/release/hepkit-q11

### Library

* `hepkit_q11::evaluate(input: &str) -> Result<String, String>` at the crate root is the contract entry point. It
  returns one JSON object without a trailing LF. A caller that needs LF-terminated lines must append the LF itself.
  It returns `Err` if any implemented gate fails or is missing (see "Internal gates and failure semantics").
* Only the free `evaluate` and the ordinary `hepkit-q11` CLI select the production schedule unconditionally.
  `Q11::setup()` uses it too, but `Q11::with_schedule`, the free `evaluate_full(input, &schedule)` and
  `evaluate_raw(input, &schedule)` use the caller's schedule. Lines from an explicit schedule are diagnostic lines
  whose `method` and `issues` text still describes the production schedule: keep the actual schedule
  (`diagnostics["schedule"]`) alongside them.
* `Q11::setup()` does the one-time process setup (Clifford algebras) and returns a reusable evaluator.
  * `Q11::evaluate` and `Q11::evaluate_full` run the complete fresh event path on every call. There is no
    per-event cache.
  * `evaluate_full` also returns diagnostics: gates, per-word values and uncertainties, per-word V, and stage
    seconds (fit, main grid, error-estimate grids). It fails closed: `Err` unless every gate passes.
  * `evaluate_raw` (method, and free `evaluate_raw(input, &schedule)`) is the only raw diagnostic path. It returns
    `RawEvaluation { line, diagnostics, all_internal_gates_pass, failed_gates, verdict_error }`; `line` is `None`
    whenever a gate fails or is missing, so failed numbers exist only inside `diagnostics` (the failed-gate line is
    withheld while diagnostics are available). Parse, input, schedule, worker-thread or non-finite output errors
    return `Err` instead, with no diagnostics, on every path including the raw one.
  * `Q11::with_schedule` runs the same path with a diagnostic schedule: `Schedule::independent()` or
    `Schedule::higher_resolution()`. Contract output means the free `evaluate` or the ordinary CLI, which always use
    `Schedule::default()`; lines produced with any other schedule are diagnostic lines (see above).
* Other functions:
  * `GATES` lists the seven implemented gate keys; `gate_verdict(diag)` is the strict verdict used everywhere.
  * `event_difference(a, b)` and `rational_ratio(a, b)` give exact event relations (used by the comparison tools).
  * `check_input` validates the input only.
  * `validate(input, nq)` runs the separate validation route.
  * `route_check_word(input, id, nq)` checks one word.
  * `pole_witness(input)` gives the structural eps^-4 and eps^-3 zero witness and its falsifier.
  * `truth_bubble(input, nq)` runs the scalar-bubble truth control and its mutants.
* Every evaluation runs on one worker thread with a 64 MiB stack while the caller waits. Panics, invalid schedules,
  non-finite output coefficients and inputs longer than `MAX_INPUT_BYTES` are returned as errors. Over-long inputs
  are rejected before any copy. The free `evaluate_full`/`evaluate_raw` check the schedule and run isolated.
* There is no blanket guarantee that every intermediate value is checked for finiteness. Explicit checks: event
  chart and exact Gram entries (a non-representable Gram entry or a NaN residual is rejected), every word's S and u
  inside P4, and NaN-propagating reductions (`nmax`) in the Gram residual and the P4, P6, P7 and P8 ratios, so a NaN
  fails the check instead of being dropped by `f64::max`.

### Compatibility (diagnostic candidate)

* Signatures of `evaluate`, `Q11::evaluate`, `Q11::evaluate_full` and the free `evaluate_full` are unchanged.
* Behaviour change: both `evaluate_full` forms previously returned `Ok((line, diag))` also when gates failed (the
  free form also skipped the schedule check and the worker thread). They now return `Err`. Callers that need the
  diagnostics of a failed evaluation must switch to `evaluate_raw`.
* Removed: `fail_closed_probe`, a hidden helper of the private predecessor fork only (it was never part of the
  published crate and accepted a true aggregate with missing or false gates). Use `gate_verdict`. New public items:
  `GATES`, `gate_verdict`, `RawEvaluation`, `evaluate_raw`, `event_difference`, `rational_ratio`; hidden test hook
  `test_force_gate_failure`.
* `q11-timing` record format: failed records no longer carry `line`; every record carries `input`; exit code 3 added.
* Consumer hardening: consumers parse JSON strictly (duplicate keys are errors), require a canonical digest, a string
  admissible `input` when present and a `line` consistent with the diagnostics; every derived quantity must be
  finite (else exit 2); `reference` takes `--event` and is conditional (exit 3) without it; empty
  `identity`/`mutants`/`witness` and surplus `validate`/`truth`/`pick` arguments are usage errors (exit 2). The
  library adds NaN-propagating gate reductions and rejects non-representable exact Gram entries; for finite inputs no
  number, threshold or schedule changed.
* A bound `reference` whose run has no usable trusted-event record now lists the rejected rows (index, digest,
  reason) in its exit-2 message. No other behaviour changed in this revision; the remaining changes are tests and
  this README.

### Input and output

* Input: one ASCII line `NL1v1 s t13 t14 t23 t24 orientation` followed by LF.
  * The five values are reduced signed rationals `NUM/DEN` in mt^2 units.
  * `orientation` is `1` or `-1`.
  * The line contains no control bytes other than the final LF.
* Output: one JSON object with exactly these keys: `schema, event_sha256, role, ids, method, status, issues, coeffs`.
  * `coeffs[i] = [Re, Im, errRe, errIm]`, as decimal strings, for eps^-4..eps^0 of the group sum at exp | mu = mt.

### CLI

* `hepkit-q11 [--verbose] < event` uses the same validation and evaluation path as the library. Its output line is
  byte-identical to `evaluate`.
* Exit codes: 0 on success, 2 for invalid input or usage (message on stderr), 1 for a runtime failure or any failed
  or missing gate. stdout is empty unless the exit code is 0; on a gate failure stderr carries the failed gates and
  the full gate objects.
* Test hook (fail direction only): `HEPKIT_Q11_TEST_FORCE_GATE_FAIL=<gate key>` forces that gate to fail (the gate is
  still computed and marked `forced_failure`). It cannot make a failing gate pass. An unknown key is exit 2.

### Timing and control driver

`q11-timing` is the one-core timing, control and comparison driver. It has these modes:

* `run [--schedule prod|ind|hr] <event>...` does the setup once, then evaluates each changed event.
* `controls <A> <X> <O>` evaluates A, A again (`A_repeat`), X under the label `X_exchange_p1p2` and O under the label
  `O_orientation_flip`. The labels are the caller's claim; no relation between the files is checked.
* `validate <event> [nq]`
* `witness <event>...`
* `truth <event> [nq]`
* `pick <file>` returns the first line that `check_input` accepts.
* `compare [--allow-repeats] <run1> <run2>` gives per-word and per-group differences in units of the run1
  uncertainty.
* `reference [--event <event>] <fixture|-> <run> [<alt-run>]` compares per member and per group against a reference
  fixture. With `--event` (a trusted event file, checked for syntax and admissibility) the comparison is bound to
  that event: a fixture `event_sha256`, if present, must be a string equal to its digest; the run must contain that
  event as its only usable record; an alternate run may contain only that event and no repeats. Without `--event`
  the arithmetic is printed labelled `conditional_arithmetic_only` with `complete` null and exit 3. Fixture identity
  is never inferred from stable graph ids alone: every graph entry must carry the matching roster name. Assumptions:
  the fixture's `exp|mu=mt` chart, orders -4..0, member values summed for the group, `unc_*` + `round_*` added per
  member and an optional package-level uncertainty added to the group.
* `identity|mutants <event>...` run the identity gate alone and its mutation self-test.
* `xcmp [--conditional] <run> i j` compares an orientation pair against 3 (u_i + u_j).
* `cont [--conditional] <run> c p3 m3 p4 m4` is the continuity control from symmetric shifts at d3 = 10 d4.

Records and consumers:

* A `run`/`controls` record is `"ok": true` only if the evaluation succeeded and the strict gate verdict passed.
  Failed records have no `line`; their numbers are only under `failed_raw_diagnostics`. Every record has `input`.
* `compare`, `reference`, `xcmp` and `cont` use only records that are ok and pass the strict verdict, so historical
  `ok: true` rows with a failed or missing gate are rejected and listed. They reject nonfinite values, nonfinite or
  negative uncertainties, malformed or duplicate orders and records whose `input` does not hash to `event_sha256`.
  Repeated events are an error unless `--allow-repeats`, a flag of `compare` only (then the first is used and repeats
  are listed with bitwise line status). Unmatched events are listed on both sides, and `complete` is true only if
  every event matched and no row was rejected. A zero uncertainty with a nonzero difference gives a null ratio and is
  never covered; this null arises only from finite operands.
* Every JSON input is parsed strictly: duplicate object keys at any depth (compared after unescaping) are input
  errors. A usable record also needs a canonical lowercase 64-hex `event_sha256`; a present `input` must be a string
  that passes `check_input` and hashes to the digest (legacy rows without `input` stay usable for `compare` and
  `reference` but cannot verify `xcmp`/`cont` relations); and its `line` must parse strictly and agree with the
  digest and with the diag group coefficients and uncertainties at orders -4..0 (contract formatting). This check
  covers only the line's `event_sha256` and its formatted group coefficients and uncertainties; it ignores the line's
  `schema`, `role`, `ids`, `status`, `method` and `issues` (the synthetic test records even use empty `ids`), and it
  does not tie per-word series, the gate objects or the schedule to the line. Consumed series are validated for
  every usable row before repeats are suppressed.
* Provenance: a usable record is self-consistent, not authenticated. The consumers cannot show that a record, its
  line or its gate objects were produced by this binary, by the production schedule or from the recorded input;
  that trust stays with whoever produced and kept the run file. A legacy row without `input` is joined by its digest
  alone.
* Every derived quantity (differences, hypot, uncertainty sums, accumulations, alternate deltas, scaled thresholds
  3u, 10 u_sum, 100 u_centre, 1e-2 d, and both operands of every ratio) must be finite; otherwise the tool exits 2
  with empty stdout.
* `xcmp` and `cont` verify the intended relation exactly from the recorded input lines (`xcmp`: identical invariants,
  opposite orientation; `cont`: one invariant shifted symmetrically about the centre with d3 = 10 d4, same
  orientation, five distinct records). Without input lines they refuse; with `--conditional` they print the arithmetic
  labelled `conditional_arithmetic_only` with `pass_3u` (`xcmp`) or `pass` (`cont`) null. `bitwise_equal` compares
  f64 bits (signed zeros differ); `numeric_equal` compares values. `cont` passes only with at least one resolved row.
* A selected `xcmp`/`cont` participant that is not usable (failed record, or a false, missing or unknown gate on an
  `ok: true` record) is an input error: exit 2, empty stdout, and stderr names `event <index>:` with the reason
  (`record not ok`, or the strict-verdict message naming the gate). A bound `reference` whose primary record is not
  usable is also exit 2 (the message lists the rejected rows); an unusable alternate record gives exit 3 with
  `complete` false and the reason under `rejected_alt`.
* Exit codes of `q11-timing`: 0 completed; 3 completed with JSON on stdout but a record failed, an input row was
  rejected, a match is missing, a relation is unverified or a reference is unbound; 2 usage or input error (no
  stdout); 1 runtime failure (no stdout). Coverage misses (ratio > 1) are results and do not change the exit code.
  `identity`/`mutants` exit 3 if the gate fails or a mutant is not detected; `pick` exits 3 if no line is accepted.
  `validate`, `witness` and `truth` print their diagnostics and exit 0; they do not judge their own numbers.
* `all_ok` (and exit 0) means completion: every record usable, every match present, every relation verified. It is
  not a numerical pass. Read `xcmp` `pass_3u` (null when unverified; `arithmetic_within_3u` is the bare arithmetic),
  `cont` `pass` (null when unverified; `arithmetic_pass` needs at least one resolved row), `compare`
  `u_a_covers_difference` and the ratios. A verified relation control can exit 0 with `pass_3u` or `pass` false.

### Dependencies

The crate depends on Numerica (git rev 4b15efef), sha2 and serde_json. GMP is used only transitively, through
Numerica. Evaluation uses one math thread. The crate is relocatable: it uses no paths outside the crate.

## Physics conventions

* The top mass is fixed at mt = 1733/10 GeV, with h = mH^2/mt^2 = 1562500/3003289.
* The native chart is built from the exact invariants with 256-bit Numerica floats, followed by an exact Gram check.
* The result is the bare complex 2<B|M2>:
  * unaveraged, with unit couplings;
  * (16 pi^2)^-2 included, in GeV^-2;
  * per n_l, with n_h = 1;
  * exp measure, mu = mt.
* The group value is V = -2 Itil S4 mt^2/(s^2 (16 pi^2)^2) exp(2 gamma_E eps).
* HV projection:
  * The physical Born uses 4-dim external spins and a 4-dim light current.
  * All Dirac matrices, loop momenta and internal indices are D-dimensional.
  * The open top chain is projected with P(X) = tr_extra(X)/d_extra.
  * The output is Itil x S4 only. The extra-index continuation E is never added to the output; it appears only in
    `validate`, as a diagnostic and as a forced S4+E mutant.
* Directed ID map: D045 has the Higgs on the top leg, D048 has the Higgs on the antitop leg.

## Numerical method

* The method is grouped and direct:
  * no reduction, grid or result cache;
  * exact iterated sector decomposition;
  * global causal contour deformation;
  * soft subtraction for D126 and D125, with one shared C0_IR add-back.
* Analytic eps-Taylor log moments (NT = 5) give S through eps^+3, so V through eps^+1. There is no eps sampling.
* D-polynomial numerators are fitted from Clifford algebras with D = 4, 5, 6 and 7, with D = 8 held out.
* Uncertainty per word and order is absolute:

      |S(N80) - S(N54)| + |S(N54, lam 2.5) - S(N54, lam 1.5)|

  * It is summed with |colour| weights and convolved with |Itil| and |exp|.
  * Re and Im get the same value.
  * It is an empirical estimate, not a bound. It is known to undercover in the cases listed under "Known uncertainty
    misses" below, at both group and member level.
* eps^-4 and eps^-3 are conditional structural zeros, printed as 0 with zero uncertainty. The zero uncertainty is
  valid only under the assumption stated at the end of this list. `pole_witness` checks this:
  * Every factor of every support has a lowest Laurent order >= -1. These factors are the Gamma prefactors of both
    numerator pieces, the soft add-back, and the moment series (which is Taylor).
  * The light bubble has a simple pole and the exp factor is regular.
  * The assembled V series is bitwise zero at these orders.
  * An injected double pole is detected.
  * The witness assumes convergent parameter integrals after sector decomposition and soft subtraction, so that the
    moments after subtraction are regular Taylor moments. This assumption is not proven. The circle route in
    `validate` checks it numerically only (zero-order residual 8.2e-16 relative on event A). If the assumption
    fails, the eps^-4 and eps^-3 zeros and the lowest V order of -2 are not guaranteed.

## Known uncertainty misses

These misses are known and are not fixed. No floor, tolerance or schedule was changed to hide them. "u" is the
default (production) uncertainty of the quantity compared. A ratio above 1 means u does not cover the difference.

Group level (the eleven-graph sum, as printed in `coeffs`):

* Against an external reference on the projected event P500, the group misses by 10.99 u (eps^-1, Re), 4.87 u
  (eps^0, Re) and 1.98 u (eps^-2, Im). The relative differences are 1.0e-8 (eps^-1), 1.8e-7 (eps^0) and 5.3e-14
  (eps^-2). The independent schedule changes the eps^-1 Re value by only 1.6e-16 against a difference of 3.8e-14 there,
  so this schedule does not explain the gap. The cause is unresolved: it may be a bias common to the methods or a
  reference error. With the reference uncertainty included, the normalised group deviation is about 0.92 or less
  (orders -2 to 0). The comparison is meaningful only for P500; other events were not compared against an external
  reference.
* Against the higher-resolution schedule on P500, the group misses by 1.30 u at eps^-2 (Im, complex relative
  difference 3.5e-14).
* Earlier comparisons reported 1.01 u Im off the surface and about 5.5 u for a single word. The production
  versus higher-resolution replay of the preceding candidate build matched six events (F, Fm, Fd3p, Fd3m, Fd4p, Fd4m) and lacked
  higher-resolution matches for the seven other production events (A, B, C, P500, EQ1, EQ2, UN1; exit 3). At group
  eps^-2 Re the ratios were 1.236 u on F, 1.235 u on Fm and 1.074 u at t13 - 1/1000. D127 S eps^0 reached 6.00459 u
  there and 2.71419 u on F. D125 and D126 S eps^-1 each reached 5.52962 u at t13 - 1/10000. These are empirical
  misses. Their cause and relation to P500 remain unresolved. (F is `NL1v1 16/1 -5/1 -7/2 -4/1 -11/2 1`; its
  neighbours shift t13 by +-1/1000 and +-1/10000.)
* The eps^-4 and eps^-3 group reference residues (about 1e-22 and 1e-21) have no finite ratio against our zero
  uncertainty, so the normalised deviation is unbounded there by construction.

Member level (single words):

* At the leading support order S eps^-1, D125 differs from the independent schedule by 2.89 u (event B) and from the
  higher-resolution schedule by 5.15 u (event P500, relative 7.6e-15). The per-word uncertainty is therefore not
  supported at that order.
* Against the P500 reference, the soft-subtracted pair D125/D126 deviates by up to 2.87e3 in normalised units, at a
  relative level of 1.7e-8. This is unresolved.
* The D042 reference has an eps^-2 residue of 7.3e-22 where our result is an exact structural zero. It has no finite
  ratio against zero uncertainty.

Where u was observed to be conservative, this holds only for the internal schedule comparisons that were tested: the
production schedule against the independent and higher-resolution schedules, on events A, B, C, P500 and F, for the
group at eps^-1 and eps^0 (ratio at most 0.065). It holds for no other order, member, event or comparison. These
schedule changes are internal and cannot exclude a bias that all methods share. Each replay of these comparisons
records its own ratios; the numbers above are the ones first reported, and later replays keep every miss.

## P1 identity (diagnostic candidate)

The released P1 gate required the eleven words to have eleven distinct exact Feynman Y matrices at the event. The Y
matrix depends on the event: D148 {g, B} and D158 {g, D} have Y = [[0, (1-X)/2], [(1-X)/2, 1]] with X = s35 and
X = s45. On the hypersurface s35 = s45 (t13 + t23 = t14 + t24, equal top and antitop CM energies) the two matrices are
equal exactly. The gate then failed although the words are distinct: they have different numerators, and their values
differ. The bridge event `NL1v1 16/1 -5/1 -7/2 -4/1 -11/2 1` lies on this hypersurface (s35 = s45 = 6).

The gate now checks:

* that the roster ids and declarations match;
* that the (kind, family, propagators) signatures, the propagator sets and the numerator kinds are pairwise distinct;
* that every propagator is inside its family and has the mass of its line;
* that the mirror map is an involution;
* that every evaluated record equals its declaration;
* that, at each event, the Y matrix used by the fit equals the independently recomputed exact Y.

An exact Y coincidence between distinct words is reported as a typed `kinematic_coincidence` record, with the pair,
whether it is a declared mirror pair, and the exact matrix. It is not an identity failure. `legacy_distinct_Y` keeps
the released count, and `s35_exact`, `s45_exact` and `s35_eq_s45` give the exact certificate.

Scope of the identity gate: it checks consistency of declared metadata (a pinned per-ID table of kind, family,
unordered propagator set and mirror id entered separately from the word list; canonical unordered sets; no repeated
propagator; masses; involution; evaluated records including kind equal to the declarations) and that the exact Y
used by the fit equals the Y recomputed from the declared propagators. It does not check floating fit values or
numerator execution, the pinned table is a second entry of the same declarations rather than an independent
derivation, and equal Y matrices neither imply nor exclude identical words or equal integrals.

Output equality is claimed only for the events actually replayed against the release build: lines byte-identical on
A, B, C, P500 and the off-hypersurface events tested; on the tested hypersurface events only the `issues` entry
"gate P1 identity failed" is gone, with V and u unchanged. No claim is made for other events.

* `identity_check(input)` runs the gate alone (exact, no integrals).
* `identity_mutants(input)` is the mutation self-test. The unmodified words must pass and thirteen mutants must fail:
  declared duplicate, evaluated swap, duplicate id, propagator outside family, tampered Y, duplicate kind, broken
  mirror map, wrong mass, kind swap, D148 and D158 both self-mirror, reordered duplicate propagator set, repeated
  propagator, evaluated record with another kind.
* Tests are in `tests/identity.rs` (coincident generic asymmetric events in both orientations, off-hypersurface
  events, mutants) and `tests/failure.rs` (failure semantics, see below).

Not changed: the estimator, schedules, tolerances, floors, and every known miss listed above. The higher-resolution
misses on the bridge event and its neighbours are listed under "Known uncertainty misses"; their cause is unresolved
and not established to be related or unrelated to the P500 misses.

## Internal gates and failure semantics

Every evaluation computes exactly these seven gates (`GATES`), and the aggregate `all_internal_gates_pass` is their AND:

* `P1_identity`: metadata consistency and per-event exact Y consistency (see "P1 identity" above);
* `P2_longitudinal`: q.L = 0 (relative <= 1e-12);
* `P3_light_convention`: light-bubble constants;
* `P4_words_finite_converged`: every word finite, fit residual and holdout <= 1e-9, word u <= 1e-6 relative;
* `P6_group_uncertainty`: group u <= 1e-6 relative at orders -1..+1;
* `P7_signed_member_controls`: every member moves the group by > 1e3 u;
* `P8_mu_round_trip`: mu round trip < 1e-12.

There is no P5: that number has no key and no predicate in this crate and is left unused so that the released gate
names stay stable. `validate`, `pole_witness`, `truth_bubble`, `identity_check`, `identity_mutants` and `pick` are
standalone checks; they are not part of the aggregate and do not certify an evaluation.

Exact predicates: P4 requires, for every word and every order -1..+1, u_w[o] <= 1e-6 * max(|S_w[o]|, 1e-3 * peak)
with peak = max over orders -1..+1 of |S_w|, plus finite S and u, fit residual and holdout <= 1e-9. P6 requires group
u <= 1e-6 |S| at every order -1..+1. P7 requires each member's drop to move the group by more than 1e3 group u at
some (not every) order -1..+1.

`gate_verdict` passes only if all seven keys are present with `pass == true`, no unknown gate key exists and the
aggregate is true. Every contract path, the CLI and all `q11-timing` consumers use it.

Test matrix (run serially, `--test-threads=1`; tests named `production` use the production schedule):

| file | what |
|---|---|
| `tests/failure.rs` | strict verdict; each gate forced false through `evaluate`, `Q11::evaluate`, `Q11::evaluate_full`, free `evaluate_full`, method `evaluate_raw` (cheap schedule) and the CLI (exit 1, empty stdout, production); `q11-timing run` with P6 forced; consumers on failed rows, historical `ok: true` rows with a failed gate, missing gates, nonfinite or negative u, duplicate orders, repeats, missing matches, reused indices, wrong relations |
| `tests/checked.rs` | overflow and nonfinite derived arithmetic in `compare`, `xcmp`, `cont` and `reference` (exit 2), with the `cont` reasons `100 u_centre`, `10 u_sum_1e3` and `10 u_sum_1e4` each isolated and zero-u/zero-difference cases still completing; duplicate JSON keys; legacy digests, non-string or inadmissible inputs, inconsistent lines; repeated rows validated; `reference` binding, alternates and both joins; usage errors; both raw interfaces directly (cheap: forced gate adds exactly that gate; production: exactly `[P2]`, CLI line equals raw line); every gate through `q11-timing run` on production input (exactly the targeted gate, computed pass true, no line, exit 3; rejected by `compare` both ways and as `reference` run or alternate; the real failed A row in either `xcmp` position next to an otherwise passing orientation partner gives exit 2, empty stdout, `event <i>: record not ok`) and `controls` with a forced gate (no line, null repeat equality, exit 3) and a missing input; selected participants: after a clean `xcmp` F/Fm and `cont` F/Fd3p/Fd3m/Fd4p/Fd4m success, each selected position with each gate false or missing on an otherwise usable record (input, line, digest and relation kept) gives exit 2, empty stdout and a reason naming the event index and gate, and `compare` names the gate for the rejected row in either run; `reference` primary with a false or missing gate exit 2 naming the gate, alternate exit 3 with the gate under `rejected_alt`; real failed rows (production, P4 forced) of F, Fm, Fd3p, Fd3m, Fd4p, Fd4m at every selected `xcmp`/`cont` position; the exact planar event (see "Planar and natural-P4 input controls") |
| `tests/identity.rs` | identity gate on coincident and off-surface events, 13 mutants |
| `tests/controls.rs` | pole witness and falsifier, truth bubble and mutants, invalid inputs for library and CLI |
| `tests/q11.rs` | malformed inputs, Taylor vs circle on cheap words |

Cheap-schedule tests cannot show an otherwise passing input because that schedule fails the convergence gates by
design; exact targeting on passing input is tested on the production schedule.

The `xcmp`/`cont`/`reference` participant tests use synthetic records (real event lines, made-up values) for the
otherwise passing participants; they test the consumers' record handling, not the numbers. An earlier version of
the `xcmp` failed-row check used the same index twice and was rejected by the distinct-index rule before any record
was read; it is replaced by the tests above. A source mutant whose consumers skip the `ok` and gate checks passes
the old checks but fails the new participant and `reference` tests.

### Planar and natural-P4 input controls

* Exact planar event: `planar_construction` in `tests/checked.rs` builds rational momenta with every y component
  zero, exact mass shells (0, 0, 1, 1, h) and exact momentum conservation, beams along (3/5, 0, 4/5), above
  threshold. The line is
  `NL1v1 8612387899914304/730599330219201 -1112105457790951/730599330219201 -175124468643439/81177703357689 -37327998273271/9019744817521 -2559553100134951/730599330219201 1`
  (SHA256 of the line with its LF: dd17b7421451c93a408a43677b5b52b64ed2204bbb6c3f12cbb600089ab57323). Expected and
  tested: `check_input` returns "Gram determinant of (p1,p2,p3,p4) not negative: no real non-planar momenta"; the
  CLI exits 2 with empty stdout; `q11-timing run` writes an error record without `line` and exits 3. Moving t24 by
  +-1/10^6 makes exactly one side admissible and leaves the other with the same Gram error.
* `NL1v1 16/1 -4/1 -4/1 -4/1 -4/1 1` is admissible (its Gram determinant is negative, so it is not planar). It is a
  natural gate-failure control: P4 fails on it, the CLI exits 1 with empty stdout. It is not a planar control.

`validate` adds the following:

* odd vs even D fits;
* Taylor vs circle (K = 64, radii 0.15 and 0.30) and derivative routes through eps^+2;
* Ward gates (Abelian + mass insertion, C_A alone) with single-member drop mutants per order;
* E and the S4+E mutant;
* an explicit 16-helicity spinor reference;
* P(gamma_extra) = 0;
* D045/D048 label-swap and wrong-sheet mutants.

The tests check:

* input hardening for the library and the CLI;
* the structural-pole witness and its falsifier;
* the scalar-bubble truth control against its closed form, with wrong-sheet and wrong-mass mutants;
* Taylor vs circle on cheap words.

## Residual risks

1. There is no independent same-event transverse validation of the eleven words.
2. There is no cross-check with external one-loop libraries (ninjars, oneloopmaster and TIRust were not run for
   these supports).
3. Normalisation and absolute phase have been reviewed statically only.
4. Arithmetic is binary64, and the error estimates are empirical.
5. The uncertainty is empirical and undercovers at both group and member level. See "Known uncertainty misses"
   for the group misses (P500 against the reference and against the higher-resolution schedule, F and its
   neighbours against the higher-resolution schedule) and the member
   misses (D125, D125/D126, D042). It was observed to be conservative only in the tested internal schedule
   comparisons for the group at eps^-1 and eps^0.
6. The non-abelian Ward check at eps^-1 is vacuous, because both sides vanish there at round-off level (2.6e-15 and
   2.6e-16 relative) and it is insensitive to the opposite sign. Dropping D042 leaves a bound ratio of 2.9e-10; the
   other single-member drops exceed 1e4. At eps^0 and eps^+1 the check discriminates.
7. The p1<->p2 exchange control gives bitwise identical results, so it cannot discriminate at round-off level.
8. The eps^-4 and eps^-3 zeros, and the lowest V order of -2, are conditional on the convergence assumption stated
   under "Numerical method". That assumption is checked numerically only.
9. The `method` and `issues` fields describe the default schedule, also for output produced with
   `Q11::with_schedule`.
10. Input hardening covers the documented event grammar and size caps; no claim of safety against hostile inputs
    is made for the library, the CLI or the comparison tools. Public `rational_ratio` tokens, route ids and
    `fit_ds` are not size-checked early, and there is no aggregate memory bound for batches.
11. The test hook is compiled into the production binaries (fail direction only, process global).
12. `q11-timing` timing paths: `setup_wall_s` covers the schedule check and the one-time setup; per-event `wall_s`
    and `cpu_s` cover one `evaluate_raw` call (input check, fresh event path on the worker thread, gate verdict),
    excluding setup, record building and output; `process_wall_s` stops before serialization. CPU seconds are read
    from `/proc/self/stat` and assume 100 Hz clock ticks (not checked against the system); they cover this process
    and its threads, not children. Affinity, thread count and memory are snapshots, not proven continuous. External
    measurement around the whole process (wall, user + system CPU including children, peak RSS, affinity) is the
    reference for timing claims.
13. Strict consumers verify recorded lines against recorded diagnostics only as described under "Records and
    consumers"; they cannot prove that either was produced by this binary, and they ignore the line's non-numeric
    fields.

This crate is a diagnostic candidate only. Nothing in this README claims a release, a validated result or an
admitted numerical value.
