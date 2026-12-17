# hepkit-q11

Status: **diagnostic**. Every output line carries `"status":"diagnostic"`. The method has not been validated
against an independent same-event computation of the eleven words.

This crate implements the q11 role of the `pp-tth-nl1-v1` contract. It sums the eleven factorisable two-loop graphs
D042 D045 D048 D125 D126 D127 D129 D143 D148 D155 D158 of q qbar -> t tbar H as one group. These graphs have a closed
massless quark loop (n_l = 1) on the s-channel gluon, combined with the one-loop top current.

License: none is specified. This candidate makes no license grant.

## Build and use

    cargo build --release --offline --locked      # without --offline if the git dependency is not cached
    cargo test --release --offline --locked -- --test-threads=1
    echo 'NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1' | target/release/hepkit-q11

### Library

* `hepkit_q11::evaluate(input: &str) -> Result<String, String>` at the crate root is the contract entry point. It
  returns one JSON object without a trailing LF. A caller that needs LF-terminated lines must append the LF itself.
* `Q11::setup()` does the one-time process setup (Clifford algebras) and returns a reusable evaluator.
  * `Q11::evaluate` and `Q11::evaluate_full` run the complete fresh event path on every call. There is no
    per-event cache.
  * `evaluate_full` also returns diagnostics: gates, per-word values and uncertainties, per-word V, and stage
    seconds (fit, main grid, error-estimate grids).
  * `Q11::with_schedule` runs the same path with a diagnostic schedule: `Schedule::independent()` or
    `Schedule::higher_resolution()`. The contract output always uses `Schedule::default()`.
* Other functions:
  * `check_input` validates the input only.
  * `validate(input, nq)` runs the separate validation route.
  * `route_check_word(input, id, nq)` checks one word.
  * `pole_witness(input)` gives the structural eps^-4 and eps^-3 zero witness and its falsifier.
  * `truth_bubble(input, nq)` runs the scalar-bubble truth control and its mutants.
* Every evaluation runs on one worker thread with a 64 MiB stack while the caller waits. Panics, invalid schedules,
  non-finite intermediate or output values, and inputs longer than `MAX_INPUT_BYTES` are returned as errors.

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
* Exit codes: 0 on success, 2 for invalid input or usage (message on stderr), 1 for a runtime failure.

### Timing and control driver

`q11-timing` is the one-core timing, control and comparison driver. It has these modes:

* `run [--schedule prod|ind|hr] <event>...` does the setup once, then evaluates each changed event.
* `controls <A> <X> <O>`
* `validate <event> [nq]`
* `witness <event>...`
* `truth <event> [nq]`
* `pick <file>` returns the first line that `check_input` accepts.
* `compare <run1> <run2>` gives per-word and per-group differences in units of the run1 uncertainty.
* `reference <fixture|-> <run> [<alt-run>]` compares per member and per group against a reference fixture. It
  compares every event in the run file, so pass a run that contains only the event of the fixture.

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
schedule changes are internal and cannot exclude a bias that all methods share.

## Internal gates and validation

Every evaluation runs these gates:

* identity;
* q.L = 0;
* light-bubble constants;
* every word finite, with fit residual and holdout <= 1e-9 and u <= 1e-6 relative;
* group u <= 1e-6 relative;
* signed member controls > 1e3 u;
* mu round trip.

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
2. There is no cross-check with external one-loop libraries.
3. Normalisation and absolute phase have been reviewed statically only.
4. Arithmetic is binary64, and the error estimates are empirical.
5. The uncertainty is empirical and undercovers at both group and member level. See "Known uncertainty misses"
   for the group misses (P500 against the reference and against the higher-resolution schedule) and the member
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

This crate is a diagnostic candidate only. Nothing in this README claims a release, a validated result or an
admitted numerical value.
