# quark_nl1

Finite two-loop amplitude for `q qbar -> t tbar H`, the part with one closed light-quark loop (coefficient of n_l^1), at a physical event chosen by the user (events too close to an edge of phase space are refused).
Nothing is stored for single events: traces, reduction and integrals are calculated when called.

**Status: reviewed on 24 December 2026. A separate review found no error in the program. This does not show that the formulas are right, and no number of this program is an approved physical result.** An earlier, much stricter test was not passed, see [below](#what-is-known-and-what-is-not). This term alone is not a cross section.

## Use

    cargo build --release --locked
    target/release/quark-nl1 < request.json > result.json
    target/release/quark-nl1 --digits 16 < request.json
    target/release/quark-nl1 define                       # the complete definition of the numbers

    {"channel":"qqbar","contribution":"two_loop_light_finite","top_mass":173.3,"higgs_mass":125,"mu_squared":30032.89,
     "points":["NL1v1 36000000/3003289 -276357/50000 -158649/100000 -158287/100000 -100881/20000 1"]}

* The same request works in `pp_tth`; in Python: `pp_tth.two_loop_light_finite("qqbar", momenta, 173.3, 125, 173.3**2, digits=None)`.
* **Only m_t = mu = 173.3 GeV and m_H = 125 GeV, only channel `qqbar`.** Everything else is refused.
* A point is five momenta `[E,px,py,pz]` in GeV (quark, antiquark incoming; top, antitop, Higgs boson outgoing) or an event line `NL1v1 s t13 t14 t23 t24 sign`.
  All numbers can be decimal strings or fractions of any length. A JSON number counts as the double it stands for; one with more than 17 digits is refused, with and without `digits`.
* `digits` = N, 1 to 64, asks for N correct digits. Without it a fast calculation is made, with its own stated error.
* `--rows` prints all intermediate numbers as text. Exit code 0: all events done. 2: bad request, nothing written. 3: at least one event refused, with a reason.
  4: digits asked for not reached. `pp_tth` stops the whole batch at a refused event (exit code 1).

In Rust: `quark_nl1::api::evaluate(line, digits)`.

## Which event is calculated

Momenta in double precision fix an event only to about 16 digits, and they are not exactly on the mass shells. They are turned into one exact event by the rule in
[EVENT_RULE.md](../oneloop_live/EVENT_RULE.md): three-momenta of the tops and directions of the beams are kept, the energies follow from the masses, both beams
are scaled by one factor, and the Higgs boson follows from momentum conservation. A change above 1e-9 of the largest energy is refused.
The answer returns the exact invariants in units of m_t^2, with s = 2 p1.p2 and t_ij = 1 - 2 pi.pj, and the event line.
To ask for 30 digits of your own event, give the momenta as long decimal strings, or give the line.
The effect of rounding in your input is not calculated and not contained in the errors.

## Result

All values are for one light flavour (multiply by n_l), summed over spins and colours, in GeV^-2, with g_s = 1 and top-Higgs vertex 1; the factors 1/(16 pi^2) are contained.

| name | meaning |
|---|---|
| `finite` | F = I + Q |
| `ratio_to_tree` | F / <M0\|M0> in units of (alpha_s/(4 pi))^2 |
| `interference_light`, `interference_light_heavy` | I = 2 Re <M0\|M2>, parts n_l and n_l n_h (n_h = 1 top loop) |
| `square_light`, `square_light_heavy` | Q: part of the squared one-loop amplitude linear in n_l, parts n_l and n_l n_h |
| `interference`, `square` | the sums I and Q |

Each has `value` and `abs_error`. The object `digits` holds the same numbers as strings, `requested_digits`, `reached_digits`, `limited_by`, the exact event and its line.

**Finite part.** d = 4 - 2e, 't Hooft-Veltman scheme. Ultraviolet: alpha_s in MS-bar with n_l flavours at mu = m_t, top loop subtracted at zero momentum;
top mass, top field and Yukawa coupling on shell. Infrared: M_fin = Z^-1 M with the minimal factor Z of Becher and Neubert (poles in e only, no pi^2 terms).
A scheme with finite terms in its operator (Catani, q_T) gives other values of I and Q. `quark-nl1 define` prints everything, with the anomalous dimensions.

**What is not in F:** terms n_l^2 and n_l^0, real radiation, parton densities, the average over initial states (1/36).

## Errors and digits

The error of every number is an estimate from repeated calculations with other nodes, paths and number types, not a strict bound.
Without `digits` the aim is 1e-7 of F or better. Parts that miss it are repeated once with longer numbers. If the aim is still missed, the answer
has the larger error, and a warning above 1e-6.

With `digits` = N the integrals are repeated with different methods and longer arithmetic until the estimated relative error of all results is at most 10^-N.
If this is not possible, there is no number: `status` is `digits_not_reached`, `limited_by` names the part that failed, `reached_digits` and `relative_error` say how far it got.
Complete events were tried up to 64 digits at one event and up to 40 digits at several. At the event with 64 digits, a run of the same program with 50 digits requested agrees within its stated errors, which is about 50 digits of F. This tests convergence, not the formulas.

CPU time on one core of a loaded server, 40 random events between 1.05 and 12 times the threshold energy: 4 to 7 s without `digits` (slowest event 17 s), 1 to 2.5 minutes for 16 digits,
with 21 to 36 MB of memory. In earlier runs 30 digits took about 5 minutes, 40 digits 12 to 14 minutes and 64 digits 88 minutes.
Building this crate takes 10 to 15 minutes of CPU time.

The digits are digits of convergence for the event printed in the answer. They do not show that the formulas are right.

**Different from the other contributions with `digits`** (`full_virtual`, `one_loop_squared`, ...): the object `digits` is there also without a request, with `requested_digits` null;
a request that is not reached gives no number, while the others give the best number they have; there is no `input_error`.

Events closer to an edge of phase space than the tested ones are refused (limits in `src/gate.rs`), also sqrt(s) above 100 TeV.

## What is known and what is not

* All poles cancel within the errors at every event, or there is no result. This does not test the finite part.
* **Comparison at new events.** At eight random events chosen after everything was fixed (sqrt(s) from 476 to 3320 GeV, m_t = mu = 173.3 GeV, m_H = 125 GeV; one near the threshold, one with an antitop close to a beam) this program was compared with separately written programs: the tree and the one-loop terms, all 87 two-loop graphs in eight groups, and the finite remainder. The largest difference was 2e-10 of the largest coefficient of a group of graphs and 6e-12 of the largest term of the remainder, by default and with 16 requested digits. A first test had been left incomplete, and a second one with much stricter limits was not passed: eight one-loop numbers at its highest energy differed by up to 7e-13 (relative) from an older program; the new comparison does not explain that. Not tested are single graphs, what both sides share (the list of graphs, the definition of the finite part, the subtraction formulas), other masses and scales, and higher energies.
* **The stricter test of 23 December 2026.** It was made with an earlier version of this program. Its first round failed: at the highest energy eight related one-loop numbers were 4.7 to 16 times the summed errors away from an older program, the limit was 3. Its second round stayed incomplete. A third one-loop program, whose author and runner had not been told the outcome, agrees with the tested version in these eight numbers. The older program was not repaired and run again, so the cause is not shown.
* Q agrees with the part linear in n_l of `one_loop_squared`, a separate calculation in this project, at the event of the test in all digits compared (about 16).
* At another Higgs mass, 15 published values (arXiv:2402.03301) were compared: 14 agree within three summed errors, one differs by 3.6. The reason is not known.

## How it works

87 two-loop graphs have one closed light-quark loop; 85 are calculated, two are exactly zero. The light bubble makes a gluon line "dressed" (its power shifts by e).
Labels such as D107 in the sources are graph numbers.

| group | graphs | method |
|---|---|---|
| q36 | 36 graphs with both loops on the light-quark side or on the s-channel gluon | exact functions of s, coefficients in `data/q36_table.txt` |
| mixed8 | 8 with a light bubble and a closed top loop | exact reduction to one-loop integrals |
| q11 | 11 one-loop corrections of the top side, light bubble on the s-channel gluon | the same |
| topline8, topside6 | 14 with a dressed gluon on the top line or at a three-gluon vertex of it | integrals from a linear system in an added mass |
| crossline8, penta4 | 12 with two gluons between the quark and the top line, one dressed | the same |
| triangle6 | 6 with a light-quark triangle | two-dimensional numerical integral with subtractions |

| folder in `src` | content |
|---|---|
| `api.rs`, `ask.rs` | the call, the definition, the JSON request |
| `eval.rs`, `groups.rs`, `parts/`, `digits.rs` | one event: all parts, repetition with longer numbers, the path with `digits` |
| `exred/`, `lower/`, `dressed/`, `tri6/` | the groups of graphs and the one-loop amplitude |
| `fast/`, `lower_float/`, `dressed_float/`, `real/` | the same formulas with 128- and 256-bit floats, used without `digits` |
| `assembly/`, `zeros.rs`, `gate.rs`, `masses/` | renormalisation and infrared subtraction by two routes, checks, limits, masses |

Tests: `cargo test --release --locked`, and `tests/two_loop_light_finite.py` in the main project.
