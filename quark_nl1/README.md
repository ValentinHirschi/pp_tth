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
* `digits` = N asks for N correct digits, N = 1 to 64. 64 is the most that can be asked for. A request that is not reached gives no number and says how far it got. Tried up to 64 digits at one event (checked there to 50) and up to 40 at several.
  Without `digits` a fast calculation is made, with its own stated error.
* `--rows` prints all intermediate numbers as text, see [From the rows to F](#from-the-rows-to-f). Exit code 0: all events done. 2: bad request, nothing written; the reason names the entry or the position in the text. 3: at least one event refused, with a reason.
  4: digits asked for not reached. `pp_tth` stops the whole batch at a refused event (exit code 1).

In Rust: `quark_nl1::api::evaluate(line, digits)`.

## Which event is calculated

Momenta in double precision fix an event only to about 16 digits, and they are not exactly on the mass shells. They are turned into one exact event by the rule in
[EVENT_RULE.md](../oneloop_live/EVENT_RULE.md): three-momenta of the tops and directions of the beams are kept, the energies follow from the masses, both beams
are scaled by one factor, and the Higgs boson follows from momentum conservation. A change above 1e-9 of the largest energy is refused.
The answer returns the exact invariants in units of m_t^2, with s = 2 p1.p2 and t_ij = 1 - 2 pi.pj, and the event line.
To ask for 30 digits of your own event, give the momenta as long decimal strings, or give the line.
The effect of rounding in your input is not calculated and not contained in the errors.

### What a number means in JSON and in Python

| given as | value used for the exact event |
|---|---|
| JSON integer `125`, JSON number `125.0` | the same double, exactly 125 |
| JSON number `173.3`, Python `float` 173.3 | the nearest double, 173.30000000000001136..., taken exactly |
| JSON number with 16 or 17 digits | also the nearest double, not the decimal number |
| JSON number with more than 17 digits, zeros at the end included | refused; write it as a string |
| JSON string or Python `str`: `"173.3"`, `"1.733e2"`, `"1733/10"` | exactly 1733/10 |
| Python `int`, `Fraction`, `Decimal` | exactly that number |

* **Masses and scale:** here a double next to 173.3, 125 or 30032.89 stands for this constant. `173.3` and `"173.3"` therefore give the same event with m_t = 1733/10 exactly, that of the event line. In momenta they are two different numbers, and the events differ by about 1e-16.
  The other contributions with `digits` take the double itself also for the masses.
* **`digits`:** in JSON `16` and `16.0` are the same number and both are accepted, `"16"` and `16.5` are not. In Python only a whole number `16` is accepted, not `16.0`, `"16"` or `True`.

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

## From the rows to F

`--rows` prints everything that F is made of. This section adds it up by hand for one exact event, the one under [Use](#use). In the folder of the main project:

```sh
cargo build --release --locked
cargo build --release --locked --manifest-path quark_nl1/Cargo.toml
cat > request.json <<'END'
{"channel":"qqbar","contribution":"two_loop_light_finite","top_mass":173.3,"higgs_mass":125,"mu_squared":30032.89,
 "points":["NL1v1 36000000/3003289 -276357/50000 -158649/100000 -158287/100000 -100881/20000 1"]}
END
quark_nl1/target/release/quark-nl1 --rows < request.json    # the rows below, among others
target/release/pp_tth < request.json                        # JSON: "finite":{"value":...,"abs_error":...} and the other sums
```

```python
import pp_tth
line = "NL1v1 36000000/3003289 -276357/50000 -158649/100000 -158287/100000 -100881/20000 1"
answer = pp_tth.two_loop_light_finite("qqbar", line, "173.3", 125, "30032.89")
print(answer["finite"], answer["digits"]["sums"]["finite"][0])
```

All three give the same F. In JSON and Python, `value` and `abs_error` are doubles, and the strings in `digits` have all digits of the `result` rows. The rows needed (the last digits can differ on another computer, within the errors):

```text
line NL1v1 36000000/3003289 -276357/50000 -158649/100000 -158287/100000 -100881/20000 1
row q36 0 6.378700010628393820211090e-6 4.963594724913333040069752e-6 6.887e-30 5.465e-30
row q11 0 -3.193912749386332703130416e-7 -1.024494869271602885304357e-6 3.694e-31 1.522e-30
row topline8 0 -1.81723712669580187e-6 -5.99124229094843555e-7 4.505e-20 4.505e-20
row topside6 0 -7.31287352690114749e-6 -5.02786834958161817e-6 1.101e-19 1.101e-19
row crossline8 0 -4.27797223105178574e-6 5.39442856321589248e-6 9.510e-20 9.510e-20
row penta4 0 4.98939616134455649e-6 -2.52293242812573608e-6 7.008e-20 7.008e-20
row triangle6 0 1.3456581450422696504e-6 3.9969930780539171732e-6 1.914e-17 1.914e-17
row mixed8 0 -7.265313441333953743108027e-7 1.869188771877387709658728e-7 7.778e-31 2.372e-31
row G 0 1.121582300770323807713531e-5 1.845530078571667481246248e-5 1.622e-29 2.352e-29
row G 1 5.572406751257013098249820e-4 1.872248506607809381241605e-5 6.076e-28 2.372e-29
row H 0 -1.063044104025772186933432e-5 -1.469817479490748601045811e-5 1.562e-29 1.972e-29
row H 1 7.477800012886130434017623e-6 -2.234742817051185789849402e-5 7.988e-30 2.733e-29
row N 0 1.765504092616479337375191e-3 0 2.272e-27 0
row N' 0 1.760738114531602912844884e-3 0 2.262e-27 0
result finite -4.95992398403549890586693e-7 error 1.95e-17
result ratio_to_tree -1.40112132686882777788942e1 error 5.50e-10
result interference_light 5.98832295860759104453590e-7 error 1.95e-17
result interference_light_heavy -4.30467298569977360581308e-7 error 1.64e-30
result square_light -8.22625619436761026186212e-7 error 1.66e-30
result square_light_heavy 1.58268223742429391727236e-7 error 8.15e-31
result interference 1.68364997290781743872282e-7 error 1.95e-17
result square -6.64357395694331634458976e-7 error 1.98e-30
```

**How to read a row.** `row NAME k re im err_re err_im`: real and imaginary part of the coefficient of e^k and their absolute errors. All rows are in GeV^-2, summed over spins and colours, for g_s = 1, top-Higgs vertex 1 and one light flavour.
**The factor 2 of 2 Re is already in the rows.** Take the real part, do not multiply by 2 again.

| row | meaning |
|---|---|
| `q36`, `q11`, `topline8`, `topside6`, `crossline8`, `penta4`, `triangle6` | 2 <M0\|M2> of the bare graphs of the group (table under [How it works](#how-it-works)), part n_l |
| `mixed8` | the same for the graphs with a light and a top loop, part n_l n_h |
| `G` | 2 <M0\|M1>, bare one-loop graphs without a closed quark loop |
| `H` | 2 <M0\|M1>, bare one-loop graphs with a closed top loop, part n_h |
| `N` | **2 <M0\|M0>: twice the tree norm.** The tree norm, as in `ratio_to_tree` and in the Born of `born_and_poles`, is N/2 |
| `N'` | 2 <M0\|m dM0/dm>, m = mass in the top propagators only: the tree with a mass counterterm |
| `TRI6` | poles of `triangle6` from a formula with one-loop graphs, a check; not to be added |
| `rest`, `zero` | what was computed where a coefficient is zero by counting, a check; not to be added |
| `result` | the final numbers with their errors |

The two-loop rows contain the factor a^2 and `G`, `H` the factor a, with a = 1/(16 pi^2); `N` and `N'` have no loop factor. Rows with k < 0 are poles. They cancel against the counterterms and the infrared subtraction and are not needed for F.

**Constants**, for mu = m_t. s, t13, t14, t23, t24 are the numbers of the event line, l = i pi - ln s, y_ij = 1 - t_ij, z2 = pi^2/6,
z3 = 1.2020569031595942853997381615114499907649862923404988817922715553418382.
An error d of z3 changes `ratio_to_tree` by 8.3 d. The 70 decimals are enough for F with 64 digits, the most that `digits` can ask for; pi needs as many. With 10 decimals F has about 10 digits.

| name | formula | value at this event |
|---|---|---|
| `a` | 1/(16 pi^2) | 6.33257397765e-3 |
| `rho0` | -10/9 - 2/3 l | 5.44762833548e-1 - 2.09439510239e0 i |
| `rho1` | b1 - 10/9 l - 1/3 l^2, b1 = -2/3 (28/9 - z2/2) | 2.46745643255e0 + 1.71142291582e0 i |
| `rho2` | b2 + b1 l - 5/9 l^2 - 1/9 l^3, b2 = -2/3 (164/27 - 5 z2/6 - 7 z3/3) | -1.88905125782e0 + 8.61459294827e-1 i |
| `c` | ((125/173.3)^2 - s + y13 + y14 + y23 + y24)/2 - 1 | 2.13697727208e0 |
| `Gamma0` | 4 [l/6 + 7/6 ln(y13 y24) + 1/3 ln(y14 y23) - (arccosh(c) - i pi) c/(6 sqrt(c^2 - 1))] - 40/3 | 3.64270223749e0 + 4.46427828515e0 i |
| `cN` | Re[8/3 rho2 - (30 + Gamma0/2) rho1 - 32/3 rho0] + 2/3 (71/6 + 8 z2) + 2/3 (113/6 + 8 z2) | -4.75555291851e1 |
| `cN'` | Re[-4 rho1 - 16/3 rho0] + 2/3 (71/6 + 8 z2) | 3.88664306961e0 |
| `cH` | 4/3 Re rho1 | 3.28994191007e0 |

a (rho0 + rho1 e + rho2 e^2) M0 is the one-loop amplitude with the light-quark loop after renormalisation, c = p3.p4/m_t^2, Gamma0 the one-loop anomalous dimension G0 of `define`.
The last terms of `cN` and `cN'` are the two-loop light-quark parts of the top mass, Yukawa coupling and top field on shell.

**The sums.** X(k) is the row X at order e^k:

    interference_light       = Re[q36(0) + q11(0) + topline8(0) + topside6(0) + crossline8(0) + penta4(0) + triangle6(0)] + 4/3 a Re G(1) + a^2 (cN N + cN' N')
    interference_light_heavy = Re mixed8(0) + 4/3 a Re H(1) + a^2 cH N
    square_light             = a Re[conj(rho0) (G(0) - 16/3 a (2 N + N'))]
    square_light_heavy       = a Re[conj(rho0) H(0)]
    interference = interference_light + interference_light_heavy        square = square_light + square_light_heavy
    finite = interference + square                                      ratio_to_tree = finite / (N/2) / a^2

At this event:

| part | value |
|---|---|
| seven groups, k = 0, real parts | -1.01371984257e-6 |
| 4/3 a Re G(1) | 4.70502373145e-6 |
| a^2 (cN N + cN' N') | -3.09247159302e-6 |
| `interference_light` | 5.98832295861e-7 |
| `interference_light_heavy` | -4.30467298570e-7 |
| `square_light` | -8.22625619437e-7 |
| `square_light_heavy` | 1.58268223742e-7 |
| `finite` | -4.95992398404e-7 |
| `ratio_to_tree` | -1.40112132687e1 |

**Flavours.** Each number belongs to one light flavour: for n_l flavours multiply I, Q and F by n_l. The parts `light_heavy` have one closed top loop besides (n_h = 1) and get the same factor n_l. With couplings: n_l g_s^8 y^2 F.

**Errors** are added linearly, not in squares: the error of a sum is the sum over all rows of |factor of the row| times its error; a printed error also contains half a unit of the last printed digit of its number. A row that enters several parts, such as `G`, counts once with its total factor. Here nearly everything comes from `triangle6`.
Therefore the errors of `interference` and `square` give at least the error of `finite` when added.

The test `tests/rows.rs` forms these sums from the rows with its own copy of the formulas of this section, and compares them with the printed results and with this page.
It does not read the formulas; it checks that their text here is still the text its copy was written from.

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
