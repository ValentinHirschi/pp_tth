# One point with `twoloop-live`: the request and the answer

`twoloop-live < request.json > answer.json` gives the two-loop part of `q qbar -> t tbar H` or `g g -> t tbar H` at one event, without input from any earlier run.

## The request
```json
{"charts": ["qqbar"], "momenta": [[E, px, py, pz], [..], [..], [..], [..]],
 "data": "DATA FOLDER", "records": "FOLDER", "save": "FOLDER", "threads": 7, "memory": 32}
```

| word | meaning |
|---|---|
| `charts` | `"qqbar"` or `"gg"` alone is the whole channel, and only then are there `results`. `"qqbar/*"`, `"qqbar/no-closed-loops"`, `"qqbar/NAME"` are parts, for tests. |
| `momenta` | In GeV, in the order parton 1, parton 2, top, antitop, Higgs; for `qqbar` parton 1 is the quark. On the mass shell and conserved to 1e-9 of the energy. |
| `invariants` | In place of the momenta: `(p1+p2)^2, (p1-t)^2, (p1-tbar)^2, (p2-t)^2, (p2-tbar)^2` over `m_t^2`, as fractions in quotes (`"-147/50"`). Exact, so two programs speak about the same event. |
| `top_mass`, `higgs_mass` | 173.3 and 125 GeV if left out. Nothing else is possible now; other values are refused. |
| `light_flavours` | 5 if left out. |
| `data`, `records` | The data of `pp_tth data fetch`, and a folder in which the program may keep what it prepares. |
| `own_data` | `true`: the data folder holds files of your own. They are not compared with the index of the installation, and the answer says so. Left out: every file is compared before its use, and a changed, missing or unknown one is refused by name. |
| `save` | A folder for finished transports and finished charts. The same call after a break or a refusal takes what is there and needs no transport for a finished chart. |
| `threads`, `memory` | Threads, and GiB for the jobs that run side by side; a wish by estimate, no hard limit. Without a key of Symbolica the call runs on one thread and says so on standard error. |
| `accuracy` | For a whole channel: error over size of `value` in `results`, 1e-5 if left out. Charts that spoil it are calculated once more with more digits where that helps; for more values of eps see `second_set`. Near a zero of `value` its own size is no measure; then a tenth of `accuracy` of the largest of `F0`, `n_l F1`, `n_l^2 F2` is enough. For parts: of the largest order of their sum, 1e-6 if left out. |
| `require_guarded` | `true`: refuse an answer unless every way is known to be regular. Left out: the answer comes, with a `path_check` or a `WARNING`. What can confirm a way is `second_start`, at about twice the time: if the two stored points rest on own flows at two different points and the results agree, the answer is `guarded`. |
| `unguarded` | For tests: `true` gives an answer also where a way is known to be bad: it crosses a threshold, or a second way gave other values. |
| `start`, `second_start` | Name of the stored event to start from, or `"next nearest"`. Left out: the nearest. The second start is always another stored event than the first, whatever it is called; where no other can serve, or both ways end with the same piece close to the event, `path_check` and `paths.no_second_way` say so and the second start confirms nothing. |
| `all_sets` | `true`: all values of eps that the data have, for every chart from the start; about twice the time. Advised for an `accuracy` below 5e-6: the error from the end of the series is an estimate, and with one set it can be too small without the poles showing it. |
| `second_set` | `"auto"` if left out: every chart starts with one set of eight values of eps, and the charts that keep `value` from its accuracy take all values that the data have. `"never"`: they keep their error. |
| `log`, `plan` | A line for every finished job; only a list of the jobs. |

The remaining words are for tests and stand in `src/bin/twoloop-live.rs`. An unknown word is refused.

## How it ends
| exit code | meaning |
|---|---|
| 0 | The answer stands on standard output, and nothing that was asked for is missed. |
| 4 | There is an answer, but read `not_met` first: what it names cannot be used as it is. The same words stand on standard error. |
| 3 | No answer: nothing that was asked for could be calculated, or a way is not allowed by `require_guarded`. Standard error says why: no such event, a region without data, damaged or changed data. |

## The answer
Look at these, in this order:

| word | meaning |
|---|---|
| `not_met` | A list, empty if all is well. Entries: the number of a whole channel is less accurate than asked; charts of it gave no result (see `refused`); its list of parts has something missing, double or unknown; its poles are wrong. In all but the first case there are no `results` for the channel. |
| `WARNING` | Only if something is wrong or unknown, and then the first line of the answer and of standard error: for how many systems of equations nothing is known of the path to this point, or it crosses a surface and nothing says that it converged. Such a surface could spoil the values beyond the stated error. |
| `path_check` | A plain line, or `null` if there is nothing to say: so many systems are clear or confirmed, and so many crossed a singular surface of the equations, or were not searched for one, and converged. That is strong evidence and no proof; no wrong value of this kind was found so far. |
| `guarded`, `paths` | `true`: every system has one of three grounds: its way crosses no singular surface and stays in the physical region, back to a point where the integrals were calculated and not carried (`clear`); an own flow at the end point gave the same values; or two starts that rest on own flows at two different points agree (`two_starts` of its transports is `AgreeFromTwoOrigins`; both count as `regular_by_second_way`). Two starts that rest on one own flow (`Agree`) confirm nothing, and ways that only converged do not count. `paths` counts the systems by their worst word and lists the pieces that are not good. `largest_difference`: of an integral between two start events, if it was above three times its errors. |
| `refused`, `left_out` | Charts that gave no result, each with `why`, and charts of the channel that were not asked for. Both empty if all is well with a whole channel. A refused chart does not stop the others: what they gave stands in the answer, the sums have `"complete": false`, the exit code is 4, and nothing is repeated for accuracy. Repair or leave the cause, then call again with the same `save` folder. |
| `results` | The number for the user, see below. |
| `poles` | For each power of `1/eps`, `n_l`, `n_h` and `N`: found, predicted from one loop, difference. `agree` must be `true`: no difference above three errors **and** above a thousandth of `accuracy` times the largest order of its row. This tests the sum and not `eps^0`. |

### `results`
For each whole channel: `channel`, `light_flavours`, `value`, `error`, `by_light_flavours` `[F0, F1, F2]` and their `errors`, `allowed_error` (what was asked for, as a plain number) and `near_a_zero` (`true`: the second measure of `accuracy` was taken; read `error` as it stands and not over `value`).

`value = F0 + n_l F1 + n_l^2 F2` is `2 Re sum conj(M0) M2` in GeV^-2, averaged over spins and colours of the incoming partons (256 for gluons, 36 for quarks), after renormalisation and minimal subtraction of the infrared poles from the amplitude:
- alpha_s with `n_l` flavours, the top decoupled; top mass, field and Yukawa coupling on shell; 't Hooft-Veltman scheme; `mu = m_t` for both subtractions; `exp(gamma_E eps)` per loop;
- `g_s^8` and the square of the coupling `y = m_t/v` of the Higgs boson are taken out, the `(1/(16 pi^2))^2` of two loops is inside. So the term in the averaged square of the amplitude is `g_s^8 y^2 value`;
- **without the square of one loop**, which is the other part of the same order, and without real radiation and parton densities. `value` is not a cross section.

`error` is an estimate and absolute. It has two parts. The errors of the integrals and coefficients of all lines are added without regard to signs: often too large, seldom too small. `cut` is the other part, from the end of the series in eps. It is estimated from the sum of all charts and not added up, since what cancels between charts cancels in this error too. Compared with sixteen values of eps (gluons and quarks at N600, gluons at 874 GeV) it was 1.0 to 1.9 times the true difference for the part without light loops of a whole channel, and 0.3 to 74 times for single powers of `N`; it is no bound. The poles are known exactly and show when it is too small: if one differs by more than its error, all errors of the channel are multiplied by that factor (`errors_raised_by`, and a sentence in `about_the_error`), and the test against `accuracy` takes the raised error. The errors under `charts` are those of single charts: their `cut` parts are stated with care and are far too large, so do not add them up.

### `version`
What to quote with the number, so that it can be found again:
- `program`: `name`, `version`, `commit` (`null` if it was built without git) and `changed` (`true`: built from sources that differ from the commit);
- `data`: `compared` and a `statement` in words (`false`: "data not compared with the index"); `release`, the name of the release if all installed parts belong to it, else `null`; `sha256`, one digest for all data together; `parts`, each with the digest of its index and `official` (`true`: this program knows the part); `not_in_index`, the stored points and files `NAME.ways.json` that were read and that no part has, for example own points. With `own_data` only the first two say something;
- `stored_points`: name and BLAKE3 digest of every stored event that the calculation started from.

### The rest, for a closer look
| word | meaning |
|---|---|
| `invariants` | The event as the program used it. |
| `finite_remainders` | The finite remainder by powers of `N`, `n_l`, `n_h` and, for gluons, the colour order of the Born amplitude; `at_three_colours` sums them. Summed over spins and colours, **not averaged**, and without the parts from other crates (`n_l^2`; `n_l` of the quarks). In the rows of the quarks the colour sum of the Born amplitude, `(N^2-1)/4`, stands as the number 2: for `N` other than 3 multiply them by `(N^2-1)/8`. `value` at `N = 3` is not touched. |
| `renormalised_parts` | Those parts, and the square of one loop: `one_loop_squared` has `born` (`sum abs(M0)^2`) and `hard` (after subtraction). Summed, not averaged. |
| `channels_at_n_3_with_5_light_flavours` | The bare sum with its poles from `eps^-4` on. Much larger than `value`, so its digits are not those of `value`. |
| `weak_parts` | Single powers of `N` or `n_h` that are less accurate than asked while the whole channel can be good. For information. |
| `calculated_again` | Charts that were calculated once more: number of values of eps, digits, error before and after, or why it was refused (the first result stays then). |
| `from_neighbours` | Charts that cannot be calculated at the event, because it lies on a zero of a denominator where the amplitude is smooth, and were interpolated from neighbours: how many, the step, the change with other neighbours over the size of the chart (it is part of the errors), and the reason. Empty for most events. |
| `sums`, `charts` | The bare sums by part, and every chart with its lines, its transports (start, samples, errors, `saved`), its time and `doubles`, the length of the numbers that its coefficients needed: 3 to 5, or 10 and more where the event is close to a zero of the equations. A line is the contribution of one graph to one power of `N`; its poles do not cancel. |
| `cost` | CPU seconds, also by step, elapsed seconds, largest memory in GiB. |
| `meaning`, `load_seconds` | The normalisation of the bare lines in words; time to read the data. |

Every series is a list of `{"eps": power, "re", "im", "abs_error"}`.

## What it costs, and where it was compared
A whole quark channel at a new event took 3,400 to 4,000 CPU seconds, 13 to 20 minutes on 7 cores, and 14 to 15 GiB. Compared so far: `INTERFACE.md`, last section. Refused: a top or antitop that has with the Higgs boson a squared mass of `9 m_t^2` or more. An event on a zero of a denominator of the equations, where the amplitude itself is smooth (for example `t14 + t24 = -s12/2`; symmetrical events always), needs nothing from you: the charts that cannot be calculated there come from neighbours of the event, and `from_neighbours` lists them (`INTERFACE.md`, "Events on a zero"). An event exactly on a threshold is refused. An event with an exact symmetry costs up to three times more.
