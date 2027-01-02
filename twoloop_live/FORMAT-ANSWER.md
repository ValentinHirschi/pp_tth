# One point with `twoloop-live`: the request and the answer

`twoloop-live < request.json > answer.json` gives the two-loop part of `q qbar -> t tbar H` or `g g -> t tbar H` at one event, without input from any earlier run.

## The request
```json
{"charts": ["qqbar"], "momenta": [[E, px, py, pz], [..], [..], [..], [..]],
 "data": "DATA FOLDER", "records": "FOLDER", "save": "FOLDER", "threads": 7, "memory": 32, "unguarded": true}
```

| word | meaning |
|---|---|
| `charts` | `"qqbar"` or `"gg"` alone is the whole channel, and only then are there `results`. `"qqbar/*"`, `"qqbar/no-closed-loops"`, `"qqbar/NAME"` are parts, for tests. |
| `momenta` | In GeV, in the order parton 1, parton 2, top, antitop, Higgs; for `qqbar` parton 1 is the quark. On the mass shell and conserved to 1e-9 of the energy. |
| `invariants` | In place of the momenta: `(p1+p2)^2, (p1-t)^2, (p1-tbar)^2, (p2-t)^2, (p2-tbar)^2` over `m_t^2`, as fractions in quotes (`"-147/50"`). Exact, so two programs speak about the same event. |
| `top_mass`, `higgs_mass` | 173.3 and 125 GeV if left out. Nothing else is possible now; other values are refused. |
| `light_flavours` | 5 if left out. |
| `data`, `records` | The data of `pp_tth data fetch`, and a folder in which the program may keep what it prepares. |
| `save` | A folder for finished transports. The same call after a break takes what is there. Worth it: they are most of the time. |
| `threads`, `memory` | Threads, and GiB for the jobs that run side by side; a wish by estimate, no hard limit. |
| `accuracy` | For a whole channel: error over size of `value` in `results`, 1e-5 if left out. Charts that spoil it are calculated once more with more digits where that helps; for more values of eps see `second_set`. Near a zero of `value` its own size is no measure; then a tenth of `accuracy` of the largest of `F0`, `n_l F1`, `n_l^2 F2` is enough. For parts: of the largest order of their sum, 1e-6 if left out. |
| `unguarded` | `true` is needed at every event that is not stored, until the test for poles close to the way is in the library. With `second_start` a second way takes its place, at about twice the time. |
| `start`, `second_start` | Name of the stored event to start from. Left out: the nearest. |
| `all_sets` | `true`: all values of eps that the data have, for every chart from the start. For tests; about twice the time. |
| `second_set` | `"auto"` if left out: every chart starts with one set of eight values of eps, and the charts that keep `value` from its accuracy take all values that the data have. `"never"`: they keep their error. |
| `log`, `plan` | A line for every finished job; only a list of the jobs. |

The remaining words are for tests and stand in `src/bin/twoloop-live.rs`. An unknown word is refused.

## How it ends
| exit code | meaning |
|---|---|
| 0 | The answer stands on standard output, and nothing that was asked for is missed. |
| 4 | There is an answer, but read `not_met` first: what it names cannot be used as it is. The same words stand on standard error. |
| 3 | No answer. Standard error says why: no such event, a region without data, damaged data. |

## The answer
Look at these five, in this order:

| word | meaning |
|---|---|
| `not_met` | A list, empty if all is well. Entries: the number of a whole channel is less accurate than asked; its list of parts has something missing, double or unknown; its poles are wrong. In the second and third case there are no `results` for the channel. |
| `guarded`, `way` | `false`: the ways from the stored event were not tested for poles close by. Such a pole can spoil digits that the stated error does not know of. The sentence says how many charts. |
| `refused`, `left_out` | Charts that gave no result (only with `keep_going`), and charts of the channel that were not asked for. Both empty for a whole channel. |
| `results` | The number for the user, see below. |
| `poles` | For each power of `1/eps`, `n_l`, `n_h` and `N`: found, predicted from one loop, difference. `agree` must be `true`: no difference above three errors **and** above a thousandth of `accuracy` times the largest order of its row. This tests the sum and not `eps^0`. |

### `results`
For each whole channel: `channel`, `light_flavours`, `value`, `error`, `by_light_flavours` `[F0, F1, F2]` and their `errors`, `allowed_error` (what was asked for, as a plain number) and `near_a_zero` (`true`: the second measure of `accuracy` was taken; read `error` as it stands and not over `value`).

`value = F0 + n_l F1 + n_l^2 F2` is `2 Re sum conj(M0) M2` in GeV^-2, averaged over spins and colours of the incoming partons (256 for gluons, 36 for quarks), after renormalisation and minimal subtraction of the infrared poles from the amplitude:
- alpha_s with `n_l` flavours, the top decoupled; top mass, field and Yukawa coupling on shell; 't Hooft-Veltman scheme; `mu = m_t` for both subtractions; `exp(gamma_E eps)` per loop;
- `g_s^8` and the square of the coupling `y = m_t/v` of the Higgs boson are taken out, the `(1/(16 pi^2))^2` of two loops is inside. So the term in the averaged square of the amplitude is `g_s^8 y^2 value`;
- **without the square of one loop**, which is the other part of the same order, and without real radiation and parton densities. `value` is not a cross section.

`error` is an estimate and absolute. It has two parts. The errors of the integrals and coefficients of all lines are added without regard to signs: often too large, seldom too small. `cut` is the other part, from the end of the series in eps. It is estimated from the sum of all charts and not added up, since what cancels between charts cancels in this error too. Compared with sixteen values of eps (gluons and quarks at N600, gluons at 874 GeV) it was 1.0 to 1.9 times the true difference for the part without light loops of a whole channel, and 0.3 to 74 times for single powers of `N`; it is no bound. The poles are known exactly and show when it is too small: if one differs by more than its error, all errors of the channel are multiplied by that factor (`errors_raised_by`, and a sentence in `about_the_error`), and the test against `accuracy` takes the raised error. The errors under `charts` are those of single charts: their `cut` parts are stated with care and are far too large, so do not add them up.

### The rest, for a closer look
| word | meaning |
|---|---|
| `invariants` | The event as the program used it. |
| `finite_remainders` | The finite remainder by powers of `N`, `n_l`, `n_h` and, for gluons, the colour order of the Born amplitude; `at_three_colours` sums them. Summed over spins and colours, **not averaged**, and without the parts from other crates (`n_l^2`; `n_l` of the quarks). |
| `renormalised_parts` | Those parts, and the square of one loop: `one_loop_squared` has `born` (`sum abs(M0)^2`) and `hard` (after subtraction). Summed, not averaged. |
| `channels_at_n_3_with_5_light_flavours` | The bare sum with its poles from `eps^-4` on. Much larger than `value`, so its digits are not those of `value`. |
| `weak_parts` | Single powers of `N` or `n_h` that are less accurate than asked while the whole channel can be good. For information. |
| `calculated_again` | Charts that were calculated once more: number of values of eps, digits, error before and after, or why it was refused (the first result stays then). |
| `sums`, `charts` | The bare sums by part, and every chart with its lines, its transports (start, samples, errors, `saved`), its time and `doubles`, the length of the numbers that its coefficients needed: 3 to 5, or 10 and more where the event is close to a zero of the equations. A line is the contribution of one graph to one power of `N`; its poles do not cancel. |
| `cost` | CPU seconds, also by step, elapsed seconds, largest memory in GiB. |
| `meaning`, `load_seconds` | The normalisation of the bare lines in words; time to read the data. |

Every series is a list of `{"eps": power, "re", "im", "abs_error"}`.

## What it costs, and where it was compared
A whole quark channel at a new event took 3,400 to 4,000 CPU seconds, 13 to 20 minutes on 7 cores, and 14 to 15 GiB. Compared so far: `INTERFACE.md`, last section. Refused: a top or antitop that has with the Higgs boson a squared mass of `9 m_t^2` or more. An event that lies exactly on a zero of a denominator of the equations is refused, also where the amplitude itself is smooth (for example `t14 + t24 = -s12/2`); move it a little.
