# Five complete two-loop results for g g → t t̄ H and q q̄ → t t̄ H

**Provisional.** Four points at 500 GeV and one at 600 GeV. 2 January 2027.

**What the numbers are.** F = 2 Re Σ M₀* M₂ at order ε⁰, in GeV⁻²: the two-loop amplitude times the Born, all colours and closed quark loops, summed over spins and colours and averaged over the initial state (1/256 for gg, 1/36 for q q̄).
Renormalised: α_s in MS-bar with five light flavours and the top decoupled; top mass, top field and top–Higgs coupling on shell. Infrared poles removed by minimal subtraction. 't Hooft–Veltman scheme. m_t = μ = 173.3 GeV, m_H = 125 GeV, g_s = 1, t t̄ H vertex 1. The loop factor (16π²)⁻² is inside. For physical couplings multiply by g_s⁸ (m_t/v)².

**Not inside:** the one-loop amplitude squared, real radiation, crossed channels such as q g. This is not a cross section.

F = F₀ + 5 F₁ + 25 F₂, where F₁ and F₂ belong to one and two light-quark loops. Averaged, in 10⁻⁸ GeV⁻²; brackets give the error of the last digits; without brackets the error is smaller than the last digit:

| Point | √s (GeV) | Channel | F₀ | F₁ | F₂ | F |
|---|---|---|---|---|---|---|
| 1 (T2) | 500 | gg | 12.5209829(53) | -1.283640497 | -0.001947882120 | **6.0540834(53)** |
| 1 (T2) | 500 | q q̄ | 19.479096(35) | 5.664040098 | -1.580849733 | **8.278053(35)** |
| 2 (D02) | 500 | gg | -23.91147(19) | -0.8223210499 | -0.001941702039 | **-28.07162(19)** |
| 2 (D02) | 500 | q q̄ | 40.119502(36) | 3.525446735 | -1.743954170 | **14.147881(36)** |
| 3 (D03) | 500 | gg | 53.8814589(73) | -2.662046406 | -0.001979610980 | **40.5217366(73)** |
| 3 (D03) | 500 | q q̄ | -42.201760(35) | 13.94378891 | -1.501466616 | **-10.019481(35)** |
| 4 (D05) | 500 | gg | 29.676151(16) | -1.668163061 | -0.001751574968 | **21.291546(16)** |
| 4 (D05) | 500 | q q̄ | -7.242039(36) | 10.02028264 | -1.581901385 | **3.311840(36)** |
| 5 (N600) | 600.3 | gg | -53.066576(78) | 0.4685393097 | -0.001571133649 | **-50.763158(78)** |
| 5 (N600) | 600.3 | q q̄ | 27.374144(35) | -0.7738471178 | -0.7440257859 | **4.904264(35)** |

| File | Content |
|---|---|
| [events.json](events.json) | exact invariants in units of m_t², masses, four-momenta with 45 digits |
| [results.json](results.json), [results.tsv](results.tsv) | F₀, F₁, F₂, F with errors, summed and averaged |
| [library.json](library.json) | what the library of this repository gives at the same points, and the comparison |

**Limits**

* The finite parts have not been recalculated in full by an independent method. Most integrals were calculated once. Two programs added the same parts and agree; that tests only the adding.
* All five points start from one set of start values of the integrals at 500 GeV. A mistake there would be in all five.
* The errors are estimates, not strict bounds.
* Of three blind tests of the gluon diagrams with one light-quark loop, the first failed, the second was incomplete and the third, at point 1, passed.
* A sixth point, at 693 GeV, is calculated and held back as a blind test.
* At one point of arXiv:2402.03301 two colour coefficients for quarks differ from the printed ones by 3.6 and 3.1 of the quoted errors (relative 6·10⁻⁴ and 2·10⁻⁴). A third, for which we have an exact formula, differs by 3.3. We take these quoted errors as too small; we have not shown it for the first two.

**Check of the conventions.** The library calculates a part of this at any point: F₂ of both channels and F₁ of q q̄. At the five points it gives the same numbers as the table, within the errors (F₂ to 15 digits, F₁ to 12). These parts of the table come from the same formulas, so this shows that the conventions fit; it is no independent test. `library.json` also has the Born, the one-loop poles and finite part, and the gg two-loop poles. For F₂ of gg, in this folder, with [jq](https://jqlang.org):

```sh
jq '{contribution: "light_squared_double_virtual", channel: "gg", digits: 20, top_mass: "1733/10",
     higgs_mass: "125", mu_squared: "3003289/100", points: [.points[].event_line]}' events.json |
  ../../target/release/pp_tth | jq '.[].digits.sums.born_two_loop_hard'
```
