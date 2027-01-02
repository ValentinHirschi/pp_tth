# Five complete two-loop results for g g → t t̄ H and q q̄ → t t̄ H

**Provisional.** Four points at 500 GeV and one at 600 GeV. 2 January 2027.

**What the numbers are.** F = 2 Re Σ M₀* M₂ at order ε⁰, in GeV⁻²: the two-loop amplitude times the Born, all colours and closed quark loops, summed over spins and colours and averaged over the initial state (1/256 for gg, 1/36 for q q̄).
Renormalised: α_s in MS-bar with five light flavours and the top decoupled at zero momentum, to all orders in ε; top mass, top field and top–Higgs coupling on shell. Infrared poles removed by minimal subtraction. 't Hooft–Veltman scheme. m_t = μ = 173.3 GeV, m_H = 125 GeV, g_s = 1, t t̄ H vertex 1. The loop factor (16π²)⁻² is inside. For physical couplings multiply by g_s⁸ (m_t/v)².

**Not inside:** the one-loop amplitude squared, real radiation, crossed channels such as q g. This is not a cross section. The library gives the squared one-loop amplitude at any point: `contribution: "one_loop_squared"`, `n_light: 5`, `digits: 20`, entry `hard` at ε⁰. At point 1, summed, it is 2.03381·10⁻⁴ (gg) and 2.06459·10⁻⁵ GeV⁻² (q q̄); all five points are in `library.json`.

F = F₀ + 5 F₁ + 25 F₂, where F₁ and F₂ belong to one and two light-quark loops. F₀ has no light-quark loop, but it contains the closed top loops. Averaged, in 10⁻⁸ GeV⁻²; brackets give the error of the last digits; without brackets the error is smaller than the last digit:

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

**The subtraction**, for a comparison with your own amplitudes. Write the renormalised amplitude as M = M₀ + a M₁ + a² M₂ with a = α_s/(4π), which is (16π²)⁻¹ at g_s = 1. Each loop has the measure $e^{\epsilon\gamma_E}\mu^{2\epsilon}d^dk/(i\pi^{d/2})$ with d = 4 − 2ε; there is no other factor $S_\epsilon$. The finite amplitude is $M^{fin} = Z^{-1}M$. Z is a matrix in colour space with pure poles in ε and no finite parts:

```math
\ln Z = a\left[\frac{\Gamma_0'}{4\epsilon^2}+\frac{\Gamma_0}{2\epsilon}\right]+a^2\left[-\frac{3\beta_0\Gamma_0'}{16\epsilon^3}+\frac{\Gamma_1'-4\beta_0\Gamma_0}{16\epsilon^2}+\frac{\Gamma_1}{4\epsilon}\right]
```

```math
\Gamma=\gamma_{cusp}\left[T_1\cdot T_2\ln\frac{\mu^2}{-s-i0}+\sum_{i=1,2}\sum_{j=3,4}T_i\cdot T_j\ln\frac{m_t\mu}{2p_i\cdot p_j}\right]-T_3\cdot T_4\,\gamma_{cusp}(\beta)+2\gamma^{in}+2\gamma^Q
```

Here $\Gamma=a\Gamma_0+a^2\Gamma_1$, $\Gamma'=d\Gamma/d\ln\mu=-2C\gamma_{cusp}$ and $\beta=\mathrm{arccosh}(p_3\cdot p_4/m_t^2)-i\pi$. For gg, $C=C_A$ and $\gamma^{in}=\gamma^g$; for q q̄, $C=C_F$ and $\gamma^{in}=\gamma^q$. At order a: $\gamma_{cusp}=4$, $\gamma_{cusp}(\beta)=4\beta\coth\beta$, $\gamma^g=-\beta_0$, $\gamma^q=-3C_F$, $\gamma^Q=-2C_F$, with $\beta_0=11-2n_l/3$ and $n_l=5$. $\Gamma_1$ has one more term, from three partons. Order by order, with $(\ln Z)_2$ the coefficient of a²:

```math
M_1^{fin}=M_1-Z_1M_0,\qquad M_2^{fin}=M_2-Z_1M_1^{fin}-Z_2M_0,\qquad Z_1=\frac{\Gamma_0'}{4\epsilon^2}+\frac{\Gamma_0}{2\epsilon},\qquad Z_2=(\ln Z)_2+\frac{Z_1^2}{2}
```

Do not cut $M_1^{fin}$ at ε⁰: its orders ε¹ and ε² enter F, so the one-loop amplitude is needed through ε². With upper index (k) for the coefficient of $\epsilon^k$:

```math
M_2^{fin,(0)}=M_2^{(0)}-\frac{1}{2}\Gamma_0M_1^{fin,(1)}-\frac{1}{4}\Gamma_0'M_1^{fin,(2)}
```

So $\Gamma_1$ is needed for the poles only, not for F. A scheme with finite parts in Z gives another F.

Reference: ln Z is Eq. (18) of [arXiv:0904.1021](https://arxiv.org/abs/0904.1021), Γ is Eq. (10) with the coefficients (11), (13), (15) and the three-parton term (27); its functions are in Eqs. (4) to (6) of [arXiv:0907.4791](https://arxiv.org/abs/0907.4791). The two-loop $\gamma^q$ and $\gamma^g$ are in App. A of [arXiv:1003.5827](https://arxiv.org/abs/1003.5827), the matrices for this process in Eq. (11) of [arXiv:2202.02913](https://arxiv.org/abs/2202.02913).

To test your poles: 2 Re Σ M₀* M₂ at point 1, renormalised, before the subtraction, summed (not averaged), in 10⁻⁶ GeV⁻²:

| Channel | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ |
|---|---|---|---|---|
| gg | 4.438392219 | 4.459771823 | -75.99473761 | 132.3204457 |
| q q̄ | 0.4710728659 | 2.702632494 | 4.868191583 | 4.182207175 |

These values come from the formula. Our two-loop diagrams with the counterterms give the same, to 2·10⁻⁹ or better. More digits and the imaginary parts are in `library.json` under `pole_test_point_1`.

**Check of the conventions.** The library calculates a part of this at any point: F₂ of both channels and F₁ of q q̄. At the five points it gives the same numbers as the table, within the errors (F₂ to 15 digits, F₁ to 12). These parts of the table come from the same formulas, so this shows that the conventions fit; it is no independent test. `library.json` also has the Born, the one-loop poles and finite part, and the gg two-loop poles, and says from which commits these numbers come. For F₂ of gg, build the program first in the top folder (`cargo build --release --locked --bin pp_tth`), then in this folder, with [jq](https://jqlang.org):

```sh
jq '{contribution: "light_squared_double_virtual", channel: "gg", digits: 20, top_mass: "1733/10",
     higgs_mass: "125", mu_squared: "3003289/100", points: [.points[].event_line]}' events.json |
  ../../target/release/pp_tth | jq '.[].digits.sums.born_two_loop_hard'
```

The answer is summed over spins and colours: −4.98658·10⁻⁹ GeV⁻² at point 1. Divide by 256 to get F₂ of the table.
