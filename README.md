# One- and two-loop QCD for top-pair plus Higgs production

## What you can calculate today

As of 2 January 2027. Times are CPU seconds per point on one core of an AMD EPYC 9754, medians of 40 random points between 0.5 and 5.5 TeV, called from the loaded library, measured on 23 and 24 December 2026. The squared one-loop amplitude was measured on 2 January 2027 at 20 of these points, as a program of its own.

| Quantity | Points | In the library | Time per point |
|---|---|---|---|
| Born and one-loop poles | any | yes | 0.2 ms |
| Complete one loop, $q\bar q$ and $gg$ | any | yes | 0.36 s and 1.6 s |
| Squared one-loop amplitude, $q\bar q$ and $gg$ | any | yes | 2.2 s and 7.9 s |
| All four two-loop poles, $gg$ | any | yes | 2.8 s |
| Two-loop finite part with two light-quark loops ($n_l^2$) | any | yes | 0.3 ms |
| Two-loop finite part with one light-quark loop ($n_l$), $q\bar q$ | any, at $m_t=\mu=173.3$ GeV and $m_H=125$ GeV | yes | 3.6 s; with 16 digits 66 s (10 points) |
| **Complete two-loop finite part, $gg$ and $q\bar q$**, older programs | only [five points](results/two-loop-500-600/README.md), 500 to 600 GeV | no, only the results | about 37 CPU hours for one point with both channels (forecast from measured parts); with the programs of 2 January about 3.1 hours, also a forecast |
| **The same with one call, branch `python-two-loop`** | points with $(p_t+p_H)^2$ and $(p_{\bar t}+p_H)^2$ below $9m_t^2$, $m_H/m_t=125/173.3$ | **yes, [provisional](#the-complete-two-loop-part)** | 10 CPU minutes to 6 CPU hours |

Everything that is in the library can be called from Python and from the command line with [one calculator](#all-terms-from-one-call). The time also depends on how busy the machine is: the same $n_l$ calls took 5.8 s and 109 s when it was busier. Starting the program itself costs less than 0.1 s per call. A point close to an edge of phase space can take longer or be refused, with a reason.

The [five complete results](results/two-loop-500-600/README.md) are provisional: no independent method has recalculated their finite parts in full. The programs that made them are not in this repository.

**Goal:** the complete two-loop matrix elements at any point, with one call, as in [pp_hj](https://github.com/ValentinHirschi/pp_hj) for Higgs plus jet: one workflow for all contributions from the Born up, and a grid of stored points, so that a new point near one of them is fast. Cross sections are not a goal. The call is there on this branch; the grid has four stored points, so most new points are far from one and slow.

This project computes the Born and complete one-loop QCD helicity amplitudes for q q̄ → t t̄ H and gg → t t̄ H. Both channels reproduce signed complex MadLoop interferences through the finite term at six events each. At the published gluon-fusion benchmark, the spin sum reproduces all five printed coefficients from ε⁻² through ε². [Helicity comparisons](benchmarks/oneloop-full-amplitude.md) · [Published benchmark replay](benchmarks/full-virtual-buccioni.json)

**Status, 23 December 2026.** `full_virtual` without an anchor computes any new event of both channels directly, through ε¹, for any top and Higgs mass. `full_gluon_poles` gives all four two-loop poles of a new gluon event. The older call with an anchor still does not accept the stored starting integrals of the release. [New call](#full-virtual-at-any-event) · [Older call](#full-virtual-with-an-anchor)

The two-closed-top coefficient of the NNLO double virtual is available through the finite term in both channels at 500 GeV and 1 TeV. The release provides the signed Born–two-loop interference, one-loop square and their sum in bare and five-flavour UV-renormalized conventions. [Directed graph census, fixed-event results and independent replay](double_heavy_double_virtual/README.md)

The native calculation uses Rust, HEPKit, Symbolica, RustRed and RustFlow. An index-parametric recurrence reduces new events to a shared scalar basis. At an event with a matching finite-field Laporta table the calculator can use its reconstructed rational functions of ε directly. RustFlow transports a physical auxiliary-mass-flow boundary, and all helicities use the same transported masters. The validation runs identify whether the source came from native AMF, the authors’ published AMFlow calculation, or independent scalar libraries. [Reduction workspace](reduction/README.md) · [Validation inputs](benchmarks/oracle/README.md)

For the complete two-loop gluon-fusion calculation, generation with five labelled massless flavours and one massive top gives 5,678 diagrams. Amputating external self energies and removing provably scaleless integrals leaves 5,370 candidates in 1,844 fixed-label denominator families. The all-flavour infrared poles and the finite contributions described below are available. The complete finite part, interfered with the Born and summed over spins and colours, exists at [five points](results/two-loop-500-600/README.md), provisional, and at new points with [one call](#the-complete-two-loop-part). [Graph inventory](benchmarks/two-loop-gg-full-family-inventory.json) · [Signed eight-line family matches](benchmarks/two-loop-eight-line-classification.json)

## All terms from one call

The Python module has the form of [pp_hj](https://github.com/ValentinHirschi/pp_hj): a calculator, points, names of terms, numpy arrays. You need Rust 1.96 or newer, a C compiler, `m4`, `make`, Python 3.10 or newer and [`just`](https://github.com/casey/just#installation).

```sh
just dev-install                     # the program and the module, in the active environment or in .venv: about two CPU hours, nearly all for Symbolica and RustFlow; less than one hour on 4 free cores
source .venv/bin/activate
pp_tth eval --channel gg --term "2Re(1loop tree*)" --invariants "12 -147/50 -19/5 -399/100 -73/25"    # the first number
pp_tth terms                         # all terms
```

```python
import pp_tth

calc = pp_tth.Calculator(pp_tth.Parameters(mt=173.3, mh=125), precision=1e-8, threads=4, progress=True)
out = calc.evaluate(momenta, channel="gg", terms=["|tree|^2", "2Re(1loop tree*)"], scheme="bare", detailed=True)
out["values"]["2Re(1loop tree*)"]      # one row per point, one column per power of eps: out.powers
out.to_csv("numbers.csv")              # also to_json, to_text, and a table in Jupyter and marimo
```

`momenta` have the shape (n, 5, 4): (E, px, py, pz) in GeV of beam, beam, top, antitop, Higgs. `invariants` have the shape (n, 5): s12, t13, t14, t23, t24 in units of m_t². Texts, fractions and decimal numbers are taken exactly. Ordinary floating-point momenta are enough: the library moves them within their rounding so that momentum conservation and the masses hold exactly, and makes the five invariants from them with 60 decimals; momenta that miss this by more than 1e-9 of the largest energy are refused. Without `detailed` only the arrays come back: a point that fails raises an exception with the reason, a missed precision gives `PrecisionWarning`. The program `pp_tth eval` does the same with points from a file, standard input or `--invariants`, and prints a table, `--csv` or `--json`.

### The complete two-loop part

It needs data, a Symbolica licence and CPU time: ten minutes to an hour at a stored point, up to some hours at others.

```sh
export SYMBOLICA_LICENSE=<your key>               # https://symbolica.io/license; no other term needs it
pp_tth data fetch --channel qqbar                 # 94 MB; --channel gg: 615 MB
pp_tth data status
pp_tth eval --channel qq~ --term "2Re(2loop tree*)" --scheme subtracted --normalization averaged \
    --invariants "12 -147/50 -19/5 -399/100 -73/25" --threads 8 --memory 32
```

**The data are not published yet.** Until then `fetch` needs a copy of the release: `--url FOLDER`.

A point that is not stored, at 640 GeV, as a user has it, with momenta:

```python
import pp_tth

momenta = [[320, 0, 0, 320], [320, 0, 0, -320],
           [253.83812712294042, -95.48061935423833, -41.10143774452227, 153.60673137706655],
           [176.70205016313068, 34.27739579490229, -2.328469480267188, -3.219145733361799],
           [209.45982271392887, 61.20322355933603, 43.42990722478946, -150.38758564370474]]
whole = "2Re(2loop tree*)"
calc = pp_tth.Calculator(threads=4, memory=32, save="parts", progress=True)
out = calc.evaluate([momenta], channel="qq~", terms=[whole, whole + "[nl^0]"], scheme="subtracted", normalization="averaged", detailed=True)
out["values"][whole][0, -1]            # 3.1122543e-08 +- 2.0e-13, after 1,400 CPU seconds
out["two_loop"][0]                     # start, paths, what was not reached, CPU seconds, memory
```

This is the finite remainder F = F0 + 5 F1 + 25 F2 in the normalisation of [results/two-loop-500-600](results/two-loop-500-600/README.md), in GeV⁻².

- **Time and memory** of one point with all parts of a channel, in CPU seconds on a loaded AMD EPYC 9754:

| Point | quarks | gluons |
| --- | --- | --- |
| one of the four stored points | 600, with 5 GiB; 12 minutes on 2 threads | 2,600, with 16 GiB; 18 minutes on 4 threads |
| the example above, 640 GeV | 1,400, with 9 GiB; 11 minutes on 4 threads | |
| other points | 1,400 to 3,500 | 11,000 to 20,000, with up to 45 GiB on 17 threads; so far only with the program `twoloop-live` |
| the same call again, all parts saved | 45 | |

These times, and all others of this section, are from a processor with AVX-512. On processors without AVX-512 (most laptops, AMD before Zen 4) stored points run at about the same speed, new points much slower: there one transport of the integrals took 63 CPU seconds instead of 5.5, with the same numbers. Faster code for them is in work.

- **Symbolica licence.** Only the complete two-loop part needs one. Without a key every other term runs, on any number of threads and in any number of programs, and a call for the complete two-loop part stops at once with `LicenceError: no valid licence of Symbolica was found` and the address for a key, which is free for students and hobbyists. The key is needed for small steps, not for the long calculation: the names and polynomials of the equations when they are set up, and the search for poles on the way. Without a key Symbolica allows one thread in one program, and these steps run on several threads.
- **Long calls.** The display shows the finished jobs and a forecast of the time left. The program writes a line every minute. Every finished part is saved at once in `save` (`--save`, default `~/.cache/pp_tth`). After Ctrl-C the same call goes on from there. `memory` limits by estimate what runs side by side; the program itself needs some GiB more.
- **Points.** m_H/m_t must be 125/173.3, and top and antitop must each have with the Higgs boson a squared mass below 9 m_t². Other points are refused with the reason. Where a denominator of the equations vanishes but the amplitude is smooth, for example at t14 + t24 = -s12/2 or with the Higgs boson at rest, the charts that cannot be calculated at the point itself are interpolated from points close by, and the change with other such points is part of the error. For the quarks this was tested: the whole channel with the Higgs boson at rest took 3,700 CPU seconds, two and a half times as much as the example above. The whole gluon channel has not been tested at such a point. The number comes with the warning that the path was not checked.
- **Paths.** At a point that is not stored the integrals are carried there from a stored one. Two things are said about this path. If nothing is known of it, or it crosses a singular surface and nothing shows that it stayed on the right values, the number comes with a warning: digits can be wrong that the stated error does not know of. If it crossed such a surface and converged, which is strong evidence and no proof, there is no warning but a line "path check: ..." in the table and in `out["two_loop"][0]["way"]`. In both cases `out["two_loop"][0]["guarded"]` is `False`. `require_guarded=True` (`--require-guarded`) refuses every path that is not known to be regular, also those that only converged. A path over a threshold, or with a second way to other values, is refused unless you say `unguarded=True` (`--unguarded`). `second_start=True` (`--second-start`) takes a second way and compares, at twice the time; it confirms a path only if the values at the two stored points were calculated independently of each other.
- **Errors.** Every family of graphs first takes eight values of eps. Against the published numbers F was then off by at most 6e-6 of itself. Families whose error is too large for `precision` (1e-5) are calculated again with more values; `second_set="never"` (`--second-set never`) leaves that out, `all_sets=True` (`--all-sets`) takes all values from the start, at about twice the time. What misses the precision is marked, and the call warns.
- **Another scheme, scale or split** of the same point costs about a second in the same Python session. In a new session the finished parts are read, and the cheap ones made again: about 45 CPU seconds for the quarks.

### Terms

| Term | Where it is there | CPU seconds per point, $q\bar q$ / $gg$ |
| --- | --- | --- |
| `\|tree\|^2` | any masses | 0.0002 / 0.0002 |
| `2Re(1loop tree*)`, also `[nl^1]` | any masses and scale | 0.36 / 1.6 |
| `\|1loop\|^2`, also `[nl^2]` | any masses and scale | 2.2 / 7.9 |
| `2Re(2loop tree*)[poles]`, also `[nl^1 poles]` | the four poles; `gg` renormalised at any masses | 2.8 for `gg` |
| `2Re(2loop tree*)[nl^2]` | any masses and scale | 0.0003 |
| `2Re(2loop tree*)[nl^1]`, also split by `nh` | `qq~`: m_H/m_t = 125/173.3; `gg`: as the complete part | 3.6 / long |
| `2Re(2loop tree*)[nl^0]`, also split by `nh`; `[nl^0 nh^0 N^c]` | as the complete part | long |
| `2Re(2loop tree*)` | $(p_t+p_H)^2$ and $(p_{\bar t}+p_H)^2$ below 9 m_t², m_H/m_t = 125/173.3 | long, see above |

In the bracket `nl` counts closed loops of light quarks, `nh` those of top quarks, and `N^c` picks a power of the number of colours: for gluons together with `nl^0` or `nl^1`, for quarks with `nl^0`. In the quark terms by powers of N the colour sum of the Born amplitude, (N²-1)/4, stands as the number 2: for N other than 3 multiply them by (N²-1)/8. Every term is there in the schemes `bare`, `renormalised` and `subtracted` and at every scale `mu_r`.

The numbers are coefficients of g_s⁴ (m_t/v)² (α_s/4π)^loops, summed over spins and colours, in GeV⁻². `normalization="averaged"` gives coefficients of g_s^(4 + 2 loops) (m_t/v)², averaged over the beams, as in [results/two-loop-500-600](results/two-loop-500-600/README.md); `"matrix-element"` puts the couplings in as well.

`just test` runs the quick tests, `just test-two-loop` compares the complete two-loop part with the published numbers, and `python example/steer.py` shows every quick term at six points with its time.

The package has two extension modules, and `just dev-install` builds only the first. It is the calculator: the crate [`evaluation`](evaluation) with a workspace of its own and Symbolica 3.1. Without its feature `two-loop` (`--no-default-features`) it has no Symbolica in it and builds in 10 to 15 CPU minutes. The second extension has the older calls for one event; it is the crate [`python`](python) in the workspace of the repository, which is bound to Symbolica 3.0, and takes about two CPU hours to build: `just dev-install-one-event`. The program without a subcommand reads JSON for these calls.

## All-flavour two-loop poles in gluon fusion

Use the JSON contribution `full_gluon_poles` with `channel="gg"` and `n_light=5`, or the Python function `pp_tth.full_gluon_poles(momenta, mt, mh, mu_squared)`. Both return signed \(2\langle M^{(0)}|M^{(2)}\rangle\) in GeV⁻² with \((\alpha_s^{(5)}(\mu)/(4\pi))^2\) stripped, a decoupled massive top and on-shell top mass, Yukawa and residue. Each spin result reports its highest complete Laurent power: ε⁻¹ in HV, ε⁻² in CDR. The one-loop input is computed at every event ([example](#all-gluon-poles-in-one-call)). The first three real CDR poles agree with the published totals at seven events, including 2, 5 and 10 TeV. [Published-point checks](benchmarks/full-gluon-ir-poles.json)

The older route takes a gluon `anchor` in JSON or `FullVirtualCalculator.full_gluon_poles(momenta, mt, mh, mu_squared)` prepared with `last_epsilon_power=1`. The result includes each of the 16 helicities in three ordered colours and the spin sum. Native diagnostics propagate the scalar input errors through both the finite colour mixing and the positive-order hard term. At the Buccioni benchmark the real HV single is 0.1961818816 GeV⁻². An independent contraction of MadLoop colour amplitudes with the published positive-order one-loop term gives 0.1961818823 GeV⁻². [Independent HV single-pole check](benchmarks/full-gluon-hv-single-check.json)

Retaining the complex contraction in the authors’ public Mathematica package gives the HV single \(0.196181881619120+0.154621694187872i\) GeV⁻². The native result is \(0.196181881619274+0.154621694187928i\) GeV⁻². The two calculations use independent tensor projectors and amplitude reductions and share the authors’ 82 scalar-integral measurements. Signed MadLoop lower orders and the printed real coefficients check the normalization and absorptive sign. [Complex ancillary replay](benchmarks/full-gluon-ancillary-complex.json)

At this point, propagating the scalar input uncertainties through the native spin sum gives an absolute bound of $1.03\times10^{-7}$ GeV⁻² on the complex single pole. The two tensor calculations differ by $1.64\times10^{-13}$ GeV⁻² using those shared inputs. The order-$\epsilon^1$ one-loop hard contribution accounts for over 99% of the scalar bound. [Uncertainty by helicity and source](benchmarks/full-gluon-native-uncertainty.json)

An independent colour contraction also checks 408 signed complex HV coefficients across eight events, covering 16 helicities and the spin sum at each of the three upper poles. Its largest difference, divided by the greater of the target magnitude and the corresponding Born square, is $3.0\times10^{-9}$. The 24 spin-sum entries are sums of the fixed-helicity entries. Seven of the eight events use MadLoop finite hard input on both sides of the double-pole comparison. [Helicity and spin-sum comparisons](benchmarks/full-gluon-hv-upper-check.json)

The three-parton contribution to the simple pole cancels in each spin sum. An independent contraction of the external colour charges resolves its sign at all 128 individual helicities across eight events. At the fourth Chen event, reversing the sign changes the universal simple-pole term by 17.03% for $(+,-,+,+)$ and 20.50% for $(-,+,-,-)$. Checks at $\mu/m_t=1/2,1,2$ also cover 63 real CDR upper poles at seven published events and the complex HV simple-pole scale change at the Buccioni event. [Definitions, signed coefficients and reproduction commands](benchmarks/oracle/two_loop_gg/scale_and_triparton.md)

A `one_loop_hard` dictionary in the free function or a JSON event replaces the computed input: minimal five-flavour MS-bar scheme, $\alpha_s/(4\pi)$ stripped. Use `kind="finite_interference"` for 16 signed projections. Use `kind="colour_amplitudes"` for 16×3 ordered amplitudes in the native helicity phases. A provider with its own helicity phases can use `kind="colour_bilinears"` and pass 16×2×3 complex products $2B_i^*H_j$ before colour summation. The Born colour index runs over $T^aT^b,T^bT^a$ and the hard index also includes the singlet. Both providers must use the same external spin states, colour basis and normalization. At each helicity the two Born colour rows must give compatible projections. For either colour input, `finite` supplies the order-zero values and optional `epsilon_one` supplies the positive-order values in the same shape. Complex entries have `re` and `im` fields.

For the CDR single pole, set `native_cdr=True` on a prepared Python calculator through one-loop order $\epsilon^1$, or set `native_cdr` to true in a JSON request with a native anchor. The additional spin contraction uses the same event, scalar values and diagram catalogue. At the first Chen point it gives $211800.24778309+38410.93747051i$ in the authors’ top-mass units, with five active flavours and $\mu=m_t$. The published real result converts to $211800.24779787$. The difference uses 0.506 of its printed rounding interval. The native absolute bound from scalar inputs is 0.102 in these units. The two scale changes in the imaginary part also agree with a separate evolution within $1.65\times10^{-13}$ in the scaled comparison. [All three scales and normalization](benchmarks/oracle/two_loop_gg/cdr_direct_scales.md) · [Native results and costs](benchmarks/renormalization/full-gluon-cdr.json)

Your own `cdr_hard_epsilon_one` is the inclusive CDR coefficient of $2\langle B|H^{(1)}\rangle$ at order $\epsilon$ after minimal amplitude-level infrared subtraction. In this conversion the $+4\epsilon^2$ multiplicity for two distinct extra polarization axes also multiplies the one-loop single Born pole. It is a complex pair in Python and has `re` and `im` in JSON. [JSON and Python replay](tests/full_gluon_poles.py)

The Rust function `two_loop_ir::full_gluon::gluon_flavour_components` resolves the flavour polynomial into the constant, \(n_l\), \(n_h\), \(n_l^2\), \(n_l n_h\) and \(n_h^2\) coefficients. Here \(n_h\) counts closed top loops. The external top pair is massive in every coefficient. An independently measured closed-top finite interference separates the constant and one-heavy double poles and the mixed single pole. [Flavour decomposition](src/two_loop_ir/full_gluon/flavours.rs)

The two-loop UV counterterm linear in $n_h$ is complete through its finite coefficient in HV at the archived 500 GeV and authors’ 1 TeV gluon-fusion events. It includes the internal-mass derivative of all 26 closed-top one-loop diagrams. The bare two-loop $n_h$ interference is still missing at these two events. At the [five points](results/two-loop-500-600/README.md) with a complete result it is contained in $F_0$ and not given separately. [Signed coefficients, uncertainties and fixed-event replay](benchmarks/renormalization/gg-heavy-mass-insertion/README.md)

At the first Wang point (2 TeV) the native real CDR simple pole differs from the converted reference by $-352.50363$. Independent evaluations of the linear and quadratic light-flavour terms agree with the published values at 2, 5 and 10 TeV. Within printing, the difference lies in the published colour coefficients $B$ and $C$ with no closed quark. Without a fitted parameter, it matches, at 2, 5 and 10 TeV, the change from evaluating the two-loop massive cusp on the unphysical side of its cut. The native branch is the one selected by the Feynman prescription and by Chen et al.'s published poles. The difference is therefore attributed to those published entries. How they were produced is not known. [Results by flavour, colour analysis and reproduction](benchmarks/oracle/two_loop_gg/cdr_direct_scales.md#reference-discrepancy-at-the-wang-2-tev-point)

## Two-loop light-flavour calculation

The mixed light–top coefficient $n_l n_h$ in gluon fusion is complete through the finite term in HV and CDR. All 50 distinct parent diagrams are included. The archive gives both ordered amplitudes for every physical helicity at seven events, plus bare, five-flavour UV and minimal hard spin sums. For five light quarks and one top, multiply the per-species coefficient by five. [Mixed coefficient, signed results and reproduction](TWO_LOOP_LIGHT_FLAVOUR.md#complete-mixed-coefficient-in-gluon-fusion)

The isolated gluon one-loop cross 2⟨L|H⟩ per unit $n_l n_h$ is available in CDR at ε¹ in the bare, minimal-hard and five-flavour UV schemes. The two archived events are each given at two scales. Its CDR−HV shifts use all 26 closed-top graphs and are cross-checked by independent routes and numerical corruption controls. [CDR ε¹ gluon cross](mixed_light_heavy_double_virtual/gg_cdr_cross/README.md)

The ε² heavy-numerator holdout on which the HV and CDR five-flavour UV radii of this cross were conditional is now measured. Six refits of the 26 closed-top numerators shift c V₂ by at most 5.7e−6 (coherent) and 8.1e−5 (all-colour envelope) of the 500 GeV UV radius, and 1.6e−9 and 1.05e−8 at 1 TeV. The released radii are kept. The bare and minimal-hard radii do not involve V₂. The CDR shift's own radius and the auxiliary scales are not covered. [V₂ numerator holdout](mixed_light_heavy_double_virtual/gg_hv_v2_holdout/README.md)

The coefficient of $n_l^2$ from two closed massless-quark loops is complete through the finite term for both channels. The Rust projection returns signed helicities and HV and CDR spin sums. The physical five-flavour contribution is 25 times the tabulated coefficient. The gluon channel has 50 bubble–bubble and 100 triangle–bubble diagrams at five flavours. [Calculation and independent checks](benchmarks/two-loop-light-squared.md)

The two-loop calculation extracts the coefficient linear in the number of massless quark flavours, with one massive top. The physical result multiplies this coefficient by five. In quark annihilation the complete mixed light–top term, proportional to $n_l n_h$, has been checked through the finite part at three published points. The UV-renormalized poles of the full linear-light term have also been checked in both channels at four physical points. The other finite colour structures are contained in the complete results at [five points](results/two-loop-500-600/README.md); the library does not calculate them at a new point. [Two-loop results and conventions](TWO_LOOP_LIGHT_FLAVOUR.md)

The finite $n_l^1$ part for quark annihilation, $n_l$ and $n_l n_h$ terms, can be computed at a new event with one call, at $m_t=\mu=173.3$ GeV and $m_H=125$ GeV; events too close to an edge of phase space are refused. At eight random events it agrees with separately written programs. An earlier, much stricter test was not passed, and the new comparison does not explain that. A separate review of the program on 24 December 2026 found no error in it, but did not derive the formulas again. This term alone is not a cross section. [Call](#finite-light-flavour-part-for-quark-annihilation) · [Definition and limits](quark_nl1/README.md) · [Tests passed and not passed](quark_nl1/README.md#what-is-known-and-what-is-not)

Use the JSON contribution `two_loop_light_poles` or the Python function `pp_tth.two_loop_light_poles(channel, momenta, mt, mh, mu_squared, n_light=1)` for the signed Born–two-loop interference. Set `n_light=5` for its physical multiplicity. The coupling is five-flavour MS-bar αs⁽⁵⁾(μ) with the massive top subtracted at zero momentum at every requested `mu_squared`. Results have units of inverse mass squared with `(αs/(4π))²` stripped. Each result includes all 16 HV helicities and the CDR spin sum. Quark annihilation returns every pole through ε⁻¹ using the analytic light-loop hard form factor. Gluon fusion through ε⁻² also needs only tree amplitudes and this form factor. To obtain the complete gg single pole, supply a full-virtual `anchor` in JSON or call `FullVirtualCalculator.two_loop_light_poles(momenta, mt, mh, mu_squared, n_light=1)` on a gluon calculator prepared through one-loop ε⁰. The result records the scalar source and the propagated uncertainty. Without that optional hard input, `complete_through_epsilon_power` is −2, `single` is null and `required_for_single_pole` identifies the input.

Run `cargo run --release --offline --locked --example two_loop_poles` for the eight channel/kinematics comparisons to the Chen tables and the three bare-to-renormalized quark-channel checks from the Agarwal tables. The latter compare the computed UV addition plus the published bare coefficient to the independent IR pole prediction and the published finite coefficient. [Numeric results](benchmarks/two-loop-light-poles.json)

## Two-loop gluon and ghost self energies

The bare Feynman-gauge result includes the 28 proper and eight iterated self-energy graphs on the exchanged $s$-channel gluon. At the archived 500 GeV event, with $m_t=\mu=173.3$ GeV, $m_H=125$ GeV and unit couplings, their contributions to the unaveraged HV $2\,\mathrm{Re}\langle M_0|M_2\rangle$ sum to $-3.39349257563517\times10^{-5}$ GeV⁻² at finite order. The signed ordered coefficients agree with the independent covariant propagator calculation within $1.62\times10^{-13}$ in the reported scaled comparison. A separate boosted-event check at $\mu=157.1$ GeV covers the eight iterated graphs. [Signed projections, costs and conventions](benchmarks/two-loop-gluon-self-energy.json) · [Independent propagator calculation, Eqs. 6.3, 6.7 and 6.10](https://arxiv.org/abs/hep-ph/9801380)

Build the native projection once, then supply the signed reduction table on standard input. The default uses the archived event. To use another physical event, append its JSON path and the renormalization scale in GeV. For the eight iterated diagrams select the `iterated` table and pass `chain` in place of `proper`.

```sh
cargo build --release --locked --offline --example contract_graph
gzip -dc reduction/fixtures/two-loop-pure-gluon-completion-propagator-rows.json.gz |
  RAYON_NUM_THREADS=1 benchmarks/with-symbolica \
    target/release/examples/contract_graph two-loop-kite-evaluate proper -
```

`benchmarks/with-symbolica` uses `SYMBOLICA_LICENSE` from the environment or sources
`~/.config/pp-tth/symbolica.env`. Licensed commands can run concurrently on independent
outputs. A run without a licence acquires the shared single-process lock. Use the same
launcher inside a Slurm batch script on UBELIX.

## Evaluate a physical point

Supply five positive-energy four-momenta in GeV in the order beam 1, beam 2, top, antitop, Higgs. Each vector is `[E,px,py,pz]`. For quark annihilation, put the quark first. The examples use unit strong and Higgs–top vertex couplings. Results sum over colour without averaging the incoming states. Divide the spin sum by 36 for quarks or 256 for gluons to obtain the unpolarized initial-state average.

The example below uses the 500 GeV reference point. Run `cargo run --release --locked --bin pp_tth < point.json` to get its Born, infrared poles and ultraviolet shifts. The output is a JSON array with one result per point, in input order.

```json
{ "channel": "gg", "contribution": "born_and_poles", "n_light": 5,
  "top_mass": 173.3, "higgs_mass": 125, "mu_squared": 1,
  "points": [[
    [250, 0, 0, 250],
    [250, 0, 0, -250],
    [175.234269769833389, -4.43322667665581527, -23.7759465758058113, 9.44511341512341573],
    [181.811355022263882, -35.1209105970476330, -0.0825822378343623598, 42.2964967111916081],
    [142.954375207902785, 39.5541372737034393, 23.8585288136401701, -51.7416101263150097]
  ]] }
```

Use `"channel": "qqbar"` for quark annihilation. The `born_and_poles` result includes the full signed complex interferences 2⟨M₀|M₁⟩ at ε⁻² and ε⁻¹, along with the UV additions through ε². The coupling uses nₗ active light flavours with the top decoupled. The heavy mass, residue and Yukawa coupling use the on-shell scheme. The finite UV addition is only one part of the finite virtual amplitude.

Set `"contribution": "light_quark"` to evaluate the loop diagrams containing a closed massless flavour, including the real and absorptive parts. The returned ε powers run from −2 to +2 and include the loop factor 1/(16π²). Set `n_light` to 1 for a per-flavour result. The RustFlow boundary at `s_hat/mt² = 16` is shared across the batch. Add `"boundary_cache": "checks/boundaries"` to keep its verified coefficients and uncertainties across invocations. A cache belongs to one build: after a change of the Cargo files of this project, as on 23 December 2026 and 2 January 2027, start with a new cache directory. The cache identity includes the differential system, master order, loop normalization, physical sheet and exact anchor coordinate. Per-point timing separates the Born calculation, path setup, transport and projection.

### Full virtual at any event

Set `contribution` to `full_virtual` and give the events. Every event is computed directly: no anchor, no stored integrals, no preparation.

```sh
jq '. + {contribution:"full_virtual", channel:"gg", n_light:5, last_epsilon_power:0}' point.json |
  cargo run --release --locked --bin pp_tth
```

`last_epsilon_power` is 0 (default) or 1, `n_light` 0 to 5; masses and scale are free. In Python: `pp_tth.full_virtual(channel, momenta, mt, mh, mu_squared, n_light=5, last_epsilon_power=0)`. The calculation is the crate [`oneloop_live`](oneloop_live/README.md), which can also be built and used alone. It tests the infrared poles and exact relations such as the Ward identities at every event. If these fail or two evaluations disagree, the batch stops with a reason, as for events in one plane with the beams or exactly at a threshold.

The amplitudes, interferences and the Born keep their names, colour basis, helicity order and phases. Each amplitude has two errors: `..._abs_error` for the numerics and `..._input_error` for the rounding of the given momenta. `colour_master_abs_error` and `master_abs_error` hold the complete numerical error of the renormalised part. They contain and replace the two `..._projection_roundoff_estimate`; the input errors replace the two `..._numerator_roundoff_sensitivity`. Preparation and route records do not exist. Order $\epsilon^2$ needs `digits` or the older route, `native_cdr` the older route.

#### A chosen number of digits

```sh
jq '(.top_mass, .higgs_mass, .mu_squared, .points[][][]) |= tostring |
    . + {contribution:"full_virtual", channel:"gg", n_light:5, last_epsilon_power:2, digits:30}' point.json |
  cargo run --release --locked --bin pp_tth
```

`digits` N, from 1 to 130, asks for N correct digits; longer number types follow by themselves. Momenta, masses and scale can then be decimal strings or fractions of any length, and a point can be an event line `NL1v1`. A JSON number counts as the double it stands for; one with more than 17 digits is refused, therefore `tostring` above. The object `digits` of the answer has the event used and every number as a string with its errors and the digits reached. If N is not reached the status is `digits_not_reached` and the exit code 4. With `digits` there are two more contributions through $\epsilon^0$: `one_loop_squared` and `light_squared_double_virtual` (coefficient of $n_l^2$, no other two-loop part), both in the 't Hooft–Veltman scheme only. They too are computed at every event, without stored integrals. `full_gluon_poles`, `two_loop_light_poles`, `born_and_poles` and `light_quark` know `digits` as well; `tree_poles_only`, `native_cdr` and the route with an anchor refuse it (`full_virtual` ignores the anchor). In Python: `pp_tth.full_virtual(..., digits=30)` and `pp_tth.with_digits(request)`; if N is not reached they give a warning, which Python shows only once per line of code, and no exception: check `status`. The digits are those of numerical convergence for the event printed, not a proof of the formulas. Momenta given as doubles fix the event itself only to about 16 digits, or 13 if they violate momentum conservation by 10⁻¹³; `input_error` says what that does to each number. [Rules, errors and limits](oneloop_live/README.md#a-chosen-number-of-correct-digits)

**Changed on 25 December 2026.** Requests that were answered before and are now refused, with a reason: `born_and_poles` and `light_quark` with an entry given twice, with `digits` beside a text or a nesting that the reader for digits cannot read (a character written as two `\u` escapes, more than 64 levels), and with `source_digits` or `warm_digits`, which only requests with an anchor use (exit code 1); `quark-nl1` with two options `--digits`, and `oneloop-live` with `digits` inside a point (exit code 2).

### All gluon poles in one call

```sh
jq '. + {contribution:"full_gluon_poles"}' point.json | cargo run --release --locked --bin pp_tth
```

This gives all four HV poles, typically in 2 to 4 s for an ordinary event, or a refusal. An event close to an edge of phase space is repeated with more digits and can take 30 to 60 s. One refused event stops the whole batch, without results for the others.

**Changed on 24 December 2026.** Before, the same call without a `one_loop_hard` returned only ε⁻⁴ and ε⁻³, in milliseconds. It now computes the one-loop input and takes seconds per event. Set `tree_poles_only` to get the old answer.

**Fixed on 24 December 2026.** Earlier versions lose digits without a warning when the top or antitop flies almost exactly along the negative z axis: at |p_z| = 200 GeV the helicity amplitudes of the Born are off by 4·10⁻⁷ at a transverse momentum of 1 MeV and by 1 % at 0.01 MeV. This concerns `born_and_poles`, `two_loop_light_poles`, `light_quark` and `full_gluon_poles`. At a transverse momentum of 1 GeV the error, spin sum included, is about 2·10⁻¹² at |p_z| = 200 GeV and 1·10⁻¹⁰ at 1500 GeV; it grows with the momentum.

`computed_one_loop` states the errors of ε⁻² and ε⁻¹, `one_loop_hard_source` the origin of the input. `tree_poles_only` (JSON `true`, Python `True`) returns only ε⁻⁴ and ε⁻³, in milliseconds. ε⁻¹ in CDR needs the older route or a `cdr_hard_epsilon_one`. For very fast tops the Born loses digits, up to about 5·10⁻¹⁴ relative at 15 times the threshold energy. The stated errors of ε⁻² and ε⁻¹ include this. Results from the Born alone state no error. [Test](tests/full_gluon_poles_one_call.py)

### Finite light-flavour part for quark annihilation

```sh
jq '. + {contribution:"two_loop_light_finite", channel:"qqbar", mu_squared:"30032.89"} | del(.n_light) |
    (.top_mass, .higgs_mass, .points[][][]) |= tostring' point.json |
  cargo run --release --locked --bin pp_tth
```

`two_loop_light_finite` gives the finite part of 2 Re⟨M₀|M₂⟩ with one closed light-quark loop, plus the part of the squared one-loop amplitude linear in $n_l$, with stated errors; multiply by $n_l$. It knows only `qqbar`, $m_t=\mu=173.3$ GeV and $m_H=125$ GeV. `digits` works as above, N = 1 to 64. 64 is the most that can be asked for. A request that is not reached gives no number and says how far it got. Tried up to 64 digits at one event (checked there to 50) and up to 40 at several. In Python: `pp_tth.two_loop_light_finite("qqbar", momenta, 173.3, 125, 173.3**2, digits=16)`. The poles cancel at every event, but that does not test the finite part; this term alone is not a cross section. [Definition, comparisons and what is not known](quark_nl1/README.md) · [Test](tests/two_loop_light_finite.py)

To test a clean copy with one new event per channel, run `bash oneloop_live/tests/release_test.sh`.

### Full virtual with an anchor

This older route moves scalar integrals that are stored, or first solved at the anchor. It cannot compute a new event by itself, and says so on standard error.

> **Status, 23 December 2026.** At present the call with an anchor does not accept the stored starting integrals of the release (quark channel, 500 GeV). The solver ties stored integrals to the exact build. Their identity also covers the Cargo files of this project, which changed on 11 December, on 23 December with the call without an anchor and on 2 January 2027 with the licence entry, and the Cargo configuration of the user. The version of the solver has not changed. For gluon fusion at $m_t=173.3$ GeV and $m_H=125$ GeV the release has no stored integrals. If the stored integrals of another build are present, the call stops with an error. Without them it calculates the starting integrals from the beginning. In a test in the quark channel this was not finished after 600 CPU seconds. Two-loop gluon poles with an anchor are affected too. The text below describes the call with usable starting integrals. The comparison with MadLoop at six events per channel used scalar integrals of an independent library, not starting integrals of this call.

Set `contribution` to `full_virtual` and supply an explicit physical `anchor` in the same five-momentum format. The generated process includes five light flavours, so set `n_light` to 5. For example, the following command uses the event in `point.json` as the anchor and requests the quark-channel finite coefficient and both poles.

```sh
jq '. + {contribution:"full_virtual", channel:"qqbar", anchor:.points[0],
         last_epsilon_power:0, source_digits:12, warm_digits:9,
         boundary_cache:"checks/full-qqbar-bank"}' point.json |
  cargo run --release --locked --bin pp_tth
```

One preparation covers all five independent physical invariants. Each event starts at the supplied +i0 AMF anchor and must have the same squared mass ratio `(mh/mt)²` in the binary64 chart. The calculator compiles 39 quark-channel or 164 gluon-channel diagrams, derives the scalar Laurent depth from their reduction weights at the anchor, and shares the transported masters across all 16 helicities. If another event needs a deeper scalar expansion, the evaluation reports the required and available powers. A cache directory retains verified source values, their errors and AMF checkpoints across processes.

`last_epsilon_power` may range from −2 through +2 and defaults to 0. The scalar source requests `source_digits` decimal digits. JSON and Python default to 12 digits for native AMF. With the published source they default to 6 digits through the finite one-loop term, 5 for an amplitude through ε¹ and 2 through ε². These positive orders require scalar coefficients one order higher. An explicit precision request is preserved. Physical transport requests `warm_digits` (default `max(1, source_digits − 3)`). The output contains bare, UV-renormalized and infrared-subtracted amplitudes in the reported colour basis. The signed complex interferences are 2⟨M₀|M₁⟩, per helicity and summed. For each Laurent coefficient, `master_abs_error` propagates the measured scalar uncertainties and `projection_roundoff_estimate` estimates rounding in the final contraction. `diagnostics` includes the separate numerator holdout residual, master accuracy, diagram and reduction counts, and timings. The requested scalar precision alone gives no bound on the numerator fit.

The default checks the real segment against the channel’s Landau surfaces before transport. An evaluation at the exact anchor can read its verified scalar values directly. A point in the batch can instead be an object with `momenta`, `waypoints` and/or `reduction_table`. Each intermediate waypoint gives the **absolute** dimensionless coordinates `(s12,t13,t14,t23,t24)/mt²`, in order, as five `[real,imaginary]` pairs. Specify the contour for the desired continuation. The kernel follows the segments in order and reports singular paths. A `reduction_table` file must match the exact event coordinates and cover every signed target. Set `anchor_reduction_table` on the batch to apply the same strict check during anchor preparation. With no table, the projection uses the native exact dimensional recurrence. [Point-table exporter](reduction/README.md#point-specific-production-reductions)

Set `causal_height` on a point to request a derived +i0 contour of that positive dimensionless height. Its midpoint has imaginary coordinates equal to the height times `(3,−1,−1,−1,−1)`, which puts all four timelike invariants on their +i0 sides. The calculator checks the physical endpoints, thresholds and channel-wide Landau determinants along its deformation of the real path. If the certificate fails, the request returns an error. `route.kind` distinguishes an exact-anchor lookup, a certified real segment, caller-supplied waypoints and a certified causal contour. Each certificate records the number of surfaces and subdivisions checked. The per-event `path_setup_seconds` includes the certification and first-use construction of the causal domain. Choose either `causal_height` or explicit `waypoints` per event.

For an independent scalar source, set `published_boundary` to the authors’ `one_loop_amflow` directory containing `config`, `calc.wl` and `results`. This selects the fixed Buccioni ancillary anchor. The fit verifies the requested Laurent depth and decimal precision against its measured errors. The output records its report, the exact rational scalar anchor and the binary64 momentum representation. Subsequent events supply displacements from that representation and use the same exact rational origin under transport. The finite-amplitude check at the supplied anchor obtained nine verified source digits. Higher Laurent orders or different master sets change the attainable precision. Supplying `boundary_cache` preserves completed differential-equation rows and the portable exact transport kernel across processes. The preparation report includes `restored_derivative_rows`, `kernel_cache_hit`, `kernel_cache_key` and the time spent preparing or reopening the kernel. When `published_boundary` is selected, the numeric source always comes from the named ancillary files. [Authors’ ancillary calculation](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow)

The public CLI matched 408 signed MadLoop coefficients at the exact ancillary anchor and one event displaced in all five invariants. For that event, the real path checked 54 surfaces in 8.45 ms and the transport took 291 ms. The two-segment causal contour took 22.4 ms to certify and 1.68 s to integrate. The benchmark includes the complete JSON request. [Normal calculator validation](benchmarks/public-full-calculator.json)

For the native gluon CDR simple pole, set `last_epsilon_power=1` and request `native_cdr=true` in JSON or `native_cdr=True` in `FullVirtualCalculator.full_gluon_poles`. At the 1 TeV published anchor, omitting precision overrides selects five source digits and two transport digits. The CLI and Python returned the same 336 signed binary64 components, including the CDR single pole $0.2364539016+0.4185372126i$ GeV⁻². Python restored six cached kernels spanning all 82 masters and five kinematic directions. Preparation took 94.9 s and evaluation took 127.1 s. [Public-entry-point measurement](benchmarks/renormalization/public-full-gluon-cdr-default.json) · [Reproduction script](tests/full_gluon_cdr_calculator.py)

## Stored two-loop points: when a new index is needed

A stored point (`nodes/NAME.node`, version 2) holds each different integral once. Which integrals of different systems are the same says the index `slots/DIGEST.slots.zst`, one file for all points. It depends on the charts and systems, not on the point.

- **No new index** for a new point, better values or smaller errors in an old one, or new charts that use the systems and exchanges of momenta that are there.
- **A new index** if charts bring a new system, a known system at a new exchange, or another list of integrals of a system. Until then points with such a way are written in version 1, which still works: `make-node` says `no index has all ways of this node`.
- Make it from points in version 1 at two energies or more that have the new ways, in `twoloop_data`: `cargo run --release --bin make-slots -- DATA NODE...` (about 10 s). It reads `charts/` and `systems/` of DATA and writes `DATA/slots/`.
- Then write the points again: `cargo run --release --bin make-node -- once OLD.node DATA/nodes/NAME.node`. It compares all copies and refuses an index that joins different integrals.
- Keep the old index as long as a point names it. Every part of a release with a point brings its index.

The same input gives the same file: `cargo test --release --test same -- --ignored` makes the index of the release again, byte for byte. The form of the files is in `twoloop_data/FORMAT.md`.

## Python

These are the calls for one event; for the calculator see [All terms from one call](#all-terms-from-one-call). From the checkout, `just dev-install-one-event` or `python -m pip install ./python` builds them. Python calls the same Rust entry points and accepts the same momenta. The following calls take the first entry of the example’s `points` array as `momenta`.

```python
import pp_tth

poles = pp_tth.born_and_poles("gg", momenta, 173.3, 125.0, 1.0, 5)
calc = pp_tth.LightQuarkCalculator(boundary_cache="checks/boundaries")
quark = calc.evaluate(momenta, 173.3, 125.0, 1.0, 1, channel="qqbar")
gluon = calc.evaluate(momenta, 173.3, 125.0, 1.0, 1, channel="gg")
```

`FullVirtualCalculator` keeps the complete channel and scalar bank alive between calls. Reuse it for other events on the same mass-ratio chart.

```python
full = pp_tth.FullVirtualCalculator(
    "qqbar", momenta, 173.3, 125.0, last_epsilon_power=0,
    source_digits=12, warm_digits=9, boundary_cache="checks/full-qqbar-bank",
)
result = full.evaluate(momenta, 173.3, 125.0, 1.0)
print(full.preparation["highest_master_power"], result["renormalized_interference"])
```

Pass `waypoints=` and `reduction_table=` to `evaluate` for a prescribed contour or a strict modular projection. Either a Python call or a JSON point object can override `warm_digits` for one event, up to the configured source precision. Both bindings return the same quantities and diagnostics. The [complete-channel calculation](#complete-channel-calculation) describes the independent validation.

Python can construct the four-momenta at the published anchor directly. This example requests the finite quark-channel amplitude, including its poles. Use `causal_height=` on later evaluations to request a certified path to a different event.

```python
p = pp_tth.published_anchor()
mt, mh = p["top_mass"], p["higgs_mass"]
full = pp_tth.FullVirtualCalculator(
    "qqbar", p["momenta"], mt, mh, published_boundary="one_loop_amflow",
    last_epsilon_power=0, source_digits=6, warm_digits=4,
)
result = full.evaluate(p["momenta"], mt, mh, mt**2)
```

`FullVirtualCalculator.n_light` is 5. The full calculation uses five active massless flavours in the MS-bar strong coupling and subtracts the top contribution at zero momentum. The top mass, external top residue and Yukawa coupling use on-shell renormalization. The publication-specific conversion to Buccioni’s normalization requires μ = mt.

The [scouting report](SCOUTING.md) records graph-count conventions and published comparisons. The [performance report](ONE_LOOP_PERFORMANCE.md) documents the earlier graph-by-graph calculation and the H+jet transport controls.

## Complete-channel calculation

The generated gluon channel has 87 scalar corners after local IBP reduction. Five additional identities between different routed sectors reduce that to **82 ordered masters**. Quark annihilation has **33**. These ranks include all pinches in the labelled one-loop graph inventory. The complete signed numerator targets from 203 labelled diagrams were cross-checked by independent modular reductions. [Master counting and timings](benchmarks/master-bank.json) · [Numerator targets and validation](benchmarks/numerator-projection.md)

| Validation | Result |
|---|---|
| Six events per channel, bare and UV-renormalized | 1,224 signed complex pole and finite coefficients. Largest difference from MadLoop divided by the corresponding Born value was 2.83 × 10⁻¹⁰. [Individual helicities and absolute errors](benchmarks/oneloop-full-amplitude.md) |
| Published 1 TeV gluon benchmark | All five spin-summed central values agree within their printed rounding intervals. The finite coefficient is 8.2613667636 × 10⁻⁸ GeV⁻². The ε² propagated scalar uncertainty is much wider than its printed interval. [Source, normalization and ε-depth](benchmarks/full-virtual-buccioni.json) |
| Three off-anchor events varying $s_{12}$ near 1 TeV | A single 82-master transport served both channels. The real path took 17–33 ms per event and the complex detour 258–311 ms. [Per-event timings and physical-path check](benchmarks/full-virtual-transport.json) |
| Three off-anchor events varying all five invariants near 1 TeV | Both complete channels together took 21.2–22.4 s per real-path event, including fresh numerators, exact reduction and 17–20 ms of scalar transport. All 1,224 signed complex amplitude checks passed across the two paths. [Timings and comparison](benchmarks/full-virtual-transport-mixed.md) |
| From the Buccioni event to four Chen and three Wang events | Exact signed Gram and Landau tests certify all 14 straight routes for the two channels, simultaneously varying the Higgs-to-top mass ratio and the five scattering invariants. These are path certificates. Scalar transport and amplitude validation at the destinations are separate calculations. [Route proofs and replay](benchmarks/transport/varying-mass-routes.md) |

To exercise the full native AMF calculation on the two 500 GeV quark events, run `cargo run --release --locked --example full_virtual -- qqbar checks/full-qqbar-bank 0 12`. The final arguments select the highest output power of ε and the requested source precision in digits. Nine reduced columns need one additional scalar order for the finite amplitude. For a faster independent replay using the bundled scalar reference tables, run `cargo run --release --locked --example full_oneloop -- both all`. [Full comparison and replay settings](benchmarks/oneloop-full-amplitude.md)

## Licence

pp_tth and its own data are released under the [BSD Zero Clause License](LICENSE) (0BSD). Sentences in older folders that no licence is given no longer hold for our own work.

**Symbolica licence.** pp_tth uses [Symbolica](https://symbolica.io), which has its own licence terms. One core per device is free for non-commercial work and needs no key; everything beyond that needs a [licence key](https://symbolica.io/license), which is free for students and hobbyists for their own projects, but not for work published with an institutional affiliation. The complete two-loop part needs such a key; a call that carries integrals to a new point starts Symbolica once.

**Data of other authors.** Some files under `benchmarks/` hold numbers or tables from publications, among them arXiv:2402.03301, the files of [TTH](https://github.com/Philipp-Alexander-Kreer/TTH) (which names no licence) and tables for PentagonFunctions++. They stay under the terms of their authors. The source is named beside them.
