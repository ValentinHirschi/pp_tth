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
| **Complete two-loop finite part, $gg$ and $q\bar q$, with one call** | points with $(p_t+p_H)^2$ and $(p_{\bar t}+p_H)^2$ below $9m_t^2$, $m_H/m_t=125/173.3$ | **yes, [provisional](#the-complete-two-loop-part)** | 10 CPU minutes to 6 CPU hours |
| Complete two-loop finite part, older programs | only [five points](results/two-loop-500-600/README.md), 500 to 600 GeV | no, only the results | about 37 CPU hours for one point with both channels (forecast from measured parts); with the programs of 2 January about 3.1 hours, also a forecast |

Everything that is in the library can be called from Python and from the command line with [one calculator](#all-terms-from-one-call). The time also depends on how busy the machine is: the same $n_l$ calls took 5.8 s and 109 s when it was busier. Starting the program itself costs less than 0.1 s per call. A point close to an edge of phase space can take longer or be refused, with a reason.

The [five complete results](results/two-loop-500-600/README.md) are provisional: no independent method has recalculated their finite parts in full. The programs that made them are not in this repository.

**Goal:** the complete two-loop matrix elements at any point, with one call, as in [pp_hj](https://github.com/ValentinHirschi/pp_hj) for Higgs plus jet: one workflow for all contributions from the Born up, and a grid of stored points, so that a new point near one of them is fast. Cross sections are not a goal. The call is there; the grid has five stored points, so most new points are far from one and slow.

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
point = ["12", "-147/50", "-19/5", "-399/100", "-73/25"]       # s12, t13, t14, t23, t24 over m_t²; or momenta as the first argument, see below
out = calc.evaluate(invariants=[point], channel="gg", terms=["|tree|^2", "2Re(1loop tree*)"], scheme="bare", detailed=True)
out["values"]["2Re(1loop tree*)"]      # one row per point, one column per power of eps: out.powers
out.to_csv("numbers.csv")              # also to_json, to_text, and a table in Jupyter and marimo
```

`momenta` have the shape (n, 5, 4): (E, px, py, pz) in GeV of beam, beam, top, antitop, Higgs. `invariants` have the shape (n, 5): s12, t13, t14, t23, t24 in units of m_t². Texts, fractions and decimal numbers are taken exactly. Ordinary floating-point momenta are enough: the library moves them within their rounding so that momentum conservation and the masses hold exactly, and makes the five invariants from them with 60 decimals; momenta that miss this by more than 1e-9 of the largest energy are refused. Without `detailed` only the arrays come back: a point that fails raises an exception with the reason, a missed precision gives `PrecisionWarning`. The program `pp_tth eval` does the same with points from a file, standard input or `--invariants`, and prints a table, `--csv` or `--json`.

### The complete two-loop part

It needs data and CPU time: ten minutes to an hour at a stored point, up to some hours at others.

```sh
export SYMBOLICA_LICENSE=<your key>               # for more than one thread; https://symbolica.io/license
pp_tth data fetch --channel qqbar                 # 328 MB; --channel gg: 848 MB; both: 893 MB
pp_tth data status
pp_tth eval --channel qq~ --term "2Re(2loop tree*)" --scheme subtracted --normalization averaged \
    --invariants "12 -147/50 -19/5 -399/100 -73/25" --threads 8 --memory 32
```

The data are the pre-release [two-loop-data-1](https://github.com/ValentinHirschi/pp_tth/releases/tag/two-loop-data-1). `--url FOLDER` takes them from a copy.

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
| one of the five stored points | 600, with 5 GiB; 12 minutes on 2 threads | 2,600, with 16 GiB; 18 minutes on 4 threads |
| the example above, 640 GeV | 1,400, with 9 GiB; 11 minutes on 4 threads | |
| other points | 1,400 to 3,500 | 11,000 to 20,000, with up to 45 GiB on 17 threads; so far only with the program `twoloop-live` |
| the same call again, all parts saved | 45 | |

These times, and all others of this section, are from a processor with AVX-512. On processors without AVX-512 (most laptops, AMD before Zen 4) stored points run at about the same speed, new points much slower: there one transport of the integrals took 63 CPU seconds instead of 5.5, with the same numbers. Faster code for them is in work.

- **Symbolica licence.** Only the complete two-loop part uses Symbolica. Without a key it runs on one thread, in one process at a time, and says so; for more threads set a key. Every other term runs without a key on any number of threads and in any number of programs. `pp_tth licence` shows the state.
- **Long calls.** The display shows the finished jobs and a forecast of the time left. The program writes a line every minute. Every finished part is saved at once in `save` (`--save`, default `~/.cache/pp_tth`). After Ctrl-C the same call goes on from there. `memory` limits by estimate what runs side by side; the program itself needs some GiB more.
- **Points.** m_H/m_t must be 125/173.3, and top and antitop must each have with the Higgs boson a squared mass below 9 m_t². Other points are refused with the reason. Where a denominator of the equations vanishes but the amplitude is smooth, for example at t14 + t24 = -s12/2, the charts that cannot be calculated at the point itself are interpolated from points close by, and the change with other such points is part of the error. For the quarks this was tested with the whole channel at the symmetrical point 12, -3, -4, -4, -3: F agrees with the mean of two points beside it to 5e-10 of itself, and took 3,700 CPU seconds, about three times as much as these. The whole gluon channel has not been tested at such a point. The number comes with the warning that the path was not checked. Points where all momenta lie in one plane, for example with the Higgs boson exactly at rest or along the beams, are refused beyond the Born level; take a point close by. Gluon points close to such a plane can miss the precision, because errors of the stored integrals grow on the way: at one point of 640 GeV, from the stored point at 600 GeV, the error was 2 per cent. The call says so and names the graphs; another stored point as `start` can be better.
- **Paths.** At a point that is not stored the integrals are carried there from a stored one. Two things are said about this path. If nothing is known of it, or it crosses a singular surface and nothing shows that it stayed on the right values, the number comes with a warning: digits can be wrong that the stated error does not know of. If it crossed such a surface and converged, which is strong evidence and no proof, there is no warning but a line "path check: ..." in the table and in `out["two_loop"][0]["way"]`. In both cases `out["two_loop"][0]["guarded"]` is `False`. `require_guarded=True` (`--require-guarded`) refuses every path that is not known to be regular, also those that only converged. A path over a threshold, or with a second way to other values, is refused unless you say `unguarded=True` (`--unguarded`). `second_start=True` (`--second-start`) takes a second way and compares, at twice the time; it confirms a path only if the values at the two stored points were calculated independently of each other.
- **Errors.** Every family of graphs first takes eight values of eps. Against the published numbers F was then off by at most 6e-6 of itself. Families whose error is too large for `precision` (1e-5) are calculated again with more values; `second_set="never"` (`--second-set never`) leaves that out, `all_sets=True` (`--all-sets`) takes all values from the start, at about twice the time. For a `precision` below 5e-6 use it always: with one set the stated error can then be too small. What misses the precision is marked, and the call warns.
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

## Older programs and results

The calls for one event (`full_virtual`, `full_gluon_poles`, `evaluate` and others), the two-loop results part by part at 500 GeV and 1 TeV, and the checks of the one-loop amplitudes against MadLoop and published numbers are described in [docs/one-event-programs.md](docs/one-event-programs.md). Nothing in the calculator needs them.

## Licence

pp_tth and its own data are released under the [BSD Zero Clause License](LICENSE) (0BSD). Sentences in older folders that no licence is given no longer hold for our own work.

**Symbolica licence.** pp_tth uses [Symbolica](https://symbolica.io), which has its own licence terms. One core per device is free for non-commercial work and needs no key; everything beyond that needs a [licence key](https://symbolica.io/license), which is free for students and hobbyists for their own projects, but not for work published with an institutional affiliation. A call of the complete two-loop part that carries integrals to a new point starts Symbolica once.

**Data of other authors.** Some files under `benchmarks/` hold numbers or tables from publications, among them arXiv:2402.03301, the files of [TTH](https://github.com/Philipp-Alexander-Kreer/TTH) (which names no licence) and tables for PentagonFunctions++. They stay under the terms of their authors. The source is named beside them.
