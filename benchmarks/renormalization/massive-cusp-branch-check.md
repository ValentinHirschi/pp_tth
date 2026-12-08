# Massive-cusp branch and the boosted simple poles

The real $B$ and $C$ differences from the published 2, 5 and 10 TeV pure-gluon simple poles have the shape of a single change in the two-loop massive cusp. Change only the continuation of its $C_A$ part, $\Gamma_1\supset-\mathbf T_t\cdot\mathbf T_{\bar t}\,8N\,F(\beta)$, from the native $\beta=b-i\pi$, $x=e^{-2b}$ to $\beta=i\pi-b$, $x=e^{2b}-i0$. With that change, all 12 boosted $A$–$D$ coefficients fall inside their printed intervals. The same change is excluded at Chen points 1 and 2 by factors of at least $3.4\times10^4$. The native branch, which is the Feynman-consistent one, is unchanged. The production `gamma_one` is not edited. [Check output](massive-cusp-branch-check.json) · [Standalone check](massive_cusp_branch_check.py) · [Boosted pole comparison](pure-gluon-boosted-simple.md)

## Identity

For $\beta=i\pi-b$ we have $\coth\beta=-\coth b$ and $x=e^{2b}>1$. Across the cut, $\mathrm{Li}_2$ jumps by $2\pi i\ln x$, $\mathrm{Li}_3$ by $i\pi\ln^2x$ and $\log(1-x)$ by $2\pi i$. The $x+i0$ side reproduces the native $F$, and

$$F(i\pi-b;\,e^{2b}-i0)-F(b-i\pi;\,e^{-2b})=4\pi^2\coth b\,(b\coth b-1),$$

which is real. The check evaluates both sides at 12 values $b\in[0.05,12]$ with 80 digits, using two routes. One route applies the exact inversion relations for $\mathrm{Li}_{2,3}(x\pm i0)$. The other uses a finite offset $10^{-70}$ with principal branches. The worst relative deviations are $1.9\times10^{-78}$ for the inversion route and $5.7\times10^{-67}$ for the offset route. The threshold is $10^{-40}$. Through $\Gamma_1/4$ the branch change moves the pole coefficients by exactly $-f(b)\,N\langle B_0|\mathbf T_t\cdot\mathbf T_{\bar t}|B_0\rangle$, with $f=8\pi^2\coth b\,(b\coth b-1)$. This colour vector has no $N^3$ or $N^{-3}$ component, so $A$ and $D$ cannot move.

## Pipeline rerun

The unmodified `pure_gluon_simple.event_result` runs three times per event: native, crossed $-i0$, and $+i0$. The native branch reproduces the committed pole files exactly, and the $+i0$ branch reproduces the native branch exactly. Each rerun shift equals the closed-form dipole term within $2.5\times10^{-15}$. The table gives the real difference from the printed value, in printed half-widths.

| Event | $b$ | Branch | $A$ | $B$ | $C$ | $D$ |
|---|---:|---|---:|---:|---:|---:|
| boost1, 2 TeV | 3.7272 | native | +0.81 | $-3.7\times10^{5}$ | $-1.0\times10^{7}$ | +0.08 |
| | | crossed | +0.81 | +0.43 | +0.69 | +0.08 |
| boost2, 5 TeV | 5.5582 | native | +0.09 | $-3.8\times10^{4}$ | $-4.2\times10^{6}$ | −0.97 |
| | | crossed | +0.09 | +0.99 | −0.001 | −0.97 |
| boost3, 10 TeV | 6.9441 | native | +0.98 | $-1.2\times10^{5}$ | $-1.4\times10^{6}$ | −0.17 |
| | | crossed | +0.98 | +0.19 | −0.08 | −0.17 |
| chen1 (held out) | 0.9624 | native | −0.77 | −0.23 | +0.22 | −0.30 |
| | | crossed | −0.77 | $+2.3\times10^{8}$ | $+5.0\times10^{9}$ | −0.30 |

## Held-out and inclusive sums

The SU(3) shift of the inclusive simple pole is regenerated from committed Born kinematics. It agrees with $8\sum_p3^p\,\Delta(A..D)$ from the rerun within $1.2\times10^{-16}$.

- At chen1 and chen2, the committed native inclusive closures (`full-gluon-cdr.json` and `full-gluon-cdr-chen2.json`) lie inside the printed rounding. The crossed shifts are $+3467.95$ and $-67.62$. These are $3.4\times10^4$ and $1.0\times10^6$ times the sum of the printed rounding, the scalar error and the geometry allowance, so both points exclude the crossed branch.
- At chen3 and chen4 the crossed shifts are $+3010.67$ and $+1730.28$, or $1.2\times10^8$ and $5.9\times10^7$ printed roundings. The per-colour $B$ and $C$ shifts exceed the Chen half-widths by more than $10^8$. These numbers show only how strongly the points could discriminate. Neither point has a committed native simple-pole closure, and the untracked `full-gluon-cdr-chen3.json` and `-chen4.json` are never opened. The check fails if they are.
- At 2, 5 and 10 TeV, adding the crossed shift to the committed native inclusive differences ($-352.50363$, $-60.90024$ and $-19.89299$) leaves $+0.00078$, $+0.00075$ and $+0.00073$. These are 0.47, 0.50 and 0.86 of the printed rounding. All three residuals share a sign, which is unexplained.

## What this shows and what it does not

The observation is limited to the published boosted pole values. They are reproduced, within printing, by this one alternative continuation of $F(\beta)$, and Chen 1–2 reject that continuation. This identifies the branch whose values the boosted tables match. It does not identify how Wang et al. obtained those tables. Their implementation is unpublished and was not inspected. Any other error that adds the same real $\mathbf T_t\cdot\mathbf T_{\bar t}\otimes B_0$ term with this function of $\beta_{t\bar t}$ would give the same numbers. One example is a continuation error elsewhere. Because the branch difference is real, the imaginary parts do not distinguish the branches. The native $\Gamma_1$ needs no correction.

The scope is the one-loop $\epsilon^{+1}$ hard input and the two-loop poles. No finite two-loop term is evaluated. The 5 and 10 TeV events use the reconstructed $\theta_t=5\pi/18$. The 2 TeV angles match the published scan. The fit closes within printing, but the effect of the reconstructed geometry on the pure-colour coefficients has not been propagated. The $n_l$ and $n_h$ parts of the two-loop cusp contain no $F(\beta)$. The check does not test whether the published $n_h$ structures use a branch-sensitive heavy-loop term.

## Provenance and reproduction

The check records every file it reads through a Python audit hook, with its SHA-256 and git state. By default it fails if any data input is untracked, modified relative to `HEAD`, or outside the checkout. The 17 data inputs at `6f0adb2` are listed in the JSON. Among them are `pure-gluon-simple-inputs.json` (`03ee1a61…`), `pure-gluon-boosted-simple-inputs.json` (`a7f92598…`), `boosted_components.csv` (`1dda9b25…`) and `chen_components.csv` (`7e2dae9b…`). Four negative controls must each make a check fail:

- a cusp shift scaled by $1+10^{-6}$;
- a closed-form coefficient scaled by $1+10^{-30}$;
- a printed value moved by two half-widths;
- the $+i0$ continuation substituted for the crossed one.

Each control is also available as `--perturb NAME`, which makes the run exit 1. The recorded run imported a workspace copy of `oracle/reproduce_bank.py`. That copy contains an unrelated uncommitted addition. A rerun from a `git archive` of `HEAD` gave identical checks, controls and measurements.

All output fields except `wall_seconds` are byte-identical across runs. On itphlies, with Python 3.14.8, mpmath 1.4.1 and numpy 2.5.5 on a single thread, five runs took 7.4–10.6 s of wall time. Of that, the three-branch pipeline took 1.5–2.1 s and the negative controls 4.2–6.1 s.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --offline --with numpy --with mpmath python -B \
    benchmarks/renormalization/massive_cusp_branch_check.py -o benchmarks/renormalization/massive-cusp-branch-check.json
```
