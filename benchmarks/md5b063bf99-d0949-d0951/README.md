# Md5b063bf99 gg n_l^1: D0949 and D0951 released with label (archived 500 GeV point only)

Two gg -> t tbar H two-loop graphs of the non-planar integral family **Md5b063bf99** (dashboard family
`light-box-both-beams-top-line`, cell `gg-two_loop_born-1`, n_l^1): a closed light-quark loop attached to both incoming
gluons and to the top line. Both are new and both are **release-with-label**; 0 plain release, 0 withheld.

| display name [cell] | stable_id | decision |
|---|---|---|
| D0949 [gg-two_loop_born-1] | `64062692809c7d4f781d9583356b8b08` | release-with-label |
| D0951 [gg-two_loop_born-1] | `bff6d6ea973c3fd55748a9f99fb351d2` | release-with-label |

With these two graphs the public gg n_l^1 coverage goes from 437/443 to **439/443 (99.1%)** and all n_l^1
(gg + q qbar) from 524/530 to **526/530 (99.2%)** (counts from the dashboard snapshot of the base commit; nothing in
`dashboard/` is changed by this package).

**Key every graph by (stable_id, cell), never by display name.** The names D0949 and D0951 also belong to two
different graphs of the n_l^0 cell `gg-two_loop_born-0`:

- D0949 [gg-two_loop_born-0] = `eadfe098933172cbf458b8b4f5928652` (one-loop-products group), not in this package;
- D0951 [gg-two_loop_born-0] = `60fa286ed502d40f2f35abbb2b342db6` (massless-bubble-insertions group), not in this package.

**What these numbers are.** Each entry is a bare single Feynman-gauge graph at one kinematic point (the archived event,
sqrt(s) = 500 GeV, m_t = binary64(173.3) GeV). A single graph is not gauge invariant and not a physical observable on
its own. No other phase-space point is included.

## Values (`results.json`)

`graphs[i].values_GeV-2[convention][order]` holds, for orders eps^-4..eps^0 and the 4 conventions
`raw|mu=m_t`, `exp|mu=m_t`, `raw|mu^2=1GeV^2`, `exp|mu^2=1GeV^2`, the strings of the binding release table of the
review supplement, unchanged:

- `value` = 2 Im S_n / [(16 pi^2)^2 m_t] GeV^-2 and `second_component` = -2 Re S_n / [(16 pi^2)^2 m_t], where S(eps) is
  the Born-projected interference of the graph, summed over helicities and colours, g_s = y_t = 1, no averaging; masters
  in raw normalisation d^Dk/(i pi^(D/2)) per loop, D = 4 - 2 eps, m_t = mu = 1.
- Conventions: exp = exp(2 gamma_E eps) x raw; mu^2 = 1 GeV^2 = exp(L eps) x (mu = m_t), L = 2 ln(1/m_t^2).
- **Zero orders.** eps^-4 is **VERIFIED-ZERO**; eps^-3 and eps^-2 are **CONSISTENT-WITH-ZERO**. They are shipped as
  `0 +- bound` (field `shipped_as`). The computed residuals (|residual| <= 8.5e-30 GeV^-2, <= 2.7e-25 |eps^0|) stay in
  `value` and `second_component` for transparency; use `0 +- bound`.
- **Nonzero orders.** eps^-1 and eps^0 carry an absolute conservative uncertainty `shipped_uncertainty_abs`
  (<= 1.5e-12 relative at eps^-1, <= 4.5e-14 relative at eps^0). It is 10 x the largest of the producer bound plus the
  transport-arc difference, the review-producer difference and the review's own bound.

D0951 has exactly the same values and uncertainties as D0949 in every convention and order (see below); the table is
repeated in its entry.

Example, D0949 = D0951, `raw|mu=m_t`:

| order | value (GeV^-2) | second_component | shipped |
|---|---|---|---|
| eps^-4 | -9.800e-32 | -1.682e-32 | 0 +- 9.800e-31 (VERIFIED-ZERO) |
| eps^-3 | -1.138e-30 | -2.412e-31 | 0 +- 2.808e-29 (CONSISTENT-WITH-ZERO) |
| eps^-2 | -7.080e-30 | -1.630e-30 | 0 +- 2.828e-28 (CONSISTENT-WITH-ZERO) |
| eps^-1 | -1.439876920946580497816250732200e-7 | 9.425302608328853168081249029487e-8 | +- 1.636e-19 |
| eps^0 | -2.388435210664685710404656110303e-5 | 2.036753895701477626445891105479e-5 | +- 8.659e-19 |

## How the values were obtained and checked

Producer: an auxiliary-mass-flow evaluation in pure Rust. The native masters of the family are fixed at a Euclidean
point E (36 boundaries at 512-bit precision, auxiliary mass on one line, flow from eta = infinity to 0, exact
reconstruction of the differential equations over finite fields), then transported from E to the physical point P
and contracted with the exact master coefficients of each graph.

Independent review and its binding supplement (verdict **PASS-WITH-FINDINGS**):

- **E boundaries.** A second auxiliary-mass-flow evaluation by the reviewer, flowing down the negative imaginary eta
  direction with its own region analysis, matching and Laurent extraction, reproduces all **36** native-127 512-bit
  E boundaries to **<= 7.2e-33** relative through eps^2.
- **E -> P transport and contraction.** An own transport on an arc distinct from the producer's two arcs, plus own
  contraction, agrees with the shipped values to **<= 3.3e-22** relative (3.289e-22 worst) at eps^-1 and eps^0 in all 4
  conventions.
- **Earlier 3.1-3.6 sigma pySecDec pulls, now settled by direct integration.** An own sector decomposition with
  deterministic quadrature, without ODEs, auxiliary mass flow or pySecDec, gives pulls against the auxiliary-mass-flow
  values of **0.026 sigma** (c22 eps^0), **0.029 sigma** (c24 eps^0) and **0.129 sigma** (c33 eps^-4). All three cells are
  AMF-CONFIRMED-BY-DIRECT-INTEGRATION; the older sector-decomposition references were the side that was off.
- **Numerators and coefficient rows.** The numerators were regenerated from the public code, and the master
  coefficients were rebuilt by an own reduction onto **34** unique masters: **204/204** checks per graph (34 cells x 6
  probes), **0** mismatches, kappa = 1. Two pairs of producer basis integrals are one and the same massless integral
  (masters 20 and 21, masters 27 and 28), so only the coefficient sums c20+c21 and c27+c28 are observable; these sums
  are verified, and the delivered values of the two masters in each pair are identical.
- **D0951 = D0949, computed directly.** At each of 2 fresh primes, **0 of 1,129** exact Born-projected numerator
  coefficients differ, **0 of 96** colour pivots differ, and 0 of the 6 x 34 coefficient-row cells differ.
  The one difference between the two graphs is the direction of the closed light-quark loop, which runs the
  opposite way.

## Labels (verbatim, binding)

Every label of the binding release table is carried verbatim in `labels_verbatim` (sha256 pinned in `verify.py`).
Both graphs carry:

> archived 500 GeV phase-space point only

> single bare Feynman-gauge graph (not gauge invariant alone)

> zero orders eps^-4..eps^-2 with the prior review classes and bounds (eps^-4 VERIFIED-ZERO; eps^-3, eps^-2 CONSISTENT-WITH-ZERO)

> eps^-1, eps^0 independent agreement as in the prior review (<= 3.289e-22 relative, 4 conventions)

> coefficient rows independently regenerated from clean P origin/main (this supplement): 34 observable cells (32 c_j + sums c20+c21, c27+c28) x 6 probes, 0 mismatches, kappa = 1

> per-cell pull classification from Check C: c22 eps^0, c24 eps^0, c33 eps^-4 AMF-CONFIRMED-BY-DIRECT-INTEGRATION (v15 / followup SD references off by 3.1-3.6 sigma_SD)

> NON-PRODUCTION history and its resolution: pulls resolved in favour of AMF by own direct integration; coefficient rows regenerated; zero orders by prior own bounds

> public package: fresh authoring + 0-hit privacy scan (binding, Check D)

D0951 also carries:

> D0951 = D0949 by direct computation (exact numerator polynomial, colour pivots and coefficient rows identical at 2 fresh primes; light-quark loop orientation reversed)

("P" in these labels is the public repository.)

## Findings carried

`results.json` `findings_carried` lists them. In short:

- the review's coefficient gate was met with 34 masters and 204 checks instead of the pre-registered 36 and 216,
  because two master pairs are identical;
- a defect in the reviewer's first direct-integration code was found and fixed before the adjudication;
- the direct values are binary64-limited, which is ample for the classification;
- the reviewer's own two eps-node sets agree to 2.7e-28 (pre-registered 1e-28);
- the crossed-vertex master c32 is taken from the same published series expansion that the producer used;
- the private producer record failed a privacy scan, so this package was written fresh and passes a 0-hit scan.

## Verify

```
python3 -B verify.py
```

Standard library only, no network, writes nothing. It checks the manifest; the 3 pinned input records and the digest
of each value table against the binding release table; the exact 2-graph inventory keyed by (stable_id, cell), with 0
duplicates, 0 withheld and the two gg-two_loop_born-0 graphs of the same names absent; exact D0951 == D0949 in all
4 conventions x 5 orders; raw <-> exp and mu = m_t <-> mu^2 = 1 GeV^2 transport between all 12 ordered pairs of
conventions in 80-digit decimal arithmetic (<= 1e-13 relative at eps^-1 and eps^0, observed ~1e-31; at the zero orders
the transported residual stays inside the target's shipped bound); the zero-order classes and bounds (residual inside its bound, |residual| <= 1e-28
GeV^-2 and <= 1e-24 |eps^0|, bound <= 1e-22 |eps^0|); the precision
(shipped uncertainty <= 1e-11 relative at eps^-1 and eps^0); the verbatim labels; the review summary numbers; no
overlap with the other `benchmarks/` packages present (no (stable_id, cell) key and no stable id of this package in any
JSON record of theirs that carries a cell or a key; the two stable ids are named, without cell or values, in
graph-generation inventories such as the `gg-factorized-top-current` fixtures, which the check lists but does not count
as releases, and in the top-level topology file `two-loop-massless-a6-bindings.json`); a sha256-based privacy scan; and this README.

It then runs 22 negative controls in memory (perturbed eps^0, broken D0951 == D0949, bad mu transport, bad raw <-> exp
transport, tampered manifest, duplicate stable_id, withheld decision, altered and dropped labels, wrong
gg-two_loop_born-0 cell, gg-two_loop_born-0 clash graph, wrong zero class, oversized zero residual, inflated
uncertainty, altered review pull, simulated overlap, and six private-text canaries). Each must make exactly its stated
checks fail. Exit status 0 means PASS.

## Inputs (pinned by sha256, not shipped)

- producer record: file `3a12e79478085f2ef2ec9cdbe716b0c0d88d432d3b4b2cb9301d34265e2cfff7`, content `074f6be62850d3f18e578e8c82c6222a8b538c3759e158f41b911d69eeeb67ac`
- first independent review: file `1e98cf17000585c66c6a90c5b30db943422343c4718a2c6ff3553f8b7881a1ed`, content `72f09fb2668c3be04f2116761004acb1c401303d2710adfad1f94f4261aa1144`
- binding review supplement (PASS-WITH-FINDINGS): file `a18125cbef8157bd6cb45387b4866a7f7fb3f18196d88dc191158a1ac88ed4c1`, content `a3bed57856536a09e6dddfdb1c66feea2685ee3d0da846195df393e9815e023a`

The records, their preregistrations, code, run outputs and logs are not shipped. Only the released values, uncertainties,
zero classes, decisions and labels of the binding release table are copied; all other text here is newly written.
