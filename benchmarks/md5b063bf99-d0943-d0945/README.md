# Md5b063bf99 gg n_l^1: D0943 and D0945 released with label (archived 500 GeV point only)

Two gg -> t tbar H two-loop graphs of the non-planar integral family **Md5b063bf99** (dashboard family
`light-box-both-beams-top-line`, cell `gg-two_loop_born-1`, n_l^1): a closed light-quark loop attached to both incoming
gluons and to the top line, with the Higgs boson outside the loop. Both are new and both are **release-with-label**;
0 plain release, 0 withheld.

| display name [cell] | stable_id | decision |
|---|---|---|
| D0943 [gg-two_loop_born-1] | `e718a490bd0577776e247bc5fbbbf000` | release-with-label |
| D0945 [gg-two_loop_born-1] | `fd4cd0f5e010d5c5172f97a495f6451a` | release-with-label |

With these two graphs the public gg n_l^1 coverage goes from 439/443 to **441/443 (99.5%)** and all n_l^1 (gg + q qbar)
from 526/530 to **528/530 (99.6%)**. Counts: dashboard snapshot of the base commit (437/443, 524/530), plus D0949 and
D0951 released in `benchmarks/md5b063bf99-d0949-d0951`, plus this package; nothing in `dashboard/` is changed here.

**Key every graph by (stable_id, cell), never by display name.** The names D0943 and D0945 also belong to two
different graphs of the n_l^0 cell `gg-two_loop_born-0`:

- D0943 [gg-two_loop_born-0] = `474651553e0512157178075437977864` (planar two-loop pentagons), not in this package;
- D0945 [gg-two_loop_born-0] = `ec1f0e0f3aed6dc5e766eb5406d638b4` (one-loop products), not in this package.

**What these numbers are.** Each entry is a bare single Feynman-gauge graph at one kinematic point (the archived event,
sqrt(s) = 500 GeV, m_t = binary64(173.3) GeV). A single graph is not gauge invariant and not a physical observable on
its own. No other phase-space point is included.

## Values (`results.json`)

`graphs[i].values_GeV-2[convention][component][order]` holds, for orders eps^-4..eps^0, the 4 conventions
`raw|mu=m_t`, `exp|mu=m_t`, `raw|mu^2=1GeV^2`, `exp|mu^2=1GeV^2` and **both signed components**, the entries of the
binding release table of the review supplement, unchanged:

- `value_2ImS_GeV-2` = 2 Im S_n / [(16 pi^2)^2 m_t] GeV^-2 and `second_component_minus2ReS_GeV-2` = -2 Re S_n /
  [(16 pi^2)^2 m_t], where S(eps) is the Born-projected interference of the graph, summed over helicities and colours,
  g_s = y_t = 1, no averaging; masters in raw normalisation d^Dk/(i pi^(D/2)) per loop, D = 4 - 2 eps, m_t = mu = 1.
- Conventions: exp = exp(2 gamma_E eps) x raw; mu^2 = 1 GeV^2 = exp(L eps) x (mu = m_t), L = 2 ln(1 GeV^2/m_t^2).
- **Zero orders.** eps^-4, eps^-3 and eps^-2 are **VERIFIED-ZERO** in both components and all 4 conventions. They are
  shipped as value `"0"` with an absolute `bound` (`shipped_as` = `0 +- bound`); the largest bound is 2.454e-30 GeV^-2.
- **Nonzero orders.** eps^-1 and eps^0 carry an absolute conservative `uncertainty`, the larger of the producer's and
  the review's own (<= 2.2e-22 relative at eps^-1, <= 6.5e-24 relative at eps^0). `review_value` is the independent
  review's own result and `rel_diff_review_vs_producer` its relative difference to the shipped value (<= 5.3e-23).
- One field is renamed: the binding table names the relative-difference field after an internal producer tag; here it
  is `rel_diff_review_vs_producer`. Nothing else is changed, and `verify.py` re-derives the digest of the original table.

D0945 has exactly the same entries as D0943 in every convention, component and order (see below); the table is repeated
in its entry.

Example, D0943 = D0945, `raw|mu=m_t`:

| order | value_2ImS (GeV^-2) | second_component_minus2ReS (GeV^-2) |
|---|---|---|
| eps^-4 | 0 +- 9.576e-33 (VERIFIED-ZERO) | 0 +- 4.015e-33 (VERIFIED-ZERO) |
| eps^-3 | 0 +- 1.432e-32 (VERIFIED-ZERO) | 0 +- 1.199e-32 (VERIFIED-ZERO) |
| eps^-2 | 0 +- 4.591e-31 (VERIFIED-ZERO) | 0 +- 2.049e-31 (VERIFIED-ZERO) |
| eps^-1 | 8.470735939297051692034634663204817448598e-8 +- 2.045e-30 | -2.718131546102619620880194226954926185242e-7 +- 1.583e-30 |
| eps^0 | -2.490066238101004963822668167979324370293e-5 +- 1.191e-29 | 2.372926809980911687268894816140452195697e-5 +- 9.154e-30 |

## How the values were obtained and checked

**Producer.** The 36 native masters of the family are taken at the Euclidean point E from the certified 512-bit
auxiliary-mass-flow boundaries of the family (the same boundaries as for D0949 and D0951: a second, independent
auxiliary-mass-flow evaluation reproduces all 36 to **<= 7.2e-33** relative through eps^2, and the earlier 3.1-3.6 sigma
sector-decomposition pulls were settled in favour of the auxiliary-mass-flow values by direct integration). They are
then transported from E to the archived point P_arch along a straight line:

- **Line differential equation E -> P_arch**, reconstructed exactly over finite fields and lifted to the rationals:
  **24,624** probes (0 bad, 7,067,088 entries, 0 mismatches), 14,020 coefficients from 29 primes, 0 unreconstructed;
  **48/48** independent check probes at **2** fresh primes (13,776 entries) with **0** mismatches.
- **Transport** at 512-bit precision on two different arcs (agreement per order <= 5.4e-28, Taylor tails <= 5.5e-38),
  then contraction with the exact master coefficients of each graph. The coefficient tables and contraction outputs of
  D0943 and D0945 are identical.

**First independent review** (verdict PARTIAL-CONFIRM; both graphs held back on two open items only, every numerical
release condition met):

- an own **320-bit** Taylor transport on a third arc, distinct from both producer arcs and their mirror, agrees with the
  producer's masters at P_arch to **<= 2.2e-27** relative over **250** cells;
- an own spot check of the line differential equation at 6 points and 2 primes (1,296 entries each, 0 mismatches);
- numerators regenerated from a clean archive of this public repository, own tensor reduction and own IBP onto the 36
  native masters: **36/36** coefficient rows per point at 6 points (2 fresh primes x 3 eps values), **0** mismatches,
  **kappa = 1**;
- **D0945 == D0943, computed directly**: D0945(k, l) = D0943(k, -l) monomial by monomial (**3,474** monomials x 3
  colour pivots x eps^0..eps^2, both primes, 0 mismatches), and every reduced row, per pivot, is identical. The only
  difference is the direction of the closed light-quark loop;
- own contraction agrees with the shipped values to **<= 5.3e-23** relative (5.29e-23 worst) at eps^-1 and eps^0 in all
  4 conventions; all zero orders VERIFIED-ZERO; negative controls NC1..NC5 loud.

**Binding review supplement** (verdict **PASS-WITH-FINDINGS**, both graphs cleared to release-with-label):

- **Item 1, native124 eps^-4: ADJUDICATED-ZERO-OLD-REF-NOISE.** An exact gauge-weight (valuation) fixpoint of the line
  differential equation shows that no allowed boundary cell reaches eps^-4 of masters 20 and 21 anywhere on the line;
  the feeding sunsets 1..7 have exactly vanishing eps^-4 and eps^-3, and the transport from allowed cells alone is
  exactly 0. The two remaining boundary cells sit at the 3.9e-38 noise floor of structurally zero orders and propagate
  to |M_-4(P)| <= 3.9e-37 (master 20) and <= 5.4e-38 (master 21). The old reference record's eps^-4 cells
  (1.26e-31..2.12e-30) are 3.2e4..7.6e5 times this structural maximum, and the same record carries eps^-6 / eps^-5
  entries of 3.6e-33..9.3e-31, which a two-loop master cannot have: reference transport noise.
- **Item 2, independent T1 bank check: MET.** An independently derived canonical-to-native map (pt = tb confirmed
  exactly) finds 19 native masters that embed line for line in the public T1 family; **15/19** are verified directly
  against the public T1 canonical basis with **0** mismatches over 125 cells (max diff/tol about 4e-6), 10 of them
  t14/t24-dependent. The 4 remaining dotted masters have no public single-word canonical row or reduction row and are
  not counted as verified.

## Labels (verbatim, binding)

Every label of the binding release table is carried verbatim in `labels_verbatim` (sha256 pinned in `verify.py`).
Both graphs carry the same 8 labels:

> archived 500 GeV point only (P_arch)

> bare single Feynman-gauge graph (not a gauge-invariant subset)

> zero orders eps^-4..eps^-2 VERIFIED-ZERO (shipped as 0 +- bound)

> D0945 = D0943 by direct computation

> <= 1e-20 review agreement on eps^-1, eps^0 (all 4 conventions; max 5.29e-23)

> certified AMFlow E-boundaries

> native124 eps^-4 reference cells adjudicated as reference transport noise (supplement Item 1: ADJUDICATED-ZERO-OLD-REF-NOISE)

> T1 bank cross-check by an independently derived canonical-to-native map (supplement Item 2): 15 of 19 embeddable native masters verified, 0 mismatches, 10 of them t14/t24-dependent

## Findings carried

`results.json` `findings_carried` lists them. In short: the producer's pre-registered native124 cross-check failed on 4
eps^-4 reference cells (now adjudicated as reference noise); the producer's opposite-i0 mirror contraction is complete
through eps^-1 only; the first review replaced one prime by the next fresh prime of the required residue class and fixed
two of its own code defects before writing (values unchanged); the old native124 record understates its own error by
about 6 to 7 orders; 4 of 19 embeddable masters stay unverified against the T1 bank; the two forbidden eps^-4 boundary
cells are certified numerically at the noise floor rather than proven analytically zero; and the private records are
not shipped, so this package was written fresh and passes a 0-hit privacy scan.

## Verify

```
python3 -B verify.py
```

Standard library only, no network, writes nothing. It checks the manifest; the 3 pinned input records and the digest
of each value table against the binding release table; the exact 2-graph inventory keyed by (stable_id, cell), with 0
duplicates, 0 withheld and the two gg-two_loop_born-0 graphs of the same names absent; exact D0945 == D0943 in all
4 conventions x 2 signed components x 5 orders; raw <-> exp and mu = m_t <-> mu^2 = 1 GeV^2 transport between all 12
ordered pairs of conventions on both components in 80-digit decimal arithmetic (<= 1e-13 relative at eps^-1 and eps^0;
at the zero orders the transported value stays inside the target's bound, and the eps^-4 bound is the same in all 4
conventions); the zero-order classes (value exactly 0, bound <= 2.5e-30 GeV^-2 and <= 1e-22 |eps^0|); the precision
(uncertainty <= 1e-20 relative, review agreement <= 1e-20 relative and equal to the stated difference); the verbatim
labels; the review summary numbers; no overlap with the other `benchmarks/` packages present (no (stable_id, cell) key
and no stable id of this package in any JSON record of theirs that carries a cell or a key; the two stable ids are
named, without cell or values, only in the top-level topology file `two-loop-massless-a6-bindings.json`); a
sha256-based privacy scan; and this README.

It then runs 26 negative controls in memory (perturbed eps^0, broken D0945 == D0943, flipped second component, bad mu
transport, bad raw <-> exp transport, tampered manifest, duplicate stable_id, withheld decision, altered and dropped
labels, wrong gg-two_loop_born-0 cell, gg-two_loop_born-0 clash graph, wrong zero class, nonzero zero-order value,
oversized bound, inflated uncertainty, review disagreement, altered review summary, simulated overlap, and seven
private-text canaries). Each must make exactly its stated checks fail. Exit status 0 means PASS.

## Inputs (pinned by sha256, not shipped)

- producer record: file `97f2bcf5fcee2e67d54a9be90bf5803891b55aff5a264b78b9865656cea5ff76`, content `9af5d7b319bf931e3a75269d75d47d7a06ad075878630c74e5d9a4d870cf5b2f`
- first independent review (PARTIAL-CONFIRM): file `98ba550f68b5aa3b7fa17348cfd1e11160cc020e07bfc6bcc1a1129518682e7a`, content `e6dc0d50a2d151e26ec0ec28eb30dea411b82c02f3d5f3cb85d2ded21753e2d6`
- binding review supplement (PASS-WITH-FINDINGS): file `422d90c2e655158c5e74d9fcda95b45c76406f02e000e00d66421982de1b6a25`, content `aaac1ab2ee20ef605db137805bf10a487d1016bc07f2ecfdab671d3b8847a46a`

The records, their preregistrations, code, run outputs and logs are not shipped. Only the released values,
uncertainties, bounds, zero classes, decisions and labels of the binding release table are copied; all other text here
is newly written.
