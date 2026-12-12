# WP3 stage 2: soft five-point bubbles (18 graphs, release with label)

Bare single-graph two-loop Born interferences for proton-proton -> t tbar H (gg channel) of the
**light-dressed-gluon-on-top-line** hosts and their colour partners:

- **6 gg n_l^1 hosts** D1032-D1037 in cell gg-two_loop_born-1 (a light-quark bubble on the gluon that joins the two top lines);
- **12 gg n_l^0 partners** in cell gg-two_loop_born-0: the ghost-loop partners D0431-D0436 and the gluon-loop partners D1577-D1582 (one of each per host).

All 18 graphs are released as **release-with-label** (0 release, 0 withheld), after an independent two-route review
(verdict PASS-WITH-FINDINGS). Values are given at **both events** (archived 500 GeV, m_t = 173.3 GeV; authors 1 TeV,
m_t = 175 GeV), in **all 4 charts** (raw|mu=m_t, exp|mu=m_t, raw|mu^2=1GeV^2, exp|mu^2=1GeV^2), for the three colour
components c_AB, c_BA, c_d and the three parts metric + long = total: 18 x 2 x 4 x 3 x 3 = **1,296 cells**.
The **supported release orders are eps^-3..eps^0**.

Every graph is keyed strictly by **(stable_id, cell)**.

## Required release labels

These five labels apply to every value of this package and must travel with it (verbatim, also in results.json):

1. GAUGE-DEPENDENT: bare Born interference of a single Feynman-gauge two-loop graph (not gauge invariant, not a physical observable on its own); HV scheme, g_s = |y_t| = 1, summed over the 16 helicities and the colours, no averaging; light-quark graphs per light flavour
2. SHARED REDUCTION: both routes (central Route 1 = pure-Rust analytic-eps one-loop masters; cross-check Route 2 = pySecDec one-loop masters) use the same exact one-loop (1+eps)-IBP reduction. It is verified independently through the longitudinal part (2,160/2,160 entries agree with direct, unreduced pySecDec values), the released D0431/D0432 [gg-two_loop_born-1] anchors (<= 8.3e-11 S; worst 8.24e-11 S), 48 exact structural IBP identities and 2 finite D = 4 numeric identities (<= 4.4e-13 relative); the metric part of the pentagon hosts has no reduction-free comparison
3. SUPPORTED ORDERS: eps^-3..eps^0 only, at both events (archived 500 GeV, authors 1 TeV) and in all 4 charts; allowance = max(delta1, delta2, |R1 - R2|) with delta = 3 sigma, transported across the charts, <= 7.7e-5 S in all 1,296 cells (release gate 1e-4 S); allowances are estimates, not bounds. eps^1 is NOT supported (132/1,296 mu = m_t cells exceed 1e-4 S, up to 2.9e-3 S) and is shipped only in informational_unsupported_eps1
4. CONTOUR: Im F <= 0 verified at every one of 6.3e9 contour-deformation points of the Route-1 master evaluation (0 violations)
5. IDENTITY: key strictly by (stable_id, cell). D0431-D0436 in this package are the gg-two_loop_born-0 ghost-loop partners; they are NOT the already-released gg-two_loop_born-1 anchors D0431/D0432 (nor the gg-two_loop_born-1 D0433-D0436), which carry the same display names and different stable ids

## D0431-D0436: cross-cell display-name clash

The display names D0431-D0436 exist in **both** gg cells with **different** stable ids. In this package they are the
gg-two_loop_born-0 ghost-loop partners of the hosts D1032-D1037. They are **NOT** the gg-two_loop_born-1 graphs
D0431/D0432 released earlier as anchors (benchmarks/bubble-wp3-d0431-d0432-long-total), nor the gg-two_loop_born-1
graphs D0433-D0436. Never look a value up by display name alone.

| name | this package | the other graph with the same name |
|---|---|---|
| D0431 | `cb62521210c4013f408cfc81d8663dfc` (gg-two_loop_born-0, ghost-loop partner of the host (gg n_l^0)) | `46292b812a3fce8b5a9b3c601f152f4e` (gg-two_loop_born-1, already released in benchmarks/bubble-wp3-d0431-d0432-long-total (anchor of this package's reduction check); NOT a graph of this package) |
| D0432 | `4966ea2df41cc0c1479e37bc041e7e76` (gg-two_loop_born-0, ghost-loop partner of the host (gg n_l^0)) | `f10370996c99ce337ad58cb5a0a86c46` (gg-two_loop_born-1, already released in benchmarks/bubble-wp3-d0431-d0432-long-total (anchor of this package's reduction check); NOT a graph of this package) |
| D0433 | `1cdc257a4fd20845fc38d636b6d3a982` (gg-two_loop_born-0, ghost-loop partner of the host (gg n_l^0)) | `03266133b4601f0182d8057137c04468` (gg-two_loop_born-1, already complete on the dashboard; NOT a graph of this package) |
| D0434 | `3ebbcf67cd502735f4097b9e51a4144a` (gg-two_loop_born-0, ghost-loop partner of the host (gg n_l^0)) | `1242ae208687ecdb488d5ab58e7921ea` (gg-two_loop_born-1, already complete on the dashboard; NOT a graph of this package) |
| D0435 | `af09b1f9e6dbb755dd50d2ffe5bc8d82` (gg-two_loop_born-0, ghost-loop partner of the host (gg n_l^0)) | `34a2df0bd0674c8f9b830a03acd91996` (gg-two_loop_born-1, already complete on the dashboard; NOT a graph of this package) |
| D0436 | `36beeb0b7e1095d5e7ea1864fca2c79a` (gg-two_loop_born-0, ghost-loop partner of the host (gg n_l^0)) | `9c95745f62aa3d4a3d7478a4371fda6b` (gg-two_loop_born-1, already complete on the dashboard; NOT a graph of this package) |

## What is shipped

| file | content |
|---|---|
| results.json | written by verify.py: per graph values_supported[event][chart][component][part][n] = [Re, Im, allowance] for n = -3..0 (GeV^-2), informational_unsupported_eps1, exact colour-zero components, the labels, the clash, every check and negative control |
| identity.json | the 18 (stable_id, cell) pairs, roles and hosts, dashboard snapshot, the D0431-D0436 clash |
| catalogue_entries.json | dashboard source rows and the +18 moves (+6 gg-two_loop_born-1, +12 gg-two_loop_born-0), not_started -> complete (release with label), for the dashboard steward |
| fixtures/two-route.json.gz | every entry of both routes: R1, delta1 (central), R2, delta2 (cross-check) and the review's allowance, n = -3..1 |
| fixtures/longitudinal-reference.json.gz | direct, unreduced pySecDec values of the longitudinal part (reduction-free reference) |
| fixtures/release-table.json | per-graph decision and the review's columns and summary numbers |
| fixtures/provenance.json | sha256 pins of the inputs, derivation of the fixtures, the five labels |
| fixtures/events/*.json | the two phase-space points (copies of the benchmarks/qqbar-bridge-partners fixtures) |
| verify.py | offline verifier, Python standard library only |
| MANIFEST.sha256 | sha256 of every file except results.json and itself |

Quantity: signed Re and Im Laurent coefficients of 2 sum_(hel, colour) B^* M_G (GeV^-2), unaveraged, 16 helicities,
explicit SU(3) colour sum; bare, HV, Feynman gauge, g_s = |y_t| = 1; light-quark graphs per light flavour.
Charts: chart c = exp(l_c eps) x raw|mu^2=1GeV^2 with l = 2 ln(m_t^2/GeV^2) (raw|mu=m_t), 2 gamma_E (exp|mu^2=1GeV^2),
2 ln(m_t^2/GeV^2) + 2 gamma_E (exp|mu=m_t).

## Values and allowances

- **Central value** = Route 1: pure-Rust analytic-eps evaluation of the 23 one-loop masters (D = 6 - 2eps, dressed power
  1+eps or eps), contracted with the exact one-loop (1+eps)-IBP reduction.
- **Cross-check** = Route 2: pySecDec evaluation of the same masters with the same reduction.
- **Allowance** = max(delta1, delta2, |R1 - R2|) in raw|mu^2=1GeV^2 (delta = 3 sigma), transported to the other charts
  with |l_c|^k/k! and never below the chart's direct value. It is an estimate, not a bound.
- S = max over n = -2..1 of |R1(n)| per cell. Release gate: allowance/S <= 1e-4 at eps^-3..eps^0.

Two-route agreement |R1 - R2| <= delta1 + delta2 + 1e-14 S holds in **1,296/1,296 cells at each of eps^-3..eps^0**;
the worst allowance/S is **7.67e-5** (D1035 [gg-two_loop_born-1], authors 1 TeV, raw|mu=m_t, c_BA, total).
432 cells are exact colour zeros (one colour component per graph, event and chart; zero in both routes at every order);
the reduction-free longitudinal reference vanishes at exactly the same places (720 exact zero entries).

**eps^1 is not a supported order.** It agrees between the routes in all 1,296 cells, but 132 cells (all in the mu = m_t
charts) exceed 1e-4 S, up to 2.9e-3 S. It is shipped only as informational_unsupported_eps1 and must not be quoted
as a release value.

| graph | stable_id | cell | bubble | host | worst allowance/S (eps^-3..eps^0) | worst delta1/S | worst delta2/S | eps^1 worst (informational) |
|---|---|---|---|---|---|---|---|---|
| D1032 | `fa4a7007a40e8c954e717b493305bcea` | gg-two_loop_born-1 | light-quark loop | D1032 | 3.18e-05 | 2.18e-05 | 3.17e-05 | 0.00131 |
| D1033 | `b88265e2534b92070f96ca2acd0cb604` | gg-two_loop_born-1 | light-quark loop | D1033 | 1.54e-05 | 1.64e-06 | 1.54e-05 | 0.000733 |
| D1034 | `60075558bf81cddb9f177ca8a109e1d0` | gg-two_loop_born-1 | light-quark loop | D1034 | 6.91e-06 | 1.38e-06 | 6.91e-06 | 0.000271 |
| D1035 | `7943051035ba8b9bc1ca89b408f5dea8` | gg-two_loop_born-1 | light-quark loop | D1035 | 7.67e-05 | 9.19e-06 | 7.61e-05 | 0.00287 |
| D1036 | `24ce18397dcdfc1bc9fac2c41c3be2c0` | gg-two_loop_born-1 | light-quark loop | D1036 | 1.77e-05 | 1.46e-05 | 9.97e-06 | 0.000436 |
| D1037 | `47041b1d07f29f8bcc3565dd96cdaf68` | gg-two_loop_born-1 | light-quark loop | D1037 | 1.60e-05 | 8.09e-06 | 1.34e-05 | 0.000539 |
| D0431 | `cb62521210c4013f408cfc81d8663dfc` | gg-two_loop_born-0 | ghost loop | D1032 | 1.78e-05 | 1.22e-05 | 1.77e-05 | 0.000747 |
| D0432 | `4966ea2df41cc0c1479e37bc041e7e76` | gg-two_loop_born-0 | ghost loop | D1033 | 8.71e-06 | 9.24e-07 | 8.71e-06 | 0.000423 |
| D0433 | `1cdc257a4fd20845fc38d636b6d3a982` | gg-two_loop_born-0 | ghost loop | D1034 | 5.17e-06 | 1.04e-06 | 5.17e-06 | 0.000208 |
| D0434 | `3ebbcf67cd502735f4097b9e51a4144a` | gg-two_loop_born-0 | ghost loop | D1035 | 5.66e-05 | 6.88e-06 | 5.62e-05 | 0.00217 |
| D0435 | `af09b1f9e6dbb755dd50d2ffe5bc8d82` | gg-two_loop_born-0 | ghost loop | D1036 | 1.45e-05 | 1.22e-05 | 8.05e-06 | 0.000361 |
| D0436 | `36beeb0b7e1095d5e7ea1864fca2c79a` | gg-two_loop_born-0 | ghost loop | D1037 | 9.76e-06 | 5.02e-06 | 8.12e-06 | 0.000334 |
| D1577 | `bcbbb15130fff09f2f3a09f92f714b90` | gg-two_loop_born-0 | gluon loop | D1032 | 2.46e-05 | 1.68e-05 | 2.45e-05 | 0.00102 |
| D1578 | `05946c1a0b6d27a1ba25afbe4cadd39a` | gg-two_loop_born-0 | gluon loop | D1033 | 1.24e-05 | 1.32e-06 | 1.24e-05 | 0.000596 |
| D1579 | `d89540d15f92b5251c0314d4396574a6` | gg-two_loop_born-0 | gluon loop | D1034 | 6.12e-06 | 1.23e-06 | 6.12e-06 | 0.000242 |
| D1580 | `78526b4d90b830953baee4c59ff9714e` | gg-two_loop_born-0 | gluon loop | D1035 | 7.05e-05 | 8.50e-06 | 7.00e-05 | 0.00266 |
| D1581 | `82a7f9aee2e9df354966fdd9a82f3c36` | gg-two_loop_born-0 | gluon loop | D1036 | 1.56e-05 | 1.29e-05 | 8.74e-06 | 0.000385 |
| D1582 | `b67fcadf2b6dfb35992405f895fd01be` | gg-two_loop_born-0 | gluon loop | D1037 | 1.25e-05 | 6.35e-06 | 1.04e-05 | 0.000423 |

## Findings of the independent review (public summary)

- The master-level precision targets of the review were not met everywhere (the pentagon masters are known to
  between 2.7e-8 and 1.6e-5 relative at eps^0); the graph-level gate is met in every cell (worst 7.7e-5 S).
- The allowance is dominated by the Route-2 (pySecDec) error; the Route-1 delta is at most 2.2e-5 S.
- The agreement test received a 1e-14 S floating-point floor after the first analysis (24 eps^-3 longitudinal entries that
  are exact zeros in both routes differed by <= 7e-34 S); the first analysis is kept by the review.
- A direct D = 4 evaluation of the soft-divergent IBP targets was not possible; it was replaced by 48 exact structural
  IBP identities and 2 IR-finite numeric identities.
- The negative controls of the review ran on one host (D1033, both events); all 7 were detected.

## Verify

    python3 -B verify.py            # all checks + negative controls; results.json must regenerate byte-identically
    python3 -B verify.py --write    # rewrite results.json

verify.py (standard library only) re-checks, for all 1,296 cells: the (stable_id, cell) identity and the D0431-D0436
clash; the two-route agreement at eps^-3..eps^0; the allowance of every entry (recomputed and transported across the
4 charts); the release gate allowance/S <= 1e-4 (and <= 7.7e-5); metric + long = total for both routes; the chart
transport of both routes; the 432 exact colour-zero cells and the 720 exact zeros of the longitudinal reference; the
agreement with the reduction-free longitudinal reference (2,160/2,160); the eps^1 status; the release table, labels,
catalogue entries, manifest and the privacy rule (sha256 digests only). Negative controls (more than 15) must each
fail loudly. Inputs are pinned by sha256 in fixtures/provenance.json; no raw record or preregistration is shipped.

## Dashboard (for the steward; not applied by this release)

+18 moves not_started -> complete (release with label): +6 in gg-two_loop_born-1, +12 in gg-two_loop_born-0
(catalogue_entries.json). Expected after applying at the snapshot: light-dressed-gluon-on-top-line 48/48 complete,
planar-two-loop-pentagons 36/360, all cells 2,028 / 4,482 complete graphs.
