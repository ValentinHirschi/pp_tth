# Gluon fusion precision upgrade for 26 three-point graphs and seven WP5 box families

At **mu=m_t**, the conservative linear uncertainty of the partial 441-graph
eps^-2 sum falls from 1.7090 to **0.6629 × gate_B**, below the gate.
This archived500 result replaces exactly 33 cell-1 entries, once each.
D0937 and D0939 remain open. The hard function is partial.

Gemini 4 Neon produced the tables. GPT 6.3 Astra independently reviewed them
at 256 bits with findings. These 47 graphs are already public.
**new_graph_count = 0** and coverage stays **2,188/4,482**.
Use (stable_id, cell) together, then event, chart, part and order.
D0433 and D0434 belong to gg-two_loop_born-1 here. WP3 uses distinct
gg-two_loop_born-0 identities. Preserve the five prior releases.

## Which values to use

| Graphs | archived500 | authors1tev |
|---|---|---|
| 25 three-point graphs other than D1085 | release | release |
| D1085 | release-with-label | release |
| 18 boxes outside the D0492 family | release-with-label | release-with-label |
| D0492, D0372, D0863 | release-with-label | metric only, labelled |

For the final row at authors1tev, every long and total column contains only
the status `withheld_pending_higher_precision_longitudinal_reexport`.
Exclude these six parts at every scale and order, including eps^1.
Never impute zero or reconstruct a total. The trio's archived500 maximum
pull over **all orders -4 through 0 is 0.23622×**, with zero exceedances.
Its authors1tev metric maximum is 0.75633×.

All values are full colour only. The review verified the binary64 numerator
exports at 6912e854 and the binary64 Dirac tables as fixed inputs.
Every box carries this qualification. Numerical uncertainties exclude
upstream rounding, shared kinematic errors and export defects. Collinear
residue checks locate longitudinal leakage in the supplied inputs.
Scale transport propagates it into later orders. Resolving the trio requires
a higher precision longitudinal re-export, fresh reduction and assembly,
then renewed collinear, Ward and historical checks.

## Historical comparisons

* Cluster 1 covers archived500 only. Of 832 physical comparisons at orders
  -2 through 0, 0/832 exceed the verified 4e-9 floor and 1/832 exceeds
  internal d_int. D1085 raw unit-scale finite long reaches 1.12× d_int.
  Six metric third-pole structural zeros on D1042, D1057 and D1091 exceed
  unity by at most 1.56e-10 in the producer comparison and none in the
  independent comparison. The active-sector overlap recheck excludes
  unused frozen sectors.
* Cluster 2 has **0/756** physical exceedances on archived500. Only six
  boxes have authors1tev history. Of 216 physical comparisons there,
  **27 exceedances** occur exclusively in the withheld long and total
  parts. The original zero-exceedance criterion failed. Across both events,
  169/1,620 historical comparisons exceed unity. In addition to the 27,
  these comprise 58 nonzero eps^-3 entries (46 total and 12 long),
  72 long eps^-3 structural zeros and 12 eps^-4 zeros. The other 15 boxes
  have no authors1tev historical comparison.

## Reading results.json

Complex pairs are real then imaginary. Each released order includes both
routes, decimal strings for the first, structural flags and absolute bounds.
The pre-floor bound is the maximum of the two route estimates and their
absolute difference. Add 2e-15 times the magnitude and raise structural
zero allowances to at least the residual magnitude. U/M divides the maximum
bound by the maximum complex magnitude over eps^-3 through eps^0.
The separate eps^1 ratio uses the order +1 bound and the inclusive scale.
The eps^-4 coefficient vanishes within the numerical allowance.

The WP5 supported metric/total maximum is **2.0000062540648084e-15**,
slightly above 2e-15. The three-point maximum across parts is 2.00397e-15.
Over the full reviewed box sample, 12 authors1tev long eps^-3 structural
zeros exceed the 1e-11 floor target (1.04e-9 to 3.56e-9), including the
three withheld graphs. Six additional graphs exceed the 1e-14 stretch
target. Nine of the 12 and all six additional cases remain in the tables.
The separate eps^1 maxima are below 2.001e-15 for each group.

## Independent archived500 impact

| Scale | eps^-2 linear / gate_B | quadrature / gate_B | Catani absolute residual / gate_B | tightening | finite linear relative |
|---|---:|---:|---:|---:|---:|
| mu=m_t | 0.6629 | 0.1426 | 0.0008817 | 4.06× | 1.137e-7 |
| mu²=1 | 13.1610 | 3.6296 | 0.0011094 | 3.25× | 7.901e-8 |

Quadrature assumes independent errors. The unit-scale linear uncertainty
remains above the gate. The impact arrays use exponential charts and run
from -4 through 0. Finite ratios exclude separate one-loop gauge uncertainty.

## Reproduce the checks

Run `PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py` here with Python 3.9+
and its standard library. The verifier checks the manifest, frozen roster,
dispositions, bounds, transport, sums and D-dimensional partner relations.
For each of 16 Ward pairs it checks triangle long plus (-1/8)^n_g times
the supplied self-energy over two events, four charts and four orders.
For ghost and gluon partners the common denominator is 8(1-eps).
Metric numerators are -3 and -57+36eps, longitudinal numerators 6-6eps
and -66+42eps. The verifier also runs deliberate corruptions in memory.

With the five prior packages present it checks their fixture hashes and
replays released physical comparisons. Standalone verification uses the
embedded references. The independent 256-bit calculation, pre-withholding
counts and 441-graph aggregation are recorded review results. The verifier
checks impact normalization without rerunning the integral calculation.
