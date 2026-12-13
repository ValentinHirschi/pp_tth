# Gluon fusion precision upgrade for 19 WP4 families and D0431/D0432

The conservative linear uncertainty of the partial 441-graph **eps^-2**
sum is **below 0.24 × gate_B at both scales**. This archived500 comparison
starts from c446a001 and replaces 21 cell-1 totals once each. The other
38 graphs are cell-0 partners and do not enter this sum.

| Exponential chart | Previous linear | Linear | Quadrature | Absolute Catani residual |
|---|---:|---:|---:|---:|
| exp&#124;mu²=1 | 13.161037 | 0.235934 | 0.084328 | 0.001111 |
| exp&#124;mu=m_t | 0.662876 | 0.235344 | 0.084117 | 0.000883 |

All columns are multiples of gate_B (1.10081550923044e-13 GeV^-2).
Quadrature assumes independent errors. D0937 and D0939 remain open and
are never imputed. The single-pole missing-pair diagnostic in
[impact_441.json](impact_441.json) gives the inferred sum and its negative.
Neither supplies an individual graph. The finite hard function remains partial.

## Scope and labels

Gemini 4 Neon produced the values. GPT 6.3 Astra independently reviewed
them at 256 bits and served as release steward. All 59 graphs are already
public. **new_graph_count = 0** and coverage stays **2,188/4,482**.

* WP4 contributes 19 light-quark hosts in gg-two_loop_born-1 and 38
  ghost and gluon partners in gg-two_loop_born-0, all in full colour.
* D0431 and D0432 are colour-resolved in **gg-two_loop_born-1**.
  Match strictly on (stable_id, cell). The WP3 cell-0 namesakes are
  disjoint. The nl0 partners D0319, D0703, D0320 and D0704 stay
  `not_started`. The full colour sum includes c_AB and c_BA, with
  c_d exactly zero in all 288 entries.

**51 release, 8 release-with-label, 0 withheld.** D0351, D0355, D0383,
D0461, D0467, D0829, D0839 and D0881 carry a separate **authors1tev eps^1**
label. Across these eight graphs 18 longitudinal coefficients in family
X943a7fd494 exceed 1e-14 of the through-finite total chart scale.
The maximum is 3.443052916830194e-14. Including the total's positive
order in that scale gives 8.336147447553684e-15. Keep eps^1 separate
from the supported precision claim. All archived500 entries are released.

**All 59 graphs use fixed binary64 external kinematics** at both events.
This common qualification applies to every disposition. The bounds exclude
upstream kinematic rounding and shared input errors. The two boxes use
224-bit Dirac traces and 256-bit master-coefficient accumulation to avoid
amplification of trace rounding.

## Numerical conventions

| Maximum U/M | WP4 | D0431 and D0432 |
|---|---:|---:|
| Supported through eps^0 | 6.807260068294434e-15 | 2.0000367251143523e-15 |
| Before the floor | 2.735650457214811e-21 | 3.672511435216882e-20 |
| Separate eps^1 | 3.443052916830194e-14 | 2.0000361052070393e-15 |

WP4 supported maxima are 2.0000027356504573e-15 for metric and total,
2.0000009516135033e-15 for nonzero longitudinal parts and
6.807260068294434e-15 for structural longitudinal zeros. All supported
ratios satisfy 1e-14. Several exceed a literal 2e-15.

The pre-floor bound is the maximum of the two route estimates and their
absolute difference. Add 2e-15 times the magnitude and cover at least
the residual magnitude for structural zeros. U and M are the largest bound
and complex magnitude across orders -4 through 0. A structurally vanishing
longitudinal part uses the total's M. For eps^1 divide its bound by the
larger of that normalization and the part's eps^1 magnitude.

There were **0 pulls above 1 × u_old in 7,560 comparisons**, maximum
**0.700787**. WP4 contributes 6,840 at orders -4 through 0 using the
quoted relative bound times the prior part scale, enlarged to the current
total scale for structural longitudinal zeros. The two boxes contribute
720 at orders -3 through +1 excluding c_d, using the Euclidean metric
allowance or the supported longitudinal and total allowance.

## Portable use

[results.json](results.json) contains all 9,360 entries, six orders
(-4 through +1) in each series. Select a composite key in graphs, then
events, archived500 or authors1tev, and charts. WP4 uses raw|mu2=1,
exp|mu2=1, raw|mu=mt and exp|mu=mt. The two boxes use an underscore
instead of the vertical bar and add a colour level. Select metric, long
or total, then orders. Complex pairs are real first. Use value_30d for
decimal sums and u_abs for absolute uncertainties. For assemble_443.py
select archived500 cell-1 totals and use full for the boxes.

[manifest.json](manifest.json) lists the roster, input pins and payload
hashes. [verification_summary.json](verification_summary.json) records
independent findings and the 18 chart labels. The impact file gives
decimal strings from the independent 85-digit assembly.

Run `python3 -B verify.py --negative-control` with Python 3.9+.
The offline checks cover MANIFEST.sha256, table identities, precision,
transport, partner and Ward relations, impact normalization and eight
in-memory perturbations. With the four prior files listed in the manifest
at their repository locations the verifier also checks the c446a001
baseline, Ward sources and historical pulls. Partial prior sets fail.
