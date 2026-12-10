# Review record

**Reviewer.** Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate.

**Record.** The full record is [`independent-review.json`](independent-review.json), a sanitised copy of the private original (sha256 `2970c3a595fb32e5019687e861d80ed1458103c7d57b307373ff4b489bca1dde`). Only the reviewer's list of file hashes and the private directory names were removed. The review was written 2026-12-10 09:54 UTC. It reviewed the producer handoff with sha256 `81b7af5608512c220998b0e729ddcda60c2f669161e3f43f08c108a4caf15e4d`.

**Verdict: "release after listed fixes".**
- 38 of the 70 two-route graphs can be released now.
- 32 have the leading-order defect of the producer's `products.py` and follow after fix R1 (with R2).
- D462 and D463 are released through ε⁻¹ only.

## Conditions and how this package meets them

| id | condition | here |
|---|---|---|
| R1 | correct the leading order in `src/products.py` (lead = lead(F_X) + lead(M), with lead(M) = −1 for the 8 UV-divergent words and the 2 soft boxes); recompute and republish the 32 graphs | not done here: the 32 graphs are withheld (no value, no uncertainty, no sum) |
| R2 | a producer check that does not share the order window with the values | not done here, for the same 32 graphs; for the 40 graphs released here, `verify.py` `leading_pole_and_exp` is that check, and its mutation `dropped_leading_pole` fails as required |
| R3 | two text corrections: D462/D463 ε⁻¹ has two routes; NinjaRS and TIRust give HV rational terms when the μ² numerator is supplied explicitly, only NinjaRS's automatic R2 is FDH | README, Read this first, item 7 |
| R4 | ε⁰ of D462/D463 only with a second route for the soft-box words at ε² | ε⁰ of D462/D463 withheld; soft-box series stored only through ε¹ |
| R5 | at 1 TeV route B central for the soft boxes, or quote \|A − B\| | route B central at 1 TeV (also for D462/D463 through ε⁻¹); README item 6 says why |

## Disclosures: what the review did not meet or did not check

Everything in the record's `checks_failed_or_unmet_first` and `not_checked`, restated.

### Failed or unmet

1. **Blind values of D076, D159, D302, D477 and D503 (exp measure): FAIL.**
   - Worst relative deviation from the producer: 0.021 (D076), 0.130 (D159), 0.096 (D302), 0.079 (D477), 0.100 (D503).
   - The reviewer's leading order is one below the producer's for each of them.
   - The raw-measure values agree (3.8e-13 to 1.0e-10).
   - The producer's exp values equal the reviewer's series with the leading order removed and then shifted by exp(2γ_E ε), to 4e-13 … 1.5e-10.
   - Cause: `lead = LEAD[X] + (−1 if soft else 0)` assumes non-soft words start at ε⁰; the 8 UV-divergent words start at ε⁻¹.
   - It affects 32 graphs, all withheld here.
   - The producer's two routes share the factor, the order window and the shift, so their agreement could not see it.
2. **Chain criterion r ≤ 1e-12 (D033, D051): FAIL against the reviewer's frozen criterion, by the reviewer's own mistake in setting it.**
   - Agreement 2.86e-12 (D033) and 3.83e-12 (D051), i.e. 2-4e-12.
   - The reviewer's own method moves by up to 9.1e-12 under a change of its fit set, so the method is good to about 9e-12 and the chains are consistent at 1e-11.
   - No sign, factor or colour issue. This package quotes 1e-11 for the chains.
3. **ε⁰ of D241, D462 and D463: NOT TESTED by the reviewer's own route.**
   - The reviewer's box word `tn~H~ntb` did not converge (its ε⁰ differed from the public value by O(1)).
   - It has no second route of its own for ε⁰ of D241 or for the soft-box words at ε².
   - D241, D462 and D463 were tested only at their poles: 5.2e-13, 4.1e-12 and 2.8e-12 against route A.
   - ε⁰ of D241 is released here on the producer's two routes (route A native; route B public deps cube plus ε circle), which agree to 4.8e-8 at 500 GeV and 4.8e-7 at 1 TeV.
4. **Independence for the soft boxes: PARTIAL.** The reviewer's route for the finite parts of the soft-box graphs (D065, D161, D462, D463) uses the public native Bq × T1 graphs. It therefore shares public native data with route A: the same native soft-box quadrature.
   - It agrees with A to about 1e-12, and with B only to 1.8e-5 at 1 TeV.
   - It is not independent evidence for the soft-box finite parts. The attribution of the 1 TeV difference to native quadrature rests on the public COLLIER comparison.
5. **Error estimates before unblinding: UNMET (the reviewer's own mistake).** The criteria asked for an error estimate for D065, D462, D463 and D241 before unblinding. For one of its two routes the reviewer wrote none (it treated it as arithmetic only). The estimates for the other route were written and hashed before unblinding.
6. **Colour census for all 56 graphs: PARTIAL.** Colour was not recomputed graph by graph. It was verified at value level (sign and magnitude, explicit SU(3)) for the 14 sampled graphs only.
7. **Sample coverage: PARTIAL.**
   - Not sampled: T_H with a K² bubble (D080, D082, D181, D183) and T_H × vertex (D284, D285, D487, D488).
   - Their factors and T_H were verified, but no graph value of these was compared by the reviewer.
   - The release steward compared them: the recomputation from the stored series agrees with the producer's table to ≤ 2e-16 at every order (README, steward's check 2).
8. **Libraries: PARTIAL; no library was run.**
   - No cargo build and no library run by the reviewer; the producer's statements were checked by reading source only.
   - NinjaRS has an explicit-μ² tensor numerator, so the producer's "HV not implemented" was incomplete (corrected here, R3).
   - The producer used the libraries only for massless B0/C0 masters, which the reviewer re-derived independently. No released value depends on the disputed statement.
9. **The reviewer's own mistakes during the review** (all fixed before unblinding unless stated):
   - a sign error in its F_NA projection (lower index used as upper), fixed;
   - products stored at the wrong index in its series multiplication, fixed before any comparison;
   - the chain criterion of item 2 (not fixed: recorded);
   - the missing error estimate of item 5 (not fixed: recorded);
   - a Taylor expansion evaluated at the pole, replaced by a Cauchy-circle Laurent extraction;
   - a D = 6 Born test that used D = 4 matrices, fixed;
   - a dtype error with mpmath objects, fixed;
   - a contour-deformation parameter not scaled with GeV² units, fixed;
   - fit assertions for rank-1 numerators and for the T_H numerator vanishing at D = 4, changed;
   - a Higgs-vertex word that did not converge with the gluon corner on a collapsed face, fixed by integrating the gluon parameter last;
   - slow T_H convergence near threshold, fixed with breakpoints and a larger deformation;
   - root-finder errors in a semi-analytic C0, replaced by its own bisection;
   - slow convergence of one T_H orientation, fixed by reordering the propagators.
10. **Stopped or abandoned runs.**
    - No process was killed.
    - One box-word run (`tn~H~ntb`, K = 40) completed but was wrong, and was abandoned and not used.
    - Nine superseded grid outputs were kept.
11. **The producer directory changed during the review.**
    - All 6,008 producer files hashed at the start were unchanged at the end, and so was the handoff.
    - 60 new files appeared after 09:10 UTC: soft-box and box work towards R4. They are outside the review.
    - The release steward used only files on the start-hash list and checked each against it.

### Not checked by the review

- graph values of D080, D082, D181, D183, D284, D285, D487, D488 (not sampled; compared by the steward, see item 7);
- ε⁰ of D241, D462 and D463 by its own route;
- the colour census for the 42 unsampled product graphs;
- the 36 graphs the producer did not reach (the 34 not reached and D462, D463 at ε⁰);
- any library run or build;
- the 60 files the producer added after the start of the review.

## Notes by the release steward

- **Uncertainties.** The 500 GeV soft-box uncertainty is 1.2e-7 instead of the review's 1.1e-7, which rounds the largest measured |A − B| (1.1007e-7, D268) down. D462 and D463 carry 1.3e-7 at 500 GeV, because their measured |A − B| is up to 1.2016e-7 (D463). All other uncertainties are the review's.
- **Leading orders.** The review lists D241, D462 and D463 as tested at "ε⁻³ … ε⁻¹". From the stored coefficients, D241 starts at ε⁻² (Vq1-A starts at ε⁻², the finite box at ε⁰), and D462 and D463 start at ε⁻³. The published series start there (README, steward's check 1).
- **Producer files.** The release steward used 16 producer files and the handoff. Each is on the review's start-hash list with an identical hash. None of the 60 later files was used.
