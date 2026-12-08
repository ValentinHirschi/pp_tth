# Complete five-to-four triangle contributions at 500 GeV

The last 366 integrals in sector 149 complete all 2,364 four-line daughters of the five-line triangle reductions in sectors 31, 93 and 157. Summed over all 2,364 daughters, the finite contribution for the two orientations D0937 and D0939 is **$+0.00141339675$ GeV$^{-2}$** in the raw loop measure. Including the direct three- and four-line terms and twelve other five-line integrals gives **$+0.00148708112$ GeV$^{-2}$**. Both results are bare, unaveraged Born interferences per light flavour at 500 GeV with one massive top, unit couplings and $\mu=m_t$. [Isolated five-to-four contribution](fixtures/two-loop-gg-complete-five-to-four-amplitude.json) · [Cumulative amplitude and all helicities](fixtures/two-loop-gg-sector149-dotted-born.json)

| Finite Born interference, GeV$^{-2}$ | Raw loop measure | Including $e^{2\gamma_E\epsilon}$ |
|---|---:|---:|
| 366 previously open sector-149 daughters | $+0.00143278389$ | $+0.00240728528$ |
| All 2,364 induced daughters | $+0.00141339675$ | $+0.00442930087$ |
| All selected terms of the two boxes | $+0.00148708112$ | $+0.00475219944$ |

The first contribution enters the second, and the second enters the third. There are 751 massless daughters, 111 scaleless daughters and 1,502 massive daughters. Of the 394 sector-149 labels, 28 undotted labels already entered the earlier subtotal. In the common three-colour basis each of the 16 helicity singlets multiplies $(-6,-6,1)$. Summing the complex helicity amplitudes against the Born and independently subtracting the direct terms and the twelve five-line terms give the same isolated chain. The largest scaled closure residual is $4.64\times10^{-37}$. The two boundary transports of those twelve terms differ by $2.20\times10^{-31}$ GeV$^{-2}$ in the cumulative raw finite interference. [Amplitude assembly](cluster/assemble_five_to_four_amplitude.py) · [Earlier null-pair contributions](NONPLANAR_INDUCED_NULL_PAIR.md)

The signed orientation difference, pair minus twice D0937, is $+1.0855\times10^{-14}$ GeV$^{-2}$ in the new raw sector-149 contribution. For the cumulative raw subtotal the difference is $-1.7358\times10^{-13}$ GeV$^{-2}$, or $1.17\times10^{-10}$ relative. With the exponential measure the cumulative change is $-2.8344\times10^{-13}$ GeV$^{-2}$. An error common to both fits remains unmeasured. The earlier subtotal through sectors 92 and 156 had a larger relative change, $3.40\times10^{-9}$, because of cancellations. [Measured differences by helicity](fixtures/two-loop-gg-sector149-orientation-sensitivity.json)

For the complete induced chain the finite helicity-11 ordered singlet in native units is $4338.57335+11931.38549i$ in D0937 per $n_l$ and $959880.105-72595.0258i$ in D0496 at $n_l^0$. Only the D0937/D0939 pair has all-helicity coverage here. The complete $n_l^2$ interference has its own ledger. The pair still has 6,540 higher-sector native words outside the selected substitutions. Another 2,213 single-light diagrams lie outside this pair. The cost of projecting the other numerators, reducing the remaining generic sectors and transporting their masters is unmeasured. [Flavour inventory](../TWO_LOOP_LIGHT_FLAVOUR.md) · [Native word coverage](NONPLANAR_LIGHT_BOX_HELICITIES.md)

## Scalar reduction and independent checks

Set $X=s+t_{13}+t_{23}-1$ and $Y=t_{13}$ in units of $m_t^2$. The four denominators are $(l-P)^2$, $(l-p_t)^2-1$, $(k-p_1)^2$ and $(k-l)^2$, with $P=p_1+p_2$ and a common $+i0$. In the Cheng–Wu gauge $\alpha_K+\alpha_C=1$, write $v=t(1-t)$. The native Symanzik polynomials are $U=A+B+v$ and $F=B(U-XA-Yv)$. At the rational mass ratio $h=(125/173.3)^2=1562500/3003289$, six exact probes determine the affine numerator factors in the five invariants. Exact polynomial multiplication gives 34,871 cells in 394 symbolic rows. Each rational-mass specialization has 17,035 nonzero coefficients and 672 scalar kernels. The signed 500 GeV event retains the archived binary64 mass ratio. Its exact-rational-mass counterpart and the distinct fixed-mass paper1 endpoint supply scalar checks. [Symbolic table](fixtures/two-loop-gg-sector149-five-invariant-table.json.gz) · [Construction and point evaluation](cluster/sector149_daughters.py)

Euler integration gives 221 distinct Appell $F_1$ periods for the 672 kernels. Partial fractions and integration by parts reduce the moments of $\Phi=u^{2\epsilon}(1-u)^{-3\epsilon}(1-Yu)^{-\epsilon}$ to $\int\Phi$, $\int u\Phi$ and $\int\Phi/(1-Xu)$. The first two are Gauss functions. The third uses a contour in the upper half-plane for $X>1$, consistent with $F-i0$. A 24-node contour in $\epsilon$ gives the six Laurent orders $\epsilon^{-4}$ through $\epsilon^1$. In all 19 signed columns, 238 of the 366 new weights have a simple pole and 128 are regular. [Euler-period reduction](cluster/sector149_appell.py) · [Scalar Laurent coefficients](fixtures/two-loop-gg-sector149-scalar-points.json.gz)

An independent calculation uses momentum-space tensor contractions for both loops and a different parameter integration for the fractional outer triangle. Across all three endpoints, 7,092 order-by-order comparisons pass. The largest difference scaled separately by $\max(1,|a|,|b|)$ for each coefficient is $1.94\times10^{-29}$. Finite-regulator tests also exchange the final two integrations at $\epsilon=3/11$ and $-2/13$. The 28 earlier undotted words give 84 additional Laurent checks at each point. Two of the dotted scalar words are related by exchanging the massless bubble lines. Both equal canonical T1 row 17 divided by $\epsilon^3(X-Y)$. At both matching endpoints and both T1 boundary transports, all forty comparisons through $\epsilon^1$ pass, with maximum absolute difference $1.43\times10^{-27}$. [Independent tensor calculation](cluster/verify_sector149_daughters.py) · [T1 check](cluster/check_sector149_T1.py) · [Verification receipt](fixtures/two-loop-gg-sector149-daughter-checks.json)

At 500 GeV the first independent contour left numerical residues of order $10^{-32}$ in scalar poles that vanish analytically. These residues failed the check on a spurious fifth-order pole after multiplication by the signed weights. Repeating the independent integral at 78 decimal digits on 24 nodes of radius $10^{-3}$ passed the same check for all 19 columns. All 80 complex helicity coefficients agreed within $1.66\times10^{-37}$ on the coefficient scale. The largest absolute change over the five Born orders was $9.41\times10^{-71}$ GeV$^{-2}$. The finite Born coefficients in both loop measures agreed at the archived 35 significant figures. The independent integral took 269.59 s inside the driver and the subsequent signed contraction took 17.30 s wall time. [Refined scalar and signed checks](fixtures/two-loop-gg-sector149-daughter-checks.json)

## Measured costs

| Local stage | Seconds |
|---|---:|
| Six exact construction probes / symbolic composition | 0.0134 / 0.418 |
| Specialize / independently rebuild and check all rows, rational-mass 500 GeV | 0.200 / 0.337 |
| Specialize / independently rebuild and check all rows, fixed-mass paper1 | 0.0974 / 0.295 |
| Symbolic command including input, validation, compression and startup | 2.425 |
| Point commands at 500 GeV / rational-mass 500 GeV / fixed-mass paper1 | 80.962 / 69.879 / 81.757 |
| Three points running concurrently | 81.764 |
| Signed command on 19 columns, including 91,504 ordinary polynomial divisions | 15.052 |
| Compare against three precomputed independent Laurent tables | 5.145 |
| **End to end, symbolic inputs through signed output and comparisons** | **104.64** |

The point commands include the 125 finite-regulator period checks and all 394 Laurent series. At fixed-mass paper1 the master evaluations took 19.39 s and the period reductions and kernel evaluations took 23.32 s. The local run took 99.31 s through writing the signed and compressed scalar outputs, before comparing the independent tables. Generating those independent reference nodes had taken 69.57 s, 87.30 s and 237.87 s. The timings start from the existing numerator fits, five-to-four weights and earlier T1 transports. Assembling the isolated chain from the signed results took another 0.42 s. The all-helicity orientation-sensitivity check from both stored numerator packets took 46.65 s. [Measured stages and input hashes](fixtures/two-loop-gg-sector149-daughter-checks.json)

UBELIX gratis job 24694098 reproduced the local symbolic, scalar and signed digests. The driver took 189.584 s with three point workers. Slurm recorded 197 s and 338,504 KiB peak batch memory. All 82 staged inputs passed their checksums. Reusing one scalar family made the all-spin and two-flavour projections possible at these costs.

Run from the project root. The first command regenerates the independent references. The second reuses three existing independent reference tables and reproduces the timing boundary in the table.

```sh
uv run --offline --with mpmath python -B reduction/cluster/replay_sector149_daughters.py "$work/fresh" --point-workers 3
uv run --offline --with mpmath python -B reduction/cluster/replay_sector149_daughters.py "$work/replay" --point-workers 3 --independent-directory "$reference_dir"
uv run --offline --with mpmath python -B reduction/cluster/assemble_five_to_four_amplitude.py "$work/replay/signed.json" "$work/chain.json"
uv run --offline --with mpmath python -B reduction/cluster/check_light_box_daughter_fits.py "$work/fit.json" --sector149
uv run --offline --with mpmath python -B reduction/cluster/check_sector149_T1.py "$work/replay/scalars.json.gz" "$work/T1.json" --basis "$ancillary/T1/basis.m"
uv run --offline --with mpmath python -B reduction/cluster/verify_sector149_daughters.py "$work/deep" --stage laurent --point 500_GeV --procs 16 --dps 78 --nodes 24 --radius 1/1000 --M 200 --K 90 --order 24
uv run --offline --with mpmath python -B reduction/cluster/project_sector85_daughters.py "$work/deep/producer-format-500_GeV-A-induced-dps78.json" "$work/deep-signed.json" --sector149
```
