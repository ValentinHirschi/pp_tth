# Repeated propagators in native sector 85

At 500 GeV the 366 repeated-propagator integrals in sector 85 add **$-0.000108756232312$ GeV$^{-2}$** to the finite bare Born interference of the light-quark boxes D0937 and D0939 per light flavour. The selected part of this pair now gives **$-0.00180834071285$ GeV$^{-2}$**. Both numbers use the raw $d^Dk/(i\pi^{D/2})$ measure for each loop, one massive top, unit couplings, $\mu=m_t$ and the unaveraged sum over 16 physical helicities and three ordered SU(3) colours. [Signed amplitudes and both boundary sums](fixtures/two-loop-gg-sector85-dotted-born.json)

| $2\operatorname{Re}\sum_h B_h^\dagger G M^{(2)}_h$ per light flavour, GeV$^{-2}$ | $\epsilon^{-4}$ | $\epsilon^{-3}$ | $\epsilon^{-2}$ | $\epsilon^{-1}$ | $\epsilon^0$ |
|---|---:|---:|---:|---:|---:|
| Sector 85 increment | $-0.000008668778$ | $-0.000016774113$ | $-0.000018585603$ | $-0.000178563318$ | $-0.000108756232$ |
| All selected terms | $-0.000003205350$ | $-0.000001960797$ | $-0.000285251640$ | $+0.002022357399$ | $-0.001808340713$ |

Multiplication by $e^{2\gamma_E\epsilon}$ gives a finite increment of $-0.000332222708988$ and a cumulative $+0.000335512928946$ GeV$^{-2}$. The previous sum includes all direct three- and four-line terms, 12 five-line T1 integrals, the current massless sector-31 contribution, and 124 massive integrals with weights induced by the selected higher sectors. Of the 394 sector-85 integrals, 28 had already entered with induced weights. Their Laurent coefficients serve as regression checks. The 366 new contributions all come from the five-to-four reduction. The two T1 boundary choices inherited from the earlier stages shift the cumulative raw finite interference by $2.20\times10^{-31}$ GeV$^{-2}$. This tests those previous stages. [Previous finite sum and its inputs](NONPLANAR_UNDOTTED_DAUGHTERS.md) · [Five-to-four reduction](NONPLANAR_FIVE_TO_FOUR.md)

## Scalar reduction at five free scattering invariants

Write $P=p_1+p_2$, set $m_t^2=1$ and take each physical propagator as $q^2-m^2+i0$. In the order $(A,B,K,C)$ the four denominators are $(l-P)^2$, $(l-P+p_{\bar t})^2-1$, $(k-p_1)^2$ and $(k-l)^2$. Among the 366 repeated-propagator words, 168 have one squared denominator, 132 have one cubed denominator and 66 have two squared denominators. Polynomial numerators have up to five factors and native loop-momentum degree up to seven. [Native routing and scalar-product coordinates](../benchmarks/two-loop-D0496-D0937-family-scalar-requests.json)

Choose Schwinger parameters $\alpha_A=x$, $\alpha_B=y$, $\alpha_K=t$, $\alpha_C=1-t$ and put $v=t(1-t)$. The routed Symanzik polynomials reduce to

$$
U=x+y+v,\qquad F=y\big[y+(1-t_{24})v\big].
$$

Auxiliary sources for the numerator generate derivatives of the polynomial powers before the sources are set to zero. Integrating $x$, substituting $y=vq$, and integrating in $t$ and $1/(1+q)$ gives three beta factors and one Gauss hypergeometric function with argument $t_{24}$. The two physical invariant sets used here have $t_{24}<0$. For the rational mass ratio $h=m_H^2/m_t^2=1562500/3003289$, each native source coefficient is affine in $(s,t_{13},t_{14},t_{23},t_{24})$. Six exact evaluations at the origin and unit displacements determine those coefficients. Algebraic multiplication and differentiation then produce 44,214 entries involving 17 normalized affine factors. This requires zero further reconstruction probes. Specializing at either fixed-mass endpoint leaves 18,986 nonzero coefficients multiplying 647 distinct functions across all 394 integrals. [Fixed-mass symbolic table](fixtures/two-loop-gg-sector85-five-invariant-table.json.gz) · [Schwinger construction](cluster/sector85_daughters.py)

An independent reduction first integrates the massless tensor bubble, then applies a momentum-space integration-by-parts identity along $Y=l-P$ to each homogeneous numerator of degree $r$. With fractional massless line $[-(Y+p_2)^2-i0]^{-\nu}$, the factor $D+r-\nu-3$ multiplies the unpinched integral. The two terms on the other side are pinched tensor sunsets with coefficients $-\nu$ and $+1$. At finite $\epsilon=1/7$ and $-2/13$ the two methods agree on all 394 words within $2.21\times10^{-80}$ scaled. A 29-node, 93-digit regulator contour in the independent implementation checks every coefficient from $\epsilon^{-4}$ through $\epsilon^1$ at three points. The largest of the 7,092 scaled differences is $4.70\times10^{-38}$ against the 38-digit archive. Of the 7,092 comparisons, 1,539 test vanishing coefficients. The two 500 GeV mass choices share their five scattering invariants, and 169 words are independent of the Higgs mass. The two distinct invariant sets account for 3,702 nonzero scalar orders. The two outer denominators have unit power in all 394 words used by the pinch verifier. Independently of this contour comparison, the 28 unit-power integrals agree with the earlier quadrature through the finite order within $1.08\times10^{-20}$ across the three points. [Tensor and pinched-sunset verifier](cluster/verify_sector85_daughters.py) · [Scalar Laurent values](fixtures/two-loop-gg-sector85-scalar-points.json.gz)

## Signed flavour projections and coverage

The physical numerator uses the archived 500 GeV binary64 mass ratio $2343056035488559/4503599627370496$. The same five invariants at exact $h$, and a second fixed-mass event called paper1, have scalar results only. D0937 and D0939 are combined in the common ordered colour basis before reduction. Their 16 helicities, their complex Born projection, and the two individual H11 singlets share the same equations. The rational Born weights agree identically when contracted before or after eliminating the higher sectors. The explicit complex helicity sum agrees with the assembled Born projection within $1.04\times10^{-38}$ relative to the sum of absolute helicity contributions or one. The physical phase $-i/[(16\pi^2)^2m_t]$ and the final real part enter after integration. [Projection, weights and normalization checks](cluster/project_sector85_daughters.py) · [Spin and colour conventions](NONPLANAR_LIGHT_BOX_HELICITIES.md)

| Flavour power and available projection | Native H11 singlet finite increment |
|---|---:|
| $n_l^1$, D0937 + D0939 | $+2376.708442+12698.008675i$ |
| $n_l^1$, D0937 alone | $+1188.354221+6349.004337i$ |
| $n_l^0$, D0496 alone | $-35596.783972-495611.002262i$ |

Both individual H11 projections have 238 weights with a simple regulator pole and 128 regular weights among these 366. The scalar $\epsilon^1$ coefficients enter the finite term for the first group. The separate $n_l^2$ coefficient is complete at this event. At the sector-85 milestone this five-to-four chain covered 490 of its 1,502 massive induced contributions. The subsequent null-pair calculation covers another 323 in sector 92 and 323 in sector 156. The remaining 366 are in sector 149. Other upper sectors, 2,213 further labelled single-light graphs and the remaining zero-light contributions are outside this two-graph projection. The printed digits describe the archived numerator packet. At helicity 11 the orientation fits differ at relative order $2.04\times10^{-11}$ on this finite increment. The scalar tests give no estimate for a common error in those fits. [Subsequent null-pair calculation](NONPLANAR_INDUCED_NULL_PAIR.md) · [Results by flavour and full-family inventory](../TWO_LOOP_LIGHT_FLAVOUR.md)

## Reproduction and measured cost

| Local calculation | Wall seconds |
|---|---:|
| Six affine construction probes, then exact symbolic composition | 0.0118 + 0.448 |
| Specialize at fixed-mass 500 GeV / paper1 | 0.139 / 0.099 |
| Independently regenerate and compare all 18,986 coefficients at each of those points | 0.269 / 0.217 |
| Symbolic build process, including both checks, compression and startup | 1.900 |
| Point calculation at the archived 500 GeV event / exact-mass 500 GeV / exact-mass paper1, each with fresh function evaluations | 13.484 / 13.166 / 10.225 |
| Read and prepare signed inputs, then reduce and pack the 19 projection columns | 3.092 + 4.060 |
| Signed process including all coefficient checks and output | 12.812 |
| Independent tensor reduction, finite-regulator checks and three-point Laurent comparison | 39.548 |
| **End to end from the archived inputs, including all three points and validation** | **91.224** |
| **One UBELIX gratis core, job 24686058** | **153.670 driver, 158 Slurm elapsed** |

The point-process timings include specializing or rebuilding the coefficients, evaluating and expanding the 647 functions, regression checks, and writing the result. The exact-mass paper1 function evaluation itself took 8.105 s. The 91.224 s driver includes final scalar packaging and hashing. The UBELIX run verified 69 input files and reproduced all three logical SHA-256 digests. Generating the original numerators, the parent five-to-four weights and the earlier T1 transports are separate costs. A shared scalar map now serves an entire sector across both graph orientations and spin projections. Integration times for the other families and an end-to-end time for the full amplitude remain unmeasured. [Stage timings, input hashes and Slurm accounting](fixtures/two-loop-gg-sector85-daughter-checks.json)

~~~sh
work=$(mktemp -d)
uv run --offline --with mpmath python -B reduction/cluster/replay_sector85_daughters.py \
  "$work/replay" > "$work/checks.json"
cmp "$work/replay/signed.json" reduction/fixtures/two-loop-gg-sector85-dotted-born.json
~~~

The receipt contains the SHA-256 of the decompressed symbolic and scalar-point tables and of the signed JSON. [Replay driver](cluster/replay_sector85_daughters.py)
