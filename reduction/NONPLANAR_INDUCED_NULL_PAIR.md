# Induced tensors in the two null-pair sectors

At the 500 GeV event, 646 additional four-propagator tensor integrals give **$+0.00186263794$ GeV$^{-2}$** in the finite bare Born interference of the opposite light-quark boxes D0937 and D0939, per light flavour. The contributions from the two sectors have opposite signs. Including the previous terms gives **$+5.4297232\times10^{-5}$ GeV$^{-2}$**. The sum uses all 16 physical helicities, the three ordered SU(3) colour components, one massive top, unit couplings, $\mu=m_t$ and the raw $d^Dk/(i\pi^{D/2})$ measure for each loop. [Signed results and the two boundary sums](fixtures/two-loop-gg-induced-null-pair-dotted-born.json)

| Finite $2\operatorname{Re}\sum_h B_h^\dagger G M_h^{(2)}$ per light flavour, GeV$^{-2}$ | Raw loop measure | Including $e^{2\gamma_E\epsilon}$ |
|---|---:|---:|
| Sector 92, 323 new weights | $+0.00415387682$ | $+0.00509551165$ |
| Sector 156, 323 new weights | $-0.00229123887$ | $-0.00308611042$ |
| Increment | $+0.00186263794$ | $+0.00200940123$ |
| Cumulative selected contribution | $+0.000054297232$ | $+0.00234491416$ |

The 357 scalar-integral labels in each sector include 28 with unit denominator powers and seven with no numerator. These sets intersect at the unit scalar corner, giving 34 previous weights per sector. The new calculation evaluates all 714 labels and adds only the 646 repeated-propagator tensors outside those overlaps. Their weights come from the five-to-four reduction. Earlier direct three- and four-line weights enter once in the previous subtotal. All 1,136 integrated massive daughters in this chain share their scalar values across helicities and the two signed flavour projections. The remaining **366 of 1,502** at this stage are in sector 149. Their subsequent integration completes the chain. [Completed five-to-four result](NONPLANAR_SECTOR149_DAUGHTERS.md) [Five-to-four equations](NONPLANAR_FIVE_TO_FOUR.md) · [Fourteen earlier scalars](NONPLANAR_DOTTED_NULL_PAIR.md) · [Previous cumulative result](NONPLANAR_SECTOR85_DAUGHTERS.md)

## Orientation-fit sensitivity

Let $S=M_{937}+M_{939}$ be the two-box sum and $\Delta=M_{939}-M_{937}$. Replacing $2M_{937}$ by the independently fitted pair changes the amplitude by $\Delta$. Both orientations were available separately for all 16 helicities. Their sum reproduces all 631,680 real rational components of the archived numerator, including both regulator orders. The sum and difference now recover either orientation exactly at each of the 9,870 native words. [Exact orientation differences](../benchmarks/two-loop-D0939-minus-D0937-all-helicity-numerator.json.gz) · [Paired numerators](../benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz)

| Change in the finite Born interference from $\Delta$, GeV$^{-2}$ | Raw loop measure | Including $e^{2\gamma_E\epsilon}$ |
|---|---:|---:|
| Previous subtotal through the 14 massive scalar daughters | $-4.88685\times10^{-13}$ | $-3.64302\times10^{-13}$ |
| 110 additional undotted daughters | $-7.85260\times10^{-16}$ | $-5.28764\times10^{-16}$ |
| 366 additional sector-85 daughters | $+2.34752\times10^{-14}$ | $+3.80609\times10^{-14}$ |
| 646 additional sector-92 and sector-156 daughters | $+2.81562\times10^{-13}$ | $+1.90013\times10^{-14}$ |
| Cumulative selected contribution | $-1.84433\times10^{-13}$ | $-3.07768\times10^{-13}$ |

The cumulative changes have relative magnitudes $3.40\times10^{-9}$ and $1.31\times10^{-10}$. Summing the absolute raw shifts of the individual helicities gives $5.99\times10^{-13}$ GeV$^{-2}$ before cancellations. The two fits use the same conventions, so a bias common to them remains unmeasured. The headline is rounded accordingly. The fixture preserves the full arithmetic at both scalar boundaries. [Per-helicity, per-sector and cumulative results](fixtures/two-loop-gg-light-box-orientation-sensitivity.json)

Packing the 32 existing numerator files took 28.39 s wall time. From the packed fits and existing scalar inputs, propagation took 55.50 s wall time, including 11.95 s for projection, reduction and the exact Born check on 2,376 complex weights, and 34.57 s for 19 contractions. The two commands together took 83.89 s. Native fitting and scalar integration precede these timings. The check reconstructs the earlier signed series, repeats the interference as an explicit helicity sum at every Laurent order, and compares the helicity-11 difference with the independently stored D0937 contribution. [Timing receipt](fixtures/two-loop-gg-induced-null-pair-checks.json)

From the project root, replay the signed check with the two tracked fits. The second command rebuilds the difference packet from the individual orientation files produced by the all-helicity numerator replay. [Numerator regeneration](NONPLANAR_LIGHT_BOX_HELICITIES.md)

```sh
uv run --offline --with mpmath python -B reduction/cluster/check_light_box_daughter_fits.py "$work/sensitivity.json"
uv run --offline --with mpmath python -B reduction/cluster/pack_light_box_orientation_fits.py "$native_scalar_directory" "$work/difference.json.gz"
```

## Kinematics and reduction

The null-separated propagators are $(k-l)^2+i0$ and $(k-l+p_2)^2+i0$. The light singleton is $(k-p_1)^2+i0$. The massive singleton is $(l-p_1-p_2+p_{\bar t})^2-1+i0$ in sector 92 and $(l-p_t)^2-1+i0$ in 156. We work in $m_t^2=1$ units. Give the first two propagators parameters $1-t,t$ and the singletons $x,y$. The native Symanzik polynomials are

$$
 U=x+y+xy,\qquad F=y[(1+x)y+x(1-z(t))],\qquad z(t)=(1-t)z_0+t z_1 .
$$

Sector 92 runs from $z_0=t_{24}$ to the on-shell $z_1=1$. Sector 156 runs from $z_0=t_{13}$ to $z_1=s+t_{13}+t_{23}-1$. Its timelike endpoint lies above the cut at both physical invariant sets. Derivatives with respect to auxiliary numerator sources generate the native tensors, including up to five numerator factors and native loop-momentum degree seven. For any resulting monomial $x^r y^s U^\alpha F^\beta$, the substitutions $x=q/(1-q)$ and $y=q u$ separate the $q$ beta integral. The $u$ integral gives a Gauss function of $z(t)$. The remaining polynomial in $t$ integrates by repeated Gauss primitives at the two endpoints. The $z=1$ endpoint uses the meromorphic Gamma quotient. The timelike endpoint uses the upper lip corresponding to the physical $F-i0$. [Native routing](../benchmarks/two-loop-D0496-D0937-family-scalar-requests.json) · [Scalar reduction and endpoint integrals](cluster/induced_null_pair.py)

At $h=m_H^2/m_t^2=1562500/3003289$ the table retains the five symbolic invariants $(s,t_{13},t_{14},t_{23},t_{24})$. Each routing takes six exact evaluations to determine its affine source coefficients. Exact polynomial products give 55,311 cells in sector 92 and 43,454 in 156, with 17 normalized affine factors per routing. There are no further reconstruction probes. At the archive point the respective matrices have 25,971 and 23,304 nonzero coefficients, with 1,322 function labels per sector. At a regular endpoint all integer shifts can be generated from the value of one Gauss function and its first derivative using the differential equation. The on-shell endpoint uses Gamma functions directly. [Five-invariant table](fixtures/two-loop-gg-induced-null-pair-five-invariant-table.json.gz) · [Contiguous Gauss evaluation](cluster/null_pair_contiguous_gauss.py)

## Independent checks and projection

The second calculation uses different loop variables, $x=l-p_1-tp_2$ and $y=l-k-tp_2$. It integrates the massless tensor bubble with lines $y^2$ and $(y-x)^2$, then the remaining fractional two-point tensor integral. At fixed Euler parameter it integrates the null-pair parameter first. The timelike endpoint uses an explicit $1/z$ continuation with $\log(-z)=\log z-i\pi$. This changes the tensor algebra, the order of the last two integrations and the numerical continuation method. The routes share the underlying graph, kinematic conventions and the multiprecision arithmetic library. [Independent momentum-space and Euler calculation](cluster/verify_induced_null_pair.py)

All 714 unexpanded integrals agree in two finite-regulator tests, at $\epsilon=1/7$ at 500 GeV and $\epsilon=-2/13$ at fixed-mass paper1. The worst scaled difference is $6.22\times10^{-83}$. Independent 24- and 29-node regulator contours give 12,852 scalar-order comparisons from $\epsilon^{-4}$ through $\epsilon^1$ across three endpoints, with largest scaled difference $4.81\times10^{-38}$ against the 38-digit output. The two 500 GeV evaluations share their five invariants. In each sector 163 of 357 words serialize identically at both mass choices. At each distinct invariant set 3,052 of the 4,284 scalar-order entries have magnitude greater than $10^{-34}$ in at least one component. The other entries test vanishing or very small poles. [Scalar Laurent coefficients](fixtures/two-loop-gg-induced-null-pair-scalar-points.json.gz) · [Verification and timing receipt](fixtures/two-loop-gg-induced-null-pair-checks.json)

The 16 helicities of the combined light-box pair, their complex Born projection and the two individual H11 singlets use the same higher-sector equations. Contracting the Born projector before or after elimination gives equal rational functions on every new label. The two individual graph columns also reproduce their archived rational weights by cross multiplication. The explicit helicity sum agrees with the assembled complex Born projection within $1.68\times10^{-38}$ scaled. In each sector, 265 of the 323 new weights have a simple pole at $\epsilon=0$ in each individual H11 graph. Their finite terms need the positive-order scalar coefficient. The other 58 have regular weights. [Projection, recombination and weight checks](cluster/project_sector85_daughters.py)

| Flavour and available native singlet | 500 GeV helicity-11 finite increment |
|---|---:|
| $n_l^1$, D0937 + D0939 | $+8013.916025-50618.159547i$ |
| $n_l^1$, D0937 alone | $+4006.958012-25309.079773i$ |
| $n_l^0$, D0496 alone | $+1253826.210691+2439022.105528i$ |

Signed values use the fitted 500 GeV numerator at $h=2343056035488559/4503599627370496$. The same five invariants at exact $h$ and the distinct exact-mass paper1 point have scalar inputs only. The two prior T1 boundaries shift the cumulative finite raw interference by $2.20\times10^{-31}$ GeV$^{-2}$. They test the earlier transported terms. The displayed digits describe the archived numerator inputs, whose common fit uncertainty remains unquantified. The separate $n_l^2$ coefficient is complete at this event. The integrated terms cover selected sectors of two of the 2,215 labelled single-light graphs and a single zero-light graph projection. [Amplitude inventory and coverage by flavour](../TWO_LOOP_LIGHT_FLAVOUR.md)

## Measured cost

| Operation | Wall seconds |
|---|---:|
| Six exact affine probes per routing, sectors 92 / 156 | 0.0113 / 0.0116 |
| Exact symbolic composition, sectors 92 / 156 | 0.436 / 0.376 |
| Fixed-mass table construction, including compression and startup | 2.040 |
| Fixed-mass paper1 specialization, then native coefficient check, both sectors together | 0.676 + 0.410 |
| Fresh scalar-point process, archived 500 GeV / exact-mass 500 GeV / exact-mass paper1 | 13.807 / 14.405 / 14.400 |
| Signed projection process, including 91,504 polynomial divisions and checks | 18.036 |
| Independent finite-regulator and three-point Laurent verification process | 101.651 |
| **End to end from the archived routing, weights, Born projector and previous sum** | **164.513** |
| **Same replay on one UBELIX gratis core, job 24689158** | **323.638 driver, 330 Slurm elapsed** |

The point timings include 100-digit function evaluation, Laurent extraction, reference checks and writing the output. At fixed-mass paper1 the two function evaluations and matrix setup took 3.508 s and 3.855 s. In the signed process, shared reduction and packing took 4.153 s for all 19 columns. The end-to-end time includes all three points, separate verification, serialization and final hashing. The UBELIX run checked the 74 staged inputs and reproduced all three output digests. Slurm recorded a peak batch memory of 332,678 KiB. Upstream numerator fits, five-to-four transfers and prior T1 transports are prerequisites. Reusing the scalar functions closes both sectors for all available projections. A full-amplitude cost still requires measurements of the outstanding higher sectors and graph families. [Input digests and Slurm accounting](fixtures/two-loop-gg-induced-null-pair-checks.json)

~~~sh
work=$(mktemp -d)
uv run --offline --with mpmath python -B reduction/cluster/replay_sector85_daughters.py \
  "$work/replay" --null-pair > "$work/checks.json"
cmp "$work/replay/signed.json" reduction/fixtures/two-loop-gg-induced-null-pair-dotted-born.json
~~~
