# Five-invariant outer reductions for native 94 and 158

At generic kinematics, the two compressed objects give rational coefficients for every native word of numerator rank at most two in these sectors. Each block contains **124 of 580 words**. Together they contain **2,031 nonzero word/master coefficients** and **3,961,635 integer monomials**. The gzip sizes are 15,571,929 and 4,491,510 bytes for 94 and 158. The nested 38-word rank-one blocks account for 577 entries and 87,490 monomials. Both ranks include the two previously published T1 corners in each sector. The full fixed-chart result, including the other 456 words per mask, is available at the archived 500 GeV event. [Fixed-chart reduction](../NONPLANAR_SECTOR94_158.md) · [Prior T1 corners](../NONPLANAR_FIVE_LINE_T1.md) · [Object hashes and primes](data/inventory.json)

| Native mask | Published T1 sector | Canonical rows | Rank ≤ 2 entries / terms | Rank ≤ 1 entries / terms |
|---:|---:|---|---:|---:|
| 94 | 122 | 1, 4, 5, 6, 14, 15, 21, 49, 50 | 1,084 / 2,947,092 | 312 / 65,551 |
| 158 | 124 | 2, 3, 4, 7, 8, 16, 51, 52 | 947 / 1,014,543 | 265 / 21,939 |

## Evaluate a new point

From a Git checkout or unpacked Git archive, run the following command at its root. Python 3.11 or later and NumPy suffice for evaluation. The coordinates and ε may be integers or fraction strings. A generic chart must avoid the encoded pole surfaces.

```sh
uv run --no-project --with numpy python -B reduction/five_invariant_94_158/point.py \
  --mask 94 --chart '3/7,41,-23,-6,-5,-14' --eps 7/19 --out /tmp/ttH-94-point.json
```

The command evaluates all 1,084 coefficients, writes the exact rational values and prints the nine rows for a dotted word with a quadratic numerator. For the word `(0,1,1,1,2,0,1,-2,0,0,0)`, the coefficients of rows 1 and 14 are respectively `150911403014143/5366278794240` and `74289488745587/18632912480`. Row 14 multiplies $T1[14]/\sqrt{G_3}$. Use `--mask 158` for the other routing or `--rank 1` for the nested block. The replay compares the entire example output to a separate exact scalar solve. [Point evaluator](point.py) · [Replay](replay.py)

The coordinate order is $(h,s,t_{13},t_{14},t_{23},t_{24})$, with $h=m_H^2/m_t^2$. All invariants are in units of $m_t^2$. Here $s=(p_1+p_2)^2$, $t_{13}=(p_1-p_t)^2$, $t_{14}=(p_1-p_{\bar t})^2$, and $t_{23},t_{24}$ use $p_2$. The five invariants and the separate mass ratio may all vary. At a physical endpoint, supply the T1 values on its physical sheet. The map is

$$
I_w=\sum_r b_{w,r}(\epsilon,h,s,t_{13},t_{14},t_{23},t_{24})\frac{T1[r]}{\mathrm{root}_r}.
$$

The top-pair crossing uses $(v_{12},v_{23},v_{34},v_{45},v_{15},m_t^2,q^2)=(s+t_{13}+t_{23}-2-h, s+t_{14}+t_{24}-2-h, t_{13}-1, s, t_{24}-1, 1, h)$. Only rows 14 and 16 carry roots, respectively $\sqrt{G_3}$ and $\sqrt{G_4}$. All other divisors are one. The integer numerator and explicit factors of each coefficient are stored as

$$
b_{w,r}=\frac{N_{w,r}(\epsilon,h,x)}
 {d_{w,r}\,\prod_f f(x)^{k_f}\,\prod_{a,b}(a+b\epsilon)^{k_{a,b}}},\qquad x=(s,t_{13},t_{14},t_{23},t_{24}).
$$

In each decoded JSON, `entries` contains `[word, row, factor_powers, positive_scale, terms]`. A term contains seven powers in the order `eps,h,s,t13,t14,t23,t24` and a signed integer string. The numerator and scale have gcd one. Unlisted word/row pairs in a covered word have zero coefficient. The Python reader exposes `load(path).at_Q(eps,x,h)`, `.at_mod(eps,x,p,h)` and `.restrict(x,h)`. The last returns numerator and denominator coefficient arrays in ascending ε powers and a separate kinematic denominator for each entry. It therefore gives the entire rational function in ε at a new chart. [Sparse reader](evalobj.py) · [94 object](data/block-r2-hsym-94.json.gz) · [158 object](data/block-r2-hsym-158.json.gz)

## Structure and validation

These are exact representations over $\mathbb Q$ of the reconstructed functions. At the archived 500 GeV chart every retained function agrees **identically in ε** with the previously reconstructed map. Direct scalar Laporta solves also give exact equalities at specified rational $(h,x,\epsilon)$, including paper1 at two ε values, 500 GeV with each mass convention, a random rational point per mask and three additional charts with $h=-19/37,0,1009/2017$. The latter compare all 6,093 entries across the two masks. The claim of equality to the general IBP solution away from the tested charts relies on measured degree bounds, finite-field reconstruction and independent checks. [Exact checks](validate.py) · [Independent checks](independent.py) · [Verified numerical and algebraic record](data/validation.json)

The other external top momentum enters the tensor numerators through contractions. After the analytic inner reduction the outer denominators depend only on $p_1,p_2$ and one retained top momentum. Tensor reduction projects onto the metric and these three momenta, so its inverse Gram matrix uses only their mutual invariants. Factors involving the other top arise polynomially on contracting the tensor indices, including $2p_t\!\cdot p_{\bar t}=h+2-s-t_{13}-t_{14}-t_{23}-t_{24}$. The literal T1 basis insertions, including $\mu_{11}$, and their root radicands depend only on the retained invariants after the top-pair crossing. Thus there can be no denominator in $h$ or the two spectator invariants in this outer reduction. The simultaneous degree, coefficient height, and completeness of the other candidate denominator factors for all 580 words have finite-field evidence. [Symbolic T1 insertions and pole checks](algebra.py) · [Outer and inner reduction](../cluster/sector94_158_map.py)

| Native mask | Rational axes in kinematic denominators | Polynomial spectator axes | Observed maxima of numerator degree in $(\epsilon,h,s,t_{13},t_{14},t_{23},t_{24})$ for 580 words |
|---:|---|---|---|
| 94 | $s,t_{14},t_{24}$ | $t_{13},t_{23}$ | $(9,4,27,4,23,4,36)$ |
| 158 | $s,t_{13},t_{23}$ | $t_{14},t_{24}$ | $(8,4,23,22,4,30,4)$ |

Coordinate-line rational reconstruction and finite-field factorization measure the candidate divisors. Shifted line fits determine unknown factors by matching their poles. Eleven sampled directions per mask then clear every observed entry with a separated denominator $D_{\rm kin}(x)D_\epsilon(\epsilon)$ and measure powers and degrees. This includes two joint $(\epsilon,x)$ directions at fixed $h$, plus independent tests on a separate $h$ line and a simultaneous seven-variable line. One mask-158 coefficient, row 3 of `(0,1,1,2,2,0,-1,1,0,0,0)`, has degree 3 on the seven-variable line and degree 2 at fixed $h$. Every reconstructed integer numerator attains the reported axis and fixed-$h$ total degrees. Literal divisibility tests establish that every explicit denominator factor of every distributed entry is needed. A nonzero numerator at a modular point on its pole surface witnesses nondivisibility over $\mathbb Q$. [Factor discovery](factorfit.py) · [Line data for 94](data/structure-94.json.gz) · [Line data for 158](data/structure-158.json.gz)

The observed whole-sector LCM contains 10 kinematic and 10 regulator factors for 94, and 9 of each for 158. The respective regulator degrees are 15 and 14. For retained invariants $(a,b)=(t_{14},t_{24})$ or $(t_{13},t_{23})$, both masks have $(1-a)(1-b)-s$ to order four and $\lambda=(a+b-2)^2-4s$ to order five in that LCM. The factor labeled `G3=(1-ta)(1-tb)-s` in the data represents the three-vector Gram polynomial up to normalization (with the literal axis names substituted). The basis roots have radicands $\lambda=\mathrm{root}_{14}^2$ or $\mathrm{root}_{16}^2$, as checked symbolically. In the distributed block the maximum $\lambda$ power is one. The data give named polynomials, row support and per-entry exponents for all 5,184 and 4,582 observed coefficients. For the rank-two objects, the support check reads the integer powers of every numerator and denominator. For the remaining entries, the support tables use the line measurements. [Polynomials](factors.py) · [Support classes and exceptions](data/support.json)

In each mask, 416 of 580 words contain the other-top numerator and have some dependence on both $h$ and the spectator invariants. At the individual word/row level, 4 entries in 94 and 6 in 158 have spectator-invariant dependence without $h$. Five and twelve coefficients respectively depend only on ε. Counting both numerator and denominator gives **zero completely constant coefficients in either mask**. Numerator rank counts negative powers in zero-based native slots 0, 5, 6, 7, 8, 9 and 10. Positive propagator powers above one are counted separately as dots. At rank ≤ 2, 96 words per mask have dots, 69 carry the other top in a numerator and 56 have both. The remaining 456 higher-rank words per mask have measured structure and no multivariate numerator object in this release. All 171 numerator-rank-3 words per mask are released separately with their own evaluator and checks. [Reproducible support count](support.py) · [Rank-3 maps](rank3/README.md)

The seven-dimensional grids use inverse Vandermonde interpolation, per-entry degree checks and surplus nodes on ε, $h$ and the three rational axes. The rank-two CRT/Wang lift uses $p=2147483629,2147483587,2147483579$. The maximum integer heights are 34 / 22 bits at rank two, and 16 / 11 bits at rank one. Both holdouts, $2147483549,2147483543$, reproduce every residue. The rank-one lift also fits $2147483563$. The rank-two objects are byte-identical after a fresh lift of the original ten prime-residue files. The clean rank-one replay regenerates its twelve grids, the lift and the nested primitive entries. The optional rank-two command below performs the dense reconstruction. [Prime-array and object hashes](data/inventory.json) · [Interpolation](recon.py) · [CRT and lift](lift.py)

Other tests compare all rank-two entries at 12 fresh points using alternate pivots, 10,155 more scalar alternate-ordering values at a second prime, and 239 entries for 16 selected words per mask under a third ordering discovered at $p=2305843009213693921$. A separate check constructs direct two-loop momentum-space IBPs from the propagators and external Gram matrix, eliminates outside words and checks the resulting 24 and 29 in-block relations at $p=2^{61}-1$. All 53 relations catch a changed coefficient. The evaluator also rejects alterations to a numerator and to kinematic or regulator denominator powers. [Independent controls](independent.py) · [Expected counts](data/independent-reference.json)

## Two physical endpoints

At 500 GeV the restriction uses the archived binary64-derived rational $h=2343056035488559/4503599627370496$. The nominal masses $m_H=125$ GeV and $m_t=1733/10$ GeV instead give $h=1562500/3003289$, the value used at paper1. At $\epsilon=5/37$, changing only $h$ changes 615 and 545 rank-two coefficients, including 120 and 110 in the nested rank-one block. The mass in the final Born measure is separately inherited as binary64 $173.3=3048725841497293/17592186044416$ GeV. Replacing it by $1733/10$ in that measure changes the result by a relative $1/15243629207486464$. [Mass and chart checks](validate.py) · [Signed fold](physical.py)

The 500 GeV kernels $K_r=\sum_w W_w b_{w,r}$ agree exactly with the old map for both Born-first columns. Folding the kernels with either transported T1 bank and the physical principal-sheet roots gives the following bare, unaveraged finite interferences, in GeV$^{-2}$. The convention is $2\,\mathrm{Re}[-i S/((16\pi^2)^2m_t)]$. The $n_l^1$ column is D0937+D0939 per light flavour, and $n_l^0$ is D0496. The second convention multiplies the Laurent series by $\exp(2\gamma_E\epsilon)$ before taking the finite part. [Physical reference values](data/physical-reference.json.gz)

| Block, native mask | $n_l^1$ raw | $n_l^1$ exponential | $n_l^0$ raw | $n_l^0$ exponential |
|---|---:|---:|---:|---:|
| Rank ≤ 1, 94 | −0.001218375880 | −0.001525818255 | +0.2676653695 | +0.2324543674 |
| Rank ≤ 1, 158 | +0.000864398825 | +0.000490536530 | +0.0503533575 | +0.107939653 |
| Rank ≤ 2, 94 | −0.009791525594 | −0.008278812799 | +0.1883904277 | +0.1855077643 |
| Rank ≤ 2, 158 | +0.001013485854 | −0.000006637784 | +0.0665652670 | +0.0633377208 |

The rank-two complex finite projections from boundaries s4 and s0 agree within $4.64\times10^{-23}$, inside their propagated bounds. Every exact block kernel has zero entries requiring weight five through the finite term. Conjugating the stored masters changes the **complex** projected finite parts by 10.36–137.34%, while the relative changes in the **real raw Born interference** span only $6.96\times10^{-14}$ to $2.12\times10^{-10}$. Flipping the labeled root sign changes the complex projection by 10.75–531.44% and the real raw interference by 10.10–624.47%. Each sign and conjugation check has separate references for each flavour, observable and convention. [Independent physical controls](data/physical-controls.json)

At paper1, $s=778/21$ and $h=1562500/3003289$. The two radicands are $50902588/127449$ and $847805281/815409$. The replay folds all 124 raw word integrals per mask through the finite order with **both** boundary solutions. Their order-by-order differences lie within the combined numerical bounds. The four old corner normalizations agree to a maximum scaled difference of $3.01\times10^{-38}$. At this point the deliverable is raw scalar integrals. Signed graph weights for these physical projections are available here only at 500 GeV. [Previous T1 scalar normalizations](../fixtures/two-loop-gg-shared-five-line-T1-physical.json)

The rank-one block sits inside rank two, and both include the old corners. The 500 GeV partial sums already belong to the prior all-word result. **The new amplitude increment is zero.** A new momentum point gives the reusable $b$ immediately. A signed physical result there additionally requires new graph/helicity weights, canonical masters transported to the matching endpoint and sheet with controlled boundaries, and the other sectors demanded by the graphs. A full $pp$ prediction also needs the remaining partonic ingredients and phase-space convolution. [Prior all-word result](../NONPLANAR_SECTOR94_158.md) · [Timings and feasibility](BENCHMARK.md)

## Reproduce the release

These commands use a writable destination. The parallel reconstruction uses POSIX fork. The measured clean runs used Python 3.14.8, NumPy 2.5.5, mpmath 1.3.0 and SymPy 1.14.0. The Git archive supplies both objects, the native scalar pipeline, inputs for reconstructing the fixed-chart maps, literal basis information, and both stored endpoint banks. The default run first reproduces the earlier all-spin fixed-chart release and checks its ten output digests. It then checks the public example over $\mathbb Q$, support, independent controls, the rank-two chart restrictions and the physical folds. The driver writes `receipt.json`, individual JSON checks and per-stage logs under the destination.

```sh
work=$(mktemp -d)
uv run --no-project --with numpy --with mpmath --with sympy python -B \
  reduction/five_invariant_94_158/replay.py "$work" --workers 8
```

To regenerate the factor discovery, all degree records, all twelve rank-one prime grids and their exact lift, use the following command. Omitting `--fixed` also rebuilds the predecessor. Its complete public manifest is verified on either path.

```sh
uv run --no-project --with numpy --with mpmath --with sympy python -B \
  reduction/five_invariant_94_158/replay.py "$work/rebuild" --fixed "$work/fixed" \
  --discover --rebuild-rank 1 --workers 8
```

Use `--rebuild-rank 2` for the much larger five-prime reconstruction per mask. It checks the canonical residue arrays, regenerated object and rational holdouts. Dedicated point benchmarks and an optional fresh integration of the published T1 equations from both boundaries are documented separately. [Measured reconstruction, evaluation and transport](BENCHMARK.md)
