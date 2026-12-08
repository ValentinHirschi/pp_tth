# Pure-QCD colour components of the gluon-fusion poles

The coefficient multiplying $(N^2-1)/N^3$ in the real two-loop simple pole agrees with all four Chen benchmarks and all three boosted Wang benchmarks within the reported rounding. The three Wang differences are $+2.29\times10^{-7}$, $-2.91\times10^{-8}$ and $-4.96\times10^{-8}$ at 2, 5 and 10 TeV. This colour component contributes to the term with zero closed fermion loops. Its agreement places the outstanding Wang discrepancy in the combination of the other three pure-QCD simple-pole components. [Signed coefficients and uncertainties](pure-gluon-colour-poles.json) · [Chen et al., Tables 1–4](https://arxiv.org/abs/2202.02913) · [Wang et al., Tables 2, 4 and 6](https://arxiv.org/abs/2402.00431)

| Point | Calculated real double pole $D_{-2}$ | Calculated real simple pole $D_{-1}$ | Published real simple pole | Printing half-width |
|---|---:|---:|---:|---:|
| Chen 1 | 143.6321997 | −578.485719915 | −578.4857199 | 5 × 10⁻⁸ |
| Chen 2 | 0.5371278923 | −1.48091340961 | −1.480913410 | 5 × 10⁻¹⁰ |
| Chen 3 | −2.044016704 | −83.9092753187 | −83.90927532 | 5 × 10⁻⁹ |
| Chen 4 | 561.6811569 | −281.606479867 | −281.6064799 | 5 × 10⁻⁸ |
| Wang, 2 TeV | 0.3515345440 | −11.4143816492 | −11.4143818780 | 2.993 × 10⁻⁶ |
| Wang, 5 TeV | −0.3789552319 | 0.4873217267 | 0.4873217558 | 2.993 × 10⁻⁸ |
| Wang, 10 TeV | −0.2266391036 | 1.2225990018 | 1.2225990514 | 2.993 × 10⁻⁷ |

The full pure-QCD projection is $(N^2-1)(N^3 A+NB+C/N+D/N^3)$ with $T_F=1/2$. We sum the two incoming and two outgoing spin indices and all colour indices without initial-state averaging. The expansion strips $a^2$, with $a=\alpha_s^{(5)}/(4\pi)$ and $\mu=m_t$. The external gluons carry $D-2$ CDR polarizations and the massive top has two normalized spin states. The reported phases are the signs of $2\langle M^{(0)}|M^{(2)}\rangle$ in the physical crossed channel. The primary tables constrain its real part. The Wang conversion multiplies each unaveraged real component by $2(0.173)^2$. The decoupling shift at this scale belongs to the term with one closed top.

For the ordered Born colours $T^aT^b$ and $T^bT^a$, write $\rho_r$ for the coefficient of $\epsilon^r$ of the doubled spin-summed Born density and $b_r=-\sum_{ij}(\rho_r)_{ij}/4$. This is the $1/N$ term in the ordered Born metric after factoring $N^2-1$. An eight-diagram six-dimensional Dirac trace computes $b_0$ and $b_1$. Define

$$
\beta=\operatorname{acosh}\!\left(\frac{s_{t\bar t}-2m_t^2}{2m_t^2}\right)-i\pi,
\qquad u=2(1-\beta\coth\beta).
$$

The one-loop soft anomalous dimension acting on the abelian Born sum has coefficient $u/N$. Its square supplies the maximally suppressed two-loop double pole. At single-pole order only the same square acting on $b_1$ and the single soft insertion acting on the one-loop finite interference reach $1/N^3$. With $h_0$ denoting the $N^{-2}$ coefficient of the finite one-loop interference divided by $N^2-1$, this gives

$$
D_{-4}=D_{-3}=0,\qquad D_{-2}=\frac{u^2 b_0}{8},\qquad
D_{-1}=\frac{u^2 b_1}{8}+\frac{u h_0}{2}.
$$

The table lists the stripped coefficient $D$. Its contribution to the SU(3) colour sum is $8D/27$. The positive-order one-loop hard interference couples to $-2N$ and first enters the $C/N$ term. The $D$ check therefore uses only the finite one-loop amplitude and the Born density. For the upper poles of $A,B,C,D$ we also evaluate the full one-loop colour matrix and $Z_2B+Z_1H_1$ with the pure-QCD anomalous dimension. All 63 nonzero upper-pole entries lie within their individual printing half-widths, with a maximum fraction of 0.989. The 21 exact zeros have computed magnitudes below $10^{-74}$. These comparisons cover the upper three Laurent orders and the simple pole of $D$. [Massive-parton infrared factorization](https://arxiv.org/abs/0904.1021) · [Process-specific singlet/octet matrices](https://arxiv.org/abs/2202.02913)

The one-loop input uses the public Buccioni helicity form factors and the same 82 scalar functions used by the native amplitude. The five powers $N^{2,1,0,-1,-2}$ are fixed from $N=2,3,4,5,6$. The $N=7,8$ values check this interpolation independently. The even powers select the closed-fermion-free finite amplitude, whose external spin sum is identical in HV and CDR. At $N=3$ the signed finite interference agrees with the independently generated MadLoop result at all seven points to $1.62\times10^{-11}$ times the Born. The full signed one-loop single pole agrees with the generic-colour soft matrix to $2.48\times10^{-13}$ times the Born. [Buccioni et al. one-loop calculation](https://arxiv.org/abs/2312.10015) · [Sampled colour contractions](pure-gluon-colour-samples.json)

## Reproduction

The archived seven-colour contractions include eight regulator samples per colour and hashes of the authors’ package and dotted-scalar input. The following command reconstructs the signed poles from these lower-loop samples and compares with the primary tables.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B \
    benchmarks/renormalization/maximally_subleading_colour.py \
    benchmarks/renormalization/pure-gluon-colour-samples.json
```

NumPy and mpmath are required. To recreate one full set of colour contractions, prepare the dotted input for the relevant archived scalar solution with the documented `cdr_hard … dotted-samples` command. Set `TTH_DOTTED_SAMPLES` to that input, `TTH_COMPLEX_OUTPUT` to a fresh output path, and `TTH_PUBLIC_DIRECTORY` to the directory containing the authors’ `TTH.wl`. Then run `WolframKernel -script benchmarks/renormalization/buccioni-general-colour.wls`. The four Chen colour contractions took 76–85 seconds each after one package initialization. [Scalar preparation and data conventions](wang-positive-order.md) · [Immutable physical scalar solutions](../transport/six-invariant-master-solutions.tar.gz)
