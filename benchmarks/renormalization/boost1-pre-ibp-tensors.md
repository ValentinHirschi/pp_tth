# Direct tensor integration of the 2 TeV external-spin correction

At the gluon-fusion point in Wang et al. Table 2, independent integration of the 164 fitted one-loop graph numerators gives **338.00106 − 336.54215i** for the coefficient of ε in the bare CDR minus HV interference. The native scalar reduction gives **337.99996 − 336.55408i**. The interference is $2\langle M^{(0)}|M^{(1)}\rangle$, summed over spin and colour with $m_t=\mu=1$. The coupling expansion uses $a=\alpha_s^{(5)}/(4\pi)$ with five massless flavours and one massive top. The raw integral carries $e^{\gamma_E\epsilon}$. [Wang et al., Table 2](https://arxiv.org/abs/2402.00431)

| ε power | Direct tensor integration | Native scalar reduction |
|---:|---:|---:|
| −2 | 0 | (1.19 × 10⁻¹⁰) − (4.99 × 10⁻¹³)i |
| −1 | 26.0839079473 − (1.96 × 10⁻¹²)i | 26.0839079467 − (1.69 × 10⁻¹¹)i |
| 0 | −208.2934382292 + 53.8999113942i | −208.2934382291 + 53.8999113941i |
| +1 | 338.00106 − 336.54215i | 337.99996 − 336.55408i |

The direct double pole uses the exact vanishing of the four-spin-dimensional external correction at $\mu_\perp^2=0$. The largest fitted residual discarded by this identity was $1.74\times10^{-8}$ in a Cartesian numerator coefficient.

The input is the shared HEPKit numerator before converting the loop momentum to inverse propagators. Each graph includes its tree denominators, colour weight and joint external spin density. The independent integration uses four-dimensional Cartesian components and $\mu_\perp^2=-k_\perp^2$. Both COLLIER backends supply ordinary Lorentz tensors and the unique metric coefficients for two-, three- and four-point functions. All 81 families produced results in both algorithms. Individual entries agree within 4.66 × 10⁻¹⁴ on the scale $\max(1,|T|)$. Combining the two pole-parameter shifts adds $\pi^2 T_{-2}/12$ to the default COLLIER finite output in the measure used here. [COLLIER conventions and tensor definitions](https://arxiv.org/html/1604.06792) · [Denner and Dittmaier, tensor reduction](https://arxiv.org/abs/hep-ph/0509141)

For $n=D-4=-2\epsilon$, contraction of $b$ powers of $\mu_\perp^2$ supplies $(-1)^b n(n+2)\cdots(n+2b-2)$ times the appropriate metric coefficients. At five points we integrate each such term directly. Its dimension-shift factor is $(-\epsilon)_b=-(b-1)!\epsilon+O(\epsilon^2)$. The finite six- and eight-dimensional integrals include the physical loop-momentum moments after completing the square. The Feynman-parameter contour moves along the negative imaginary gradient of the quadratic denominator. Its imaginary part on each primary sector is a nonpositive weighted sum of squared derivatives.

| Sites per primary sector | Independent digital shifts | Direct ε coefficient | Standard errors of real and imaginary means | Wall time |
|---:|---:|---:|---:|---:|
| 8,192 | 4 | 338.09489 − 336.59140i | 0.09473, 0.08115 | Unmeasured |
| 65,536 | 8 | 338.01145 − 336.57872i | 0.01640, 0.01702 | 54.75 s |
| 262,144 | 12 | 338.00106 − 336.54215i | 0.00793, 0.00890 | 174.51 s |

The wall times cover loading the graph coefficients, both COLLIER calls and numerical integration with one BLAS thread. The standard errors measure variation among shifted nets. Replacing the native positive external-spin coefficient by the finest direct result shifts the real two-loop simple pole by −0.0066 through its coefficient −6. The difference from Wang is approximately −352.50. The two calculations share HEPKit graph generation, the fitted numerator and the external spin density. Their tensor reductions and loop integrals are independent. This measurement covers the one-loop input to the two-loop pole. [Native 2 TeV pole](full-gluon-cdr-boost1.json) · [Independent spin-density check](boost1-open-tree-density.json) · [Closed-flavour comparison](wang-heavy-flavour.md)

The routed particle identifiers give 108 graphs with no closed fermion, six for each of the five light species and 26 with a closed top. The ε coefficient of the 108 graphs is 345.06439 − 335.67582i on the finest net. The quadratic coefficient vanishes at one loop. A separate six-dimensional Born trace with one shared extra gluon polarization multiplies the finite massless triangle plus self energy by $-2T_F/3$. This predicts +0.30725051045 for the real ε coefficient per light flavour. The separate 26-parent massive projection predicts −8.59957382786 − 0.86633559329i for one closed top. The direct tensor result differs from these controls by $7.41\times10^{-13}$ per light flavour and $5.42\times10^{-11}$ for the top in complex magnitude. [Tensor measurements](boost1-pre-ibp-tensors.json) · [Massive projections](wang-closed-heavy-one-loop.json)

## Reproduction

The three measured inclusive refinements, a fourth run with closed-flavour labels, and the 67 rank-zero scalar comparisons can be replayed into the signed report. Assembly from the archived measurements took 0.128 s. Repeating the optional rank-zero check with the two-TeV physical scalar archive took 0.718 s. Its largest difference was $4.72\times10^{-16}$ on the scale $\max(1,|I|)$. The analytic one-light entry uses the complex six-dimensional trace from the tagged run. [Raw integration measurements](boost1-inclusive-tensor-measurements.json.gz) · [Report builder and scalar check](assemble_inclusive_tensors.py)

```sh
report=benchmarks/renormalization
python -B "$report/assemble_inclusive_tensors.py" | cmp - "$report/boost1-pre-ibp-tensors.json"
```

Set `COLLIER_DIR` to an installation with `include/collier.mod` and `libcollier.a`. The archived compressed graph input contains all coefficients needed by the independent integration. The calculation requires NumPy and a Fortran compiler compatible with the COLLIER module.

```sh
gfortran -I"$COLLIER_DIR/include" examples/cdr_hard/direct_tensor.f90 \
    "$COLLIER_DIR/libcollier.a" -o /tmp/ttH-collier-tensors
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --with numpy python -B \
    benchmarks/renormalization/boosted_evanescent_tensors.py \
    benchmarks/renormalization/boost1-pre-ibp-polynomials.jsonl.gz \
    /tmp/ttH-collier-tensors --bits 18 --replicates 12 \
    --flavours benchmarks/renormalization/gg-one-loop-closed-pdgs.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --with numpy --with mpmath python -B \
    benchmarks/renormalization/assemble_inclusive_tensors.py --rank-zero /tmp/ttH-collier-tensors
```

To regenerate the numerator using the five invariants and Higgs mass, run the following commands from the package directory. The `flavours` command independently reads the particle identifiers along each graph's one-loop cycle.

```sh
cargo build --locked --offline --release --example evanescent_cartesian
flock /tmp/pp-tth-symbolica-$UID.lock env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
    target/release/examples/evanescent_cartesian \
    benchmarks/renormalization/boost1-pre-ibp-kinematics.json > /tmp/ttH-boost1-numerators.jsonl
flock /tmp/pp-tth-symbolica-$UID.lock env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
    target/release/examples/evanescent_cartesian flavours > /tmp/ttH-one-loop-closed-pdgs.json
```

A fresh run from the kinematics-only manifest produced identical monomial coefficients for graphs D000, D047 and D099 in all 708 signed complex entries.

The compressed input has SHA-256 `80cf829c54f9d0dae477e0b66e5d4519dc82e5ae2fb63ebd0642bbcb574de2c4`. Decompression gives `56142b4ccdc61e8c4b14b80d1ddfc0e8358dad5b12eb933fd145d9bfa13081e0`. Each graph line lists the shifted denominators, maximum rank, monomial powers, and four signed coefficients in increasing ε order. The first line carries its rational invariants, momenta and axis conventions.
