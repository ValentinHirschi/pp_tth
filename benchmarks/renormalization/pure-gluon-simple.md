# Colour components of the gluon-fusion simple pole with zero closed quarks

At 2 TeV the difference in the real simple pole occurs in the coefficients of $N$ and $1/N$ inside the overall factor $N^2-1$. For $N=3$ their contributions to the difference are $-269.25173$ and $-83.25237$. The $N^3$ and $1/N^3$ components agree with Wang Table 2 within its printing precision. These measurements resolve the discrepancy in the comparison between the two calculations. The available results leave its cause open. [Wang et al., Eq. 24 and Table 2](https://arxiv.org/html/2402.00431v1) · [All-flavour comparison](wang-high-energy-cdr.md)

| Pure colour | Native two-loop $\epsilon^{-1}$ coefficient, 2 TeV | Wang real | Printed half-width | Real difference |
|---|---:|---:|---:|---:|
| $A$ | $-30.0698973182+56.1878494456i$ | −30.0698997462 | $2.993\times10^{-6}$ | $+2.428\times10^{-6}$ |
| $B$ | $148.2679705222-4.6526131502i$ | 159.4867925020 | $2.993\times10^{-5}$ | −11.2188219798 |
| $C$ | $-23.8781027689+70.4856422070i$ | 7.3415358136 | $2.993\times10^{-6}$ | −31.2196385825 |
| $D$ | $-11.4143816492-12.0117439072i$ | −11.4143818780 | $2.993\times10^{-6}$ | $+2.288\times10^{-7}$ |

All entries are the signed unaveraged CDR interference $2\langle M^{(0)}|M^{(2)}\rangle$, with $[\alpha_s^{(5)}/(4\pi)]^2$ stripped and $m_t=\mu=1$. Wick contractions contain no closed light or top loop. The external top lines and their mass remain in the calculation. Here $2\langle M^{(0)}|M^{(2)}\rangle=(N^2-1)[N^3 A+N B+C/N+D/N^3]$. The table tests the real parts. The imaginary parts are numerical predictions. Terms proportional to $n_l$, $n_l^2$, $n_h$, $n_l n_h$ or $n_h^2$ have separate controls. The light-independent term at fixed $n_h=1$ includes the latter heavy contributions. [Flavour-resolved comparison](wang-all-energy-flavour-poles.json)

The two-loop result uses the massive infrared anomalous dimension in the singlet and two octet channels. There are four terms before inserting the positive-order hard coefficient. They are $\Gamma_1 B_0/4$, the double-pole operator on the coefficient of $\epsilon$ in the doubled Born density, the triple-pole operator on its $\epsilon^2$ coefficient, and $\Gamma_0 H^{(1)}_0/2$. All are contracted against the appropriate colour metric. The remaining term is $-2N H^{(1)}_{+1}$. The three powers $N^2,1,N^{-2}$ in $H^{(1)}_{+1}/(N^2-1)$ therefore affect $A,B,C$, respectively. [Chen et al., infrared subtraction and colour matrices](https://arxiv.org/abs/2202.02913) · [Independent finite colour bilinears](../oracle/two_loop_gg/gg_one_loop_colour_bilinears.csv)

The 108 one-loop graphs with zero closed quarks fall into three groups. There are 52 with a pure adjoint ordered coefficient, 22 with a single gluon exchanged between open-line vertices and no coloured insertion between the vertices, and 34 with such an exchanged gluon enclosing at least one colour insertion. In the second group the ordered colour factor scales as $C_F=(N^2-1)/(2N)$. In the third it scales as $-1/(2N)$. The colour-singlet loop tensor has degree zero. The ordered tree–loop colour metric after factoring $N^2-1$ has entries $N\delta_{ij}/4-1/(4N)$ for the two ordered tensors, and $1/2$ for the singlet. The native calculation uses these weights for both the physical four-dimensional spin sum and the joint extra-polarization density. It applies the on-shell mass, Yukawa and field counterterms at fixed external spinors and subtracts the minimal infrared poles before extracting $H^{(1)}_{+1}$. The 108-graph projection from precomputed scalar values took 222.79 s at 2 TeV. [Pure colour projection](../../src/two_loop_ir/full_gluon/colour.rs) · [Colour-space assembly](pure_gluon_simple.py)

An independent open-line projection selects 48 abelian graphs. It measures the $N^{-2}$ hard coefficient using a sum of the two ordered amplitudes on both sides of the interference. Of those graphs 18, 20 and 10 enclose zero, one and two external beams. At 2 TeV the resulting complex $C$ agrees with the 108-graph calculation within $2.2\times10^{-9}$. At Chen point 1 this projection gives $C=-497.535051690368+600.575478535534i$, which reproduces the printed real value $-497.5350517\pm5\times10^{-8}$. Its positive-order physical-helicity sum agrees with the published Buccioni form factors within $1.30\times10^{-13}$ times the Born. [Abelian graph and spin projection](../../src/two_loop_ir/full_gluon/abelian.rs) · [Physical one-loop form factors](https://arxiv.org/abs/2312.10015)

The angular comparison opens the two tree and nine loop colour primitives of the published form-factor calculation. It retains the complex interference and reverses both ordered pairs to express the paper's generators with the top index first. At 2 TeV all six signed SU(3) finite Born–loop bilinears agree with MadLoop within $3.03\times10^{-12}$ times the Born. The three native physical $H^{(1)}_{+1}$ colour coefficients agree with the published tensors within $2.72\times10^{-12}$ in absolute units. These angular calculations share the native scalar source. Recombining the three independent pure hard coefficients at $N=3$ and adding the five light and one top contributions reproduces the complete physical HV and CDR positive hard sums within $4.3\times10^{-13}$ and $2.6\times10^{-9}$ respectively. [Unweighted complex form-factor contraction](buccioni-primitive-colours.wls) · [SU(3) and regulator conventions](wang-positive-order.md)

At held-out Chen point 1, the full 108-graph method reproduces all four printed simple poles within their rounding intervals. The same colour polynomials also reproduce the calculated complex projections at unused $N=6,7,8$. The same 108-graph projection took 222.99 s at Chen 1. The separate 48-graph projections took 54.20 s at 2 TeV and 56.80 s at Chen 1. Scalar transport, the queue for a worker and the published angular calculation are separate costs. The independent two-event Python assembly took 5.06 s in the review replay. [Chen et al., real pole tables](https://arxiv.org/abs/2202.02913) · [Signed poles and individual terms](pure-gluon-simple-poles.json)

| Pure colour | Native two-loop $\epsilon^{-1}$ coefficient, Chen 1 | Native minus printed real | Printed half-width |
|---|---:|---:|---:|
| $A$ | $559.8062597617+93.1834234730i$ | $-3.83\times10^{-8}$ | $5\times10^{-8}$ |
| $B$ | $3901.3323688865-1350.8964518992i$ | $-1.13\times10^{-7}$ | $5\times10^{-7}$ |
| $C$ | $-497.5350516892+600.5754785347i$ | $+1.08\times10^{-8}$ | $5\times10^{-8}$ |
| $D$ | $-578.4857199148+520.7865089950i$ | $-1.48\times10^{-8}$ | $5\times10^{-8}$ |

For $A,B,C$, the scalar-error bounds from the positive hard input at 2 TeV are $1.55\times10^{-7}$, $6.25\times10^{-7}$ and $1.55\times10^{-10}$. At Chen 1 they are $6.33\times10^{-4}$, $1.91\times10^{-3}$ and $3.10\times10^{-7}$. These conservative sums allow correlations among the physical and extra-polarization projections. The original 2 TeV run stored the per-colour scalar bounds. A fresh 108-graph run from the hashed scalar member reproduced every original numerical field in 223.78 s. Its positive CDR hard coefficients in the three colour powers have projection roundoff estimates of $(1.60,4.32,1.37)\times10^{-15}$ and fitted-numerator sensitivities of $(1.22,7.49,3.30)\times10^{-12}$. The raw Chen projection and the separate 164-graph calculation also retain their diagnostics. The scalar bounds apply to the positive hard input. The finite colour-mixing term has a separate angular check. Across $N=2,\ldots,8$, the maximum absolute CDR–HV difference in the finite hard term is $1.91\times10^{-10}$ at Chen 1 and $2.93\times10^{-10}$ at 2 TeV. [Raw projections, graph lists and measured scalar errors](pure-gluon-simple-inputs.json) · [2 TeV inclusive diagnostics](full-gluon-cdr-boost1.json)

## Reproduction

The saved input contains both events, two ordered Born colours by nine angular loop primitives at eight dimensional regulators, the native three-colour projections and the auxiliary 48-graph calculation. The comparison uses Python, NumPy and mpmath. It checks the archived scalar member hashes and the held-out finite colour tensors before comparing with the published poles.

```sh
report=benchmarks/renormalization
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --with numpy --with mpmath python -B "$report/pure_gluon_simple.py" \
    "$report/pure-gluon-simple-inputs.json"
```

The following commands regenerate the native raw projections at the 2 TeV point. For Chen 1 use `event=chen1` and `sign=negative`. The pure colour projection needs all 82 ordered physical scalar series. The real path and Feynman branch of these series have been checked separately. [Scalar input archive](../transport/six-invariant-master-solutions.tar.gz) · [Reproducible Rust projection](../../examples/abelian_gluon_hard.rs)

```sh
event=boost1
sign=positive
run_dir=$(mktemp -d)
tar -xOzf benchmarks/transport/six-invariant-master-solutions.tar.gz "$event-gg.json" > "$run_dir/input.json"
cargo build --locked --offline --release --example abelian_gluon_hard
flock "/tmp/pp-tth-symbolica-$UID.lock" env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
    target/release/examples/abelian_gluon_hard "$run_dir/input.json" "$sign" all-colours > "$run_dir/pure.json"
flock "/tmp/pp-tth-symbolica-$UID.lock" env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
    target/release/examples/abelian_gluon_hard "$run_dir/input.json" "$sign" > "$run_dir/abelian.json"
```

To regenerate the angular samples, prepare the event's eight dotted integral lists with the documented `cdr_hard … dotted-samples` command. Set `TTH_DOTTED_SAMPLES` to that file, `TTH_COMPLEX_OUTPUT` to a fresh path and `TTH_PUBLIC_DIRECTORY` to the authors' package directory. Run `WolframKernel -script benchmarks/renormalization/buccioni-primitive-colours.wls`. An independent 2 TeV replay produced a byte-identical angular fixture with SHA-256 `74105ea88633f56ad7a93a480b97132a366cbc10f1d4b3bd4caf0f6216fdcccc`. [Source library](https://github.com/Philipp-Alexander-Kreer/TTH) · [Dotted scalar preparation](wang-positive-order.md)
