# Wang 2 TeV positive-order hard interference

The native real simple pole in conventional dimensional regularization (CDR) differs from Wang et al. by −352.5036340 at `μ=mt`. All numbers below use the unaveraged interference, unit couplings and top-mass units, with the appropriate power of `a=αs⁽⁵⁾/(4π)` stripped. The physical flavour counts are five light flavours and one decoupled top. All five closed-fermion monomials agree at 2, 5 and 10 TeV within their respective published rounding allowances. At 2 TeV, subtracting them from the inclusive interference gives the real coefficient with no closed fermion loop, −3003.72350793 native versus −2651.21993537 published. The residual in this coefficient is −352.50357256. Its diagram-level origin is open. [Flavour separation and rounding widths](wang-heavy-flavour.md) · [Wang et al., Table 2](https://arxiv.org/html/2402.00431v1#S6.T2)

| 2 TeV observable | Independent evaluation | Native |
| --- | ---: | ---: |
| Universal CDR Born contribution to the simple pole | −809.616454489155 + 1405.935869532469i | −809.616454489154 + 1405.935869532468i |
| Finite colour mixing | −1773.503103844905 + 7884.041318971850i | −1773.503103844939 + 7884.041318972304i |
| Four-dimensional external polarizations (HV), hard interference at ε¹ | +74.886621778422 − 367.321796355500i | +74.886621778366 − 367.321796355474i |

An explicit eight-component Dirac trace in six dimensions evaluates the tree interference with zero, one and two extra gluon polarizations. Interpolation at `D−4=−2ε` gives the complete CDR Born density through ε². The finite mixing uses six signed MadLoop colour bilinears and the published singlet/octet anomalous dimension. The finite-regulator decoupling relation at `μ=mt` gives a simple-pole shift of `−4π²B/3 = −24.18116765`, with `B=1.83754839595825`. After this conversion Wang’s real simple pole is −3977.32381615. The native result is −4329.82745015. [Table conversion and conventions](../oracle/two_loop_gg/cdr_direct_scales.md#reference-discrepancy-at-the-wang-2-tev-point)

The hard interference does not explain the difference. Within printing, the difference lies in the colour coefficients $B$ and $C$. Without a fitted parameter, it matches the change from evaluating the two-loop massive cusp on the unphysical side of its cut. How the published entries arose is not known. See [the colour and branch analysis](../oracle/two_loop_gg/cdr_direct_scales.md#reference-discrepancy-at-the-wang-2-tev-point). The rest of this paragraph and the next one record what the hard input would have to be if the table were correct; they do not indicate an error in it. The Born and finite colour terms enter additively. The coefficient of the remaining one-loop hard interference at ε¹ is −6. The table would therefore require `Re 2⟨B|H¹⟩_CDR[+1] = 232.367376302737`. The native value of 291.117981970023 exceeds it by 58.750605667286, accounting for the full −352.5036340 in the simple pole. The published table constrains the real part. [Trace and inferred hard values](wang-cdr-simple-parts.json) · [Native complex result](full-gluon-cdr-boost1.json)

At this scale the five- and six-flavour couplings satisfy $a_6=a_5(1+a_5 d_1+\cdots)$, with $d_1=(T_F n_h\pi^2/9)\epsilon+O(\epsilon^2)$. The one-loop amplitude carries two powers of $a$ including the Born coupling. Its double pole is $V_1[-2]=-12B$. Thus the real two-loop simple pole acquires $2(T_F n_h\pi^2/9)(-12B)=-4\pi^2B/3$ for one top and $T_F=1/2$. [Wang et al., renormalization conventions](https://arxiv.org/html/2402.00431v1#S2)

The HV comparison uses the authors’ unmodified one-loop tensors, helicity and colour projectors, and UV counterterms. Both calculations use the same physical scalar solution. Its 82 ordinary masters are transformed exactly into the authors’ dotted basis at eight regulator values `ε=±{1,2,3,4}/10000`. The fitted complex HV coefficient differs by `3.37×10⁻¹¹ B`. This check constrains the four-dimensional numerator. The scalar input and CDR extra-polarization interference require separate controls. [Authors’ package](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748) · [Fitted comparison and variation](boost1-ancillary-hv-comparison.json)

The extra-polarization hard coefficient is the sum of the bare term and the ultraviolet counterterm minus the minimal infrared subtraction. At ε¹ the independent trace gives an ultraviolet contribution of −15.71858374129 and an infrared subtraction of $106.05001920435-49.58136807087i$. These agree with the native complex values to $1.52\times10^{-11}$ and $7.25\times10^{-14}$ in absolute units. Holding the shared-scalar HV result fixed, the table would require a real bare extra-polarization contribution of 279.24935747, compared with the native 337.99996314. Within printing, their difference of 58.75060567 equals the cusp-branch shift described there, divided by −6. It matches none of the polarization-averaging conventions tested: $(1-\epsilon)^2$, $(1-\epsilon)$ and a per-loop factor $1+\pi^2\epsilon^2/12$. Each of these would also move the $N^3$ coefficient $A$, which agrees. The same native extra-polarization code agrees with Chen et al. at their points 1 and 2. [Counterterm calculation](wang_evanescent_counterterms.py) · [Independent values at 2, 5 and 10 TeV](wang-evanescent-counterterms.json)

The external Born tensor multiplying this bare loop also admits a componentwise check. Explicit products of the eight ordered tree diagrams reproduce 98,496 open Lorentz, spin and colour components of its extra-polarization density at integer spin dimensions 5 through 8. The maximum difference in each dimension is $1.02\times10^{-15}$ times that dimension’s largest component. The two calculations share the Clifford basis and the colour metric. This tests the external tensor for any attached loop amplitude. The loop numerator, its reduction and the scalar integrals enter separately. [Component counts and reproduction](boost1-open-tree-density.json)

Replacing all 91 required positive-order scalar coefficients by independent integrations changes the real CDR hard value from 291.11798197 to 291.11779503. The summed absolute change between integration grids is 0.00306. The numerator, coefficients through ε⁰ and counterterms are shared. [Integral coverage, signed changes and quadrature commands](boost1-independent-positive.md)

Reflecting the physical four-momenta reverses the signed four-volume from $+807.90298570$ to $-807.90298570$ in top-mass units. Both orientations use the same 82 scalar masters. All 34 signed comparisons agree within $7.86\times10^{-10}$ after division by the largest of 1, the Born value and the two magnitudes. The 102 lower-loop controls for each orientation also agree after reversing all four helicity labels. The real simple pole changes from −4329.8274501542 to −4329.8274501369. Both orientations give the same discrepancy with the published −3977.3238161505 to the precision relevant here. The reflected assembly took 153.26 s after acquiring the shared worker. [Orientation check and signed results](wang-boost1-parity.json) · [Reflected native output](full-gluon-cdr-boost1-mirrored.json)

From the crate directory, replay the independent comparisons with

```sh
python -B tests/check_cdr_reflection.py
uv run --offline --with numpy python -B benchmarks/renormalization/wang_cdr_simple_parts.py
uv run --offline --with numpy python -B benchmarks/renormalization/wang_evanescent_counterterms.py
uv run --offline --with mpmath python -B tests/check_buccioni_transported.py \
    benchmarks/renormalization/boost1-ancillary-hv-samples.json \
    benchmarks/renormalization/full-gluon-cdr-boost1.json \
    benchmarks/oracle/two_loop_gg/boosted_gg_one_loop.csv
```

With one BLAS thread the three commands took 0.25 s, 0.45 s and 0.14 s respectively on the benchmark host. The helicity comparison starts from the saved eight regulator samples. Generating the samples and transporting the scalar integrals are separate costs.

To regenerate the eight samples, set `TTH_PUBLIC_DIRECTORY` to the directory containing the authors’ `TTH.wl` and `input_files`. Set `TTH_SCALAR_DEFINITIONS` to their `one_loop_amflow` directory containing `calc.wl`. The kernel uses the locally configured Wolfram license.

```sh
export TTH_DOTTED_SAMPLES="$PWD/checks/wang-dotted-samples.json"
export TTH_COMPLEX_OUTPUT="$PWD/checks/wang-helicity-samples.json"
cargo build --release --offline --locked --example cdr_hard
flock /tmp/pp-tth-symbolica-$UID.lock env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
    target/release/examples/cdr_hard benchmarks/transport/one-loop-boost1-solution.json \
    dotted-samples "$TTH_SCALAR_DEFINITIONS" > "$TTH_DOTTED_SAMPLES"
WolframKernel -script benchmarks/renormalization/buccioni-transported.wls
```

To regenerate the reflected assembly, use the same scalar solution, the mirrored event orientation and a single worker. The executable writes the complete signed result and returns status 1 for its failed absolute table comparison. The orientation comparison in the command above uses the two saved reports.

```sh
cargo build --release --offline --locked --example cdr_hard
flock "/tmp/pp-tth-symbolica-$UID.lock" env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
    target/release/examples/cdr_hard benchmarks/transport/one-loop-boost1-solution.json \
    transported-mirror boost1 > checks/wang-boost1-mirrored.json
```
