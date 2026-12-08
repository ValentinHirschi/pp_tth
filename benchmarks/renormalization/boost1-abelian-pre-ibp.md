# Direct tensor check of the 2 TeV abelian colour contribution

The 48 open-line graphs determine the coefficient of $(N^2-1)/N^2$ in the pure one-loop $gg\to t\bar t H$ interference. This coefficient enters the two-loop simple pole $C$ through the term $-2H^{(1)}_{+1}$. We integrated the extra-polarization part of the 48 bare graph numerators independently of the scalar reduction, using the positive-orientation 2 TeV point in Wang Table 2. The interference is the unaveraged, signed $2\langle M^{(0)}|M^{(1)}\rangle$, evaluated in top-mass units at $\mu=m_t$. We use the five-flavour decoupled-top coupling and remove $\alpha_s^{(5)}/(4\pi)$. All 48 graphs have zero closed fermion loops. Their coefficients of $n_l$ and $n_l^2$ vanish. [Wang et al., Table 2](https://arxiv.org/html/2402.00431v1) · [Four-colour pole comparison and hard subtraction](pure-gluon-simple.md)

The bare input is $E=2\langle M^{(0)}|M^{(1)}_{\mathrm{bare}}\rangle_{\mathrm{CDR-HV}}$. The native scalar reduction gives $E_0=-2.0267475700+1.0934563215i$ and $E_{+1}=-0.0780782609-6.3692284623i$. Direct COLLIER evaluation of the finite coefficient gives $-2.0267475699+1.0934563216i$. For the positive power, both COLLIER backends supply the ordinary tensor integrals. Six pentagon families also require finite six- and eight-dimensional moments evaluated with deformed Feynman parameters and independently shifted Sobol nets. The 36 tensor families comprise six bubbles, twelve triangles, twelve boxes and six pentagons. Every family produced results with both backends. The largest backend difference was $4.66\times10^{-14}$ on the scale $\max(1,|T|)$. [Open-line graph polynomials](boost1-abelian-pre-ibp-polynomials.jsonl.gz) · [Tensor and contour conventions](boost1-pre-ibp-tensors.md)

Holding the measured physical $H^{(1)}_{+1}$, on-shell counterterm, minimal soft subtraction and finite colour mixing fixed, Wang's printed $C=7.3415358136\pm0.0000029929$ would require $\operatorname{Re}E_{+1}=-15.6878975512$. The independent tensor measurement directly tests this input to the pole. It shares the HEPKit graph rules, open-line colour factors and joint external-spin density. The tensor reduction and integration use independent methods. The fit supplies 1,344 Cartesian monomials in the 48 graphs, with four Laurent numerator components per monomial. [Input to the four-colour calculation](pure-gluon-simple-inputs.json) · [Independent geometry and spin controls](boost1-open-tree-density.json)

| Sites per primary sector | Digital shifts | Direct $E_{+1}$ | Standard errors, real and imaginary | Time |
|---:|---:|---:|---:|---:|
| 8,192 | 4 | $-0.0752655-6.3664514i$ | 0.001591, 0.002607 | 5.28 s |
| 16,384 | 4 | $-0.0763553-6.3676382i$ | 0.001659, 0.002055 | 2.65 s |
| 65,536 | 8 | $-0.0780665-6.3689802i$ | 0.000539, 0.000500 | 22.93 s |
| 262,144 | 12 | $-0.0780130-6.3691977i$ | 0.000144, 0.000152 | 103.14 s |

The finest result differs from the native scalar calculation by $+0.0000653+0.0000308i$, or 0.45 and 0.20 empirical standard errors. Substituting it gives $H^{(1)}_{+1}=-3.60030267-10.07311416i$ and $C=-23.87823339+70.48558067i$. The real difference from Wang is $-31.2197692$. The independent integration contributes empirical standard errors of 0.000289 and 0.000304 to the real and imaginary parts of $C$. These estimates describe variation among digital shifts at fixed grid size. Successive grid levels reuse shifts. The two-loop finite term remains outside this comparison. [Four measured refinements and family results](boost1-abelian-tensor-measurements.json) · [Signed substitution into the two-loop pole](boost1-abelian-tensor-comparison.json)

## Reproduction

The kinematic input contains five invariant ratios and the Higgs-to-top squared mass ratio. Its SHA-256 is `ed08b7173a9d74efe5ede48e64ff61f78c25d588fa0df91a95c1fce52177e738`. The machine-readable comparison includes these exact rational coordinates and the orientation. The scalar reduction used for the comparison and the shared pole terms comes from `boost1-gg.json`, SHA-256 `d0c9d28ecb92821c8b62ebb4c310c32a67fc8840252bd5ac828e3c3a6b8077aa`. The direct tensor integration needs only the graph polynomials. All 48 labels and Fierz weights are checked against the independent open-line selection. The polynomial input's uncompressed SHA-256 is `1bd52b4623e6be2e96f2cc508c353cf64599a5f17d43440e611058522d3d8d10`; the compressed one is `620add4df66f3b23bdff7d7966d24e8d4a24412438adb9301ad6b3b866042706`. [Kinematic manifest](boost1-pre-ibp-kinematics.json) · [Standalone numerator exporter](../../examples/abelian_evanescent_cartesian.rs)

Set `COLLIER_DIR` to the COLLIER installation containing `include/` and `libcollier.a`. Use a Fortran compiler compatible with its module files. The reproduced run used COLLIER 1.2.9 and GNU Fortran 15.2.0.

```sh
report=benchmarks/renormalization
run_dir=$(mktemp -d)
cargo build --locked --offline --release --example abelian_evanescent_cartesian
flock "/tmp/pp-tth-symbolica-$UID.lock" env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
    target/release/examples/abelian_evanescent_cartesian "$report/boost1-pre-ibp-kinematics.json" positive \
    > "$run_dir/numerators.jsonl"
gfortran -I"$COLLIER_DIR/include" examples/cdr_hard/direct_tensor.f90 \
    "$COLLIER_DIR/libcollier.a" -o "$run_dir/collier-tensors"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --with numpy python -B "$report/boosted_evanescent_tensors.py" \
    "$report/boost1-abelian-pre-ibp-polynomials.jsonl.gz" "$run_dir/collier-tensors" \
    --bits 18 --replicates 12 > "$run_dir/measurement.json"
python -B "$report/abelian_tensor_comparison.py" "$report/boost1-abelian-pre-ibp-polynomials.jsonl.gz" \
    "$report/boost1-abelian-tensor-measurements.json"
```
