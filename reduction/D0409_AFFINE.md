# D0409 numerator sensitivity at fixed kinematics

The affine-spin refit moves the finite 23-integral partial contribution by **−0.00000141299872254072 − 0.000000244180894666343 i**. At the same 500 GeV event, external helicity 5 and ordered colour 0, the original binary64 numerator gives $8024.078160006320-54152.197758120776i$. The alternative gives $8024.078158593322-54152.197758364964i$. These figures have the same loop normalization, master inputs, and set of 23 integrated terms as the published single-light projection. The signed shift measures sensitivity to the two native numerator determinations. [Per-order and per-master comparison](fixtures/two-loop-gg-d0409-affine-spin-sensitivity.json) · [Signed integral conventions](D0409_E12.md)

The graph's finite spin-index contractions are affine in the internal spin dimension. Independent native evaluations at $D_s=6,8$ determine the two coefficients, and a fresh $D_s=9$ evaluation checks the refit. On the two signed single-pinch faces, 120 real source data entries change on the eight-line face, 90 in the edge-9 contacts, and 420 in the edge-12 contacts. A third run subtracts the exact rational images of the two binary64 numerators before tensor reduction, IBP, CRT and integration. This directly resolves the small signed shift while carrying every source digit. [Affine spin certificate and independent D9 checks](../benchmarks/two-loop-D0409-spin-dimension-bound.json)

| Finite signed projection | Original real | Original imaginary | Affine real | Affine imaginary | Direct shift, real | Direct shift, imaginary |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Four six-line masters | −49114.1645015813 | −62704.3675671356 | −49114.1645025251 | −62704.3675676039 | −9.43790477294×10⁻⁷ | −4.68350017897×10⁻⁷ |
| Nineteen one-scale proper integrals | 57138.2426615876 | 8552.1698090148 | 57138.2426611184 | 8552.1698092389 | −4.69208245246×10⁻⁷ | 2.24169123231×10⁻⁷ |

Build the isolated examples and choose a fresh output directory. The `difference` invocation alone evaluates the small signed change end to end. Passing `both` also reconstructs the affine numerator and compares it to the frozen original result. All computations here use local GMP/MPFR arithmetic.

```sh
cargo build --release --locked --offline -j2 --manifest-path reduction/Cargo.toml \
  --example d0409_affine --example d0409_bubble --example d0409_outer_weights \
  --example d0409_e12 --example d0409_e12_bubble --example d0409_e12_cut \
  --example d0409_e12_value --example d0409_e12_massless
work=$(mktemp -d)
bash reduction/examples/replay_d0409_affine.sh "$work" difference
```

The finite result appears in `difference/combined.json` under `known_physical_subcomponent`. The `both` mode additionally writes `affine-spin-sensitivity.json`. The script takes the signed top and contact files, the two archived outer recurrence tables, the 914-source sector-215 plan and the independent physical master data from the repository. [Portable replay](examples/replay_d0409_affine.sh)
