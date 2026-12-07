# Physical continuation with a varying Higgs mass ratio

Starting from the Buccioni scalar boundary, all four Chen benchmarks and all three boosted Wang benchmarks admit a single real affine path in `(mH²/mt², s12, t13, t14, t23, t24)`. Each channel inherits the Feynman sheet of the supplied boundary. The exact rational coordinates, native certificates and independent checks are in the accompanying fixture. [Route certificates](varying-mass-routes.json)

| Channel | Distinct varying surfaces | Chen 1, 2, 3, 4 proof intervals | Wang 2, 5, 10 TeV proof intervals |
| --- | ---: | --- | --- |
| gg | 102 | 2, 4, 4, 1 | 1, 4, 6 |
| qq̄ | 54 | 2, 4, 3, 1 | 1, 1, 1 |

`CausalDomain::certify_varying_mass_real` reconstructs each endpoint using its own Higgs mass ratio. Exact rational inequalities enforce positive final-state energies and the physical transverse Gram cone. It checks the modified Cayley determinant and chord Gram determinant of every routed one-loop family and all its pinches, together with the external four-momentum Gram. Structurally constant surfaces drop out of the path variation. On a real subinterval, the scalar polynomial lies between its least and greatest Bernstein coefficients. A strict common sign excludes both crossings and tangencies. The routine subdivides ambiguous intervals and rejects paths it cannot certify. These internal subdivisions leave the straight differential-equation path intact.

The independent Python check expands the multivariate determinants directly from the routed propagator shifts. It clears denominators and uses integer Bernstein control points plus de Casteljau subdivision. Both implementations reproduce the results above. The native regressions include a real Higgs mass shift across the two-top threshold with all five scattering invariants held fixed.

```sh
cargo run --locked --offline -j2 --example certify_mass_routes -- benchmarks/transport/varying-mass-routes.json
python -B benchmarks/transport/verify-varying-mass-routes.py benchmarks/transport/varying-mass-routes.json
```

The Wang targets use the archived binary64 invariant values derived from the printed benchmark kinematics. Their exact rational representations and the ratio `(125/173)²` are recorded in the fixture. The Chen targets retain the published rational invariants and mass ratios. [Chen et al.](https://arxiv.org/abs/2202.02913) [Wang et al.](https://arxiv.org/abs/2402.00431)
