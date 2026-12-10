# Closed-flavour content of the boosted gluon simple poles

At 2 TeV every flavour-dependent monomial in the CDR gluon simple pole agrees with Wang Table 2 within its own printed rounding allowance. With one heavy top, the light-independent term contains both the pure gluon/open-top-line term and the one-heavy term. Subtracting the separately resolved fermion terms from the signed inclusive native result gives a strictly zero-closed-fermion **real** coefficient of −3003.72350793, compared with −2651.21993537 from the table. The residual is −352.50357256. This is a subtraction from the inclusive native calculation. A direct colour decomposition places it in the coefficients $B$ and $C$, where it matches a cusp-branch shift. See [the colour and branch analysis](../oracle/two_loop_gg/cdr_direct_scales.md#reference-discrepancy-at-the-wang-2-tev-point). [All signed coefficients and allowances](wang-heavy-flavour-poles.json) · [Inclusive 2 TeV result](full-gluon-cdr-boost1.json) · [Wang et al., Tables 2, 4 and 6](https://arxiv.org/html/2402.00431v1)

| Per-flavour monomial at 2 TeV | Native real coefficient | Published real coefficient in 5F | Absolute printing half-width |
|---|---:|---:|---:|
| $n_l^2$ | −1.82178801 | −1.82178861 | 0.0000007981 |
| $n_l n_h$ | +2.66226081 | +2.66226117 | 0.0000007981 |
| $n_h^2$ | 0 | 0 | 0 |
| $n_l$ | −291.47182855 | −291.47182105 | 0.00004576 |
| $n_h$ | +163.48859674 | +163.48863377 | 0.00004576 |
| Pure, inferred | −3003.72350793 | −2651.21993537 | 0.001374 |

The same five fermion monomials also agree at 5 and 10 TeV. At these energies the per-top coefficients are +13.51652164 and +2.47513345. The largest fraction of an individual nonzero rounding half-width is 0.8093, 0.9915 and 0.6606 at 2, 5 and 10 TeV. The allowances sum the decimal half-units of the contributing colour coefficients with their absolute SU(3) weights. All three use the recovered physical momenta underlying Wang’s rounded invariants. The earlier full-channel tests describe the reconstructed angles. [Reference coefficients and their print widths](../oracle/two_loop_gg/boosted_interferences.csv) · [Actual four-momenta](../oracle/two_loop_gg/boosted_born.json)

The convention is unaveraged $2\langle B|M_2\rangle$ at $m_t=\mu=1$ with $a=\alpha_s^{(5)}/(4\pi)$ stripped. Write $H_h$ for the UV-renormalized one-loop amplitude with a single closed top in the five-flavour coupling. This amplitude is finite in the on-shell, decoupled scheme. Its two-loop poles follow from $Z_1 H_h$. For the simple pole, the mixed coefficient is $(2/3)\,2\langle B|H_h[0]\rangle$. The one-heavy coefficient is $2\langle B|\Gamma_{0,n_l=0}H_h[0]/2\rangle-6\,(2\langle B|H_h\rangle)_\mathrm{CDR}[1]$. The two-heavy pole vanishes. Converting Wang’s six-flavour result at this scale shifts only the one-heavy coefficient by $-4\pi^2 B/3$. The pure $n_l$ result uses the independently evaluated fixed-one-top linear coefficient and the now separated mixed coefficient. [Native closed-top calculation](../../examples/wang_heavy_poles.rs) · [Light-power calculation](wang-light-flavour-simple.json)

The 26 one-loop heavy graphs cover Higgs emission from the open and closed top lines. We use the ordered colour components through finite, the signed CDR heavy spin sum through ε¹ and the full fixed-helicity HV projections. The CDR correction to the 20-parent closed-Higgs commutator uses only finite scalar integrals. Its scalar error is reported separately for each event. The signed imaginary components are native predictions. Wang’s printed numbers test the real parts. [Heavy one-loop inputs and sixteen helicities per event](wang-closed-heavy-one-loop.json)

At Chen point 1 a separate implementation of the published singlet/octet soft matrix acts on the archived heavy ordered amplitudes. The independently measured MadLoop Born colour density fixes their relative helicity phases. The one-heavy result is +3597.95793496, within 0.72 printing half-units of +3597.95793551. The mixed result is +154.995326931, within 0.51 half-units of +154.995326944. [Chen comparison and phase check](wang-heavy-flavour-poles.json) · [Chen et al.](https://arxiv.org/abs/2202.02913)

Run from the package root.

```bash
python -B benchmarks/renormalization/wang_heavy_comparison.py \
  benchmarks/renormalization/wang-closed-heavy-one-loop.json \
  --inclusive benchmarks/renormalization/full-gluon-cdr-boost1.json

scalar_dir=$(mktemp -d)
tar -xzf benchmarks/transport/six-invariant-master-solutions.tar.gz -C "$scalar_dir" \
  boost1-gg.json boost2-gg.json boost3-gg.json
cargo build --release --offline --locked --example wang_heavy_poles
flock /tmp/pp-tth-symbolica-$UID.lock env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
  target/release/examples/wang_heavy_poles "$scalar_dir"/boost{1,2,3}-gg.json
```

The archive supplies the three scalar inputs to the native calculation with their chart, signed coefficients and transport errors. All three gluon records match the native inputs byte for byte. The Python comparison and its independent Chen control took 0.10 s on the benchmark host. The original three-event native run did not record an exclusive time. [Portable scalar inputs](../transport/six-invariant-master-solutions.tar.gz) · [Standalone 2 TeV scalar source](../transport/one-loop-boost1-solution.json)
