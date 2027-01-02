# Conversions of the two-loop interference

`2 sum conj(M0) M2` for `q qbar → t t̄ H` and `g g → t t̄ H`, by powers of `n_l`, `n_h` and `N` and, for gluons, by the colour order of the Born amplitude, from `eps^-4` to `eps^0`:

- **bare** → **renormalised** → **infrared subtracted**, in both directions;
- the same numbers at **another scale** mu.

```rust
let lower = LowerOrders::new(Channel::Gg, invariants, higgs_mass_squared, top_mass)?;
let finite = lower.convert(&bare, (Form::Bare, top_mass), (Form::Subtracted, mu))?;
```

Everything that is added follows from one-loop amplitudes, which `oneloop_live` calculates at the point: nothing is stored. `LowerOrders::bare_poles` gives the poles that the sum of the two-loop graphs must have, a test of every calculation. Powers of `n_l` and `n_h` that the input does not have stay absent, so each part can be converted alone; a missing power of `N` is an error.

Scheme: `alpha_s` with `n_l` flavours and the top decoupled; top mass, field and Yukawa coupling on shell; 't Hooft-Veltman; minimal subtraction of the infrared poles at amplitude level, with `exp(gamma_E eps)` per loop; the same mu in both subtractions. Units and factors are in `src/lib.rs`. In the quark channel `(N^2 − 1)/4` is put in as 2.

## Tests
`cargo test --release`, about a minute. `tests/stored.rs` compares with tables made earlier by other programs at two points (600 and 500 GeV), for both channels, all powers of `n_l`, `n_h`, `N` and all powers of eps:

| quantity | numbers at each point | largest difference |
|---|---|---|
| poles of the bare sum (at 1 GeV, m_t, sqrt(m_t Q) and Q) | 438 | 3e-16 |
| counterterms | 430 | 3e-16 |
| infrared poles | 272 | 5e-16 |
| finite part of the subtraction | 116 | 2e-16 |
| sums of the graphs turned into remainders | 47 | 3e-16 |
| change of the remainder from m_t to m_t/2, 2 m_t, sqrt(m_t Q) and Q | 110 | 7e-16 |

The differences are relative to the largest number of the same kind and power of eps; doubles carry no more. The tables for m_t/2 and 2 m_t come from the differential equation in mu, which is another way than the one of this crate. The closed light loops of the quark channel, and all with two light loops, are stored as sums at N = 3 only.

The time for one point is given by `cargo run --release --example convert`.
