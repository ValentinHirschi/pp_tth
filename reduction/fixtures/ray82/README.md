# Full gluon-channel directional connection

The matrix acts on the 82 raw scalar masters in the order of the gluon-channel basis. Internal quark masses and scalar products use units of $m_t^2$. The Higgs mass squared is $12/23$, the dimension is $D=4-2\epsilon$ and all five external invariants move along

$$
(s_{12},t_{13},t_{14},t_{23},t_{24})=(13,-6,-3,-2,-4)+z(1,1/3,-1/4,1/5,-1/6).
$$

The origin is inside real scattering phase space. Its two transverse momentum squares are $8/13$ and $7/13$, their scalar product is $-271/598$ and their Gram determinant is $45055/357604$. The program checks the physical chart and fixed 82-master ordering before issuing probes. The master basis includes all pinched sectors. The output describes the exact derivatives $dI_i/dz$ on this one-dimensional path as functions of $z$ and $\epsilon$.

## Measured reconstruction

The exported 82 × 82 matrix contains 669 nonzero entries. Of these, 659 are affine in $\epsilon$ and ten are constant in $\epsilon$. Every regulator denominator is one. For example, row 1 is the massless bubble and its single diagonal entry is $-\epsilon/(13+z)$. The matrix references 1,094 distinct rational functions of $z$, with 601 different normalized denominator polynomials. The maximum numerator degree among those functions is 21 and the maximum denominator degree is 25. [Exact matrix](gg-directional-de.json)

| Propagators | Masters | Nonzero directional coefficients |
| ---: | ---: | ---: |
| 1 | 1 | 0 |
| 2 | 12 | 21 |
| 3 | 23 | 89 |
| 4 | 34 | 303 |
| 5 | 12 | 256 |

One release process completed the reconstruction and its numeric checks in 3.407 s. It issued 832 prime-field **full matrix** probes. Ten probes discovered the regulator profiles. The five fitting primes each used 54 distinct values of $z$ and three values of $\epsilon$ per $z$, giving 810 probes. Twelve further probes at three unused primes checked 80,688 matrix entries. Three distinct exact rational points supplied another 20,172 comparisons. The sequence of stable coefficient functions after the five CRT primes was 0, 653, 1,210, 1,316 and 1,328. Deduplication produced the smaller function library in the exported matrix. [Probe counts, exact points and timings](gg-directional-de-metrics.json)

### Independent comparisons

Direct construction of the same full directional connection over $\mathbb Q(z,\epsilon)$ took 1.018 s. Comparing its exact rational coefficients to the saved map took 0.096 s, and all 6,724 differences vanished identically. For comparison, the five prime-field fits and CRT steps took 3.008 s. The 3.407 s end-to-end reconstruction includes process startup, support discovery, exact and modular held-out checks and checkpoint writes. These timings apply to the specified one-dimensional kinematic line and the symbolic regulator. [Exact directional comparison](gg-directional-direct-comparison.json)

The separate one-parameter two-point derivation checked 13 complete rows. The momentum-IBP box and triangle comparisons checked 9 and 5 complete rows, respectively. After accounting for overlap, these independent derivations cover 18 rows and 1,476 exact matrix identities. [Row indices and executable hashes](ray82-replay.json)

Over $\mathbb Q[z]$, the 601 coefficient-function denominators contain 85 distinct irreducible factors. Across matrix entries they form 550 distinct denominator products, with a largest pole power of three. Their maximum multiplicities give a matrix-wide least common denominator of degree 203, and the largest denominator of any one matrix entry has degree 25. The pole record contains each primitive integer polynomial, its maximum multiplicity and the number of matrix entries containing it. [Verified denominator factors](gg-directional-poles.json)

## Reproduce

From the `pp_tth` package root, build the numerical oracle in the main crate and the interpolation driver in the isolated RustRed workspace. The checkpoints retain each completed prime, both executable identities, the family inventory and the basis identity. This loop grants at most six new training primes per lock acquisition and resumes from the same checkpoint directory.

```sh
cargo build --release --locked --offline -j4 --example de_ray_oracle
cargo build --manifest-path reduction/Cargo.toml --release --locked --offline -j4 --example ray82
ray_work=$(mktemp -d)
for stage in 1 2 3 4 5 6; do
  flock "/tmp/pp-tth-symbolica-$UID.lock" reduction/target/release/examples/ray82 \
    target/release/examples/de_ray_oracle benchmarks/one-loop-families.json \
    "$ray_work/checkpoints" "$ray_work/output" 6 || break
  test -f "$ray_work/output/gg-directional-de.json" && break
done
test -f "$ray_work/output/gg-directional-de.json"
flock "/tmp/pp-tth-symbolica-$UID.lock" target/release/examples/de_ray_oracle \
  benchmarks/one-loop-families.json direct "$ray_work/output/gg-directional-de.json" \
  "$ray_work/output/gg-directional-direct-comparison.json"
```

## Construction and validation

Each numerical probe builds the native projective Feynman-parameter IBP connection in the prime field at the specified $(z,\epsilon)$, verifies the differentiated inter-family relations and contracts the five matrices with the direction above. The interpolation program sees only the ordered scalar values. RustRed learns the rational dependence on $\epsilon$ at independent $z$ values and primes. At each subsequent $z$, it fits the discovered dimension profiles with an extra within-slice check. Newton/Thiele interpolation recovers the resulting coefficient functions in $z$. Carried CRT, Wang and maximal-quotient rational reconstruction lift their coefficients to $\mathbb Q$. The final checks read the serialized matrix and include every structural zero.

The two release processes communicate through JSON residue tables. The main-crate oracle uses Symbolica `4b15efef7baa286e41eddf02f72b1088eed0a26b`. The isolated fitter uses RustRed `af92d53d7db0a6c53e1b14c98bbce10569c8edd4` with Symbolica `394f6e16d97823ac3920e95a5537741a26622dcd`. [Oracle source](../../../examples/de_ray_oracle.rs) · [Fitter source](../../examples/ray82.rs)

`gg-directional-de.json` contains one sparse row per master. An omitted column is zero. For an entry, the arrays `epsilon_numerator` and `epsilon_denominator` hold function indices in increasing powers of $\epsilon$. Each index refers to one exact rational function in `z_functions`, whose numerator and denominator contain rational strings in increasing powers of $z$. These functions use the lowest nonzero denominator coefficient as their unit normalization. The exported rows act directly on the scalar integrals $I_i$.

The direct symbolic comparison separately constructs the projective IBP connection over $\mathbb Q(z,\epsilon)$, contracts the direction and clears denominators against the interpolated matrix. It shares the parameter-space IBP identities with the numerical oracle. The bubble check uses a different derivation. For the quadratic Feynman polynomial $F(t)=st^2+bt+c$ it integrates $\partial_t[(ut+w)F^{-\epsilon}]$ exactly. The two endpoint terms give massive tadpoles. This yields the full two-point rows at symbolic $z$ and $\epsilon$ independently of the projective master-reduction formulas.

Two further comparisons use independently reconstructed ordinary momentum-space IBP connections. Their fingerprints select these zero-based rows of the common bank. Each comparison includes the columns outside the selected subspace, whose coefficients vanish.

| Ordinary IBP connection | Common master rows | Coordinates on the ray |
| --- | --- | --- |
| Nine-master heavy box | 0, 9, 10, 11, 12, 32, 33, 34, 69 | $s=s_{12}$, $a=s-2+t_{13}+t_{14}$, $b=s-2+t_{23}+t_{24}$ |
| Closed-top triangle | 35, 8, 12, 9, 0 | $a=s_{12}$, $b=h+4-s_{12}-t_{13}-t_{14}-t_{23}-t_{24}$ |

The exact pole census reads the verified matrix.

```sh
cargo build --manifest-path reduction/Cargo.toml --release --locked --offline -j4 --example ray82_denominators
flock "/tmp/pp-tth-symbolica-$UID.lock" reduction/target/release/examples/ray82_denominators \
  "$ray_work/output/gg-directional-de.json" "$ray_work/output/gg-directional-poles.json"
```
