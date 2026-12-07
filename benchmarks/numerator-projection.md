# One-loop numerator projection for ttH

The pinned HEPKit generator gives 39 labelled `q qbar` and 164 labelled `gg` virtual graphs with QCD vertices and the top Yukawa. At the rational point below, Symbolica rewrites their exact spin and colour tensors into **2,808 distinct non-scaleless signed scalar targets**. All 345 `q qbar` targets occur in the `gg` set. Their tensor coefficients and the two amplitudes are channel dependent. The signed powers for every generated graph are available in [numerator-targets.jsonl](numerator-targets.jsonl).

| Channel | Graphs | Maximum loop rank | Loop-component monomials | Signed target occurrences | Non-scaleless occurrences | Distinct signed targets | Distinct non-scaleless targets | Projection time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `q qbar` | 39 | 3 | 200 | 517 | 389 | 385 | 345 | 1.08 s |
| `gg` | 164 | 4 | 1,524 | 4,284 | 3,512 | 3,049 | 2,808 | 7.94 s |

An occurrence counts one nonzero open-operator coefficient per graph and power vector. A distinct target pairs the labelled canonical denominator family with its signed power vector. Physical denominators come first. Additional coordinates are selected in order from $K^2,2K\cdot p_1,2K\cdot p_2,2K\cdot p_t,2K\cdot p_{\bar t}$ until the basis has rank five. A negative power places that factor in the numerator. The scaleless filter removes sectors whose surviving denominators have zero masses and zero squared shift differences. IBP can further reduce these integrals.

## Kinematics and dimensional checks

The metric is mostly minus. Taking $m_t=1$, the five momenta in $(E,p_x,p_y,p_z)$ order are

```
p1    = (5/2, 0,    0,   5/2)
p2    = (2,   0,    0,  -2)
pt    = (5/3, 4/3,  0,   0)
ptbar = (5/4, 0,    3/5, 9/20)
pH    = (19/12, -4/3, -3/5, 1/20)
```

The invariant tuple $(m_t^2,m_H^2,s_{12},t_{13},t_{14},t_{23},t_{24})$ equals $(1,11/30,20,-22/3,-3,-17/3,-29/5)$. The native UFO fragments receive symbolic Lorentz dimension $D$ before they are multiplied. For a nondegenerate denominator span of rank $r$, the angular projection uses $g_\perp K_\perp^2/(D-r)$ at rank two and both factors $(D-r)(D-r+2)$ at rank four. A null Gram subspace uses the full external span. In that four-vector frame $K_\perp^2=-\mu^2$. The native Dirac algebra has $\operatorname{tr}(1)=4$. External helicity spinors and polarizations live in four physical dimensions. The generated Dirac and SU(3) tensors remain in the weights until contraction.

The two massless down-quark bubbles `D10` and `D12` each contain two loop-component monomials, six signed targets and one non-scaleless bubble. After the pinches vanish, the stripped trace $\operatorname{tr}[\gamma^\mu\not K\gamma^\nu(\not K-\not q)]$ gives $2s(D-2)/(D-1)$ times $g^{\mu\nu}-q^\mu q^\nu/s$, with $s=q^2$. The probe checks the transverse coefficient and a Ward contraction. The gluon-channel pentagon `D099` has four top propagators and one gluon, 16 component monomials and 126 signed targets, of which 125 have a nonzero scale. For all 20 monomials across these three graphs, exact angular quadratures at $D=5,6$ reproduce the covariant weights at $\bar K=(7/3,2/5,-1/4,3/7)$ and $\mu^2=4/9$.

For the pentagon check, the strong coupling and the magnitude of the top Yukawa vertex are one. One calculation fixes the external states after the covariant tensor projection. An independent calculation contracts the native graph first, then reconstructs its loop-momentum polynomial. All 126 signed targets at both $D=5,6$ cover **12,096 complex coefficients** across the 16 external helicities and three colour tensors. The largest difference divided by $1+\max(|a|,|b|)$ was $9.35\times10^{-14}$, and the largest absolute difference was $1.27\times10^{-12}$. The quartic target $(-3,1,1,1,1)$ vanishes within $3\times10^{-14}$ after spin contraction. The cubic target $(-2,1,1,1,1)$ reaches magnitude 10.22 and the scalar corner reaches 180.26. Two held-out $D=7$ loop momenta gave a maximum scaled error of $2.98\times10^{-13}$.

## Profile and replay

These elapsed times sum the per-graph dimension promotion, native numerator extraction, Gram inversion and production of the open coefficients. The run used one Symbolica thread, unoptimized Rust and an AMD EPYC 9754. Generation, validation, helicity contraction and integral reduction are timed separately by their own probes. The expression trees contain 69,894 additions, 164,598 multiplications and 3,445 powers in `q qbar`, and 5,724,823 additions, 11,138,546 multiplications and 173,690 powers in `gg`. Each $n$-ary sum or product contributes $n-1$ operations before common-subexpression elimination. Tensor contractions and scalar integral evaluations incur additional work.

From the package root, regenerate the signed-target inventory and compare it byte for byte. The first command filters the Symbolica startup banner.

```sh
cargo run --locked --example numerator_probe -- --all --targets | sed -n '/^{/p' > /tmp/ttH-numerator-targets.jsonl
cmp benchmarks/numerator-targets.jsonl /tmp/ttH-numerator-targets.jsonl
cargo run --locked --example numerator_probe -- --gg --check-contract-all
```

Within each record the signed powers are lexicographically sorted. For the compact JSON records with newline terminators, the SHA-256 signatures are

| Records | SHA-256 |
| --- | --- |
| `q qbar` | `5a9ab3bd82a4746363793c9a54d9729e2c2d219f7f50e55bf66d063fb9a493b8` |
| `gg` | `5136c8a8802d963faf6121a4b69a1b6866f709cc2940d18c963aa9b97f88c305` |
| Combined | `a2a17f13ad769b17316ffdb1289cd04277d243469711ff1ca93e8174adfed48a` |

The `--weights` option exports canonical Symbolica coefficient strings, aligned with the power vectors, and the common graph factor separately. The RustRed driver consumes the same signed demand together with the routes from the pinned generator.

```sh
cargo run --locked --example family_inventory -- both --routes | sed -n '/^{/p' > /tmp/ttH-numerator-routes.json
cargo run --locked --manifest-path reduction/Cargo.toml --example routed_probe -- /tmp/ttH-numerator-routes.json e45e8e7ec872053898337745462053ed benchmarks/numerator-targets.jsonl
```
