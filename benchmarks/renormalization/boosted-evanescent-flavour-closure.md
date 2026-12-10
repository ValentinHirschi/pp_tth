# Closed-flavour decomposition of the boosted one-loop spin correction

The seven graph groups resolve the bare one-loop contribution to the CDR external-spin correction at the 5 and 10 TeV gluon-fusion points of Wang et al. The observable is the signed, unaveraged interference $2\langle M^{(0)}|M^{(1)}_{\rm bare}\rangle_{\rm CDR-HV}$ through $\epsilon^1$. The calculation uses $m_t=\mu=1$, unit Born couplings and the physical $+i0$ sheet. One power of $\alpha_s^{(5)}/(4\pi)$ has been removed. The top spin sum contains two normalized massive spin states. [Publication and kinematics](https://arxiv.org/abs/2402.00431) · [Full boosted simple-pole comparison](wang-high-energy-cdr.md)

| Energy | No closed fermion, $\epsilon^1$ | Per light flavour, $\epsilon^1$ | One top, $\epsilon^1$ | Absolute difference of the sum from the original |
|---:|---:|---:|---:|---:|
| 5 TeV | $294.8456027774-165.4932481091i$ | $0.050389514252+6.7\times10^{-13}i$ | $-0.240993110976-0.069607196552i$ | $5.60\times10^{-11}$ |
| 10 TeV | $122.0401528792-50.7169813839i$ | $0.012157906511+2.5\times10^{-12}i$ | $-0.015467716906-0.005504090606i$ | $6.32\times10^{-11}$ |

All four signed coefficients from $\epsilon^{-2}$ through $\epsilon^1$ reproduce the original 164-graph calculation within $8.43\times10^{-11}$ and $3.69\times10^{-10}$ times the Born. The full dimensionless Born interferences are 0.664544877019 and 0.171226821774. The original 5 and 10 TeV graph partitions took 115.96 s and 118.12 s, from loading the scalar input through the seven native projections. Scalar transport and waiting for a worker are separate costs. An independent replay of the Python comparison took 2.72 s for both points. At $\epsilon^1$ the sums of absolute propagated scalar errors are $9.15\times10^{-7}$ and $2.29\times10^{-7}$. The projection-roundoff estimates are $3.76\times10^{-14}$ and $1.47\times10^{-14}$. The fitted-numerator sensitivities are $2.89\times10^{-11}$ and $1.24\times10^{-11}$. The latter two quantities measure different arithmetic effects and do not provide rigorous total errors. [All signed coefficients and error components](boosted-evanescent-flavour-closure.json) · [5 TeV raw groups and holdouts](boost2-evanescent-flavour-groups.json) · [10 TeV raw groups and holdouts](boost3-evanescent-flavour-groups.json)

The 108 graphs without a closed quark and the 26 with a closed top contribute to the constant at fixed $n_h=1$. Each of the five massless quark flavours has six graphs. Its multiplier is one in the per-flavour column and five in the physical sum. The one-loop correction has zero coefficient of $n_l^2$. We read particle identifiers directly on each one-loop cycle, compare all 164 labels to the graph manifest, then fit, reduce and sum each group independently. The original complete calculation fits and reduces the 164 graphs in one accumulator. Both use the same scalar solutions and HEPKit graph rules. [Graph labels and PDGs](gg-one-loop-closed-pdgs.json) · [Independent accumulators](../../examples/cdr_flavour_split.rs)

For a closed massless loop the finite self-energy and triangle reduce to a three-gluon current with coefficient $-2T_F/3$. Two external gluons on the same extra axis supply its only nonzero contribution at $\epsilon^1$. A separate program evaluates the eight tree graphs and the current with eight-dimensional gamma matrices representing the six-dimensional Clifford algebra. For the 26 massive graphs, the signed CDR hard term through $\epsilon^1$ minus the sum over sixteen HV hard interferences gives an independent closed-top check. Heavy ultraviolet and infrared shifts cancel in this spin difference at $\mu=m_t$ in the decoupled-top gluon channel. The massive fixture reports a scalar bound on the 20-parent closed-Higgs commutator. The comparison also gives the observed discrepancy on all 26 graphs. [Six-dimensional light trace](boosted_evanescent_tensors.py) · [Heavy calculation and conventions](wang-heavy-flavour.md)

The independent light trace gives 0.0503895142525761 and 0.0121579065076196. The complex differences from each direct light group have magnitudes $1.16\times10^{-12}$ and $4.18\times10^{-12}$. The corresponding differences for the complete massive group are $3.57\times10^{-11}$ and $1.23\times10^{-10}$. Using those two controls to subtract the fermionic contributions from the original 164-graph sum recovers the separately reduced 108-graph result within $8.42\times10^{-11}$ and $1.67\times10^{-10}$ in absolute units.

The inclusive two-loop snapshots contain the polynomial in $n_l$ at fixed $n_h=1$. Resolving the separate $n_h$ monomials uses the heavy calculation and the six-monomial join. The graph split here checks the one-loop extra-polarization input. The two-loop real simple-pole difference is analysed separately by colour coefficient. See [the colour and branch analysis](../oracle/two_loop_gg/cdr_direct_scales.md#reference-discrepancy-at-the-wang-2-tev-point). The reconstructed 5 and 10 TeV configurations use $\theta_t=5\pi/18$. The earlier comparison's geometry allowance was $2\times10^{-6}$ times the larger of the absolute real reference and Born. The direct flavour test uses the same coordinates on both sides. [Flavour-resolved two-loop poles](wang-all-energy-flavour-poles.json) · [Boosted event definitions](../oracle/two_loop_gg/boosted_born.json)

Fresh per-PDG native runs hashed the exact scalar bytes consumed and wrote the rational scalar coordinates. All seven graph groups at each energy reproduce every original numerical field through $\epsilon^1$, including the stored scalar-error, projection and numerator diagnostics. The 5 and 10 TeV replays took 128.62 s and 112.63 s, compared with 115.96 s and 118.12 s originally. The checker rejects a missing producer hash or a changed point in these records and identifies older files without producer receipts.

## Reproduction

The comparison uses Python and NumPy. From the package root, the following command evaluates the independent six-dimensional light-current trace, reads the heavy input, checks the scalar coordinates against the portable archive, and compares all four signed Laurent coefficients.

```sh
report=benchmarks/renormalization
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --with numpy python -B "$report/check_evanescent_flavours.py" \
    "$report/boost2-evanescent-flavour-groups.json" "$report/boost3-evanescent-flavour-groups.json"
```

To repeat the graph integration, build the example and pass each of the two ordered physical scalar files. The scalar archive SHA-256 is `96d1e75f1697a994269c7e9913251268d54f221c710e24ea8376eed62a065c44`. Member hashes, the input trace and native timing are also stored in the comparison. [Portable scalar series](../transport/six-invariant-master-solutions.tar.gz) · [Comparison program](check_evanescent_flavours.py)

```sh
run_dir=$(mktemp -d)
cargo build --locked --offline --release --example cdr_flavour_split
for event in boost2 boost3; do
    tar -xOzf benchmarks/transport/six-invariant-master-solutions.tar.gz "$event-gg.json" > "$run_dir/$event.json"
    flock "/tmp/pp-tth-symbolica-$UID.lock" env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
        target/release/examples/cdr_flavour_split "$run_dir/$event.json" positive > "$run_dir/$event-groups.json"
done
```
