# Original Cartesian numerators at the 500 GeV gluon event

The archive restores the original HEPKit Cartesian interpolation files for D0937, D0939 and D0496. Replaying the public converter on those bytes reproduces the three published all-helicity scalar packets, including both binary64 parts of every signed coefficient. The light-box sum and difference each contain 631,680 real scalar components. D0496 contains 784,168 components across 16 helicities and three additional colour/spin controls. These are numerator inputs at one physical event. [Measured replay](verification.json) · [Source-build and packet identities](build-verification.json) · [Original source paths and byte hashes](sources.json) · [Converter sources](converter.json)

| Original Cartesian file | Bytes | SHA-256 of original JSONL bytes |
| --- | ---: | --- |
| D0937, all-spin source for sum and difference | 23,277,465 | `d50f335c0670ea5de9bf5d5b8d10b2243ce7c22db4419904a8873341320512c6` |
| D0937, separate full-spin source of the H11 anchor | 29,888,361 | `da8507687ce2b439c7a219aa64ab82b0c047159896af6926b735f528f7456cbe` |
| D0939, all-spin and H11 source | 23,286,786 | `27ed9a71b6510b33a753f45e9a67302d9bc5c091766509641a51640e2ebab82c` |
| D0496, all-spin and H11 source | 33,973,770 | `c1dbe9540ee747efdab20558625589f969c9ae45e0eff44f54dd5b7f662b75cb` |
| D0496, separate native rerun of the fit | 26,569,173 | `e0b95b013c11b7c532e2f5b48a8f9f82eef24f60c96869a6bc903f09d2023f4e` |

The five JSONL files total 136,995,555 bytes. Six archived graph reports, including the historical D0937 H11 sidecar, and three native DOT files bring the total to 137,123,104 bytes. The deterministic tar.xz takes 16,071,456 bytes, SHA-256 `59cd5173c399177b4a9945f842d0f0ad30839cdbe7be982d73009cd6839a151d`. Each tar member restores verbatim, including the JSON number spellings and newlines. The original D0496 report omits the event field. Its independent fit report supplies the four-momenta, which agree with the H11 anchor, the Born fixture and the regenerated packet. The original report records the SHA-256 of its D0496 model DOT. Earlier fixtures independently pin ten of the fourteen member byte hashes, including all five Cartesian files and the D0937 and D0496 DOTs. The four additionally sealed items are the D0939 report and DOT and the original and certified D0937 H11 reports. The independent source audit compared all fourteen with the original campaign paths. The D0939 DOT is bound by this archive, its native graph ID and model, its direct spin evaluations, and the historical fit metadata for the same oriented graph. The two runs apiece for D0937 and D0496 use the same deterministic interpolation algorithm, training sites and native witnesses. The 123 identical raw complex entries for D0937 and 60 for D0496 correspond exactly to 41 and 20 zero-quadratic slots across all three regulator orders. The D0937 and D0939 orientations are distinct native graphs. [Lossless source archive](cartesian-sources.tar.xz) · [Earlier D0496 fit and executable records](../../../reduction/fixtures/two-loop-gg-d0496-all-helicity-checks.json)

## Signed packet boundary

| Regenerated packet | Signed content | SHA-256 after gzip decompression |
| --- | --- | --- |
| D0937 + D0939 | 9,870 signed words × 16 spins × four real components | `90a441b649b3b002da3c81842dd961e2f63878058ab74237ca4057568236b33b` |
| D0939 − D0937 | Same words and spins, reversed light-quark orientation subtracted in the common chart | `9325811e44aa4a8ae107e4968e1301cdaecc15ac6ac85679264a681e5e4c81bb` |
| D0496 | 10,318 words × 19 columns × four real components | `ea966f1eacc130806f9e4d9df0dcb5bdcbce93d8ad68013b9a8bbf209369a652` |

The four components are real and imaginary parts at ε⁰ and ε¹. The native two-part binary64 input is summed as an exact dyadic rational before packing. The release checks the five scalar-packet momenta against MadLoop event zero embedded in the native converter, with $m_t=173.3$ GeV and $m_H=125$ GeV. The orientation-difference packer reads the 32 freshly converted D0937/D0939 graph/helicity files and the freshly generated sum. It checks every signed component and stores separate hashes of the 32 signed row arrays. A row hash uses sorted compact JSON of the rows. A packet’s logical hash covers the complete uncompressed JSON bytes. The preserved gzip files also matched byte-for-byte in the recorded run, including their headers. Comparing the logical bytes allows a different gzip implementation to reproduce the physics. [Pair converter](../reproduce_light_box_helicities.py) · [Signed difference packer](../../../reduction/cluster/pack_light_box_orientation_fits.py) · [D0496 converter](../reproduce_d0496_helicities.py)

The ordered colour basis is $(T^aT^b,T^bT^a,\delta^{ab}\mathbf1)$. The two oriented light boxes carry the direction $(-6,-6,1)$ and their closed traces run in orders `adbc` and `acbd`. The colour checks cover 462,848 complex comparisons at the two affine orders. The degree certificate supplies another 231,424 zero-quadratic comparisons. The largest measured affine colour and charge-reversal differences divided by their respective component scales are 2.03e−13 and 1.69e−13. The loop-momentum reversal and oriented colour trace are required for this comparison. D0496 carries $(0,0,1)$. Its two fits agree on every signed scalar row at all 16 helicities. The physical D0496 numerator retains the affine slope $b-3c$ in its ε¹ column. Downstream Laurent multiplication can carry that slope into the finite term. The three extra D0496 columns are the Cartesian Born-colour projection, the two vanishing colour components and the $(2c,3c)$ spin-bound shift. The two quadratic-placement controls confirm its sign, with a maximum relative ε¹ rounding discrepancy of 4.94e−17. [Colour and charge reversal](../../../reduction/cluster/verify_light_box_reversal.py) · [D0496 colour and projection](../reproduce_d0496_helicities.py)

## The original D0937 H11 model field

The original D0937 H11 graph report has SHA-256 `573b801c563bbd5b5365b8204a98616254e271a5f40a23f8ce558b32cbb5cb2a`. It records the post-contraction model fingerprint `394e1ce98aa0f3a4fc699552b4efd7e657b5f5d98bbafc5fcbfa78fd815ea12d`. The original D0937 DOT has SHA-256 `cf36a37a6790c49d217ea26140960a1ab1b96fb0aeb2b0e77a1efdd86ee40f59` and declares the generating SM fingerprint `e8413cab47e6b784557c6c14527117aa0106a4862a903ac520a86f8bd41ff384`.

The archived certified report, SHA-256 `04a9bc7104fa407677e75827f08adcc0819af918e8391bee1227031adff52efa`, replaces the single `model_fingerprint` field with that native DOT value. It also adds `post_contraction_model_fingerprint` and `model_fingerprint_source_dot_sha256` for provenance. The verifier compares every original field and checks the raw DOT hash. It rejects a one-byte DOT change, the post-contraction fingerprint used as the certificate, and a change to a second original report field. All five external four-momenta, the oriented edges, weights and held-out witnesses survive the rebind. The historical generator emitted the contracted model fingerprint. The subsequent native version uses `structure_fingerprint()` for the generating model. The converter uses the generating SM vertex rules and graph topology to certify the maximum polynomial degree in the spin dimension at fixed Cartesian loop momenta and transverse Gram coordinates. [Certificate implementation](../../../src/contraction/two_loop/spin_degree.rs) · [Provenance joins](replay.py)

The full original H11-source file differs from the D0937 production file in 520,581 of their 520,704 complex Cartesian entries. For D0496 the primary and later fit differ in 584,868 of 584,928. At each Cartesian monomial the native degree-one map preserves the two values at $D_s=6,8$ and maps $(a,b,c)$ to $(a-2c,b-3c,0)$ for $\epsilon=(4-D_s)/2$. After applying it, the two D0937 files agree at every binary64 bit for every helicity, colour and order. The same holds for the D0496 pair. D0937’s separate H11-source fit reproduces all 9,870 high/low signed H11 rows in the published anchor and all 15 other per-spin row hashes of the production source. D0939 and D0496 share their primary Cartesian bytes with their own H11 anchors. D0496’s additional native fit supplies a separate all-spin conversion. [Raw and affine component comparisons](compare_fits.py) · [Separate H11 anchors and directed joins](boundary.py)

Passing the untouched older D0937 graph report to the same executable leaves its spin polynomial unconstrained. All 19,740 H11 real and imaginary scalar components at ε² are nonzero, with maximum 1.05683e−7 across 9,870 signed words. The largest raw-versus-certified shifts at ε⁰ and ε¹ are 2.11365e−7 and 3.17048e−7, compared with largest certified component magnitudes 6959.48 and 3541.97. Applying the affine map **after** the scalar conversion gives the same two lower orders up to 3.68e−27 and 9.64e−26. Applying it at the Cartesian level reproduces the published rows exactly. The 853,496-byte derived comparison file stores all 9,870 untouched-report high/low rows and makes these two small post-conversion residuals independently recomputable from the full signed arrays using standard-library exact rational arithmetic. The full native driver regenerates and checks the complete derived file. [Derived unbounded H11 rows](unbounded-h11-rows.json.xz)

The original four fixed-chart probes give the following values. Here $P_{11}=-24(B_{ab}^*+B_{ba}^*)=-0.04265880148-0.02909550599i$ uses the published H11 Born colour weights. These projections evaluate a numerator at specified loop momenta before the loop measure and integration.

| Probe | Unconstrained quadratic magnitude | Relative to the largest certified affine magnitude | Unconstrained $2\operatorname{Re}(P_{11}c_2)$ | Unconstrained $2\operatorname{Im}(P_{11}c_2)$ |
| --- | ---: | ---: | ---: | ---: |
| 1 | 1.210e−13 | 5.67e−15 | +5.43e−15 | −1.13e−14 |
| 2 | 2.013e−13 | 1.28e−14 | +1.95e−14 | +7.17e−15 |
| 3 | 5.295e−8 | 9.77e−12 | +1.78e−9 | +5.17e−9 |
| 4 | 9.324e−8 | 4.95e−11 | +9.28e−9 | −2.56e−9 |

A second, standard-library calculation evaluates all 3,616 native Cartesian monomials directly at the four supplied loop coordinates. It recovers the unbounded complex quadratic projections in the table within 1.88e−23 absolute. A sector-integrated shift for the unbounded polynomial would require a separate reduction of its signed rows. [Full loop coordinates, complex differences and normalization](verification.json)

## Independent spin-degree checks

In each light box the closed trace runs on edges 9–12. External edges 0 and 1 carry fixed physical polarization vectors. Only gluon indices on internal edges 7 and 8 connect to the open top line, each at a single gamma vertex. The normalized trace uses $\operatorname{tr}(1)=4$ independent of $D_s$ and contains four propagator slashes and four gluon gamma matrices. Of its 105 complete Clifford pairings, 90 contract both open indices against fixed vectors. The other 15 pair those indices with each other and leave one summed gamma sandwich on the top line. For each antisymmetrized rank-$r$ gamma product on that line, $\gamma_\rho\Gamma^{[r]}\gamma^\rho=(-1)^r(D_s-2r)\Gamma^{[r]}$. The single sum therefore contributes at most one power of $D_s$. This supplies a graph-specific analytic upper bound of one for both orientations, independently of the native code’s grouped metric-routing enumeration. [Exact pairing count on the recovered native graphs](spin_checks.py)

HEPKit also contracts each native DOT directly at $D_s=6,7,8,9$ on the four H11 loop configurations. Interpolating the direct 6 and 8 results to the held-out dimension 9 produces maximum residuals of 7.61e−14 for D0937, 4.67e−14 for D0939 and 1.48e−13 for D0496, divided by $1+|N_{D_s=9}^{\rm direct}|$. Comparing the supplied scalar polynomial with the direct native contraction at dimension 9 gives 1.21e−11, 1.15e−11 and 2.42e−12 with that same denominator. The original native fits also retain two distinct held-out loop configurations at $D_s=9$ plus independent coherent-spin and colour controls. The fixed-chart checks measure individual residuals. They establish no global interpolation or physical-integral error bound. [Native direct contractions and measured denominators](verification.json)

## Independent source audit

A separate review reproduced the 14 primary members from their original campaign files and matched every signed packet field and gzip byte in 185.17 s wall with the archived executable. Using exact rational arithmetic for every H11 word, it recovered $N_{0937}=(S-\Delta)/2$ and $N_{0939}=(S+\Delta)/2$ from the signed sum $S$ and orientation difference $\Delta$. An independent SU(3) calculation fixed the signed Born weights. An 80-digit Cartesian evaluation recovered the complex H11 Born projection at all four archived loop momenta within 1.3e−24 per real or imaginary component. The external MadLoop comparison benchmarks the tree Born normalization. The signed two-loop numerators have native DOT, algebraic and charge-reversal validation. An external numerical finite two-loop graph benchmark remains open. [Independent measurements](independent-review.json) · [Independent checks](review_checks.py) · [MadLoop Born reference](../gg_madloop.csv)

The reviewer also evaluated a six-dimensional fixed-vector example of the eight-gamma light-box contraction over the rationals at $D_s=6,7,8,9,10$. Its first difference is exactly $-146020/27$ at all four steps. For D0496, all 81 possible cubic-gluon metric routings give 74 dimension-independent terms, six with one open gamma contraction and one with one closed metric loop. These graph-specific tests give the structural degree bound used by the converter.

Two additional H11 loop configurations chosen by the reviewer give the following maximum residuals, scaled at each point by $1+|N^{\rm direct}_{D_s=9}|$. They test fresh native contractions within the HEPKit stack.

| Graph | Affine extrapolation from 6 and 8 | Quadratic extrapolation from 6, 7 and 8 | Cartesian fit evaluated at 9 |
| --- | ---: | ---: | ---: |
| D0937 | 8.20e−16 | 2.55e−15 | 1.49e−14 |
| D0939 | 7.09e−16 | 1.02e−15 | 1.77e−14 |
| D0496 | 3.43e−15 | 3.31e−15 | 9.93e−15 |

## Replay and costs

From a clean checkout, Python 3.11 or later checks the source archive, signed input joins, both D0937 records, graph-specific degree argument, direct Cartesian quadratics, measured spin controls and twenty corruption cases. The compact verifier checks the historical light-box and D0496 colour residuals directly against their earlier release receipts.

```sh
p=benchmarks/oracle/raw_cartesian_500
python -B -I "$p/verify.py" --controls
python -B "$p/sources.py" --extract /tmp/fresh-500-Cartesian-sources
python -B "$p/sources.py" --test-publication /tmp/fresh-500-Cartesian-extraction-tests
python -B -I "$p/review_checks.py"
```

For full numerical replay, build the committed converter and use a Python installation with NumPy and mpmath. The native direct-DOT checks use the project’s existing Symbolica wrapper. Choose a fresh output directory. The driver restricts numerical libraries to one thread and reads the archived fitted inputs from this checkout.

```sh
cargo build --locked --release --example contract_graph -j 2
binary="${CARGO_TARGET_DIR:-target}/release/examples/contract_graph"
python -B -I "$p/replay.py" /tmp/fresh-500-Cartesian-replay --binary "$binary"
python -B -I "$p/verify.py" --controls --receipt /tmp/fresh-500-Cartesian-replay/receipt.json --binary "$binary"
python -B -I "$p/review_checks.py" --binary "$binary" --native-work /tmp/fresh-500-independent-DOT
```

The optional `--match-archived` switch additionally checks the canonical JSON SHA-256 of the complete scientific record, including the signed, floating-point and direct-DOT measurements. Runtime and preparation timings are recorded separately.

The original graph reports give separate native fit timings. Each fit trained at $D_s=6,7,8$ and used two held-out loop configurations at $D_s=9$, with six coherent-spin and 96 independent-colour components. For the tabulated fit error, the denominator at each held-out configuration is the largest direct magnitude across its 16 helicities and three colours. Those two denominators are 66.8905 and 133.124 for D0937, 85.2258 and 49.5534 for D0939, and 2791.23 and 2963.84 for D0496. [Native interpolation and held-out normalization](../../../src/contraction/two_loop.rs)

| Original fit | Graph generation (s) | Native evaluator compilation (s) | Cartesian interpolation (s) | Held-out evaluation (s) | Reported maximum scaled error |
| --- | ---: | ---: | ---: | ---: | ---: |
| D0937 production | 2.95 | 0.037 | 31.46 | 0.382 | 1.05e−14 |
| D0937 H11 source | 2.88 | 0.039 | 33.98 | 0.404 | 3.69e−14 |
| D0939 production | 2.95 | 0.040 | 30.83 | 0.387 | 2.55e−14 |
| D0496 production | 6.56 | 0.043 | 23.81 | 0.243 | 2.17e−14 |
| D0496 later fit | 6.08 | 0.047 | 20.66 | 0.232 | 9.63e−15 |

The full archived-executable replay took 171.74 s wall, including 1.33 s for unpacking and verifying source bytes, 39.21 s for the 32 light-box conversions and sum, 28.15 s for forming the signed difference, 14.05 s for the separate D0937 fit and unbounded H11 comparison, 77.13 s for the two D0496 fits and five extra Cartesian controls, 3.23 s for the all-component affine checks and 5.85 s for the twelve direct HEPKit dimension evaluations. Native fit generation, Rust compilation and integral reduction have separate timing scopes. For archival reconstruction, `sources.py --repack /path/to/original/pp_tth --output /tmp/fresh-source.tar.xz` reads the immutable paths in the manifest and checks each raw byte hash before packing. [Source archive tool](sources.py) · [Numerical driver](replay.py)

The archived executable is `faff08f9bc69edd84c3b076f7f29f3ceead2f275e72bbfaef12768bdb9796738`. The historical dispatcher is consistent with revision `62fdc4a`, where `examples/contract_graph.rs` hashes to `1428e857…`. The source used for the fresh build is pinned at `128124e9`. Its dispatcher hashes to `c6884e03…` and gained the eight-line `gg-born-colours` diagnostic in `733ca34`. `Cargo.toml`, `Cargo.lock`, `examples/contract_graph/scalar_requests.rs`, `examples/contract_graph/scalar_requests/uncut.rs`, `src/contraction/two_loop/spin_degree.rs` and `src/contraction/two_loop.rs` are identical between those source revisions. [Historical and current converter bindings](converter.json)

A fresh two-job, locked, offline release build took 2,515.17 s wall and produced the 59,229,584-byte executable `a48290dc8139396fc700df0df741781e06f9c944048c2393117e8df5ff586c4a`. The native sources and dependency lock are identical in the public release tree. The complete source-built replay from a clean Git export took 212.65 s wall (187.21 s user, 18.24 s system). The archived executable repeated the full calculation from another clean export in 177.08 s. The initial archived run, clean archived rerun and source-built run all produced the same canonical scientific-record digest `307ef391445607f02fcf5440c280dde0027e9d65235b5ef53dff5e8256ccf690`, as well as the same three gzip files. The new dispatcher also reproduces all 16 complex ordered Born rows. [Measured build, runtime stages and packet digests](build-verification.json)

The two historical pre-projection Cartesian files, D0937’s H11 source and D0496’s primary source, are recovered as original bytes. The newer native generator applies the affine map before JSONL export. Re-running that generator provides a deterministic post-projection fit. The source archive preserves the historical unconstrained coefficients needed to compare both exports. The extractor publishes its destination after checking the archive seal and all 14 member hashes. A failed extraction preserves any staged data in a separate sibling and leaves the requested destination absent.
