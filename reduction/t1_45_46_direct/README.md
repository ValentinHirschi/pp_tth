# Direct Feynman-parameter control of T1[45] and T1[46]

This package evaluates the two published T1 masters of sector 94 directly from their momentum-space propagators. T1[45] and T1[46] are native mask 214 = {D2, D3, D5, D7, D8}. The evaluation uses Feynman/Lee–Pomeransky parameters at the three physical charts. It reads no T1 differential equation, transport, compiled value or witness. The values were frozen first and compared afterwards with the published native bank ([e951f88](../../benchmarks/oracle/native_planar/README.md)), the archived s4/s0 transports and the compiled PentagonFunctions++ values ([compiled_tth](../../benchmarks/oracle/compiled_tth/README.md)). Before this control, both rows had only transported values (see [sector215_born](../sector215_born/README.md)); the D0409 face does not reach them ([common-247](../sector247_common_five_line/README.md)). [Results](results.json) · [Provenance and pins](provenance.json) · [Freeze](receipts/frozen_reference.json) · [Comparison](receipts/post_freeze_comparison.json)

This is **not** the native mask-94/158 project. That five-invariant family maps to T1 sectors 122/124, rows 49–52 ([five_invariant_94_158](../five_invariant_94_158)). It is a different integral family.

| Chart | √s | Rows | Comparators | Largest \|direct − comparator\| | Worst ratio to combined modelled error |
|---|---:|---|---|---:|---:|
| archived (binary64 h) | 500 GeV | T1[45] / T1[46] | bank, s4, s0, D0937 s4, compiled | 1.32e−21 / 8.37e−21 | 0.122 / 0.116 |
| paper1 (exact decimal h) | 1054.82 GeV | T1[45] / T1[46] | bank, paper1 s4, compiled | 6.54e−21 / 8.53e−21 | < 0.001 |
| fresh (exact decimal h) | 500.774 GeV | T1[45] / T1[46] | bank, compiled | 2.74e−22 / 1.81e−21 | < 0.001 |

All five complex canonical weights w = 0…4 are compared for both rows at each chart (weight 5 is also computed). The values are the canonical T1 masters with $m_t^2=\mu^2=1$, measure $d^Dk/(i\pi^{D/2})$ per loop, $D=4-2\epsilon$, no $e^{\gamma_E\epsilon}$, and Minkowski propagators $q^2-m^2+i0$. At the archived chart the five comparators agree with each other far below 1e−21, so the 1e−21 differences are the error of the direct evaluation.

## Routing and prefactors

The native propagators come from the [scalar requests](../../benchmarks/two-loop-D0496-D0937-family-scalar-requests.json). The T1 propagators are the literal lines of eq. (T1props) in arXiv:2312.08131v2 ([copied lines and upstream hashes](upstream-paper-lines.json)). An exhaustive search over the four physical external crossings and unimodular affine loop maps finds exactly two maps of mask 214 into T1:

* **top-crossed → sector 94** (rows 45, 46): $(\ell_1,\ell_2) = (-l + p_1+p_2,\; k - p_1-p_2)$, det 1. Native D2, D3, D5, D7, D8 → T1 ρ4, ρ5, ρ7, ρ2, ρ3. The same map sends the full native mask 247 to T1 sector 223.
* **Z-paired → sector 87** (rows 39, 40). This gives the crossing identity T1[45,46](E) = T1[39,40](E_Z) under v12↔v23, v34↔v15, which is checked against the compiled archived_Z run.

The literal [basis.m rows and roots.m radicands](../sector247_common_five_line/paper-tables.json) give the bindings

* T1[45] = (1 − 2ε) ε³ √G2 · W_unit, with W_unit = [0,1,1,0,1,0,1,1,0,0,0] and √G2 = √(v23² − 4 m_t² qsq), principal positive root;
* T1[46] = ε³ (qsq + v23) v34 · W_dot3, with W_dot3 = [0,1,2,0,1,0,1,1,0,0,0]. The /z5 of basis.m is the dot on native D3 = ρ5. The bubble-symmetric W_dot5 (dot on D5) is checked to be equal.

The exact Symanzik polynomials of the native and paper parametrisations agree identically at all three charts. Their signs are physical: c_NA < 0, c_AF, c_BF, c_AB > 0, c_NF = c_NB = 0, and 0 < h < 4.

## Three numerical methods

| Method | What it is | Role |
|---|---|---|
| A (primary) | Analytic k-bubble and analytic (x_F, x_N) integration. Two-sector decomposition with exact subtraction. Exact truncated ε-series (no Cauchy error). mpmath tanh-sinh at 38 and 50 digits, with step and contour-angle variations. | frozen values |
| B | Independent NumPy complex128 evaluation at finite complex ε on Cauchy circles \|ε\| = 0.07 and 0.045, with a discrete Cauchy transform. | cross-check |
| C | Unreduced 3D Cheng–Wu quadrature in (t, x_F, y_N) before the analytic x_F, x_N integration, at finite convergent real ε. | integrand-level check of the reduction, signs and contour rotation |

| Chart | \|A − B\| T1[45] / T1[46] | C: 3D vs 2D, W_dot3 at ε = −9/20 | C: W_unit at ε = 1/6 |
|---|---:|---:|---:|
| archived | 4.75e−14 / 7.32e−11 | 8.0e−8 | 1.0e−3 |
| paper1 | 2.55e−13 / 1.58e−11 | 2.2e−8 | 1.3e−3 |
| fresh | 5.69e−14 / 1.14e−8 | 7.8e−8 | 1.0e−3 |

**Analytic low weights.** At every chart, Method A gives T1[45] w0 = w1 = 0 exactly. T1[46] has w0 = −1/6 (to 3e−36) and Im w1 = −π/2 (to ≤ 2.3e−25).

## Corruptions and crossings

All twelve negative controls are recomputed at the archived chart. Each is rejected by a factor of 9.5e8 to 1.7e30 over the frozen modelled error.

| Control | max \|Δ\| T1[45] / T1[46] | factor |
|---|---:|---:|
| √G2 root sign flipped | 10.8 / — | 1.1e24 |
| Euclidean (wrong-sign) dot | — / 8.95 | 3.3e29 |
| rows 45 ↔ 46 interchanged | 9.48 / 9.48 | 1.7e30 |
| anti-causal −i0 sheet | 3.40 / 7.22 | 1.3e24 |
| un-crossed chart (no t ↔ t̄) | 1.61 / 0.98 | 1.6e23 |
| beam-only p1 ↔ p2 crossing | 0.57 / 9.62 | 1.5e23 |
| Z-paired crossing | 1.72 / 8.63 | 2.4e23 |
| extra e^{2γ_E ε} in the measure | 6.22 / 4.63 | 1.5e23 |
| (1 − 2ε) dropped on row 45 | 12.2 / — | 3.9e22 |
| v15 in place of v34 in the row-46 factor | — / 1.57 | 5.9e28 |
| v23 × (1 + 1e−6) | 1.5e−5 / 5.1e−6 | 1.5e18 |
| exact decimal h in place of binary64 h | 9.6e−15 / 4.0e−15 | 9.5e8 |

The last row is the **decimal versus dyadic chart**. The archived 500 GeV chart uses the binary64 value h = 2343056035488559/2⁵², not the exact (125/173.3)². Paper1 and fresh use the exact decimal value. Mixing the two shifts the archived T1 values by about 1e−14, far above the agreement of 1e−21. The anti-causal evaluation equals the complex conjugate of the causal one to 4.5e−14 / 7.3e−11 (the Method B level).

## Two-row fixed-coefficient effects at the 500 GeV Born point

The two published feeds that contain these rows are held fixed: #197 ([sector215_born](../sector215_born/README.md) coefficients) and the 247 → 214 pair of [9740de1](../sector247_common_five_line/README.md). The table replaces only the transported T1[45,46] with the direct values. It is **not** a new Born increment and not a physical total. The observable and conventions are those of the two feeds: bare $2\operatorname{Re}\sum_h B_h^\dagger G M_h$, $g_s=|g_{Htt}|=1$, $m_t=\mu=173.3$ GeV (decimal; the binary64 $m_t$ of born.json is checked per row to 2e−37), units GeV⁻².

| Feed | Flavour | Two-row finite raw (s4) | direct A − s4, raw / exp | propagated modelled error |
|---|---|---:|---:|---:|
| #197 sector 215 | n_l¹ | +8.336769052e−4 | +7.2e−27 / +7.2e−27 | 1.0e−24 |
| #197 sector 215 | n_l⁰ | −5.133581837e−2 | −1.76e−24 / −1.79e−24 | 2.1e−22 |
| 247 → 214 | n_l¹ | −2.535631989e−4 | +7.1e−28 / +5.8e−28 | 2.5e−25 |
| 247 → 214 | n_l⁰ | +6.177098790e−3 | −1.31e−24 / −1.34e−24 | 1.5e−22 |

The contraction reproduces the published per-row values of born.json (≤ 2e−37) and the 214 → T1[45,46] values of the 9740de1 projections (relative ≤ 1.4e−17). Under the same fixed coefficients, the root, dot, row, crossing, measure and normalisation corruptions above would shift these numbers by 1e−5 to 5e−2 GeV⁻². The decimal/dyadic chart mix-up would shift them by up to 6e−17 GeV⁻². The anti-causal sheet would shift them by only ≤ 5e−13 GeV⁻², because the fixed real-part projection is nearly blind to it. The sheet is therefore controlled at the T1 level, where it fails by 1.3e24.

No independent upstream IBP or D0409 anchor of rows 45/46 is claimed. The coefficients are not re-derived here, and their upstream numerator-fit uncertainty (O(1e−12) GeV⁻² for D0496) is far larger than every difference in the table.

## Freeze chronology and timing

The independent review wrote the map, then the freeze, then the comparison. Only path handling was changed for this release ([provenance](provenance.json)).

| Step | UTC (2026-12-09) | Wall time |
|---|---|---:|
| map derivation | before freeze | < 1 s |
| freeze: A, B, C at three charts, 8 workers (shared 384-core node, load 430–530) | 10:32:31 | 260.4 s (A in parallel 143.5 s) |
| first post-freeze comparison, 12 controls, Born propagation | 10:38:05 | 55.4 s |
| release re-freeze from the public package, 8 workers (load ≈ 470–540) | — | 162.3 s (A 135.6 s), bit-identical A, B and C |
| release comparison (this receipt) | 10:51:47 | 68.9 s |
| clean `git archive` replay of the release commit with `--refreeze`, plus tests (Python 3.14.8, mpmath 1.4.1, numpy 2.5.5) | — | 271.9 s (re-freeze 211.4 s, bit-identical; tests 5.1 s) |

The per-chart CPU times of every Method A variant and the B and C wall times are in [results.json](results.json) (`timings_s`). The frozen file records that no T1 bank or compiled value was read before it was written. The SHA-256 of the derived map (8747…acc9) is stored in the freeze. The release derives that map again from public inputs and gets the same bytes.

## Limitations

* **Modelled, not rigorous, errors.** The Method A error is 10 × (step + contour-angle + precision variation). At the archived chart this is ≤ 7.2e−20 and the observed agreement is ≤ 8.4e−21. At paper1 the contour-angle spread of the h32 runs (≤ 3.3e−12) sets a budget of ≤ 3.3e−11, although h48 and h32 agree to 1e−17 and all comparators to 8.5e−21. Fresh has no h48 run; its budget (≤ 1.3e−15) is the h32-vs-h16 spread. Method B is limited by complex128 roundoff and Cauchy aliasing (to 1e−8 on T1[46] at fresh). Method A's own floor (~1e−21) comes from the tanh-sinh endpoint cutoff.
* **Method C convergence.** Method C checks finite real ε, not Laurent orders. W_dot3 converges with level (2e−5 → 8e−8). W_unit stays at about 1e−3 at ε = 1/6 and up to 7e−3 at ε = 1/8, and does not improve from level 3 to 4. It is an integrand-level sign and normalisation check only.
* **Near threshold.** The archived and fresh charts lie about 28 GeV above the tt̄H threshold (471.6 GeV). √G2 is 0.991 and 0.984 there, so the direct integrals have no small denominators. No chart probes √G2 → 0.
* **Shared definitions.** Row labels, insertions and radicands are the symbolic arXiv definitions (basis.m, roots.m), which the comparators also use. No numerical benchmark value entered the freeze. The compiled comparator shares the published canonical basis; the native bank is an independent DE route.
* **Scope.** Two rows at three charts. Other transport-only rows (T1[18,19,21,78,79]) and the rest of the 247/254 cascade are outside this control.

## Replay

Needs Python 3.11+ with mpmath and numpy. On the release host, `uv run --offline --no-project --with numpy --with mpmath` provides them. From the repository root:

```sh
src=reduction/t1_45_46_direct
python -B "$src/release.py"               # pins, map bytes, freeze chain, comparison, results, claims (~70 s)
python -B "$src/release.py" --refreeze    # also recompute A, B and C at three charts (~3-5 min on 8 workers)
python -B "$src/test_release.py"          # 20 positive and corruption tests (~3 s)
python -B "$src/verify_archive.py" --output-dir /tmp/t1-45-46   # clean git-archive replay with receipt
```

The replay checks the SHA-256 of the 21 repository inputs in [provenance.json](provenance.json). It re-derives the map and compares the bytes with the frozen one. It verifies the freeze digest and chronology, then re-runs every post-freeze comparison and requires every number to equal the receipt. Last, it rebuilds results.json byte for byte. `direct_eval.py` writes only into `T1_DIRECT_OUT` and refuses `receipts/`. If `PP_TTH_ARXIV_2312_08131` points at the unpacked arXiv source, the map derivation also re-reads integral_families.tex, basis.m and roots.m and checks their hashes and the copied text. The [clean-archive receipt](clean-replay.json) records that replay. It was run on the package commit before this receipt and its timing row in this README were added. Every other package file is byte-identical to the SHA-256 listed in the receipt.
