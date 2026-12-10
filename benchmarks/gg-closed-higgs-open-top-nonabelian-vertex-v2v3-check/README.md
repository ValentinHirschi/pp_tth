# Independent check of the Class C V2 and V3 routes (16 graphs, both events)

> **Re-pin note (10 December 2026).** On 10 December 2026 a branch-cut defect in the numerical massive bubble of the shared [`sectors.py`](../gg-factorized-top-current/README.md) was corrected. The 33 diagrams of [gg-single-heavy-open-current](../gg-single-heavy-open-current/CORRECTIONS.md) were regenerated and the 61-route union of [gg-single-heavy-gluon-ghost](../gg-single-heavy-gluon-ghost/README.md) was rebuilt, so that package's `results.json` has new bytes (sha256 `928a3630…` → `258b9198…`). The released [non-Abelian vertex](../gg-closed-higgs-open-top-nonabelian-vertex/README.md) `results.json` embeds 12-character pins of that file and of the four-gluon contacts `results.json`, so it was rebuilt and has new bytes (`39a053e4…` → `2e16f469…`), with no value changed. The [self-energy](../gg-closed-higgs-open-top-self-energy/README.md) `results.json` changed bytes in the same way (`52025ce7…` → `29669b7e…`). This re-pin propagates the branch-cut correction: `verify.py` pins the two new hashes. The reviewer saw the bytes of the release file at 66a4f6b, and the current file differs from them only in two pinned hash strings. The verifier now checks exactly that, replacing the single gate that compared the reviewer's pin with this package's pin. (a) The reviewer record's hash for the file must equal the named literal `REVIEWED_C_RESULTS_SHA` (`39a053e4…`, reviewed at 66a4f6b). (b) The current file, with each pin string listed in `REPIN_SUBSTITUTIONS` substituted back to its reviewed value, must have that SHA-256. (c) The byte gate on the current pin is kept. A new refused corruption changes one digit of a value in the current release file; it fails (b) and (c). The verifier now runs 208 gates (was 207) and 19 corruptions (was 18). `reviewer/milestone.json.gz`, its pinned digest and the `coordinator/` records are unchanged. **No checked or published value of this package moved** (largest shift: zero).

This package is a **check, not a result**. It re-derives the 8 + 8 non-Abelian vertex graphs of type V2 and V3 published in [`../gg-closed-higgs-open-top-nonabelian-vertex`](../gg-closed-higgs-open-top-nonabelian-vertex/README.md) (release commit `66a4f6b`) with an independent 50-digit implementation. It then compares them with the released values: per graph, per helicity, per order, at both events, at both scales and with both measures.

- No released Class C value, uncertainty, coverage statement or spin-summed result is changed.
- Nothing is inferred about full Class C (V1 and V4 are not checked here), about gauge invariance or about channel coverage.
- The release package, its pins and its verifier are untouched.

[Verifier](verify.py) · [Results](results.json) · [Cold replay record](runs/cold-replay.json) · [Replay script](replay.sh) · [Reviewer sources](reviewer/src/) · [Frozen evidence](reviewer/out/) · [Release-added checks](check/)

```
python3 -B verify.py                 # stdlib only: 208 gates + the stored corruption table (seconds)
python3 -B verify.py --mutations     # re-run the 19 refused corruptions
./replay.sh /tmp/c32-replay PYTHON   # cold out-of-tree recomputation (needs mpmath; about 2–4 min wall)
```

## What was checked

| quantity | events | scales and measures | method | agreement |
|---|---|---|---|---|
| Compton parent c_qp, ε⁰…ε³, both closed routings R1, R2 | both | μ = mₜ raw | own 1D Feynman-parameter integral, 50 digits; cross-checked with Cauchy contour, a 2D tensor form, n = 96 vs 120 and the Ward identity | Cauchy ≤ 4.2e−39 relative (5.5e−30 at 1 TeV R1, near threshold); Ward ≤ 3.5e−50 |
| V2 vertex, exact ₂F₁ form | both | all | Cauchy contour and endpoint subtraction (tanh-sinh) | ≤ 5.7e−41 and ≤ 2.3e−47 relative |
| V2 ε⁺¹ = p₀v₊₁ + p₁v₀ + p₂v₋₁ + p₃v₋₂ | both | μ = mₜ raw | all four products shown separately, all nonzero | closes to ≤ 1.7e−32 relative |
| V3 vertex moments | both | all | Cheng–Wu tanh-sinh (primary); 2D-sector Gauss–Legendre (second method) | ≤ 4.1e−22 vs producer; second method only 1.2e−11 at n = 48 (2.9e−10 at n = 32) |
| scale/measure transport | both | μ² = 1, exp | exact exp(αε) series in Decimal, α = 2 ln(μ²/mₜ²) (+ 2γ_E for exp) | ≤ 5.8e−32 relative |
| Class A convention anchor (open-top self-energy) | both | all | independent Σ(q) = C_F/(16π²) Γ(ε) ∫dx [−(D−2)x q̸ + D m](Δ/μ²)^{−ε}, Δ = (1−x)(m² − x q²), inserted as S(−iΣ)S; dps 50 and 65 agree | spin summed ≤ 3.1e−25 relative (public 25-digit values); per helicity ≤ 3.7e−20 (public 20-digit values) |

The Class A anchor is computed fresh in [`check/class_a_anchor.py`](check/class_a_anchor.py). The review asserted this anchor but no artifact for it existed. It fixes the shared conventions: the sign of i, the 16π² normalisation, the ε-expansion of Γ(ε)(Δ/μ²)^{−ε}, the Born helicity states and the 2Re/2Im definition. It does so on a published class that does not share the V2/V3 code.

## Spin-summed coverage

All released spin-summed fields are compared individually. Every nonzero field lies within the released u (conservative or signed; the two agree here).

| vertex | nonzero individual graph fields | nonzero subtotal fields | total | zero fields | max \|ours − release\| / u (individual / subtotal) |
|---|---|---|---|---|---|
| V2 | 256 | 32 | **288** | 288 | 0.3229 / 0.2751 |
| V3 | 192 | 24 | **216** | 360 | 0.3412 / 0.2911 |

Each of these comparisons is a 2Re value; the counts are 8 graphs × 4 orders × 2 events × 4 scale/measure tags = 256 for V2, plus 32 for the subtotal. V3 has 8 × 3 orders × 2 × 4 = 192 plus 24 subtotals, because its ε⁻² vanishes identically. The spin-summed 2Im vanishes exactly. The verifier sums the complex per-helicity values and gets 2Im = 0 exactly (ratio 0 relative to Σ|2Im_h|). Per helicity, 2Im does not vanish. A spin-summed zero is never applied per helicity; the "mask misuse" corruption tests this.

The subtotal alone cannot see a pair of graphs shifted by +d and −d. The per-graph comparison catches such a pair at 9.6e7 u (archived event) and 5.7e7 u (1 TeV), while the subtotal shift is 0 (`original_blind.sign_opposed_pair_control`).

## V2

- The tanh-sinh endpoint integral is the only quadrature accepted. Gauss–Legendre with n = 8, 16, 32 or 64 misses by 1.3e−2 … 2.4e−4 relative and is refused.
- Dropping the ε³ term of the Compton parent shifts the V2 ε⁺¹ subtotal by 8.1 % (archived) and 7.8 % (1 TeV). The parent is therefore needed through ε³.
- The reviewer's original blind V2 ε⁺¹ values differ per graph from this check and from the release by 2e−15 … 8e−14 GeV⁻² (1e6…2e7 u). These differences cancel exactly in pairs (D2835/D2845, …). The original resolved aggregate agrees to ≤ 7.2e−21 GeV⁻². Both facts are pinned in `results.json → original_blind`; they are differences in the original blind route, not in the release.

## V3: the 12 discrepant 1 TeV values

At 1 TeV, the original blind V3 route disagreed with the release at ε⁰ and ε⁺¹ for 6 graph pairs (12 values: D3387/D3422, D3403/D3417, D3441/D3444 at ε⁰ and ε⁺¹), by up to 2258 u, 539 u and 20,481 u. The isolation audit replaces one ingredient of that route at a time, compared with the released u:

| ε⁰ (ε⁺¹) | baseline R0 | swap closed parent R1 | swap Born states R2 | swap C0_V3 only R3 | original C0_V3, n = 48 | n = 64 | n = 96 | swap full V3 vertex R5 |
|---|---|---|---|---|---|---|---|---|
| D3387/D3422 | 2259 (97) | 2259 (97) | 2259 (97) | 0.003 (0.015) | 0.086 (0.023) | 0.006 (0.016) | 0.006 (0.016) | 0.009 (0.016) |
| D3403/D3417 | 539 (20) | 539 (20) | 539 (20) | 0.052 (0.003) | 0.026 (0.003) | 0.052 (0.003) | 0.052 (0.003) | 0.052 (0.002) |
| D3441/D3444 | 20481 (142) | 20481 (142) | 20481 (142) | 0.402 (0.044) | **1.341** (0.090) | 0.402 (0.044) | 0.402 (0.044) | 0.402 (0.044) |
| D3464/D3468 | 0.16 (0.007) | 0.13 (0.000) | 0.16 (0.003) | 0.335 (0.003) | 0.335 (0.002) | 0.335 (0.002) | 0.335 (0.002) | 0.298 (0.000) |

Replacing the scalar C0_V3 alone removes the discrepancy, and nothing else does. With the original C0_V3 code, n = 48 is not converged for D3441/D3444 ε⁰ (1.34 u). At n = 64 and n = 96 the values agree with R3. The new full observable (this check) is within 0.196 u of the release for all 12 values.

These are two different things:

- **Reconstructed moment control (third route).** The review's third route rebuilds the V3 moments from the producer's own `run_c.py` atoms and `vertex_c.py`. It shares those inputs with the release and agrees to 2.8e−14 relative. It is a reconstruction control, not an independent derivation.
- **New full observable.** The 50-digit V3 vertex and parent of this check, contracted with independently built Born states. Only this observable is called independent here.

**Denominators for D3441/D3444 ε⁰ (1 TeV, 2Re).** These figures use different denominators and must not be mixed:

| quantity | value |
|---|---|
| \|original − release\| / u_release (old-to-release allowance) | **20,481.0** |
| … / (u_release + u_reviewer), published rounded u | 18,508.4 |
| … / (u_release + u_reviewer), unrounded internal u (1.974495e−22 + 2.10383e−23) | **18,504.2** |

The earlier "18,504 combined" figure is the last row. The "20,481" figure is the first.

## Per-helicity comparison and the input chart

The released per-helicity u is the producer's rounding allowance. The per-helicity values depend on how the binary64 kinematics in `points.json` are turned into invariants. All 2048 cells (16 graphs × 16 helicities × 4 orders × 2Re/2Im) were recomputed in five charts at every scale and measure tag ([`check/chart_audit.py`](check/chart_audit.py)):

| chart (how p₅ and m_H² enter) | 500 GeV over u | 1 TeV over u (mt_raw) | 1 TeV max ratio (mt_raw) |
|---|---|---|---|
| **closure**: p₅ = p₁ + p₂ − p₃ − p₄, m_H² = p₅² (the frozen blind convention) | 0 / 2048 (max 0.229) | **36 / 2048** (28 V2, 8 V3) | **1.08130355** |
| mhpin: closure p₅, m_H = 125 | 0 | 32 | 1.0581 |
| p5json: JSON p₅, m_H² = p₅² | 0 | 8 | 1.0061 |
| p5json_mhpin: JSON p₅, m_H = 125 | 0 | 0 | 0.985467 |
| **mixed (producer)**: JSON p₅ in the Born, closure invariants in the loops | 0 | **0** | 0.993183 |

In the closure chart at the other 1 TeV tags, 16 cells are over u for mt_exp, 44 for mu1_raw and 40 for mu1_exp (max 1.0809). All exceedances are 2Re cells of the helicities +-++ and -+--.

- **Binary64.** The release reads the JSON momenta in binary64. Its Born uses the JSON p₅ (`run_point.load_point` → `kin.born` reads `point["momenta"]`), while the loop invariants use closure. In that producer chart no cell is over u at any tag.
- **Earlier figures.** The review's "0.9855 under p5_json + mh_pin" figure existed only as prose. Over all 2048 cells it is confirmed as 0.985467. The original `v3_isolation_audit` tabulated p5_json/mh_pin on only two single-helicity samples. The table above covers all 36 cells and all 2048.
- **Residual.** In the producer chart, release/ours − 1 is a single complex factor δ per (helicity, colour channel ab/ba). Its spread over the 28 cells in a group is ≤ 4.7e−16, and |δ| ≤ 4.78e−15 (+-++/ab at 1 TeV). |δ| tracks the cross-channel colour leakage leak(h,c) = max(\|⟨B|G|other⟩\|, \|⟨B|G|δδ⟩\|)/\|⟨B|G|this⟩\| with |δ|/leak ≤ 7.6e−16, about 7 ulp. This is consistent with binary64 colour-coordinate leakage in the producer's Born projection. It is a shared input effect, not a loop-integral error.

**Separately named check floor.** For per-helicity comparisons across charts, this package defines

  u_check = u_release + ρ · leak(h,c) · |cell|,  ρ = RHO_COLOUR_LEAK = 1e−15,

calibrated on the observed |δ|/leak ≤ 7.6e−16. Under u_check, 0 of 2048 cells are over in every chart and tag (max ratio 0.453 at 1 TeV, 0.270 at 500 GeV). The old exceedances (36 in closure, etc.) are reproduced under u_release. u_check is a check-side allowance only. It does not replace the released per-helicity u, which stays as published. The corruption "ρ/10" is refused.

Signed and conservative u coincide for every compared field. The distinctions kept throughout:

- (a) spin-summed floor: the released u and the 288/216 comparisons above;
- (b) per-helicity comparisons: chart-dependent, covered by u_check;
- (c) cancellations: the sign-opposed pair, and the 2Im spin sum;
- (d) shared inputs: points.json binary64, and the colour basis of the Born.

## Chronology

| event | UTC 2026-12-09 |
|---|---|
| release commit 66a4f6b | 18:55:45 |
| blind freeze, both events | 19:25:22 – 19:27:03 |
| unblind comparison | 19:38:03 |
| review milestone | 19:40:53 |
| coordinator cold replay | 19:44:15 |
| coordinator readback | 19:47:05 |
| this package | later the same evening |

Blindness is declared by the reviewer. Three things support it:

- the file timestamps;
- the absence of any release field in the frozen file;
- the exact out-of-tree reproduction of the frozen values from the bundled sources, which read only `points.json` and the census.

The digests were **not** deposited with a third party before unblinding. The coordinator first recorded them at 19:44–19:47Z. Everything added after unblinding (input charts, u_check, Class A anchor) is labelled release-added.

## Portability and replay

- `reviewer/src/` holds the nine review scripts. Their only change is that the absolute root becomes `PP_TTH_ROOT` (default: this checkout) and an account literal becomes `<USER>`. [`reviewer/PORTABLE.json`](reviewer/PORTABLE.json) gives for each file the original sha256 (equal to the review milestone's pins), the bundled sha256 and a canonical sha256. `verify.py` re-derives all three.
- The frozen evidence is stored gzipped with mtime 0 and is pinned by `reviewer/out/*.sha256`.
- `replay.sh` copies the sources out of tree and runs two single-threaded workers with BLAS/OMP pinned to 1. It compares every fresh artifact with the bundled one after removing volatile keys (timestamps, wall times, paths), then runs `verify.py`.
- The recorded replay ([`runs/cold-replay.json`](runs/cold-replay.json)) reproduces all six artifacts exactly. The frozen intermediates are byte-identical.

Measured cost on one core per step (Python 3.13.11, mpmath 1.3.0; max RSS ≤ 104 MB). Two cold replays were recorded: [`runs/cold-replay-first.json`](runs/cold-replay-first.json) on a quiet host, and [`runs/cold-replay.json`](runs/cold-replay.json) for the final sources, run while other verifiers shared the host.

| step | first replay | final replay |
|---|---|---|
| blind freeze, both events (worker 1) | 99 s | 151 s |
| unblind audit (worker 1) | 3 s | 6 s |
| V3 isolation (worker 1) | 33 s | 61 s |
| input-chart audit, 2048 cells × 5 charts × 4 tags (worker 2) | 79 s | 110 s |
| Class A anchor (worker 2) | 13 s | 19 s |
| compare + verify.py | < 2 s | < 2 s |

The two workers run in parallel, so a replay takes about 2.3 to 3.6 minutes of wall time. On its own, `verify.py` takes 2 s, or 45 s with `--mutations`. Both replays reproduce all six artifacts.

## Refused corruptions

`verify.py --mutations` applies each of these corruptions to the evidence in memory. Each one must make at least one gate fail:

| corruption | failing gates |
|---|---|
| V2 omission (D2870 removed) | 7 |
| V3 omission (D3441 removed) | 7 |
| cancelling pair D2835 +d / D2845 −d (subtotal unchanged) | 12 |
| insufficient endpoint n (GL n = 64 for tanh-sinh) | 2 |
| wrong scale (ln(1/mₜ) for ln(1/mₜ²)) | 15 |
| wrong measure (e^{γ_E ε}) | 15 |
| phase (per-helicity values conjugated, spin sums unchanged) | 7 |
| mask misuse (spin-summed 2Im zero applied per helicity) | 8 |
| unmask (V3 ε⁻² structural zero → 1e−30) | 3 |
| p5/mh chart swap (p5_json + mh_pin presented as closure) | 4 |
| hidden common shift of our values ×(1 + 1e−20) | 3 |
| hidden common shift of release +-++/ab ×(1 + 2e−14) | 9 |
| Class A anchor ×(1 + 1e−22) | 4 |
| Class A self-energy sign flipped | 6 |
| 20,481 ↔ 18,504 denominator labels swapped | 2 |
| one digit of the frozen file changed | 5 |
| n = 48 claimed converged for D3441/D3444 ε⁰ | 1 |
| check floor ρ/10 | 2 |
| one digit of a value in the current release `results.json` changed (re-pin gate) | 2 |

All 19 are refused.

## Honest limits

- The second V3 method (2D-sector Gauss–Legendre) reaches only 1.2e−11 relative. The V3 precision claim rests on the primary Cheng–Wu route, which agrees with the producer to 4.1e−22, and on the n-scan of the original C0_V3.
- The "independent" Born states and parents are independent code, but they use the same `points.json`, the same graph census and the same conventions as the release. The Class A anchor checks those conventions; it does not remove them as shared inputs.
- V1 and V4, the other Class C vertices, other classes, gauge-parameter dependence and channel coverage are not addressed.
