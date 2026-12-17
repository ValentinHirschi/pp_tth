# q44: live exact-event q36 + mixed8 (44 of 87 IDs), DIAGNOSTIC

Source-only Cargo workspace for the qqbar -> t tbar H n_l^1 bare two-loop roles q36 and mixed8 (contract
pp-tth-nl1-v1, `../core/data/contract.json`). Everything here is diagnostic and nothing is validated; see
`nl1q44/README.md` for API, method, gates, settings, controls and limitations.

| directory | content |
|---|---|
| `nl1q44/` | the evaluator: library `evaluate(&str)`, CLI `nl1q44`, controls `nl1q44-control`, tests |
| `m8fast/` | production mixed8 kernel (one real shear chart for both triangle orientations, two tanh-sinh levels) |
| `c0p1/` | shear-chart primitives used by `m8fast` |
| `m8hpc/` | physics types, Born, numerators, assembly types; slow kernel kept as a numerical control; unit tests |
| `group-check/` | group-level check through the published core API (`../core`, `groups::evaluate_groups`) |

`Cargo.toml` (workspace) and `Cargo.lock` sit in this directory. Tables are compiled from committed files by
repository-relative path (`../../qqbar-light-s-channel36/src/alg.rs`, `../../qqbar-incoming-nonabelian/coeffs.json`,
`../../qqbar-light-gluon-polarization14/forms.json`) and the core is the path dependency `../core`, so build inside
a checkout:

```
cd benchmarks/qqbar-nl1-livered/q44
cargo test  --release --offline --locked --workspace --no-run -j2
cargo build --release --offline --locked --workspace -j2
cargo test  --release --offline --locked --workspace -j2 -- --include-ignored --test-threads=1
printf 'NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n' | RAYON_NUM_THREADS=1 target/release/nl1q44
```

(`target/` is Cargo's default; it moves with `CARGO_TARGET_DIR`.) Native code enters only through Symbolica's GMP/MPFR
features (`rug`, `gmp-mpfr-sys`); a Symbolica licence is needed as Symbolica requires, and none is shipped.

Validation and refusal: inputs are one strict ASCII line (exact reduced rationals, orientation 1 or -1, at most
4096 bytes); malformed, non-physical, planar or below-threshold events are refused with exit 2 and empty stdout;
kernel refusals, non-finite or incomplete levels are runtime errors (exit 3), never packets; no missing value is
replaced by zero; every uncertainty is a decimal string rounded outward to 3 digits.

Not covered: the other 43 IDs, lower orders, the one-loop square, UV/IR pole and hard-function comparisons, and any
untouched-event test. Do not use these packets as a channel result.
