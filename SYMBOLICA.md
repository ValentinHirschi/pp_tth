# Symbolica dependency

`RationalPolynomial::series`, the direct Laurent expansion of a rational function, exists only on the official `community` branch of [symbolica-dev/symbolica](https://github.com/symbolica-dev/symbolica), since `7fa3b94a` of 15 December 2026. The branch `main` does not have it. The official distribution [symbolica-community](https://github.com/symbolica-dev/symbolica-community) builds on the same branch; it is a Python package and is not linked here.

| Live workspace | Commit of symbolica-dev/symbolica |
| --- | --- |
| `reduction`, `benchmarks/qqbar-light-s-channel36`, `benchmarks/qqbar-nl1-livered/q44` | `b03bee306b8374b6be81ad4c18dd3bb980bd1586`, on `community` |
| `benchmarks/qqbar-nl1-livered/core`, `benchmarks/qqbar-nl1-livered/finalize`, `benchmarks/qqbar-nl1-livered/crossline8` (Numerica only) | the same |
| `.` with `python`, `benchmarks/qqbar-nl1-livered/lower` | `4b15efef7baa286e41eddf02f72b1088eed0a26b`, no longer on `community` |
| `twoloop_live`; `evaluation`, which without its feature `two-loop` takes only Numerica from it | `1548cdd3b9457cf28e09f403b79e89525ec45297`, version 3.1.0, on `main`, named in the lock files |

The manifests name commits, not the branch, because upstream rewrites the branch. `4b15efef` was its tip before such a rewrite. The former pin of `reduction` and `q44`, `394f6e16`, was a fork whose sparse-solver patches `community` has since merged (#171, #172, #175).

## Why the root and `lower` wait

Both link RustFlow `8e5cb6cf`, the tip of its `main`. It pins RustRed `7142e80e`, which needs `symbolica::utils::resources`, and gammaloop `cd79757a`, which needs `conj` in Numerica's trait `Real`. No commit on `community` or `main` has both. RustRed `e2ceeafd` and gammaloop `3a254401` do build on `community`, but RustFlow does not compile with them.

When RustFlow is ported, move the root and `lower` to its new revision, to the gammaloop revision it uses and to the community commit in one step. That gammaloop removed `GenerationOptions` and moved `external_momentum`, so the FeynKit calls in `src/families.rs`, `src/exact/graphs.rs`, `src/two_loop/inventory.rs`, `src/numerator.rs`, `src/numerator/projector.rs` and `examples/numerator_probe/validation.rs` need porting too. A trial on 2 January 2027 with Symbolica `1548cdd3`, RustFlow `c5822d43` and gammaloop `6f218a35`: all dependencies compile, the root stops with 45 errors in the modules `families`, `numerator`, `contraction`, `exact`, `two_loop::inventory`, `two_loop_ir::full_gluon` and `virtual_amplitude`. Besides the two changes above, the names of graphs are optional, a diagram number can be refused, and spenso's products changed. That is why the Python package has two extension modules.

Until the root is ported leave both manifests alone: RustFlow hashes the bytes of the root `Cargo.toml` and `Cargo.lock` into the identity of its persistent caches.

## One kernel per build

A second copy of Numerica or Symbolica compiles, but its types are distinct and its global state is separate. `[patch.crates-io]` covers crates.io requirements only, so every direct `git` dependency on `numerica` must name the same commit; `core`, `finalize`, `crossline8`, `lower/elementary` and the `q44` crates have one. In `reduction`, `cargo test --locked --test symbolica_community` checks the locks of all live workspaces against the revisions in that test, which repeat the table above, and tests the series API.

To move to a newer commit, replace it in the manifests, in `reduction/src/lib.rs`, in `reduction/README.md` and here. Then run `cargo fetch` once in each workspace and use `--locked` from there on. Before the first solver build run `cargo test --locked --offline --test symbolica_community` in `reduction`: checkpoints are stamped with the constant in `lib.rs`, and only this test compares it with the lock.

`Rational::to_f64` rounds correctly on `community` since `0037c306`. The former pins could be off by one or two units in the last place, so a double printed from an exact rational can differ in its last digit from earlier output.

`reduction` uses RustRed `e2ceeafd`, the end of its port to `community`. The RustRed and Symbolica revisions are part of the input hash of `sector220_table_v9` and `scaling_pilot_v3`, so their checkpoints written with other revisions are refused with exit status 65. Files of the older `sector220_rank5_table` carry no identity: start it in an empty directory, or through `reduction/sector220_rank5/solver.py`, which refuses another binary.

## Pinned separately on purpose

These packages reproduce recorded results and keep the revision they were recorded with.

| Package | Reason |
| --- | --- |
| `benchmarks/analytic-four-masters/crate`, `benchmarks/equal-mass-vacuum-seeds/crate`, `benchmarks/gg-light-massless72-1tev`, `benchmarks/nl1-1tev-hard-one-loop-cross` | manifest and lock are listed in `MANIFEST.sha256` |
| `benchmarks/gg-famid-d3009-regression` | revision fixed in `00_criteria_freeze.json` |
| `benchmarks/gg-crossline-bubbles-wp4/producer/onelooplib` | archived producer lock without a manifest |
| `benchmarks/qqbar-nl1-livered/q11` | Numerica only, listed in `SOURCES.sha256` |

Revisions quoted in fixtures and in the benchmark READMEs describe the build that produced those results. For the current build the manifests and locks are authoritative. In particular, `benchmarks/qqbar-light-s-channel36/README.md` and `benchmarks/qqbar-nl1-livered/q44/nl1q44/README.md` still name the former pins, because the dashboard evidence pins their bytes.
