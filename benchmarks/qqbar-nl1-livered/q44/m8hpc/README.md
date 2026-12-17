# m8hpc: mixed8 kernel (DIAGNOSTIC)

Library-only high-precision kernel for the mixed8 group (D140, D141, D142, D149, D150, D152, D154, D159) of the
n_l^1 qqbar -> t tbar H bare two-loop amplitude: physics types, Born, numerators, assembly and the slow
Gauss-Legendre kernel used as a numerical control. Its consumers are `../m8fast` and `../nl1q44`, which documents
the API, gates, status and build (`../nl1q44/README.md`).

`cargo test --release --offline --locked -p m8hpc` in the workspace directory `..` runs the branch-cut unit tests
of `src/num.rs`.
