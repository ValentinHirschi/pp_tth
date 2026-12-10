# Regenerating the evaluations in `fixtures/evaluations.json`

These scripts need numpy, mpmath and sympy (Python 3; one thread per process: set `OMP_NUM_THREADS=1` and run with `python -B`). The oneloopmaster control also needs that library's Python binding and the Symbolica licence environment of the repository.

| step | command (from this directory) | output |
|---|---|---|
| bubble tensors from the Feynman rules | `python -B engine/bubbles.py` | coefficients c_g, c_L of the quark, gluon and ghost loops |
| engine B, 42 Abelian partners | `./run_partners.sh` (4 workers; lists in `logs/abelian-partners.txt`) | `out/partners/<event>--<ch>--<name>.json`, variants central (N = 500, λ = 1), gridN400, lam07 |
| engine 2, 54 partners | `./run_engine2.sh` (6 workers) | `out/engine2/<event>--<ch>--<name>--{central,v2}.json` |
| engine B, deformation-strength scan | `./run_lambda_scan.sh <pid to wait for, or 0>` (6 workers) | `out/lambda-scan/<event>--<ch>--<name>.json`, λ ∈ {0.25, 0.5, 2, 4} at N = 500 |
| engine 2, integer-power runs | `./run_engine2_int.sh` | `--int.json` (leading-pole prediction) |
| closed-form self energies | `cd engine2 && python -B se_closed.py ../out/engine2/se_closed.json` | 16 two-point partners |
| direct gluon/ghost-loop graphs | `cd engine2 && python -B tri.py D178,D077,D182,D081 --ch qq --routes qq-full --ev <event> --out ../out/handcheck` | needs the full n_l⁰ q q̄ route inventory of the scoping study |
| integer-power library controls | `cd controls && python -B intpower.py <oneloop binding dir> ../out/controls-intpower.json` (inside the Symbolica licence wrapper) | 24 families × 2 events |
| fixtures | `python -B assemble/collect.py <package dir>` (run from the working directory that holds `out/`; it locates the repository three levels above that directory) | `fixtures/evaluations.json` |
| comparison report | `python -B assemble/partners_table.py` | per-partner agreement of all evaluations |

Engine B and engine 2 share no code. Engine 2 also contains `se_closed.py`, which `tri.py` uses only for kinematics, spinors, Borns and SU(3) generators.

The package uses the engine-2 `v2` run (more nodes, larger t range, other ε circle) as the engine-2 value, and the `central` run only through the spread. `pyenv.sh` sets `PY` to an offline `uv run` with numpy, mpmath and sympy and one BLAS thread. The job lists for the workers are in `logs/`. The engines find the repository four directories above their own (`PPTTH_REPO` overrides this for engine B and engine 2).
