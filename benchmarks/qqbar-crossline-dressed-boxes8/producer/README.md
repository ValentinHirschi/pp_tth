# Producer source for the published values

**GAUGE-DEPENDENT SUBSET.** These scripts compute single Feynman-gauge graphs. Nothing physical is built from them.

The Python files and job lists here are the producer's, **verbatim**. Each is pinned in [`../fixtures/pins.json`](../fixtures/pins.json) to the SHA-256 recorded in the producer record (`qqbar-crossline-dressed-boxes-eight.json`, SHA-256 `b2651f42d412a1011a0eb92b5c80070d4942c6ca56bc1b68936411a817af8e3a`). The one exception is `src/jobs.txt`, which is not in the record's file lists; its hash was taken at release. Only `rerun-values.sh`, `compare-rerun.py` and this README were written by the release steward.

The layout is the producer's: the pilot directory (`src/`, `runs/census.json`, `kernel.md`, `protocol.md`) with the eight-route stage in `eight/`. All paths in the code are relative. `src/pair.py` reads the public inputs from `ref/benchmarks/qqbar-bridge-partners/fixtures/`. `rerun-values.sh` points `ref` at this repository after checking the three pinned public files.

## What reproduces what

| step | code | output |
|---|---|---|
| route A, D113 and D120 | `src/run.py` with `src/jobs.txt` (the pilot) | `runs/A/<graph>_<event>_<part>_<tag>.json` |
| route A, the six and the conjugated-event runs | `eight/src/run8.py` with `eight/jobs_all.txt` | `eight/runs/A/...` |
| imported modules | `src/pair.py`, `src/numer.py` (HV Dirac traces), `src/secdec.py` (sector decomposition, contour deformation, ε circle), `src/amp.py`, `src/poles.py`; `eight/src/common8.py`, `eight/src/amp8.py` (generalised Ward reduction), `eight/src/poles8.py` | |
| published value | colour × n80 Laurent coefficient; allowance abs(colour) × max(variant spread, 3 abs(n80 − n64)); other charts by exact transport | done by `../verify.py` from `../fixtures/route-a-laurent.json.gz` |

```
PY='uv run --offline --no-project --with numpy --with mpmath --with sympy python -B' bash rerun-values.sh /path/to/workdir       # 32 central jobs
PY=... bash rerun-values.sh /path/to/workdir all                                  # all 270 route-A jobs
PY=... bash rerun-values.sh /path/to/workdir central '^D119 archived500 metric'   # one job
python3 -B compare-rerun.py /path/to/workdir
```

Nothing is written inside the package: the sources are copied to the work directory first. The release steward reran one job (`D119 archived500 metric n80`, 88 CPU-s): its Laurent coefficients are **bit-identical** to the pinned ones (`compare-rerun.py`: 0.0).

Producer costs, single-threaded: about 8.5 CPU-min of route A per graph and event (all variants and the integer-power part), 1.4 CPU-min route L, 2.5 CPU-min route B and RB-long; about 4 CPU-h in all.

## Left out, and why

| producer file(s) | why not here |
|---|---|
| `eight/src/assemble8.py`, `src/assemble.py`, `build_notes8.py`, `make_milestone8.py`, `src/make_milestone.py` | They assemble the producer record from about 300 run outputs, including private review files outside the workspace. `make_milestone8.py` carries host-specific search terms in its own privacy filter. The published values follow from route A alone, and `../verify.py` performs that assembly from the pinned Laurent coefficients. |
| `env.sh`, `src/runjobs.sh`, `eight/src/runjobs8.sh`, `eight/src/queue.sh` | Job runners. They contain a host-specific absolute path, or they wait on process ids. `rerun-values.sh` replaces them. |
| `eight/src/runL.py`, `secdecL.py`, `testL.py` (route L); `src/rb.py`, `src/rbl.py`, `eight/src/rb8.py`, `rbdiag8.py` (route B, RB-long); `negctl*.py`, `signcheck8.py`, `test8.py`, `test_*.py` | Producer checks, not values. Their results are in `../fixtures/producer-record-excerpt.json` (`checks`, `negative_controls`), including the four failed checks. |
| `src/ml/`, `eight/src/ml8.py` (MadLoop control) | Need MG5_aMC 3.7.0, gfortran and make. The control is described in the main README; the verifier does not require it. |
| `eight/src/olm8.py` (oneloopmaster scalar boxes) | Needs the oneloopmaster Python adapter (Symbolica-based, licensed). Described, not required. |
| `src/colour_pair.py`, `eight/src/colour8.py`, `colour8p.py` | Colour check. `../verify.py` recomputes the colour from the census with exact SU(3) invariants. |
| run outputs (`runs/A/*.json` with the ε-circle values, diagnostics, logs) | Large. The Laurent coefficients of every run that enters a published value or the charge-conjugation check are in `../fixtures/route-a-laurent.json.gz`, each with the source file's pinned SHA-256. |
