# Reading the pp → tt̄H dashboard

The opening comparison concerns the coefficient linear in the number of light flavours. At new momenta the quark calculation covers 77 of 87 terms on passing inputs and refuses the sum. The fixed 500 GeV event has results for 87 quark and 443 gluon graphs with precision qualifications. Both scales reuse that event, with top mass 173.3 GeV and Higgs mass 125 GeV.

## Which result is available?

Use **Results by channel** to choose new momenta or either benchmark. Each row separates Born × two-loop, the one-loop square and their double-virtual sum through ε⁰. The finite hard coefficient has a separate subtraction convention. The square already contributes to the quadratic coefficient.

**Central** flags the gg nₗ² interference and sum. Their central values are unchanged. The [gluon error erratum](https://github.com/ValentinHirschi/pp_tth/blob/70e5c43cb5b2d108ef881b18839710bfb5376c7e/light_squared_double_virtual/HARD_ERROR_ERRATUM.md) explains why the scalar error estimates for the hard Born × two-loop interference and the signed sum have no general enclosure guarantee. The qualification applies to both HV and CDR. The one-loop square and quark channel are unaffected.

**One-off setup by family** distinguishes reusable reductions and reconstruction rules, transport equations and boundary values. A direct integration can bypass transport. An open step needs work. Unknown means the evidence does not establish its status. A new point can still require path selection, contour checks, reconstruction, propagation and validation.

**Cost per point** shows one nₗ² event in a fresh process. The opening link shows both channels together at 500 GeV. Follow it to compare single-channel and joint medians at both energies. Full nₗ¹ and nₗ⁰ events and the isolated one-loop square lack matching measurements. Quark diagnostic timings have their own inputs, operations and memory scope.

**Graph coverage** counts a partial graph as open. These counts describe the 500 GeV Born interference for nₗ¹ and nₗ⁰. They cannot measure progress on the amplitude or predict computation time. The 49 topology groups and 99 maximal integral families give overlapping views. The latter cover the 2,805 graphs with a maximal assignment. The gallery identifies the drawn graph, keeps counts within the selected channel and shows the setup for each subset in the detail view. A single drawing can serve both a topology and an integral family.

## How to read the timings

The [reviewed aggregates](evidence/current.json) for nₗ² use the public [500 GeV event](https://github.com/ValentinHirschi/pp_tth/blob/90353ff34376667fb352df4ebaadd2c52432a732/one_loop_squared/fixtures/squared_amplitudes_500gev.json) and [1 TeV event](https://github.com/ValentinHirschi/pp_tth/blob/90353ff34376667fb352df4ebaadd2c52432a732/one_loop_squared/fixtures/squared_amplitudes_1tev.json) with the [calculation at 90353ff3](https://github.com/ValentinHirschi/pp_tth/blob/90353ff34376667fb352df4ebaadd2c52432a732/examples/light_squared_double_virtual.rs). A private harness timed 11 fresh launches per selection on one pinned logical CPU of a shared Linux host. The executable cache was warm. Each launch evaluated one event for q q̄, gg or both. The joint run shared preparation and transport and returned two separate channel results. Its time was measured directly.

The review on 18 December 2026 covered 66 launches. For each of the six selections, the wall and worker CPU medians are the sixth values in two independently sorted lists. The two medians can come from different launches. The evidence stores wall time in nanoseconds and worker CPU time in microseconds. The page displays both in milliseconds to three decimal places.

* Wall time starts just before spawn and ends after the worker exits and `wait4` returns. It includes setup, input parsing, transport, projection, error propagation and output.
* CPU time adds worker user and system time within a launch. It excludes the launcher and supervisor. The build, output comparisons and independent gg infrared check ran outside the measured work.
* Lifetime peak RAM remains unresolved because the memory counters disagree. The evidence leaves `peak_rss_bytes` null.

The public files document the inputs and calculation. Regenerating the dashboard reads the reviewed medians from the evidence file. The private harness and individual launches are outside that reproduction.

**Repeated nₗ² calls after setup** uses the separate [public timing fixture](../light_squared_double_virtual/fixtures/timings.json). The example repeats a joint call 20 times on one thread at unchanged momenta. These warm wall medians exclude preparation of the weights, reading the starting data and writing the result. Core pinning, CPU time and peak RAM were unreported for this loop.

## Evidence and reproducibility

[generate.py](generate.py) validates the full scientific record and inventory in memory. [current.py](current.py) builds a compact schema 4 projection using the following inputs.

| Input | Checked content |
| --- | --- |
| [Current evidence](evidence/current.json) | Event definitions, coefficient availability, fresh process medians, warm joint calls and selected diagnostics |
| [Setup evidence](evidence/setup.json) | Twelve channel, power and term combinations, setup stages, graph assignments and exact-zero exceptions |
| [Catalogue](catalogue.json) | Published channel and observable status, evaluator revision and source references |
| [Family inventory](remaining/families.json) | Graph counts, progress and maximal family membership |
| [HEPKit manifest](remaining/renders/render-manifest.json) | Channel, graph identity, representative drawing and validated geometry |

The generator checks evidence hashes and compares each referenced input with its Git blob. The science snapshot at `70e5c43c` supplies the UTC date and the erratum. The separate `latest_science` field identifies published evaluator `e2930e39`. The measurement source at `90353ff3` has its own links. The generator also checks the timed event inputs, starting data and public example against that revision and its fixture manifest. The drawings and family pipeline keep their inventory revision.

The page fetches [data.json](data.json) and [drawings.json](drawings.json). Two priority drawings render immediately. The gallery resolves the rest by position in the sorted drawing keys. Each graph record stores its number, fixed-event status, nullable integral index, setup index and optional zero reason. All client counts derive from those records. The separate family pipeline remains an offline consistency check.

Run from the project root with Python, Git and Node available.

```sh
python -B dashboard/generate.py
python -B dashboard/generate.py --check
python -B -m unittest discover -s dashboard/tests -p 'test_*.py'
node dashboard/tests/top_cards_logic.mjs
node dashboard/tests/clarity_logic.mjs
node dashboard/tests/gallery_logic.mjs
node dashboard/tests/render_check.mjs
```

The check compares all three generated files byte for byte. The Node rendering check verifies offline dependencies and element references. Its `--browser-script` option emits a self-contained control and overflow check for an already loaded dashboard. Exercise it in an isolated browser at 320, 360, 768, 1040, 1041 and 1440 CSS pixels in both color schemes and with enlarged text. The script changes selections, opens details and returns to the overview.

When evidence changes, review the scopes, update the input digests, expected partitions and tests, then regenerate. Keep diagnostic measurements separate from whole-channel measurements. Review changes to the public projection before publication.
