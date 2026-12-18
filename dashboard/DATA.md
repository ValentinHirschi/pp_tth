# Reading the pp → tt̄H dashboard

The opening comparison concerns the coefficient linear in the number of light flavours. At new momenta the quark calculation covers 77 of 87 terms on passing inputs and refuses the sum. The fixed 500 GeV event has results for 87 quark and 443 gluon graphs with precision qualifications. Both scales reuse that event, with top mass 173.3 GeV and Higgs mass 125 GeV.

## Which result is available?

Use **Results by channel** to choose new momenta or either benchmark. Each row separates Born × two-loop, the one-loop square and their double-virtual sum through ε⁰. The finite hard coefficient has a separate subtraction convention. The square already contributes to the quadratic coefficient.

**Central** flags the gluon nₗ² result. Its central projection and the joint warm timings are available. The uncertainty on the hard interference and its contribution to the total still need an independent check after subtraction. Reusing the renormalized uncertainty does not establish that bound.

**One-off setup by family** distinguishes reusable reductions and reconstruction rules, transport equations and boundary values. A direct integration can bypass transport. An open step needs work. Unknown means the evidence does not establish its status. A new point can still require path selection, contour checks, reconstruction, propagation and validation.

**Cost per point** separates the warm wall clock for both nₗ² channels together from single-channel and component measurements. The two medians use repeated calls at unchanged momenta on one thread. Pinning, CPU time and peak resident memory were unreported. There is no isolated full-channel clock to infer from those medians. Diagnostic timings have their own inputs, included operations and memory scope. A missing value means there is no matching measurement.

**Graph coverage** counts a partial graph as open. These counts describe the 500 GeV Born interference for nₗ¹ and nₗ⁰. They cannot measure progress on the amplitude or predict computation time. The 49 topology groups and 99 maximal integral families give overlapping views. The latter cover the 2,805 graphs with a maximal assignment. The gallery identifies the drawn graph, keeps counts within the selected channel and shows the setup for each subset in the detail view. A single drawing can serve both a topology and an integral family.

## Evidence and reproducibility

[generate.py](generate.py) validates the full scientific record and inventory in memory. [current.py](current.py) builds a compact schema 3 projection using the following inputs.

| Input | Checked content |
| --- | --- |
| [Current evidence](evidence/current.json) | Event definitions, coefficient availability, joint timing and selected diagnostic measurements |
| [Setup evidence](evidence/setup.json) | Twelve channel, power and term combinations, setup stages, graph assignments and exact-zero exceptions |
| [Catalogue](catalogue.json) | Published channel and observable status, evaluator revision and source references |
| [Family inventory](remaining/families.json) | Graph counts, progress and maximal family membership |
| [HEPKit manifest](remaining/renders/render-manifest.json) | Channel, graph identity, representative drawing and validated geometry |

The generator checks reviewed evidence hashes and compares each referenced input with its Git blob. The snapshot revision names the public base and supplies the UTC date. The separate latest science revision identifies the published evaluator. The drawing collection and family pipeline keep their own inventory revision.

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

The check compares all three generated files byte for byte. The Node rendering check verifies offline dependencies and element references. Its `--browser-script` option emits a self-contained control and overflow check for an already loaded dashboard. Exercise it in an isolated browser at desktop and 360 px widths. The script changes selections, opens details and returns to the overview.

When evidence changes, review the scopes, update the input digests, expected partitions and tests, then regenerate. Keep diagnostic measurements separate from whole-channel measurements. Review changes to the public projection before publication.
