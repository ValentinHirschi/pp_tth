# Updating the amplitude report

Use Python 3.10 or newer from this directory. The builder needs only the standard library. The entire report is in the generated HTML. JavaScript remembers the colour scheme and flags updates older than 36 hours.

## Daily edit

1. Edit `status.json`. Set `as_of` to the UTC observation time. Add `log` entries with `date` (YYYY-MM-DD), `time` (HH:MM UTC) and `text`. Omit unknown times. Set `folded` to true to keep an entry under **Other entries**. Use `period` for coarse times. The page marks entries wholly in the last 24 hours, shows up to three recent entries and selects up to three recent `highlight` texts by lowest `priority` (default 100), then newest first. Without highlights it uses the latest entries. For comparisons set `comparison` to true and supply `limits`.
2. Update affected data and plans.
   - Keep `intro`, `amplitudes`, `map`, `digits` and `work.qqbar` consistent with `quark_released` and the public call in `release`. Update the follow-up in `release.patch` separately from the original release time and commit. Keep the visible Born warning in `duplicate_digits` and the planned behaviour in `duplicate_policy`. Earlier states belong in test fixtures. Keep the three tests together. Its optional short public `commit` and `time` (24 Dec 2026 UTC, HH:MM) default to null. The time adds the release to the log automatically.
   - The 24 Dec blind gluon verdict in `gluon_test` leads recent news and remains in the dated log under **Other entries**. Keep its event counts intact. Comparison and cause times add separate log entries. Keep `work.gg.news`, `record`, `finding`, `public_check` and `method` consistent. Update `status` and `first_limits` together for safety controls and approval. Keep the public-event and nonblind limits with every later comparison. Count only graph values for the two versions compared. Keep the three undecided values and incomplete outcome with the 08:35 comparison. In `work.gg` describe the differences, limits, open questions and next steps. Distinguish the blind four-graph check from the later trial at the known event.
   - Quark groups give description, total, calculated and agreeing counts. Keep independent counts in group order. Each `starting.rows` entry gives channel, total, equal and incomparable counts.
   - In `no_light`, review `any_event`, `runtime`, `sample`, `threshold`, `acceptance`, `before_release`, `limit`, `light_code` and `next` together. Check `parts`, `progress` and `second_values` by event.
   - Keep the first two published events in `finite`. Set `third_event` to null while pending or supply all three rows in order (`CF`, `CA`, `d33`). Each row gives event number, structure, relative difference, difference in units of summed stated errors and published relative error. Use scientific-notation strings for the two relative quantities. Include `third_time` (24 Dec UTC), `third_news` and `third_notes` for the third event. Its comparison adds a headline and a log entry. Review the pole and uncertainty notes with each comparison.
   - Set `no_light.all_colours.first` for the 126 new graphs. The builder adds 327 earlier nonzero graphs for the first bar. Set `no_light.checks.graphs` for the 453 nonzero graphs and split it into `individual`, `paired` and `grouped`, counting graphs throughout. Update each observation’s UTC date and time. The bars and daily series follow those fields. Keep earlier log counts fixed at their observation times, including 385 at 08:17 and 396 at 09:28 UTC on 25 Dec. When a day changes, save the previous **full** counts in `history.all_colours` and `history.checked`. Keep the 24 Dec first count of 434. Only the last seven dates appear. Update the blind subset in `no_light.repeats` separately, with separate counts for graphs repeated (`graphs`) and matching the stated accuracy (`agreeing`). Record the accuracy relative to graph size. D382 is the single exception. Review the exception and validation together if that changes. Review open families, pole tests, the 1% rule in `open_gap` and `sum_plan`, and plans.
3. Use plain public language. Use `{n0}`, `{n1}`, `{n2}`, `{mixed}`, `{h2}` for flavour terms, `{N2}` and `{Nnl}` for leading colour, `{qq}` for quarks, `{final}` for the final state, `{mt}` and `{mh}` for masses and `{1.2e-8}` for scientific notation. Check for private information, unpublished values and overstated claims.
4. Rebuild and test, inspect the changes and commit the intended files.

```sh
python -B build.py
python -B -m unittest discover -s tests
git add -- status.json index.html
git diff --cached -- status.json index.html
git commit --only -m "Update amplitude report" -- status.json index.html
```

## Timing updates

Optionally place a public `pp-tth-performance-v1` file at `performance.json` before building. Include it in the same review and commit. Use seconds for CPU, wall and setup times, MB for peak memory, fractions for relative errors and JSON null for missing measurements. Any measurement for an amplitude replaces all older timings for that amplitude. Supply all intended channels and settings together. The optional `quark_sample` carries the package’s own `measured_utc` and `points` on the same machine. Supply its four `quark_nl1` rows using `default` and `digits=16`, each fresh and loaded. Keep earlier stress-test limits separate. One loop uses the released `default` rows. The gg pole API now returns all four HV poles by default. The timing file retains earlier labels. Use `normal` with a note starting “One call, all four poles” and `default` with “Option tree_poles_only:” for just the two highest poles. The builder rejects inconsistent labels. Within the same amplitude, channel, setting and call type the largest sample wins. Review each amplitude’s `conditions` when replacing the file. Raw benchmark notes stay in the input. Pair CPU samples with energies in ascending energy order. Joint calls have their own rows. Without this file the labelled older measurements remain visible.

## Files

The page uses only `index.html`, `dashboard.css`, `dashboard.js` and the two fonts. Keep their licences and the existing service files. No restart is needed.

See [DATA.md](DATA.md) for how to read the page. The new page does not use `generate.py`, `current.py`, `data.json`, `drawings.json`, `catalogue.json`, `family-pipeline.json`, `livered.json`, `evidence/`, `remaining/` or the previous tests (`tests/*.mjs`, `remaining_fixtures.py`, `test_progress.py`, `test_remaining.py`, `test_top_cards.py`). These are historical inputs and tools. The server still references `observe_campaigns.py`.
