# Updating the amplitude report

Use Python 3.10 or newer from this directory. The builder needs only the standard library. The entire report is in the generated HTML. JavaScript remembers the colour scheme and flags updates older than 36 hours.

## Daily edit

1. Edit `status.json`. Set `as_of` to the UTC observation time. Add `log` entries with `date` (YYYY-MM-DD), `time` (HH:MM UTC) and `text`. Omit unknown times. Use `period` for coarse times. The page marks entries wholly in the last 24 hours, shows five recent entries and selects up to three recent `highlight` texts by lowest `priority` (default 100), then newest first. Without highlights it uses the latest entries. For comparisons set `comparison` to true and supply `limits`.
2. Update affected data and plans.
   - Keep `intro`, `amplitudes`, `map`, `digits` and `work.qqbar` consistent with `quark_released` and the public call in `release`. Earlier states belong in test fixtures. Keep the three tests together. Its optional short public `commit` and `time` (24 Dec 2026 UTC, HH:MM) default to null. The time adds the release to the log automatically.
   - Keep `gluon_test` and `work.gg.next` consistent. Supply `frozen` (HH:MM:SS), `drawn` and `running` (HH:MM) for 24 Dec 2026 UTC. The start time adds a log entry. Keep event details, reserve counts and results off the page.
   - Each group gives a description, total and number calculated. Quark groups also give agreement. Keep independent counts in group order. Each `starting.rows` entry gives the channel, total graphs, equal and incomparable counts.
   - In `no_light`, update `any_event`, `acceptance`, `poles`, `uncertainty`, `limit` and `next` together. Check `parts`, `progress` and `second_values` by event. For `finite`, give event, structure, relative difference as a scientific-notation string and difference in units of summed errors. Supply all three structures at both events.
   - In `no_light.all_colours`, add `morning` and `since_noon` to get the cumulative count. Update `daily`, `newest`, `outlook` and `history.all_colours` accordingly. Record observations even when unchanged. The last seven recorded dates appear.
3. Use plain public language. Use `{n0}`, `{n1}`, `{n2}`, `{mixed}`, `{h2}` for flavour terms, `{N2}` and `{Nnl}` for leading colour, `{qq}` for quarks and `{1.2e-8}` for scientific notation. The introduction gets `{pole_time}` from the fresh four-pole median. Check for private information, unpublished values and overstated claims.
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
