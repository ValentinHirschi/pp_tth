# Updating the amplitude report

Use Python 3.10 or newer from this directory. The builder needs only the standard library. The entire report is in the generated HTML. JavaScript remembers the colour scheme and flags updates older than 36 hours.

## Daily edit

1. Edit `status.json`. Set `as_of` to the UTC observation time and add entries to `log` with `date` (YYYY-MM-DD), `time` (HH:MM UTC) and `text`. Omit the time if unknown. An optional `period` such as Morning preserves coarse dates. The last 24 hours end at `as_of`. Only entries wholly inside the window are marked. Up to three recent `highlight` texts appear at the top. Lower integer `priority` comes first (default 100), then newest first. Without highlights the latest entries appear. Add `limits` beside a comparison highlight and mark it with `"comparison": true`. The log opens with the five newest recent entries in time order.
2. Update affected amplitudes, map, groups and plans. Groups give description, total and calculated. Quark rows also give agreement. Use `"Running"` for unknown counts. Keep independent counts in group order. The quark `sample` supplies `{events}` and `{results}`. Keep the earlier failure beside the result. Edit `work.qqbar.next` for the package audit and `no_light.top_plan` for the top-loop sum. Keep numerical comparisons between the gluon test programs off the page, including the log and history.
   - Each `digits.rows` entry gives contribution name, label and CPU seconds at 16 and 30 digits. Use a positive number, a range `[low, high]` or two nulls if unmeasured. Keep the timed order and sample in `digits.sample`.
   - In `no_light`, each `parts` row gives label, graph count and status at 500 and 693.2 GeV. In `progress` count groups with values at the two events in `done` and `finished`. Count second values at 693.2 GeV in `second`. Use `single_set` for groups with only one point set at new events. Review `any_event`, `limit` and `next` when timings change. At 500 GeV the four `second_values` counts must sum to the leading-colour total. Each `closure` row gives closed, tried and total.
   - Keep released counts unchanged until release. Update `all_colours.morning` and `since_noon` with the count at noon and additions since then. Date the split in `daily`. Record the cumulative total in `history.all_colours`. Check `inventory` against the earlier and new graph sets. Record observations even when unchanged. The last seven recorded dates appear.
3. Keep copy public and plain. Use `{n0}`, `{n1}`, `{n2}`, `{mixed}`, `{h2}` for flavour terms, `{N2}` and `{Nnl}` for leading colour and `{qq}` for the quark channel. The introduction gets `{pole_time}` from the fresh four-pole median. Use `{1.2e-8}` for scientific notation. Check for private information, unpublished results and overstated claims. Automated checks catch common patterns only.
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
