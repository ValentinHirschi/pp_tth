# Updating the amplitude report

Use Python 3.10 or newer from this directory. The builder needs only the standard library. The entire report is in the generated HTML. JavaScript remembers the colour scheme and flags updates older than 36 hours.

## Daily edit

1. Edit `status.json`. Set `as_of` to the UTC observation time and add entries to `log` with `date` (YYYY-MM-DD), `time` (HH:MM UTC) and `text`. Omit the time if unknown. An optional `period` such as Morning preserves coarse dates. The last 24 hours end at `as_of`. Only entries wholly inside the window are marked. Up to three recent `highlight` texts appear at the top. Lower integer `priority` comes first (default 100), then newest first. Without highlights the latest entries appear.
2. Change the affected amplitude, map cell, group counts, checks and next steps together. Each group lists its description, total, calculated count and count with a second calculation in agreement. Use `"Running"` for work with no count yet. Keep the independent counts in the same group order. Keep the second quark test verdict distinct from later comparisons. Each comparison lists the reference, event count, value count, limit in summed errors and count above that limit. Record each day's observations in `history`, including unchanged totals. Leave unobserved days out. The table shows the last seven recorded dates.
3. Keep copy public and plain. Use `{n0}`, `{n1}`, `{n2}`, `{mixed}` and `{h2}` for flavour terms and `{qq}` for the quark channel. Use `{1.2e-8}` for scientific notation in prose and plain strings like `"1.2e-8"` for gluon precision estimates and finite-part estimates. Review all text for private information, unpublished results and overstated claims. Automated checks catch common patterns only.
4. Rebuild and test, inspect the changes and commit the intended files.

```sh
python -B build.py
python -B -m unittest discover -s tests
git add -- status.json index.html
git diff --cached -- status.json index.html
git commit --only -m "Update amplitude report" -- status.json index.html
```

## Timing updates

Optionally place a public `pp-tth-performance-v1` file at `performance.json` before building. Include it in the same review and commit. Use seconds for CPU, wall and setup times, MB for peak memory, fractions for relative errors and JSON null for missing measurements. Any measurement for an amplitude replaces all older timings for that amplitude. Supply all intended channels and settings together. Keep independent stress-test limits in the amplitude’s `limit` field. One loop uses the released `default` rows. For gluon two-loop poles, `default` measures two poles in one call and `normal` all four HV poles in two. Within the same amplitude, channel, setting and call type the largest sample wins. Review each amplitude’s `conditions` when replacing the file. Raw benchmark notes stay in the input. Pair CPU samples with energies in ascending energy order. Joint calls have their own rows. Without this file the labelled older measurements remain visible.

## Files

The page uses only `index.html`, `dashboard.css`, `dashboard.js` and the two fonts. Keep their licences and the existing service files. No restart is needed.

See [DATA.md](DATA.md) for how to read the page. The new page does not use `generate.py`, `current.py`, `data.json`, `drawings.json`, `catalogue.json`, `family-pipeline.json`, `livered.json`, `evidence/`, `remaining/` or the previous tests (`tests/*.mjs`, `remaining_fixtures.py`, `test_progress.py`, `test_remaining.py`, `test_top_cards.py`). These are historical inputs and tools. The server still references `observe_campaigns.py`.
