# Updating the pp → tt̄H dashboard data

[catalogue.json](catalogue.json) names a reviewed Git commit and the evidence for each milestone. [generate.py](generate.py) reads files from that commit's Git object database and produces the public [data.json](data.json). It uses Git and the Python standard library. The generator reads neither the native campaign caches nor the network.

## Publish a scientific result

1. Commit the validated numerical artifact and its conventions in the project. Copy the full commit ID from `git rev-parse HEAD` into the catalogue's `revision`.
2. Register a source in `sources`, using an ID, a readable title and a repository-relative path. Give existing measurements a full source `revision` to retain their original evidence when the snapshot advances. The generator verifies that each source revision is an ancestor of the snapshot. Give literature sources a versioned HTTPS URL.
3. Edit the relevant `milestones`, `stages` or `checks` entry. Record the observable, event, flavour normalization, external-state scheme and measured scope when they affect the interpretation. Include any shared inputs, overlaps or unmeasured costs. The matrix contains exactly one cell for each of the two channels, three flavour powers and three observables.
4. Regenerate and check the result from the repository root.

```sh
python3 -B dashboard/generate.py
python3 -B dashboard/generate.py --check
git diff -- dashboard/catalogue.json dashboard/data.json
```

The served scientific view reads `data.json` beside the dashboard page. The representative drawings are written to `drawings.json` (coordinates rounded to 0.1 of a viewBox unit, whitespace and comments removed), which the page loads after the cards and tables have rendered; `data.json` keeps the list of drawn graphs (`drawing_ids`). `generate.py --check` compares both files. Publish the regenerated file with the updated catalogue. A dashboard-only commit can be newer than the scientific evidence it displays. `snapshot.timestamp` is the pinned scientific commit time in UTC. A repository source's `date` is its last commit date up to that revision. A measurement can be older than either date. Each source link opens the exact version read.

## Catalogue fields

| Field | Meaning |
| --- | --- |
| `schema_version`, `revision`, `scope` | Version 1, full scientific Git commit ID, physical target. |
| `sources` | Rows with `id`, `title` and either a tracked file `path` or a published `url`. |
| `milestones` | Each row has `id`, `channel` (`gg`, `qqbar`), `flavour` (`n_l^0`, `n_l^1`, `n_l^2`), `observable` (`two_loop_born`, `one_loop_square`, `double_virtual`), `status`, `scope`, `summary` and `source_ids`. |
| `stages` | Each row has `id`, `stage`, `workload`, `summary`, `measurements` and `source_ids`. Timings include their process, precision, input and cache state as applicable. |
| `checks` | Each row has `id`, `kind`, `label`, `summary`, `measurements` and `source_ids`. `external` uses a published or external reference, `independent` uses a separate numerical or analytic route, and `internal` uses shared inputs or compares repeated evaluations. |
| `campaigns` | Dated fallback observations for `gg`, `qqbar` and `d099`, each with a label, stage, summary, UTC observation time, known checkpoint time or null, measurements and source IDs. |

`complete` applies to the entire indicated finite coefficient at the stated events and scheme. `partial` identifies a released subset of the coefficient. `open` means that the indicated finite coefficient is unavailable. An externally published target, an isolated master or a graph count alone does not complete a coefficient. The physical double virtual includes one Born–two-loop interference and one one-loop square. Its quadratic-light component already contains the quadratic term of the square.

Any result row can include `event` and `convention`. A measurement has a `label`, `unit`, `kind` and either a `ref` into a cited JSON or gzip-compressed JSON source, or a numerical `value` transcribed from a cited table. Measurement kinds are `wall`, `cpu`, `count`, `accuracy` and `other`. A missing cost takes `value: null` and a short `detail` explaining what the receipt actually measured.

A reference starts with its source ID, followed by dictionary keys, list indexes or an object that must uniquely identify one list entry. The public JSON stores machine numbers. A referenced decimal string is rounded to binary64 for display, and the linked source preserves its full precision. Optional `scale` converts the source number into the displayed unit. The following measurement reads the quark-channel sum for one event and scheme. In this fixture index 4 corresponds to ε⁰.

```json
{
  "label": "500 GeV UV-renormalized sum",
  "kind": "other",
  "unit": "GeV⁻²",
  "ref": ["dv-values", "rows", {"event": "archived_500gev", "channel": "qqbar", "scheme": "renormalized"}, "double_virtual_hv", 4]
}
```

For an isolated replay, export the dashboard files from a released commit. Supply the original repository's Git object database so the generator can verify the pinned sources and their dates. This works without a scientific working tree, a Rust build or campaign files.

```sh
repo_objects=$(git rev-parse --absolute-git-dir)
replay_dir=$(mktemp -d)
git archive HEAD dashboard | tar -x -C "$replay_dir"
GIT_DIR="$repo_objects" python3 -B "$replay_dir/dashboard/generate.py" --check
```

## Remaining-work inventory

The "Remaining work, graph by graph" section shows the progress of every Born × two-loop cell in graphs, further down the page after the coverage cards, the programme pulse and the LiveRed section (owner requests, board #250 and #255; the coverage cards moved to the top on 16 Dec 2026). Its inputs are public copies of the remaining-work inventories, committed in `dashboard/remaining/`: graph views with schema `pp-tth-remaining-inventory-v1`, plus an optional method view `pp-tth-remaining-ingredients-v1`. Before committing, the copies are stripped of internal task keys and private file names. When the directory is absent, `data.json` has no `remaining` block and the page hides the section.

| File in `dashboard/remaining/` | Content |
| --- | --- |
| `<milestone id>.json` | Graph view for each Born × two-loop cell whose milestone is `partial` or `open`, e.g. `gg-two_loop_born-0.json`. A complete cell takes no file. |
| `<milestone id>-items.jsonl` | Per-graph table: `graph_id`, `name`, `family`, `status`, and for an in-progress graph one public `note` (`computed privately; independent review pending` or `production running`). Optional, but then on every graph: `group` (a treatment group of `families.json`) and `integral_family` (the maximal family id, given exactly for graphs in `two-loop-families`, else null); per cell they must reproduce the group and maximal-family progress of `families.json`. `waits_on` with `since` (YYYY-MM-DD) says in plain prose what an in-progress graph waits on (required for in-progress graphs, allowed for partial ones, absent otherwise; no task keys, job or account numbers, hashes or file names). The generator recounts every family from it, the page lists a family's graphs when it is opened, and the "Find a graph" box searches it across all cells. The page splits the in-progress graphs by their note: `production running` counts as being computed, the other note as computed and awaiting review or release; partial graphs with a `waits_on` are shown as partial graphs with further work in flight. |
| `families.json` | Families view (`"view": "families"`): the same graphs partitioned once into treatment groups and, for those that need a two-loop integral family, into maximal families. Every count carries one of the declared `labels`. Optional, but then on every maximal family: a readable `title`; `reduction` and `masters`, each with a `state` (not started, plan, pilot, production, done, public) and a plain `detail`; master `counts` under the unaudited label (until an audit by another worker is on record) and, where they exist, `published` counts; `in_flight` items in plain prose with a `since` date; `completed` public items pinned like any public entry (for example a released sector reduction, which moves no graph count); `unlocks` (step in the order of attack and graphs it newly unlocks, unaudited); a `representative_graph` (`id`, `name`, `cell`, checked against the cell's list); and `inventory_families` (graphs per cell and inventory family, which must equal the per-graph table). The page lists these families with work first, then the most graphs, and links them both ways with the inventory families. `totals.masters` may carry an `audit` by another worker (record name and SHA-256, verdict, a plain `statement`, an `estimate`, the audited upper counts and a non-empty `not_checked` list); it then carries the `audited_upper` label, the producer's count stays in the data, and no audited upper count may exceed it. |
| `history.jsonl` | Dated progress log (`date`, `origin_main` of the update, `inventory_as_of`, the four counts). A line is appended for a cell only when its counts or its inventory change, never at an update that moves nothing. Lines are never rewritten or back-filled; the repeated lines of 10 Dec 2026 written before this rule stay. `data.json` carries the full log (`history`) and `history_changes`: one entry per cell and distinct state, with the lines it collapses and the change since the cell's previous entry. |
| `ingredients.json` | Optional method view: reductions, boundaries, transport, numerators, renormalisation and assembly. Not published at present. |
| `renders/render-manifest.json`, `renders/*.svg` | HEPKit drawings, one SVG per representative graph. The manifest holds a list (top level, or under `renders`) of `{cell, graph_id, file, sha256}`. `cell` may be omitted when the graph ID is unique. |
| `renders/missing.json` | Representative graphs that deliberately have no drawing yet, with the public reason. The page shows a "No drawing yet" placeholder for them. |

**Family pipeline.** An optional `pipeline` object in `families.json` gives a `label` and `records`. Each record names a maximal family, a stage (`numerators`, `reduction`, `differential_equations`, `boundary`), a state (`partial` or `public`) and the public commit and path that establish it. A stage without a record is "not started"; work in flight never sets a state. The stage ids and the three states are unchanged since 10 Dec 2026; since 11 Dec 2026 the titles and meanings follow the combined reduction strategy: Numerators (exact Born-projected numerators and exact demand word lists of the family, per crossing chart), Combined reduction (numerator-coupled IBP reduction to master integrals: demand-driven word tables or direct Born-projected master-coefficient reduction, select-once/restore-only), Differential equations (of the master integrals, with transport across crossing charts) and Boundary values (at a starting point, carried to the physical points). An optional `strategy` object (`title`, `summary`, `items`) says how the reductions are organised. Each item has a kebab-case `id`, a `title`, a plain `text` and a `basis`: `public` items cite at least one public entry (commit and path, pinned like any public entry); `not yet public` items describe work in flight, cite nothing and set no state. Strategy text carries no account labels, scheduler words or e-mail-like strings. Since 12 Dec 2026 an item may also carry a short `track` (at most 24 characters, for example `RustRed` or `LiveRed vs PreRed`) and a one-line `headline` (at most 200 characters), under the same text rules. The generator copies the validated block into `data.json` and `family-pipeline.json`, and the page shows it at the top of the integral-family block. The items with a headline also form the "Production approaches" summary card below the coverage cards, next to the public graph-progress card (counted from the per-graph tables); items that are `not yet public` are badged "internal R&D / not yet public" there and in the strategy block. The generator writes [family-pipeline.json](family-pipeline.json): one row per maximal family in the order of attack (the greedy order of the family study, which must number the families 1 to N once each), with the four stage states, their records and the graph progress. The page shows the same states in the integral-family list in place of the former reduction and master-integral states. `generate.py --check` compares this file too.

**Gauge-dependent marker.** Each overview row of a Born × two-loop cell carries `gauge_dependent` when some of its complete graphs lie in families whose public text calls the results a gauge-dependent subset (or gauge- and reference-dependent, or not gauge invariant). The per-graph table has no such flag, so `complete_upper` counts every complete graph of those families and is an upper bound. The overview bar shows it as a marker.

To publish an update, refresh the copies, append a line to `history.jsonl` for each cell whose counts or inventory changed, then regenerate and check:

```sh
python3 -B dashboard/generate.py
python3 -B dashboard/generate.py --check
python3 -B -m unittest dashboard/tests/test_remaining.py
```

`generate.py` validates the copies and fails, including under `--check`, on any of the following:

- **Status vocabulary.** A status outside `complete`, `partial`, `in_progress`, `not_started`. A family marked `complete` or `not_started` whose progress says otherwise.
- **Partition.** Family counts that do not sum to `total.count`. A `progress` that does not sum to its `count`. A consistency block that does not record the same sum with `equals_total: true`, the `unclassified` family's count and `overlaps: []`. A `status_totals` that disagrees with the families.
- **Overlap.** A duplicate family ID. A representative graph listed in two families. An items table that lists a graph twice, disagrees with a family's progress, or gives a note other than the two public ones (or a note on a graph that is not in progress); an in-progress graph without `waits_on`, a `waits_on` on a complete or not-started graph, or per-graph groups and integral families that disagree with `families.json`.
- **Families view.** Per-cell counts that differ from the graph views. Treatment groups or maximal families that do not partition the graphs, cell by cell. Master totals without the `unaudited producer count` label and without an audit, an audited upper count above the producer's or an audit that does not say what it did not check, or per-family graph counts without the `assigned` label. Exact zeros without a public record that are not `not_started`.
- **History.** A missing file, lines out of date order, a newest line per cell that differs from the counts shown, or a line that repeats the previous line of its cell (same counts, same inventory), except the legacy repeats of 10 Dec 2026.
- **Missing source.** A count without at least one source pinned to a full 40-hex commit. A cited path that is not tracked at its commit. A cited commit that is not an ancestor of the inventory's `as_of.origin_main`. A `sha256` that does not match. A measured cost without a value in `s`, `CPU s` or `GiB`, or without its source.
- **Drawings.** A representative graph that has no render and is not listed in `missing.json`. A family with no drawing at all unless all of its representatives are listed. A listed graph that does have a render. A render that belongs to no representative. An SVG that is not well-formed, lacks a `viewBox`, declares a DOCTYPE, exceeds 256 KiB, or contains elements, event handlers, `href`s or CSS that reach outside the drawing.
- **Files.** A missing graph view for a partial or open Born cell. An inventory file for a complete cell.
- **Graph names.** Names such as D0544 are per cell: the same name is a different graph in another cell or generation. A name in a cell's displayed text that is not in that cell's list. A name that sits in another family of the cell, or a name qualified with another cell (written `gg nₗ¹ graph D0937`), without an entry in the cell's `graph_references` (`name`, `cell`, `graph_id`, `why`) whose stable id carries that name in that cell's list. An unused declaration. In `families.json`, any unqualified name. Names inside file names are not references.

The generator expands the inventories' path shorthand: `a; b` lists several files, `dir/{x,y}/f` expands braces, and a trailing `/` names a tracked directory. A source with `commit: null` is private evidence. It counts in `private_sources` but is never linked, and every count still needs one pinned source. Internal task keys in work-in-progress entries are never copied to `data.json`. Each entry is tagged `in_review` or `in_production` only when its own wording says so.

The overview lists all six Born × two-loop cells. A cell with a graph view shows its total and four counts; a complete cell shows no count, because no public census file is pinned for it. The one-loop square is shown as a separate line from its six milestone statuses. The generator sorts each cell's families, and the maximal families, least complete first. The 18 milestone statuses are never read from or changed by the inventory, and no sum is presented as a channel or amplitude total.

Drawings are embedded once in `data.json` (`remaining.drawings`, keyed by stable graph ID), because the origin serves only a fixed list of files. Each family row shows its first drawn representative as a lazily decoded `data:` image without any click. Opening a family shows its other drawings and builds its per-graph list. Images in `data:` URLs cannot run script.

The tests in `dashboard/tests/` use synthetic fixtures written to a temporary directory (`remaining_fixtures.py`). Never copy fixtures into `dashboard/remaining/`. `render_check.mjs` drives a headless Chromium over the DevTools protocol against a local preview of the page, at four widths. It checks for horizontal scroll and external requests. It checks that every collapsed family row shows a drawing, or the declared placeholder, and that the overview's four numbers and bar segments add up to each total. It also checks keyboard access to families, drawing decoding, and that the per-graph lists cover every graph.

## Top coverage cards: event view, workflow and per-point timings

Since 16 Dec 2026 (owner request) the two coverage cards are the first section under a compact header. They show the **archived 500 GeV event** by default; a toggle switches to the **two-event ledger**, the catalogue statuses unchanged. The event view is derived in the page and never written back: a Born × two-loop cell is shown complete at 500 GeV only when its public per-graph census has every graph complete, and the nₗ¹ double virtual only when the `double-virtual-nl1` critical-path component in `livered.json` is complete at 500 GeV, both nₗ¹ Born cells of its channel are complete there and the milestone cites the `nl1-archived500-dv-*` sources (release 8603879a, shown as "qualified" with its documented qualifications). Every cell whose two statuses differ names the other one in the card, in its accessible label and in the detail panel; the 1 TeV event, other phase-space points and arbitrary-point evaluation are never shown complete.

A four-step strip below the cards names the present family-based workflow (signed Born projection, shared family reduction, RustFlow AMF boundary, kinematic transport), each with the basis chip of its strategy item. Each card lists representative per-point timings read from `stages` (`nl2-hot`, `positive-transport-gg` / `-qqbar`, `nearby-amplitude`) and, for gg only, from the LiveRed block (`kpis` `livered-t1`, `livered-s127` and the RustFlow pipeline stage, labelled conditional and internal). Each row states measured, component, conditional or not measured, its unit (wall, CPU or CPU-s per point) and its sample; the last row states that no full two-loop per-point time exists for an nₗ¹ or nₗ⁰ coefficient and that no row is added or scaled to one. The label and value of every row stay visible, with a short scope phrase; the sample, scope and source sit in a native `<details class="timing-detail">` per row. Scopes, read from the LiveRed block: the T1 figure (47.025 CPU-s per point median, 60.406 mean) is one sector, sector 255 of the planar T1 family (D0935 + D0936), over n = 7 warm sampled points at 473–2,400 GeV, not a channel rate and not a full two-loop amplitude; the sector-127 figure (41.64 s) is a single-input surrogate test at the archived 500 GeV point with 26 surrogate seed words, not a rate across events; 21.2–22.4 s wall per event is the actual measured complete one-loop interference for gg and q q̄ together (one run, three nearby events, not split per channel). The same scope line follows the T1 and sector-127 LiveRed cards and the LiveRed programme pillar. `tests/test_top_cards.py`, `tests/top_cards_logic.mjs` and `tests/clarity_logic.mjs` check this without a browser; `render_check.mjs` checks the rendered order, default view, toggle and timing rows.

## Current counts versus recorded prose (clarity pass, 16 Dec 2026)

Counts on the page are derived at render time from the per-graph census in `data.json` (`remaining.cells`, `remaining.families.maximal_families`). Prose that earlier releases wrote into `data.json` or `livered.json` is shown verbatim, never rewritten; where it quotes a count the census no longer supports, the page shows the derived figure beside it and keeps the prose as dated, labelled history. Each check compares numbers in one named field only:

- LiveRed coverage card footer: written from the census (nₗ¹ open graphs by name if any, nₗ² status from the milestones, nₗ⁰ open by channel).
- "N-graph gg nₗ¹ sum" in a critical-path component scope, a strategy item or an approach headline: when N differs from the gg nₗ¹ cell total, a "Dated" note gives the census count.
- Maximal-family counts quoted in calibration items, component notes and strategy items (`M… N public`): flagged only when N matches neither the family's public total nor its public count in one cell (ratios such as "196 / 214 public" are not read), with the census per channel and the snapshot commit.
- Family-scoping caveat ending "so N are open now": when N differs from the census, the census open count leads and the running tally moves into a disclosure dated by the releases it names.
- Diagram classes (`remaining.cells[].families[]`): the row reads "Now: k of N complete · m open (…)" from the tally; the recorded "Remains" text sits in a disclosure dated by the inventory, with a note when it quotes "j of N" for the class size and j differs from the tally. "In review" / "In production" tags show in the row only while the tally has graphs in progress; otherwise the work items are listed as recorded work notes with the tally stated.
- Maximal families: a pipeline stage recorded as "not started" while graphs of the family are public through graph-level releases reads "no family-level record" (unreported in this snapshot), never a completion; stages with a public record keep their state, and families with no public graph keep "not started". Work recorded in flight on a family whose graphs are all public moves to "Earlier work notes" with its date.
- The programme pill and masthead name the **science revision** (the commit whose public releases are counted) and say the page is a static snapshot; the dashboard record that publishes it is a later commit.
- Coverage cards: the note under the toggle counts the cells whose two views differ and names the qualified combination (revision read from the `nl1-archived500-dv-*` source); each differing cell explains in its title and accessible label that the ledger needs both archived events and the coefficient is not complete at 1 TeV.
- Once every nₗ¹ graph is public, the D0937 = D0939 closing-path heading reads "Retrospective (closed at …)".

## LiveRed + RustFlow telemetry block

An optional [livered.json](livered.json) (`schema: "pp-tth-livered-v1"`) stores structured internal R&D metrics for the flagship **LiveRed + RustFlow** section, the pure-SVG per-point runtime and log–log cumulative scaling charts, the 5-asset preparation strip, the 6-stage per-point pipeline matrix, the granular track progression, and the `D0937 = D0939` closing-path cards. When `generate.py` runs against the default `dashboard/remaining/` directory (or when `--livered PATH` is passed), it validates `livered.json`—enforcing plain prose, rejecting forbidden terminology and unrendered HEPKit `drawing_id` references—and embeds the validated block as `data.json["livered"]`. It sets no pipeline state and moves no public graph count.

Its optional `critical_path` block drives the "Critical path to the first full double-virtual matrix element" panel below the four pillars. The block itself holds only titles, the estimated wall-time and cost ranges, and their calibration notes. `generate.py` computes every count shown there from `remaining/families.json`, the `*-items.jsonl` tables and the catalogue milestones: graphs per component cell, the non-family remainder, the open maximal families and graphs per difficulty tier, and the audited master totals. Generation fails when the tiers do not cover every open maximal family exactly once, when the tier and remainder totals differ from the open-graph count, or when a component marked complete lists a milestone that is not complete. A recount therefore updates the panel automatically.

## Native campaign observations

[observe_campaigns.py](observe_campaigns.py) reads the local campaigns separately. The host can call `observe()` during a dashboard request and cache the returned JSON for five minutes. A standalone invocation writes the same public shape atomically.

```sh
python3 -B dashboard/observe_campaigns.py
python3 -B dashboard/observe_campaigns.py --output /tmp/pp-tth-campaigns.json
```

Each current row distinguishes the time of the live process observation, the last per-channel numerical progress report, and any verified channel-specific checkpoint or completed output. The numerical report time is the modification time of that solver log. A regulator node is announced before its computation. The full gg and qq̄ runs share a disk cache, so the observer reports each runner's own counters. Last-slice wall time covers the interval from acquiring the lock to solver exit. D099 uses its separate idle supervisor and records its latest numerical group when available.

The observer checks the owner's running commands against the exact supervisor or solver path, arguments and project directory. It exports fixed labels, numeric counters and timestamps. When no local evidence is present it returns the dated catalogue row for that campaign. The public UI also uses those dated rows when the optional runtime endpoint is unavailable.
