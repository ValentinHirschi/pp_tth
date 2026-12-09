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

The served scientific view reads `data.json` beside the dashboard page. Publish the regenerated file with the updated catalogue. A dashboard-only commit can be newer than the scientific evidence it displays. `snapshot.timestamp` is the pinned scientific commit time in UTC. A repository source's `date` is its last commit date up to that revision. A measurement can be older than either date. Each source link opens the exact version read.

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

## Native campaign observations

[observe_campaigns.py](observe_campaigns.py) reads the local campaigns separately. The host can call `observe()` during a dashboard request and cache the returned JSON for five minutes. A standalone invocation writes the same public shape atomically.

```sh
python3 -B dashboard/observe_campaigns.py
python3 -B dashboard/observe_campaigns.py --output /tmp/pp-tth-campaigns.json
```

Each current row distinguishes the time of the live process observation, the last per-channel numerical progress report, and any verified channel-specific checkpoint or completed output. The numerical report time is the modification time of that solver log. A regulator node is announced before its computation. The full gg and qq̄ runs share a disk cache, so the observer reports each runner's own counters. Last-slice wall time covers the interval from acquiring the lock to solver exit. D099 uses its separate idle supervisor and records its latest numerical group when available.

The observer checks the owner's running commands against the exact supervisor or solver path, arguments and project directory. It exports fixed labels, numeric counters and timestamps. When no local evidence is present it returns the dated catalogue row for that campaign. The public UI also uses those dated rows when the optional runtime endpoint is unavailable.
