"""Refresh progress.json from the campaign tables. See README.md, "Progress bars".

    python3 -B progress.py --sources SOURCES.json [--allow-lower]

SOURCES.json stays outside the repository because it holds local paths:

    {"gluons": "path/to/CLASS*-N3-P500.tsv",      graph table, the highest version is used
     "completable": 56,                            graphs without a value that finished calculations may complete
     "quarks": "path/to/QUARK-LINES-500-v*.tsv",   list of quark entries, the highest version is used
     "finished_since": 12}                         last checks finished after that list was written, 0 for a new list

Only names and classes are read from the tables, never a value. All other text in
progress.json (steps, expected dates, overall state, finished pieces) is edited there by hand.
"""
import argparse
from collections import Counter
from datetime import datetime, timezone
from glob import glob
import json
import os
from pathlib import Path
import re

import build

FILE = Path(__file__).resolve().parent / "progress.json"


def newest(pattern):
    """The file with the highest version number, where the pattern has its star."""
    start = len(Path(pattern).name.split("*")[0])

    def version(path):
        found = re.match(r"\d+", Path(path).name[start:])
        return int(found[0]) if found else -1
    paths = glob(pattern)
    build.require(paths, "A source table is missing")
    return max(paths, key=version)


def table(path, *columns):
    """The named columns of a tab-separated table. Error messages never quote a cell."""
    with open(path, encoding="utf-8") as stream:
        lines = [line.rstrip("\n").split("\t") for line in stream if line.strip() and not line.startswith("#")]
    build.require(lines and set(columns) <= set(lines[0]), "A source table has other columns than expected")
    places = [lines[0].index(name) for name in columns]
    build.require(all(len(line) > max(places) for line in lines), "A source table has a short row")
    return [tuple(line[k] for k in places) for line in lines[1:]]


def gluons(sources):
    path = newest(sources["gluons"])
    rows = table(path, "graph", "class", "hold")
    build.require(len({graph for graph, _, _ in rows}) == len(rows), "A graph appears twice")
    classes = Counter(name for _, name, _ in rows)
    # Every class here except the last two rests on one calculation.
    known = {"one source (hold)", "second source on one set only", "two sets, one placement", "one set only", "no value", "zero"}
    two = {name: n for name, n in classes.items() if name.startswith(("1a ", "1b ", "two placements"))}
    build.require(set(classes) <= known | set(two) and len(two) == 3, "Unknown graph class")
    valued = len(rows) - classes["no value"]
    # Graphs on hold are counted apart, with and without a value.
    held = Counter(name for _, name, hold in rows if hold != "-")
    waiting, doubt = held["no value"], sum(held.values()) - held["no value"]
    single = sum(n for name, n in classes.items() if name not in two and name not in ("no value", "zero"))
    apart = sum(n for name, n in held.items() if name not in two and name not in ("no value", "zero"))
    shared = sum(n for name, n in two.items() if name.startswith("1b "))
    halves = sum(n for name, n in two.items() if name.startswith("two placements"))
    alone = classes["one source (hold)"]
    aside = f", and {apart:,} more {'is' if apart == 1 else 'are'} set aside" if apart else ""
    source = f"Gluon graph table at 500 GeV, version {re.search(r'[0-9]+', Path(path).name)[0]}"
    nonzero = valued - classes["zero"]
    ready = sources["completable"]
    build.require(build.count(ready) and ready <= classes["no value"], "More graphs to complete than missing")
    easy = f"; {ready:,} of them can probably be completed from finished calculations" if ready else ""
    return {
        "gluon-values": dict(
            total=len(rows), done=valued, running=0, source=source,
            missing_text=(f"{classes['no value']:,} graphs have no value yet{easy}. "
                         + (f"Of these, {waiting:,} {'is' if waiting == 1 else 'are'} set aside: a test failed and a direct calculation is needed. " if waiting else "")
                         + (f"In {doubt:,} other{'' if doubt == 1 else 's'} the value may be wrong and is being tested. " if doubt else "")
                         + (f"{alone:,} graph{'' if alone == 1 else 's'} with a value from one source may count in the first number only if "
                            f"{'it passes' if alone == 1 else 'they pass'} three checks, which are running." if alone
                            else "" if doubt else "No graph with a value is set aside.")).strip()),
        "gluon-second": dict(
            total=nonzero, done=sum(two.values()), running=0, source=source,
            missing_text=f"{single - apart:,} graphs still rest on one calculation{aside}. "
                         f"A second one uses another method or another setup. For {shared:,} graphs both could share a mistake, "
                         f"and for {halves:,} each of the two sets of sample points was calculated only once. "
                         "Some second calculations only repeat the first with more digits. How many is being counted."),
    }


def quarks(sources):
    path = newest(sources["quarks"])
    rows = table(path, "graph", "power", "state")
    build.require(len({row[:2] for row in rows}) == len(rows), "A quark entry appears twice")
    states = Counter(state for _, _, state in rows)
    again = states["older carried value only"]
    last = states["value exists, seal pending"] - sources["finished_since"]
    build.require(build.count(sources["finished_since"]) and last >= 0, "More quark checks finished than pending")
    done, running = states["value"] + sources["finished_since"], again + last
    missing = len(rows) - done - running
    text = f"{missing:,} entries have no value yet." if missing else "Every entry has a value."
    if running:
        text += " " + ", ".join(part for n, part in ((again, f"{again:,} are being calculated again with a better method"),
                                                     (last, f"{last:,} are in the last check")) if n) + "."
    return {"quark-entries": dict(total=len(rows), done=done, running=running, missing_text=text,
                                  source="List of quark entries at 500 GeV")}


def refresh(page, counts, now, allow_lower=False):
    """Return a new page. Refuse counts that do not add up or that fall."""
    page = json.loads(json.dumps(page))
    items = {item["id"]: item for item in page["items"]}
    for name, new in counts.items():
        old = items[name]
        build.require(new["done"] + new["running"] <= new["total"], f"{name}: done and running exceed the total")
        for key in ("done", "total"):
            build.require(allow_lower or new[key] >= old[key],
                          f"{name}: {key} falls from {old[key]} to {new[key]}. Use --allow-lower if that is right")
        old.update(new, updated_utc=now, state="done" if new["done"] == new["total"] else "running")
    page["updated_utc"] = now
    build.validate_items(page)
    return page


def main():
    parser = argparse.ArgumentParser(description="Refresh progress.json from the campaign tables.")
    parser.add_argument("--sources", type=Path, required=True, help="JSON file with the local table paths")
    parser.add_argument("--allow-lower", action="store_true", help="accept a count that falls")
    args = parser.parse_args()
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    try:
        sources = json.loads(args.sources.read_text(encoding="utf-8"))
        page = refresh(json.loads(FILE.read_text(encoding="utf-8")), {**quarks(sources), **gluons(sources)},
                       now, args.allow_lower)
    except (KeyError, ValueError, TypeError) as exc:
        raise SystemExit(f"Progress not changed: {exc}") from exc
    part = FILE.with_suffix(".json.part")
    part.write_text(json.dumps(page, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    os.replace(part, FILE)
    for item in page["items"]:
        if item["total"]:
            print(f'{item["id"]}: {item["done"]:,} done, {item["running"]:,} running, {item["total"]:,} total')


if __name__ == "__main__":
    main()
