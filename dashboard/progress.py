"""Refresh progress.json from the campaign tables. See README.md, "Progress bars".

    python3 -B progress.py --sources SOURCES.json [--checking N] [--allow-lower]

SOURCES.json stays outside the repository because it holds local paths:

    {"gluons": "path/to/CLASS*-N3-P500.tsv",      graph table, the highest version is used
     "quarks": "path/to/LINES-v13i.tsv",          entries with a value and an error estimate
     "quarks_open": "path/to/LINES-WITHOUT-ERROR-v13i.tsv",
     "checking": 36}                              open quark entries whose value is being checked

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
    """The file with the highest version number in its name."""
    def version(path):
        found = re.search(r"\d+", Path(path).name)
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
    known = {"one source (hold)", "second source on one set only", "no value", "zero"}
    two = {name: n for name, n in classes.items() if name.startswith(("1a ", "1b ", "two placements"))}
    build.require(set(classes) <= known | set(two) and len(two) == 3, "Unknown graph class")
    valued = len(rows) - classes["no value"]
    doubt = sum(hold != "-" and name != "no value" for _, name, hold in rows)
    shared = sum(n for name, n in two.items() if name.startswith("1b "))
    halves = sum(n for name, n in two.items() if name.startswith("two placements"))
    source = f"Gluon graph table at 500 GeV, version {re.search(r'[0-9]+', Path(path).name)[0]}"
    nonzero = valued - classes["zero"]
    return {
        "gluon-values": dict(
            total=len(rows), done=valued, running=0, source=source,
            missing_text=f"{classes['no value']:,} graphs have no value yet. "
                         f"In {doubt:,} others the value may be wrong and is being replaced."),
        "gluon-second": dict(
            total=nonzero, done=sum(two.values()), running=0, source=source,
            missing_text=f"{nonzero - sum(two.values()):,} graphs still rest on one calculation. "
                         f"A second one uses another method or another setup. For {shared:,} graphs both could share a mistake, "
                         f"and for {halves:,} each of the two sets of sample points was calculated only once."),
    }


def quarks(sources):
    done, open_ = (table(sources[key], "line") for key in ("quarks", "quarks_open"))
    build.require(len(set(done + open_)) == len(done) + len(open_), "A quark entry appears twice")
    running = sources["checking"]
    build.require(build.count(running) and running <= len(open_), "More quark entries being checked than open")
    rest = len(open_) - running
    return {"quark-entries": dict(
        total=len(done) + len(open_), done=len(done), running=running, source="Quark entry table at 500 GeV",
        missing_text=f"{rest:,} entries have no finished value. {running:,} more have one that is being checked."
                     " Some error estimates are being checked again.")}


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
    parser.add_argument("--checking", type=int, help="open quark entries being checked, in place of the number in SOURCES")
    parser.add_argument("--allow-lower", action="store_true", help="accept a count that falls")
    args = parser.parse_args()
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    try:
        sources = json.loads(args.sources.read_text(encoding="utf-8"))
        if args.checking is not None:
            sources["checking"] = args.checking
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
