#!/usr/bin/env python3
"""A list of whole calls of `twoloop-live`: a list of events in, one piece for every event and channel.

    calls.py PACKAGE LIST EVENTS.tsv [--channels qqbar gg]

EVENTS.tsv has on every line a name and five fractions, see events.py. The package must hold the program
`call` and the data. `collect.py PACKAGE LIST --values FILE.tsv` then makes the table of values.
"""
import argparse
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import events  # noqa: E402
import pack  # noqa: E402

# Threads, GiB as the library counts them, MB for the worker, CPU s: from calls at 600, 640 and 874 GeV.
PRICE = {"qqbar": (4, 12, 16000, 3000), "gg": (8, 30, 40000, 12000)}


def add(package, name, rows, channels=("qqbar", "gg"), price=PRICE, rank=0, **words):
    for event, *invariants in rows:
        invariants = [str(Fraction(x)) for x in invariants]
        if len(invariants) != 5 or not events.physical([Fraction(x) for x in invariants]):
            raise SystemExit(f"{event}: no physical event")
        for channel in channels:
            threads, memory, mb, cpu = price[channel]
            request = {
                "charts": [channel], "invariants": invariants, "data": "data", "own_data": True,
                "records": "records", "save": "save", "threads": threads, "memory": memory, "log": True,
            }  # fmt: skip
            package.piece(
                name, dict(request, **words), [], id=f"{event}-{channel}", kind="whole call", system=channel,
                placement="all", start="nearest", event=event, eps="one set, more where needed", digits=0,
                program="call", cpu_s=cpu, mb=mb, cores=threads, rank=rank,
            )  # fmt: skip


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("package")
    parser.add_argument("list")
    parser.add_argument("events")
    parser.add_argument("--channels", nargs="+", choices=sorted(PRICE), default=["qqbar", "gg"])
    options = parser.parse_args()
    package = pack.Package(options.package, root=os.path.join(options.package, "in"))
    if "call" not in package.programs:
        raise SystemExit("the package has no program `call`")
    with open(options.events, encoding="utf-8") as f:
        rows = [line.split() for line in f if line.strip() and not line.startswith("#")]
    add(package, options.list, rows, options.channels)
    package.close()
    cpu = sum(piece["cpu_s"] for piece in package.lists[options.list].values())
    print(f"{len(package.lists[options.list])} calls, forecast {cpu / 3600:.1f} core hours")


if __name__ == "__main__":
    main()
