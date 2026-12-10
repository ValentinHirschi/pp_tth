"""Select the 24 listed graphs and the 10 controls from a census produced by qqbar_full_inventory, or compare a
fresh census with the shipped fixture.

    python3 -B generator/extract_routes.py CENSUS.json            # compare (default): exit 1 on any difference
    python3 -B generator/extract_routes.py CENSUS.json --write    # (re)write fixtures/routes.json.gz

Graphs are matched by stable id; every field of every selected route record must be identical.  The display
name is compared too (it is the position in the generation order of the census and is reproducible at the same
generator revision).  The census file itself is not byte-reproducible (it records the run time).
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()


def main(census_path, write):
    census = json.load(open(census_path))
    sel = json.load(open(HERE / "selection.json"))
    wanted = [g["id"] for g in sel["graphs"]] + [c["id"] for c in sel["controls"]]
    by_id = {r["id"]: r for r in census["routes"]}
    missing = [i for i in wanted if i not in by_id]
    if missing:
        print("MISSING from census:", missing)
        return 1
    header = {k: census[k] for k in ("channel", "active_light_flavours", "selection", "generated", "trace_counts",
                                      "generation")}
    if write:
        doc = {"schema": "qqbar-exact-zero-graphs/routes/1",
               "census": header,
               "note": "verbatim route records of qqbar_full_inventory 1 (generator/), selected by stable id",
               "routes": [by_id[i] for i in wanted]}
        with gzip.GzipFile(HERE / "fixtures" / "routes.json.gz", "wb", mtime=0) as fh:
            fh.write(json.dumps(doc, sort_keys=True, indent=0).encode())
        print("wrote", len(wanted), "routes")
        return 0
    with gzip.open(HERE / "fixtures" / "routes.json.gz", "rt") as fh:
        fixture = json.load(fh)
    fx = {r["id"]: r for r in fixture["routes"]}
    bad = 0
    if fixture["census"] != header:
        print("census header differs:", header, fixture["census"])
        bad += 1
    for i in wanted:
        if canonical(by_id[i]) != canonical(fx[i]):
            print("DIFFERS", i, fx[i]["name"], by_id[i]["name"])
            bad += 1
    print("compared %d routes: %s" % (len(wanted), "identical" if not bad else "%d differences" % bad))
    print("census sha256 (informational, not reproducible):", hashlib.sha256(open(census_path, "rb").read()).hexdigest())
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], "--write" in sys.argv[2:]))
