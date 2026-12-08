"""Put several D0409 native T2 sources on one shared list of integral words.

The ordinary planner and evaluator require every compared source to carry the same
word list. Missing words receive an exact zero coefficient. Usage:

    python -B d0409_next_union.py out-dir name=source.json [name=source.json ...]
"""

import json
import sys
from pathlib import Path

ZERO = {"numerator": [], "denominator": ["1"]}


def main(out, pairs):
    sources = {}
    for pair in pairs:
        name, path = pair.split("=", 1)
        sources[name] = json.loads(Path(path).read_text())
    events = {json.dumps(s["event"]) for s in sources.values()}
    if len(events) != 1:
        raise ValueError("sources belong to different events")
    union = sorted({tuple(t["powers"]) for s in sources.values() for t in s["terms"]})
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for name, src in sources.items():
        by = {}
        for t in src["terms"]:
            key = tuple(t["powers"])
            if key in by:
                raise ValueError(f"repeated word {key} in {name}")
            by[key] = t["coefficient"]
        doc = {k: v for k, v in src.items() if k != "terms"}
        doc["union_of"] = sorted(sources)
        doc["terms"] = [
            {"powers": list(k), "coefficient": by.get(k, [ZERO, ZERO])} for k in union
        ]
        (out / f"{name}.json").write_text(json.dumps(doc, separators=(",", ":")) + "\n")
    print(json.dumps({"words": len(union), "sources": sorted(sources)}))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
