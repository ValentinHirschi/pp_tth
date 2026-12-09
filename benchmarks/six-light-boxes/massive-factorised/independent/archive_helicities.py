"""Extract four extremal single-helicity Born-weight witnesses from the original local native campaigns."""

import argparse
import gzip
import json
import sys
from fractions import Fraction as Q
from importlib import import_module
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(campaign_root, output):
    sys.path.insert(0, str(campaign_root / "six-box-shared-subtotal-UsvzbZW9"))
    # The original campaign registers its native source and Born-projector paths on import.
    L = import_module("six_lib")
    import born_sharing as bs
    from frs import CROSSINGS, Registry, gram_from_chart
    from merge import Mapped
    from sources import load_archive_pair, load_planar, load_uncut

    fixture = json.loads(gzip.decompress((HERE.parent / "fixture.json.gz").read_bytes()))
    keys = [(("D0934", "id"), tuple(r["word"])) for r in fixture["requests"]]
    gram = gram_from_chart(fixture["kinematic_chart"])
    pair = load_archive_pair(gram)
    sources = {g: load_planar(g, gram) for g in ("D0934", "D0938")}
    uncut = {g: load_uncut(g, gram)[0] for g in ("D0409", "D0410", "D0496", "D0939")}
    priority = [
        pair["D0937"].chart,
        sources["D0934"].chart,
        uncut["D0409"].chart,
        uncut["D0939"].chart,
        sources["D0938"].chart,
        uncut["D0496"].chart,
        uncut["D0410"].chart,
    ]
    reg = Registry(priority, crossings=tuple(CROSSINGS))
    canon = L.Canon(reg)
    projectors, _ = bs.fixture_projectors()
    zero = (Q(0), Q(0))
    witnesses = {}
    selected = {"D0934": (0, 14), "D0938": (8, 10)}
    for g, helicities in selected.items():
        mapped = Mapped(sources[g], reg)

        def weights(projected, mapped=mapped):
            integers, den = bs.integer_projectors(projected)
            return L.canonicalise_weights(canon, bs.born_after_map(mapped, integers, den))[0]

        all_weights = weights(projectors)
        for key, row in zip(keys, fixture["requests"], strict=True):
            if all_weights[key] != [tuple(map(Q, z)) for z in row["born_weights"][g]]:
                raise ValueError(f"Native unpolarised weights differ on {g}/{key}")
        witnesses[g] = {}
        for h in helicities:
            projected = [[projectors[hh][c] if h == hh else zero for c in range(3)] for hh in range(16)]
            w = weights(projected)
            witnesses[g][str(h)] = [[[str(a), str(b)] for a, b in w.get(k, [zero, zero])] for k in keys]
    raw = json.dumps(
        {
            "fixture_sha256": "c7d85fd6df49ef1dcd931fa8c9fc7489b9c193bfe637ef63776c7ea9035a5d9f",
            "words": [list(k[1]) for k in keys],
            "born_weights": witnesses,
        },
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    with output.open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=9, mtime=0))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("campaign_root", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    run(a.campaign_root.resolve(), a.output)
