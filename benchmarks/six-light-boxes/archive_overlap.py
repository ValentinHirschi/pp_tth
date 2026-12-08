"""Recover the exact canonical images of two earlier request sets and extract the crossed-pair benchmark."""

import argparse
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NC = ROOT / "checks/native-campaign"
SIX = NC / "six-box-shared-subtotal-UsvzbZW9"
RUN = SIX / "run/out-1"
CROSS = NC / "planar-beam-crossing-gS7pOtr7/run"
sys.path.insert(0, str(SIX))
import mpmath as mp
import registry_charts
import six_lib
from evaluate_three_line_sunsets import point_kernels, text_pair
from frs import SourceMapping


def read(path):
    payload = path.read_bytes()
    return json.loads(gzip.decompress(payload) if path.suffix == ".gz" else payload)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def enc(image):
    return [["/".join(t), list(w), str(v)] for (t, w), v in sorted(image.items()) if v]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New overlap extract to write")
    output = parser.parse_args().output
    mp.mp.dps = 70
    reg, coords, gram = registry_charts.build()
    canon = six_lib.Canon(reg)
    oldpath = ROOT / "benchmarks/two-loop-family-born-union-extension-fixture.json.gz"
    fx = read(RUN / "six-box-fixture.json.gz")
    if coords != fx["kinematic_chart"]:
        raise ValueError("Registry and six-box chart differ")
    census = {
        (r[0], tuple(r[1])): r[5] for r in read(RUN / "six-box-census.json.gz")["rows"]
    }
    moved = []
    for r in read(oldpath)["requests"]:
        t, w = tuple(r["target"].split("/")), tuple(r["word"])
        image = canon(t, w)
        if image != {(t, w): Q(1)}:
            moved.append([r["target"], r["word"], enc(image)])
    print("nonidentity images of old requests", len(moved), flush=True)
    pri = CROSS / "three-line-integration.json"
    packed = read(pri)
    table = ROOT / "reduction/fixtures/two-loop-gg-direct-three-line-sunsets.json.gz"
    _, kernels = point_kernels(read(table), six_lib.beam_swap_chart(coords))
    tree = ROOT / "reduction/fixtures/two-loop-gg-light-box-born.json"
    out = {
        "schema": "ttH-six-box-overlap-v1",
        "archived_projection_source_sha256": sha(pri),
        "born_sha256": sha(tree),
        "sunset_table_sha256": sha(table),
        "earlier_1513_nonidentity_images": moved,
        "crossed_pair": {},
    }
    for g in ("D0935", "D0936"):
        ref = packed["graphs"][g]["projections"]
        doc = read(CROSS / f"scalar/{g}-b-h11-c2.json")
        if doc["exact_kinematic_chart"] != coords:
            raise ValueError(f"Wrong native chart for {g}")
        ch = six_lib.chart_general(g, six_lib.NEW_IDS[g], doc, gram)
        sm = SourceMapping(ch, reg)
        chosen = sorted(
            w
            for w in (tuple(r["powers"]) for r in doc["rows"])
            if sum(n > 0 for n in w[:8]) == 3
            and w[5] == 0
            and w in kernels
            and any(kernels[w])
        )
        if len(chosen) != 40:
            raise ValueError(f"Unexpected native sunset count for {g}")
        labels, images = {}, {}
        for w in chosen:
            t, _, first = sm.map_word(w)
            final = defaultdict(Q)
            for word, coeff in first.items():
                for k, v in canon(t, word).items():
                    final[k] += v * coeff
            mapped = enc(final)
            for target, word, _ in mapped:
                key = (target, tuple(word))
                labels[census.get(key, "absent")] = (
                    labels.get(census.get(key, "absent"), 0) + 1
                )
            images[w] = mapped
        print(g, "images", labels, flush=True)
        # Project each original scalar coefficient in the common tree and SU(3) colour metric.
        G = ((Q(16, 3), Q(-2, 3), Q(4)), (Q(-2, 3), Q(16, 3), Q(4)))
        hproj = {}
        for h in read(tree)["helicities"]:
            i = sum((x > 0) << (3 - j) for j, x in enumerate(h["helicities"]))
            hproj[i] = [
                (
                    sum(Q(z["re"]) * row[c] for z, row in zip(h["ordered"], G)),
                    -sum(Q(z["im"]) * row[c] for z, row in zip(h["ordered"], G)),
                )
                for c in range(3)
            ]
        weights = {w: [[Q(0), Q(0)] for _ in range(2)] for w in chosen}
        source_digests = {}
        for h in range(16):
            for c in range(3):
                path = CROSS / f"scalar/{g}-b-h{h}-c{c}.json"
                source_digests[path.name] = sha(path)
                if ref[f"h{h}-c{c}"]["integrated_words"] != 40:
                    raise ValueError("nonuniform native support")
                a, b = hproj[h][c]
                file_words = set()
                for v in read(path)["rows"]:
                    w = tuple(v["powers"])
                    if w not in weights:
                        continue
                    file_words.add(w)
                    lo = v.get("epsilon_coefficients_low") or [[0.0, 0.0]] * 3
                    for e in (0, 1):
                        x, y = [
                            Q(u) + Q(vv)
                            for u, vv in zip(v["epsilon_coefficients"][e], lo[e])
                        ]
                        z = weights[w][e]
                        z[0] += a * x - b * y
                        z[1] += a * y + b * x
                if file_words != set(chosen):
                    raise ValueError("lost a native word")
        prior = {hc: d["laurent_crossed_sigmaP_kernels"] for hc, d in ref.items()}
        rows = [
            {
                "word": list(w),
                "image": images[w],
                "born_weights": [list(map(str, z)) for z in weights[w]],
                "sigma_P_sunset": list(map(text_pair, kernels[w])),
            }
            for w in chosen
        ]
        out["crossed_pair"][g] = {
            "native_inputs_sha256": source_digests,
            "words": rows,
            "prior_helicity_colour_sums": prior,
        }
    with output.open("xb") as f:
        f.write(
            gzip.compress(
                (
                    json.dumps(out, sort_keys=True, separators=(",", ":")) + "\n"
                ).encode(),
                mtime=0,
            )
        )
    print(output.name, sha(output), flush=True)


if __name__ == "__main__":
    main()
