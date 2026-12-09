"""Compact the public arXiv substitution rules and their s4 source controls."""

import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "two_loop"))
import check_planar_masters as published
from extract_references import archive

RANKS = {"T1": 111, "T2": 19, "ZT2": 19}


def pack(directory, download=False):
    files = {}

    def source(t, name):
        data = t.extractfile(name).read()
        files[name] = hashlib.sha256(data).hexdigest()
        return data.decode()

    with archive(directory, "2611.12661v1", download) as tar:
        rules = {family: {} for family in RANKS}
        one_loop = set()
        for w in range(5):
            name = "pentagonbasis_weight0.m" if w == 0 else f"pentagonBasis_weight{w}.m"
            body = published.clean(source(tar, "ancillary/" + name))[1:-1]
            marks = list(re.finditer(r"master\[(T0|T1|T2|ZT2),(\d+),(\d+)\]->", body))
            for i, tag in enumerate(marks):
                family, row, weight = tag.groups()
                if family not in RANKS:
                    if family != "T0" or int(weight) != w:
                        raise ValueError("Unrecognized family or weight")
                    one_loop.add((int(row), w))
                    continue
                if int(weight) != w:
                    raise ValueError("Incorrect substitution weight")
                end = marks[i + 1].start() if i + 1 < len(marks) else len(body)
                terms = rules[family].setdefault(row, [])
                if len(terms) != w:
                    raise ValueError("Missing or duplicated substitution")
                terms.append(body[tag.end() : end].rstrip(","))
        if one_loop != {(j, w) for j in range(1, 19) for w in range(5)}:
            raise ValueError("Unexpected excluded one-loop basis")
        funcs = published.clean(source(tar, "ancillary/funcs.m"))
        s4functions = {
            f"{a},{b}": expr
            for a, b, expr in re.findall(
                r"F\[\s*(\d+)\s*,\s*(\d+)\s*\]\s*->\s*([^,}]+)", funcs
            )
        }
        roots_body = published.clean(source(tar, "ancillary/roots.m"))[1:-1]
        roots = {
            key: expr.strip()
            for key, expr in re.findall(r"(sqrt\w+)\s*->\s*([^,]+)", roots_body)
        }
        if len(roots) != 14:
            raise ValueError("Missing published radicands")
        later = published.numeric_vector(source(tar, "ancillary/numeric/ZT2.m"))[-1]
    with archive(directory, "2312.08131v2", download) as tar:
        s4 = {}
        for family, count in RANKS.items():
            if len(rules[family]) != count or any(
                len(v) != 5 for v in rules[family].values()
            ):
                raise ValueError("Incomplete master basis")
            rows = published.numeric_vector(
                source(tar, f"anc/{family}/benchmarks/s4.m")
            )
            if family == "ZT2":
                if len(rows) != 18:
                    raise ValueError("Unexpected early ZT2 basis")
                rows.append(later)
            if len(rows) != count:
                raise ValueError("Wrong s4 row count")
            s4[family] = [
                [
                    [published.mp.nstr(z.real, 65), published.mp.nstr(z.imag, 65)]
                    for z in entries
                ]
                for entries in rows
            ]
    if len(s4functions) != 211:
        raise ValueError("Expected all 211 published function controls")
    return {
        "source_member_sha256": files,
        "two_loop_rules": rules,
        "root_formulas": roots,
        "s4_functions": s4functions,
        "s4_two_loop_raw": s4,
        "provenance": "All 740 earlier s4 coefficients are from 2312.08131v2. The five coefficients for ZT2[19] are supplied only in 2611.12661v1. The published function values at s4 are a benchmark produced by PentagonFunctions++.",
    }


def write(document, path):
    encoded = json.dumps(
        document, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()
    with (
        path.open("xb") as stream,
        gzip.GzipFile(
            filename="", mode="wb", fileobj=stream, mtime=0, compresslevel=9
        ) as out,
    ):
        out.write(encoded)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--download",
        action="store_true",
        help="fetch and verify missing arXiv archives",
    )
    a = parser.parse_args()
    write(pack(a.archives, a.download), a.output)
