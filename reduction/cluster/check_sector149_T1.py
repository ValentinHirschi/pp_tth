"""Compare the two sector-149 bubble-line dots with both boundary transports of published T1 row 17."""

import argparse
from fractions import Fraction as Q
import gzip
import hashlib
import json
from pathlib import Path
import re

import mpmath as mp
from three_line_sunsets import EDGES, ROOT
from sunset_integrals import number

FILES = {
    "500_GeV": "two-loop-D0937-planar-daughters.json",
    "fixed_mass_paper1": "two-loop-D0937-fixed-mass-paper1-T1.json",
}
BUBBLE_DOTS = ((1, 0, 1, 0, 2, 0, 0, 1, 0, 0, 0), (1, 0, 2, 0, 1, 0, 0, 1, 0, 0, 0))


def check(points_file, basis):
    mp.mp.dps = 82
    basis_bytes = basis.read_bytes()
    pattern = r"Topology\[\{([^}]+)\},\s*Insertion\[(.*?)\]\]"
    rows = re.findall(pattern, basis_bytes.decode(), re.DOTALL)
    powers, factor = rows[16]
    if (
        list(map(int, powers.split(","))) != [1, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0]
        or "".join(factor.split()) != "(ep^3*(qsq+v12-v34))/z5"
    ):
        raise ValueError("published T1 row 17 changed")
    points = json.loads(gzip.decompress(points_file.read_bytes()))
    result = {
        "basis_sha256": hashlib.sha256(basis_bytes).hexdigest(),
        "native_dot_words": BUBBLE_DOTS,
        "points": {},
    }
    for point, filename in FILES.items():
        raw = (ROOT / "benchmarks" / filename).read_bytes()
        bank = json.loads(raw)
        scalars = points[point]
        h, s, t13, t14, t23, t24 = map(Q, scalars["chart"])
        crossed = [
            s + t13 + t23 - 2 - h,
            s + t14 + t24 - 2 - h,
            t13 - 1,
            s,
            t24 - 1,
            Q(1),
            h,
        ]
        witness = bank["native_routing_witness"]
        rho = {v["edge"]: v["rho"] for v in witness["edges"]}
        if (
            scalars["chart"] != bank["native_event"]["coordinates"]
            or scalars["scalar_orders"] != [-4, -3, -2, -1, 0, 1]
            or crossed != list(map(Q, bank["top_crossed_paper_chart"]))
            or (witness["parent"], witness["beam_exchange"], witness["top_exchange"])
            != ("T1", False, True)
            or [rho[EDGES[i]] for i in (0, 7, 4, 2)] != [1, 3, 5, 7]
            or [src["source"] for src in bank["sources"]] != ["s4", "s0"]
            or not all(
                src["all_physical_destination_sheets_checked"]
                for src in bank["sources"]
            )
        ):
            raise ValueError("different chart, crossing or physical sheet")
        normalization = crossed[6] + crossed[0] - crossed[2]
        if normalization != s + t23 - 1 or not normalization:
            raise ValueError("singular or inconsistent normalization")
        (row,) = [
            r["coefficients"] for r in bank["canonical"] if r["published_row"] == 17
        ]
        if [c["weight"] for c in row] != list(range(5)):
            raise ValueError("missing T1 weights")
        entries = {
            tuple(r["word"]): [mp.mpc(*v) for v in r["laurent"]]
            for r in scalars["words"]
        }
        checks = {}
        for boundary, prefix, error in (
            ("s4", "", "primary_error"),
            ("s0", "alternate_", "alternate_error"),
        ):
            gaps, ratios = [], []
            for w in BUBBLE_DOTS:
                if abs(entries[w][0]) > mp.mpf("1e-50"):
                    raise ValueError("unexpected fourth pole")
                for c, value in zip(row, entries[w][1:], strict=True):
                    expected = mp.mpc(c[prefix + "re"], c[prefix + "im"]) / number(
                        normalization
                    )
                    err = mp.mpf(c[error]) / abs(number(normalization))
                    rounding = mp.mpf("2e-37") * max(1, abs(value))
                    gap = abs(value - expected)
                    if gap > err + rounding:
                        raise ValueError(
                            f"T1 row 17 mismatch at {point}, {boundary}, {w}"
                        )
                    gaps.append(gap)
                    ratios.append(gap / (err + rounding))
            checks[boundary] = {
                "comparisons": len(gaps),
                "max_absolute_difference": mp.nstr(max(gaps), 15),
                "max_fraction_of_transport_and_roundoff_allowance": mp.nstr(
                    max(ratios), 15
                ),
            }
        result["points"][point] = {
            "transport_sha256": hashlib.sha256(raw).hexdigest(),
            "q_squared_plus_v12_minus_v34": str(normalization),
            "boundaries": checks,
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("points", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--basis",
        type=Path,
        default=ROOT / "checks/oracle/two-loop/2312.08131v2/anc/T1/basis.m",
    )
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.points, args.basis), indent=2) + "\n")
