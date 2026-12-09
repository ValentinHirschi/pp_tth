"""Compare compiled function values to two normalized transport solutions and their exact routing."""

import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "two_loop")]
import check_planar_masters as paper
from points import ROOT, Q, points, require

mp = paper.mp
mp.mp.dps = 75
RANKS = {"T1": 111, "T2": 19, "ZT2": 19}
ROOTS = (
    "sqrtG1",
    "sqrtG2",
    "sqrtG3",
    "sqrtG4",
    "sqrtG5",
    "sqrtD5",
    "sqrtC1",
    "sqrtC2",
    "sqrtR1",
    "sqrtR2",
    "sqrtR3",
    "sqrtR4",
    "sqrtN1",
    "sqrtN2",
)
ROOT_DEGREES = (1, 1, 1, 1, 1, 2, 1, 2, 1, 2, 2, 3, 2, 2)


def real(value):
    v = Q(value)
    return mp.mpf(v.numerator) / v.denominator


def gz(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def phasespace_roots(geometry, form):
    variables = dict(
        zip(
            ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq"),
            map(real, geometry),
            strict=True,
        )
    )
    out = {}
    for name in ROOTS:
        expr = form[name]
        if expr.startswith("root["):
            require(expr.endswith("]"), "Incomplete principal root")
            v = mp.sqrt(paper.expression(expr[5:-1], variables))
        else:
            require(
                name == "sqrtN2",
                "Only the signed nested root has a rational representation",
            )
            v = paper.expression(expr, variables)
        out[name] = variables[name] = v
    return out


def weight_one_logs(input_vector):
    """The seven analytic weight-one functions, in the library's mu^2=1 convention."""
    a, b, c, s, d, m, h = map(real, input_vector)
    c1 = mp.sqrt(h * (h - 4 * m))
    return [
        -mp.log(m),
        mp.log((h + a) / m) - mp.j * mp.pi,
        mp.log((h + c1) / (h - c1)) - mp.j * mp.pi,
        -mp.log(s) + mp.j * mp.pi,
        mp.log((h + b) / m) - mp.j * mp.pi,
        mp.log(-d / m),
        mp.log(-c / m),
    ]


def projected(record, basis, scalar_scale):
    functions = {
        "F" + key.replace(",", "_"): mp.mpc(*value)
        for key, value in record["functions"].items()
    }
    target = 2 * (mp.log(real(scalar_scale)) - mp.euler)
    values = {}
    for fam, rows in basis["two_loop_rules"].items():
        for j, rules in rows.items():
            original = [paper.expression(rule, functions) for rule in rules]
            values[fam, int(j)] = paper.convert_orders(original, target)
    return values


def transport(kin):
    banks = {}

    def merge(label, family, source, alt=None):
        require(
            kin[label]["chart"] == list(map(Q, source["top_crossed_paper_chart"])),
            "Transport on a different chart",
        )
        if "native_routing_witness" in source:
            witness = source["native_routing_witness"]
            require(
                witness["top_exchange"]
                and not witness["beam_exchange"]
                and witness["parent"] == family,
                "Wrong graph routing",
            )
        if alt is None:
            alt = source
        else:
            require(
                source["native_event"]["coordinates"]
                == alt["native_event"]["coordinates"],
                "Alternative transport uses another event",
            )
        for bundle in (source, alt):
            require(
                [entry["source"] for entry in bundle["sources"]] == ["s4", "s0"],
                "Transport boundary ordering changed",
            )
        arows = {r["published_row"]: r["coefficients"] for r in alt["canonical"]}
        bank = banks.setdefault(label, {})
        for record in source["canonical"]:
            j = record["published_row"]
            new = []
            for w, (a, b) in enumerate(
                zip(record["coefficients"], arows[j], strict=True)
            ):
                require(a["weight"] == b["weight"] == w, "Incorrect weight order")
                z4 = mp.mpc(a["re"], a["im"])
                z0 = mp.mpc(b["alternate_re"], b["alternate_im"])
                e4 = mp.mpf(b["primary_error"])
                e0 = mp.mpf(b["alternate_error"])
                require(
                    abs(z4 - z0) <= e4 + e0 + mp.mpf("1e-65"),
                    "Boundary disagreement exceeds recorded model",
                )
                new.append((z4, z0, e4, e0))
            key = (family, j)
            if key in bank:
                for lhs, rhs in zip(bank[key], new, strict=True):
                    for side in (0, 1):
                        require(
                            abs(lhs[side] - rhs[side])
                            <= lhs[2 + side] + rhs[2 + side] + mp.mpf("1e-65"),
                            "Overlapping native derivative closures disagree",
                        )
            else:
                bank[key] = new

    def load(n):
        return json.loads((ROOT / n).read_bytes())

    merge(
        "archived",
        "T1",
        load("benchmarks/two-loop-D0409-matched-masters.json"),
        load("benchmarks/two-loop-D0409-independent-sources.json"),
    )
    merge("archived", "T1", load("benchmarks/two-loop-D0937-planar-daughters.json"))
    merge("archived", "T2", load("benchmarks/two-loop-D0409-T2-matched-masters.json"))
    merge("paper1", "T1", load("benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json"))
    crossed = load("reduction/fixtures/two-loop-gg-coincident-crossed-T1.json")[
        "points"
    ]
    for label, n in [
        ("archived_uncrossed", "500_GeV"),
        ("paper1_uncrossed", "fixed_mass_paper1"),
    ]:
        merge(label, "T1", crossed[n])
    return banks


def compare(values, reference):
    differences = []
    for label, (z, r) in values.items():
        delta = abs(z - r)
        differences.append((label, delta, delta / max(1, abs(r)), abs(r)))
    require(differences, "Empty comparison")
    out = {"compared": len(differences), "reference": reference}
    for i, tag in [(1, "absolute"), (2, "scaled")]:
        label, delta, scaled, norm = max(differences, key=lambda x: x[i])
        out["max_" + tag] = {
            "at": label,
            "value": mp.nstr(delta if i == 1 else scaled, 9),
            "reference_abs": mp.nstr(norm, 9),
        }
    return out


def native_differences(sc, bank, whose):
    return {
        (f"{f}[{j}],w{w}"): (sc[f, j][w], v[whose])
        for (f, j), coeffs in bank.items()
        for w, v in enumerate(coeffs)
    }


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(
        description="Export all 745 mapped, scaled canonical two-loop coefficients for one compiled vector."
    )
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--run", help="label in the frozen compiled vector packet, e.g. archived.qd.32"
    )
    group.add_argument(
        "--input", type=Path, help="single JSON record produced by regenerate.py"
    )
    args = p.parse_args()
    if args.run:
        record = gz(HERE / "compiled-values.json.gz")[args.run]
    else:
        record = json.loads(args.input.read_bytes())
    if "native_to_library_scale" in record:
        scale = Q(record["native_to_library_scale"])
    else:
        point = points()[record["point"]]
        require(
            point["input"] == record["input"], "Built-in input does not match chart"
        )
        scale = point["scale"]
    require(scale > 0, "Invalid conversion scale")
    chart = [Q(x) / scale for x in record["input"]]
    from points import physical

    physical(chart)
    sc = projected(record, gz(HERE / "public-basis.json.gz"), scale)
    rows = {
        family: {
            str(i): [[mp.nstr(z.real, 65), mp.nstr(z.imag, 65)] for z in sc[family, i]]
            for i in range(1, n + 1)
        }
        for family, n in RANKS.items()
    }
    print(
        json.dumps(
            {
                "point": record["point"],
                "input": record["input"],
                "scale": str(scale),
                "working_precision": record["precision"],
                "weights": [0, 1, 2, 3, 4],
                "raw_masters": rows,
            },
            sort_keys=True,
            indent=2,
        )
    )
