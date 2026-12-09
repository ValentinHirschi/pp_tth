"""Extract compact portable checkpoints from the original fixed-chart campaign."""

import argparse
import gzip
import hashlib
import json
import pickle
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from triangle import VECTORS, derivatives, equation, seeds


def load(path):
    return json.loads(path.read_bytes())


def dump(path, obj):
    body = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode() + b"\n"
    with (
        path.open("wb") as f,
        gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0, compresslevel=9) as g,
    ):
        g.write(body)
    print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name, flush=True)


def plans(campaign):
    """Identify each archived row by its exact polynomial, generator and seed."""
    plans = {}
    for name in ("k", "kalt"):
        # Only the original campaign provenance tool reads these trusted local pickles.
        with (campaign / f"plan247-{name}.pkl").open("rb") as f:
            p = pickle.load(f)
        words = p["words"]
        plans[name] = [
            (frozenset((words[k], v) for k, v in p["rows"][i].items()), words[lead])
            for i, lead in p["expect"]
        ]
        if name == "k":
            chart, targets = p["chart"], sorted(p["targets"])
        elif (p["chart"], sorted(p["targets"])) != (chart, targets):
            raise ValueError("Inconsistent chart or target set")
    wanted = {row for plan in plans.values() for row, _ in plan}
    deriv = derivatives(chart)
    found = {}
    for seed in seeds():
        for v in VECTORS:
            rel = frozenset(equation(seed, v, deriv).items())
            if rel in wanted:
                found[rel] = [seed, v]
    if len(found) != len(wanted):
        raise ValueError(f"Matched {len(found)}/{len(wanted)} archived identities")
    return {
        "event": chart,
        "targets": targets,
        "plans": {
            name: [[*found[row], lead] for row, lead in plan]
            for name, plan in plans.items()
        },
    }


def pair(entry):
    return [[x["numerator"], x["denominator"]] for x in entry["coefficient"]]


def top(outer):
    return {
        str(row["T1_row"]): [row["divide_by"], pair(row)]
        for row in outer["canonical_terms"]
    }


def certificate(campaign):
    tops, lower_witnesses = {}, {}
    for file in sorted((campaign / "k/feed").glob("outer-*/r*/canonical-*.json")):
        flavour = file.parent.parent.name.removeprefix("outer-")
        key = flavour + "-" + file.stem.removeprefix("canonical-")
        (alt,) = (campaign / "kalt/feed" / file.parent.parent.name).glob(
            "r*/" + file.name
        )
        a, b = load(file), load(alt)
        if a["event"] != b["event"] or a["column_name"] != b["column_name"]:
            raise ValueError(f"Different orderings' charts or columns at {key}")
        tops[key] = [top(a), top(b)]
        proper = [
            {
                tuple(t["powers"]): pair(t)
                for t in r["proper_terms"]
                if any(x["numerator"] for x in t["coefficient"])
            }
            for r in (a, b)
        ]
        # One explicit nonzero coefficient in k that vanishes in k-alt proves inequality.
        word = min(proper[0].keys() - proper[1].keys())
        lower_witnesses[key] = [word, proper[0][word], [[[], ["1"]], [[], ["1"]]]]
    return tops, lower_witnesses


def fits(campaign):
    columns = {}
    chart = names = None
    for plan in ("k", "kalt", "cprime"):
        folder = campaign / plan / "feed"
        for path in sorted((folder / "results").glob("*-fit.json")):
            key = path.name.removesuffix("-fit.json")
            fit = load(path)
            values = load(folder / "results" / f"{key}-value.json")
            six = load(folder / "results" / f"{key}-top.json")
            outer = load(folder / "merged" / f"{key}.json")
            chart = chart or fit["event"]
            names = names or fit["raw_labels"]
            if not (
                chart
                == fit["event"]
                == outer["event"]
                == values["event"]["coordinates"]
                and names == fit["raw_labels"]
            ):
                raise ValueError(f"Inconsistent event/basis for {key}")
            terms = {
                (v["raw_master"], v["component"]): [v["numerator"], v["denominator"]]
                for v in fit["terms"]
            }
            if len(terms) != 34 or not all(
                f["prime"] not in fit["primes"] for f in fit["final_independent_fields"]
            ):
                raise ValueError(f"Incomplete direction or holdout for {key}")
            check = {}
            for e in values["laurent"]:
                k = str(e["epsilon"])
                if int(k) > 0:
                    continue
                if e["missing_master_orders"]:
                    raise ValueError(f"Missing master order at {key}/{k}")
                lo = e["full_180_source_S95_oriented_component"]
                check[k] = {
                    b: [lo[lk], six["total"][k][b]]
                    for b, lk in (("s4", "decimal"), ("s0", "alternate_decimal"))
                }
            columns[f"{plan}/{key}"] = {
                "ordinary": [
                    [terms[n, c] for c in ("real", "imaginary")] for n in names
                ],
                "six_line": top(outer),
                "ordinary_holdouts": fit["final_independent_fields"],
                "amplitude_check": check,
            }
    return {"event": chart, "ordinary_directions": names, "columns": columns}


def born_weights(campaign):
    out = {"columns": {}}
    for f in ("n_l1", "n_l0"):
        weights = load(campaign / "k/feed" / f"weights-{f}.json")
        words = out.setdefault("words", weights["words"])
        if words != weights["words"]:
            raise ValueError("Different six-line labels")
        for col in weights["columns"]:
            if col["index"] != 16:
                continue
            nums = []
            for i, values in col["terms"]:
                if i != len(nums):
                    raise ValueError("Wrong word alignment")
                for n, d in values:
                    if n and d != out.setdefault("denominator", d):
                        raise ValueError("Mixed daughter denominator")
                nums.append([n for n, d in values])
            out["columns"][f + "-" + col["class"]] = nums
    return out


def evidence(campaign, basis):
    counts = []
    current = None
    for line in basis.read_text().splitlines():
        if m := re.search(r"Sector (\d+)", line):
            current = int(m[1])
        if m := re.search(r"Topology\[\{([^}]+)\}", line):
            ns = list(map(int, m[1].split(",")))
            sector = sum(1 << i for i, n in enumerate(ns) if n > 0)
            if sector != current:
                raise ValueError("Published basis comment and propagators differ")
            counts.append(sector)
    if len(counts) != 111:
        raise ValueError("Missing published basis rows")
    records = (
        "weights247",
        "witness247",
        "daughters247",
        "stability247",
        "check_ibp247",
        "k/check_ibp247",
        "k/nf247",
        "k/checks_nf",
        "k/ordering-holdout",
        "k/outer-routeB",
        "k/native-checks",
        "k/top-control",
        "k/controls",
        "k/summary",
        "kalt/summary",
        "provenance",
    )
    return {
        "published_T1_basis_sha256": hashlib.sha256(basis.read_bytes()).hexdigest(),
        "published_T1_row_sectors": counts,
        "campaign": {key: load(campaign / (key + ".json")) for key in records},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    historical = modes.add_parser("campaign", help="extract the archived campaign")
    historical.add_argument("campaign", type=Path)
    historical.add_argument("out", type=Path)
    historical.add_argument(
        "--basis", type=Path, help="published T1/basis.m from arXiv:2312.08131v2"
    )
    cut = modes.add_parser("kernels", help="encode the generated per-word cut kernels")
    cut.add_argument("kernels", type=Path)
    cut.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.mode == "kernels":
        dump(args.output, load(args.kernels))
        return
    args.campaign = args.campaign.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    dump(
        args.out / "campaign.json.gz",
        evidence(
            args.campaign,
            args.basis
            or args.campaign.parents[1] / "oracle/two-loop/2312.08131v2/anc/T1/basis.m",
        ),
    )
    dump(args.out / "triangle-plans.json.gz", plans(args.campaign))
    data = fits(args.campaign)
    data["ordering_top"], data["ordering_lower_witness"] = certificate(args.campaign)
    dump(args.out / "coefficients.json.gz", data)
    dump(args.out / "daughter215-weights.json.gz", born_weights(args.campaign))
    src = args.campaign / "fixtures/k-subloop-daughters-routeA.json.gz"
    dst = args.out / "daughter-checks.json.gz"
    dst.write_bytes(src.read_bytes())
    print(hashlib.sha256(dst.read_bytes()).hexdigest(), dst.name)


if __name__ == "__main__":
    main()
