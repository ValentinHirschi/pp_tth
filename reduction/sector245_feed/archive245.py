"""Extract human-readable seeds and exact fit inputs from a trusted producer archive."""

import argparse
import gzip
import json
import pickle
import sys
from itertools import combinations_with_replacement as combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cut245 import GENERATORS, HERE, UNIT, Family, mask
from pack import dump

MODELS = {"default": "plan245.pkl", "alternate": "alt/plan245-alt.pkl"}


def trusted(path):
    with path.open("rb") as fp:
        return pickle.load(fp)


def seeds():
    for dots in range(3):
        for raised in combinations((0, 2, 4, 5, 6, 7), dots):
            for rank in range(8):
                for low in combinations((1, 3, 8, 9, 10), rank):
                    w = list(UNIT)
                    for j in raised:
                        w[j] += 1
                    for j in low:
                        w[j] -= 1
                    yield tuple(w)


def plans(campaign, out):
    sources = {}
    wanted = {}
    for name, file in MODELS.items():
        plan = trusted(campaign / file)
        words = plan["words"]
        rels = []
        for i, lead in plan["expect"]:
            row = frozenset((words[k], v) for k, v in plan["rows"][i].items())
            wanted[row] = None
            rels.append((row, words[lead]))
        sources[name] = (rels, plan["info"]["masters"], plan["chart"], plan["mu"])
    parent = HERE.parent / "sector247_feed" / "daughter-checks.json.gz"
    fixture = json.loads(gzip.decompress(parent.read_bytes()))
    sets = [
        {tuple(w) for w, _, _ in group["terms"] if mask(w) == 245}
        for group in fixture["rows"].values()
    ]
    if len(sets[0]) != 549 or any(s != sets[0] for s in sets):
        raise ValueError("Parent source differs across signed Born classes")
    chart = sources["default"][2]
    family = Family(chart)
    for seed in seeds():
        for gen, (q, v) in enumerate(GENERATORS):
            sig = frozenset(family.ibp(seed, q, v).items())
            if sig in wanted:
                wanted[sig] = (seed, gen)
    if None in wanted.values():
        raise ValueError("Failed to identify a producer IBP equation")
    outdoc = {
        "chart": chart,
        "sources": sorted(sets[0]),
        "mu": [[w, str(c)] for w, c in sorted(sources["default"][3].items())],
        "plans": {},
    }
    for name, (rels, ms, ch, murow) in sources.items():
        if ch != chart or murow != sources["default"][3]:
            raise ValueError("Cut definitions differ between orderings")
        outdoc["plans"][name] = {
            "masters": ms,
            "generators": [[*wanted[row], lead] for row, lead in rels],
        }
    dump(out, outdoc)


FIT_FILES = {
    "default": "fit245.pkl",
    "alternate": "alt/fit-alt.pkl",
    "curvature": "cprime/fit-cprime.pkl",
    "parent_215_control": "ctl215/fit215.pkl",
}


def encode(pair, denominators):
    num, den = pair
    den = list(map(str, den))
    if den not in denominators:
        denominators.append(den)
    return [list(map(str, num)), denominators.index(den)]


def fits(campaign, out):
    result = {}
    for name, path in FIT_FILES.items():
        fit = trusted(campaign / path)
        dens = []
        rows = {}
        for key in sorted({key for key, mi in fit["rec"] if not isinstance(key, str)}):
            flavour, c, kind, part = key
            label = f"{flavour.replace('^', '')}-{c}-{kind}"
            vals = rows.setdefault(label, [None] * 4)
            for i in (0, 1):
                vals[2 * i + part] = encode(fit["rec"][key, i], dens)
        basis = {
            k: [encode(fit["rec"][k, i], dens) for i in (0, 1)] for k in ("MU", "UNIT")
        }
        result[name] = {
            "masters": fit["masters"],
            "denominators": dens,
            "basis": basis,
            "rows": rows,
            "fit_points": fit["NFIT"],
            "holdouts_per_prime": fit["NHOLD"],
            "crt_primes": fit["primes"],
            "fresh_primes": fit["fresh"],
        }
    dump(out, result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("command", choices=["plans", "fits"])
    p.add_argument("campaign", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    {"plans": plans, "fits": fits}[args.command](args.campaign, args.output)
