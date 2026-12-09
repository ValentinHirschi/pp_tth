"""Select the one-closed-top factorised s-channel x open-top-current graphs from the full labelled native gg
census and match them graph by graph to the published 33 light graphs (gg-factorized-top-current)."""

import gzip
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LIGHTDIR = ROOT / "benchmarks" / "gg-factorized-top-current"
sys.path.insert(0, str(LIGHTDIR))
from inventory import (
    KIND,
    by_id,
    factorizes,
    published_module,
    read,
    require,
)
from inventory import (
    select as light_select,
)
from words import word as light_word

FULL = LIGHTDIR / "fixtures" / "native-five.json.gz"
FULL_SHA = "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994"
EXT = ("g1", "g2", "t", "tbar", "H")


def load_full():
    data = gzip.decompress(FULL.read_bytes())
    require(
        hashlib.sha256(data).hexdigest() == FULL_SHA, "Full labelled gg census changed"
    )
    return json.loads(data)


def traces(r):
    fl = r["fermions"]
    return (
        sum(1 for f in fl if not f["external"] and f["pdg"] <= 5),
        sum(1 for f in fl if not f["external"] and f["pdg"] == 6),
        len(r["ghosts"]),
    )


def closed_cycle(r):
    c = [
        f for f in r["fermions"] if not f["external"] and f["pdg"] in (6, 1, 2, 3, 4, 5)
    ]
    require(len(c) == 1, "one closed trace")
    return c[0]


def attachments(r):
    E = {e["edge"]: e for e in r["edges"]}
    ext = dict(zip(EXT, r["external_vertices"]))
    cyc = set(closed_cycle(r)["edges"])
    cv = set()
    for x in cyc:
        cv |= {E[x]["source"], E[x]["target"]}
    att = []
    for v in sorted(cv):
        att += [n for n, vv in ext.items() if vv == v]
        for e in r["edges"]:
            if e["edge"] in cyc or v not in (e["source"], e["target"]):
                continue
            c = e["coeff"]
            s = 1 if e["target"] == v else -1
            att.append("loop" if any(c[:2]) else str(tuple(s * x for x in c[2:])))
    return ext["H"] in cv, tuple(sorted(att)), len(cyc)


def heavy_word(r):
    """Light-benchmark word with the closed top in place of the light trace."""
    sub = json.loads(json.dumps(r))
    cyc = set(closed_cycle(r)["edges"])
    verts = set()
    for e in sub["edges"]:
        if e["edge"] in cyc:
            e["pdg"] = 1 if e["pdg"] > 0 else -1
            e["mass"] = "zero"
            verts |= {e["source"], e["target"]}
    for v in verts:
        sub["vertices"][str(v)] = "V_74"
    return light_word(sub), sub


def signature(r, cyc_edges):
    """Loop-momentum-labelling independent invariants: for each loop the multiset of pairwise external-momentum
    differences with both masses and line species; tree propagator momenta up to sign; vertex kinds; weight;
    powers."""
    groups = {}
    tree = []
    for e in r["edges"]:
        c = e["coeff"]
        kind = (
            "closed"
            if e["edge"] in cyc_edges
            else ("gh" if abs(e["pdg"]) == 9000005 else abs(e["pdg"]))
        )
        if any(c[:2]):
            a = c[0] if c[0] else c[1]
            key = (
                (0, 1) if c[0] == 0 else (1, 0) if c[1] == 0 else (abs(c[0]), abs(c[1]))
            )
            groups.setdefault(key, []).append(
                (tuple(x * a for x in c[2:]), e["mass"], kind)
            )
        else:
            v = tuple(c[2:])
            tree.append((max(v, tuple(-x for x in v)), e["mass"], kind))
    loops = []
    for items in groups.values():
        pair = []
        for i, (ri, mi, ki) in enumerate(items):
            for j, (rj, mj, kj) in enumerate(items):
                if i < j:
                    d = tuple(x - y for x, y in zip(ri, rj))
                    a, b = (
                        (d, (mi, str(ki), mj, str(kj))),
                        (tuple(-x for x in d), (mj, str(kj), mi, str(ki))),
                    )
                    pair.append(min(a, b))
        loops.append(
            (
                len(items),
                tuple(sorted(pair, key=str)),
                tuple(sorted(((m, str(k)) for _, m, k in items))),
            )
        )
    vk = Counter(KIND[v] for v in r["vertices"].values())
    ext = Counter(KIND[r["vertices"][str(v)]] for v in r["external_vertices"])
    return (
        tuple(sorted(loops, key=str)),
        tuple(sorted(tree, key=str)),
        tuple(sorted(vk.items())),
        tuple(sorted(ext.items())),
        r["weight"],
        tuple(sorted(r["powers"])),
    )


def select():
    full = load_full()
    by_trace = Counter(traces(r) for r in full["routes"])
    require(
        len(by_id(full["routes"])) == 5678
        and (by_trace[0, 1, 0], by_trace[0, 1, 1]) == (969, 50),
        "incomplete full labelled census",
    )
    require(
        sum(v for (light, heavy, _), v in by_trace.items() if light == 0 and heavy == 1)
        == 1019,
        "unexpected ghost count in the one-heavy census",
    )
    out, excluded = [], defaultdict(list)
    for r in full["routes"]:
        t = traces(r)
        if t[:2] != (0, 1):
            continue
        loops = [e for e in r["edges"] if any(e["coeff"][:2])]
        if not factorizes(loops):
            excluded[("nonfactorised", f"ghost{t[2]}")].append(r["id"])
            continue
        hc, att, n = attachments(r)
        if hc:
            excluded[("closed_H", f"ghost{t[2]}", n)].append(r["id"])
            continue
        s_channel = att in (
            (("(-1, -1, 0, 0)", "(1, 1, 0, 0)")),
            ("(-1, -1, 0, 0)", "g1", "g2"),
        )
        require(s_channel, f"unexpected open-H closed-top attachment {att}")
        cyc = set(closed_cycle(r)["edges"])
        opn = next(f for f in r["fermions"] if f["external"])
        other = [e for e in loops if e["edge"] not in cyc]
        on_top = sum(1 for e in other if e["edge"] in opn["edges"])
        if t[2] != 0 or on_top == 0:
            kinds = "ghost-loop" if t[2] else "gluon-loop"
            excluded[
                ("open_H_s_channel_x_" + kinds, "bubble" if n == 2 else "triangle")
            ].append(r["id"])
            continue
        w, _ = heavy_word(r)
        out.append(
            {
                "id": r["id"],
                "name": r["name"],
                "word": w,
                "light": "bubble" if n == 2 else "triangle",
                "top_lines": on_top,
                "weight": r["weight"],
                "route": r,
            }
        )
    out.sort(key=lambda x: x["id"])
    require(
        len(out) == 33 and sum(map(len, excluded.values())) == 986,
        "one-heavy census partition",
    )
    return out, excluded, full


def match_light(heavy):
    """Graph-by-graph comparison with the published light 33 (one-flavour d representative)."""
    lsel = light_select()
    native = by_id(read(LIGHTDIR / "fixtures" / "native-one.json.gz")["routes"])
    lw = {light_word(native[x["id"]]): x for x in lsel}
    require(len(lw) == 33, "33 distinct light words")
    pairs = []
    for h in heavy:
        L = lw[h["word"]]
        lr = native[L["id"]]
        # substitute light -> top on the light graph and compare invariants with the heavy route
        lsub = json.loads(json.dumps(lr))
        lcyc = set(closed_cycle(lr)["edges"])
        for e in lsub["edges"]:
            if e["edge"] in lcyc:
                e["pdg"] = 6 if e["pdg"] > 0 else -6
                e["mass"] = "top"
        for e in lsub["edges"]:
            if e["edge"] in lcyc:
                for v in (e["source"], e["target"]):
                    lsub["vertices"][str(v)] = "V_137"
        sh = signature(h["route"], set(closed_cycle(h["route"])["edges"]))
        sl = signature(lsub, lcyc)
        pairs.append(
            {
                "heavy_id": h["id"],
                "heavy_name": h["name"],
                "light_id": L["id"],
                "light_name": L["name"],
                "word": h["word"],
                "invariants_equal_after_substitution": sh == sl,
                "light_weight": lr["weight"],
                "heavy_weight": h["weight"],
                "light_family": lr["family"],
                "heavy_family": h["route"]["family"],
            }
        )
    return pairs


def inventory():
    selected, excluded, full = select()
    pairs = match_light(selected)
    ids = {r["id"] for r in selected}
    require(
        all(p["invariants_equal_after_substitution"] for p in pairs),
        "light substitution changes a directed route",
    )
    require(
        len({p["word"] for p in pairs})
        == len(ids)
        == len({p["light_id"] for p in pairs})
        == 33,
        "directed heavy/light matching",
    )
    require(ids.isdisjoint({p["light_id"] for p in pairs}), "heavy/light ID overlap")
    require(
        all(
            r["weight"]
            == "InternalFermionLoopSign(-1)*ExternalFermionOrderingSign(1)/AutG(1)"
            for r in selected
        ),
        "native weight",
    )
    selected_by_id = {r["id"]: r for r in selected}
    classify = published_module("summarize-two-loop-families.py")
    one_top = [r for r in full["routes"] if traces(r)[:2] == (0, 1)]
    zeros = sorted(
        r["id"] for r in one_top if classify.sector_type(classify.family_key(r))[1]
    )
    external = {
        r["id"]: classify.external_insertions(r)
        for r in one_top
        if classify.external_insertions(r)
    }
    require(
        len(zeros) == 12 and len(external) == 16 and not (set(zeros) & external.keys()),
        "full-inventory scaleless/external split",
    )
    require(ids.isdisjoint(external), "external-leg insertion in amputated selection")
    require(ids.isdisjoint(zeros), "scaleless selected integral")
    double = {r["id"] for r in full["routes"] if traces(r) == (0, 2, 0)}
    require(len(double) == 44 and ids.isdisjoint(double), "double-heavy trace boundary")
    previous_heavy = read(ROOT / "double_heavy_double_virtual/fixtures/census.json")[
        "channels"
    ]["gg"]["graphs"]
    require(
        {r["id"] for r in previous_heavy} == double
        and ids.isdisjoint({r["id"] for r in previous_heavy}),
        "published double-heavy IDs differ from their trace class",
    )
    return {
        "full_census_sha256": FULL_SHA,
        "full_labelled": len(full["routes"]),
        "one_top_no_ghost": 969,
        "one_top_one_ghost": 50,
        "outside": {"|".join(map(str, k)): len(n) for k, n in sorted(excluded.items())},
        "outside_by_directed_id": {
            "|".join(map(str, k)): sorted(v) for k, v in sorted(excluded.items())
        },
        "outside_with_scaleless_massless_subloop": zeros,
        "outside_with_on_shell_external_insertion": {
            g: [list(row) for row in rows] for g, rows in external.items()
        },
        "outside_amputated_scale_present": sum(
            r["id"] not in ids | set(zeros) | external.keys() for r in one_top
        ),
        "members": {
            p["heavy_id"]: {
                "word": p["word"],
                "weight": selected_by_id[p["heavy_id"]]["weight"],
                "native_name": p["heavy_name"],
                "light_partner": p["light_id"],
                "open_top_propagators": selected_by_id[p["heavy_id"]]["top_lines"],
            }
            for p in pairs
        },
    }


if __name__ == "__main__":
    print(json.dumps(inventory(), indent=2))
