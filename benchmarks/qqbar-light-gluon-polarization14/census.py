"""Census of the 14 directed light-quark two-loop s-channel gluon self-energy routes (gate 1).

From the pinned native inventories: the routes of the coupled class (public census_partners.analyse) whose q
and qbar sit on one vertex are the current self-energies.  Each is typed from its block, its Born side read
from the Higgs vertex, its exact colour decomposed into x C_F T_F + y C_A T_F (feynman.colour_decompose), and
it is located against every previously evaluated public set by directed native ID.  The colour-tag ledger
splits the 14 routes into (ID, colour tag) fragments and proves

    all14 (full colour) = published C_F T_F projection of the six  +  entire new C_A T_F  (each fragment once).

    python -B census.py            -> census.json
"""
import collections
import sys

import common as K

sys.path.insert(0, str(K.CENSUS_PARTNERS_PY))
import census_partners as CP  # noqa: E402  (public, pinned)
import feynman as F  # noqa: E402

TOPV = ("V_137", "V_141")


def block_type(r):
    B = F.block(r)
    se = B["se"]
    inside = B["inside"]
    vt = collections.Counter(r["vertices"][str(v)] for v in se)
    closed = [f for f in r["fermions"] if not f["external"]]
    assert len(closed) == 1
    loop = set(closed[0]["edges"])

    def connected(edges):
        par = {v: v for v in se}

        def f(v):
            while par[v] != v:
                v = par[v]
            return v
        for e in edges:
            par[f(e["source"])] = f(e["target"])
        return len({f(v) for v in se}) == 1
    onepi = all(connected([x for x in inside if x is not e]) for e in inside)
    nl = len(loop)
    if vt.get("V_37"):
        t = "four-gluon tadpole with light bubble"
    elif nl == 4:
        g = [e for e in inside if e["pdg"] == 21]
        a, b = g[0]["source"], g[0]["target"]
        adj = collections.defaultdict(set)
        for e in r["edges"]:
            if e["edge"] in loop:
                adj[e["source"]].add(e["target"])
                adj[e["target"]].add(e["source"])
        t = "quark loop + quark self-energy insertion" if b in adj[a] else "quark loop + exchanged gluon (vertex type)"
    elif nl == 3 and vt.get("V_36") == 1:
        t = "light triangle + g g g"
    elif nl == 2 and vt.get("V_36") == 2:
        t = "gluon loop with light bubble on one line"
    else:
        t = "other"
    return {"type": t, "block_vertices": dict(sorted(vt.items())), "light_loop_edges": nl,
            "internal_lines": len(inside), "one_particle_irreducible": onepi, "scaleless_block": B["vin"] == B["vout"]}


def fr(x):
    return str(x)


def evaluated_sets(A):
    cp = K.load_json(K.ROOT / "benchmarks/qqbar-bridge-partners/fixtures/census-partners.json")
    twelve = set(cp["partners_one"])
    chains = {x["id"] for x in cp["all_one"] if x["class"].startswith("chain:")}
    eleven = {x["id"] for x in cp["all_one"] if x["class"] == "chain:Vq0|Bq|T1"}
    nlnh = {x["id"] for x in cp["all_one"] if x["class"] == "other-factorised"} | set(cp["nl_nh_top_bubble_chains_one"])
    inc = K.load_json(K.ROOT / "benchmarks/qqbar-incoming-nonabelian/census.json")
    incoming8 = set(inc["class_one_flavour"])
    cur = K.load_json(K.ROOT / "benchmarks/two-loop-current-graphs.json")
    d098_106 = {m["native_id"] for m in cur["matches"] if m["role"] == "incoming_vertex_with_light_bubble"}
    public6 = {m["native_id"]: m for m in cur["matches"] if m["role"].startswith("radiative")}
    tl = K.load_json(K.ROOT / "benchmarks/qqbar-topline-nl.json")
    topline8 = {v["native_id"] for v in tl["native_graph_map"]["map"].values()}
    sets = {"released 12 partners": twelve, "eleven (Vq0|Bq|T1)": eleven, "23 union": twelve | eleven,
            "incoming non-Abelian 8 (separate class, not part of the 14)": incoming8,
            "D098/D106 incoming vertex with light bubble": d098_106, "C_F top-line 8": topline8,
            "n_l n_h factorised": nlnh, "all one-particle-reducible chains": chains,
            "public radiative six (C_F T_F projection)": set(public6)}
    return sets, public6, inc


def main(out="census.json"):
    K.require_pins()
    A = K.load_json(K.ONE)
    Fv = K.load_json(K.FIVE)
    rows = {}
    skipped = []
    classes = collections.Counter()
    for r in A["routes"]:
        a = CP.analyse(r)
        classes[a["class"]] += 1
        if a["class"] != "coupled":
            continue
        ev = r["external_vertices"]
        if ev[0] != ev[1]:
            continue
        top = {int(v) for v, nm in r["vertices"].items() if nm in TOPV}
        if any((e["coeff"][0] or e["coeff"][1]) and ({e["source"], e["target"]} & (top | {ev[0]}))
               for e in r["edges"]):
            skipped.append(r["name"])
            continue                      # loop touches the top line: not a current self-energy
        bt = block_type(r)
        row = {"id": r["id"], "weight": r["weight"], "AutG": F.autg(r["weight"]),
               "born_diagram": "H next to t" if ev[4] == ev[2] else "H next to tbar", **bt}
        if not bt["scaleless_block"]:
            g = F.Graph(r)
            col = g.colour()
            row["colour_exact"] = {"x_CF_TF": [fr(col["x_CF_TF"][0]), fr(col["x_CF_TF"][1])],
                                   "y_CA_TF": [fr(col["y_CA_TF"][0]), fr(col["y_CA_TF"][1])],
                                   "SU3": [fr(col["SU3"][0]), fr(col["SU3"][1])],
                                   "checked_at_N": [2, 3, 4, 5]}
            row["family_maps"] = len(g.maps)
        rows[r["name"]] = row
    names = sorted(rows)
    assert names == K.ALL14, names
    coupled = classes["coupled"]
    proven = set(A["singular_sectors"]["proven_scaleless_ids"])
    scaleless = sorted(n for n in names if rows[n]["scaleless_block"])
    assert {rows[n]["id"] for n in scaleless} == proven and scaleless == K.SCALELESS
    sets, public6, inc = evaluated_sets(A)
    ids = {n: rows[n]["id"] for n in names}
    overlap = {k: sorted(n for n in names if ids[n] in v) for k, v in sets.items()}
    expect_public = ["D091", "D092", "D093", "D099", "D100", "D101"]
    assert overlap["public radiative six (C_F T_F projection)"] == expect_public
    for k, v in overlap.items():
        if not k.startswith("public radiative six"):
            assert v == [], (k, v)
    # the separate incoming eight are disjoint and also coupled, q qbar on different vertices
    inc_rows = {x["name"]: x for x in inc["rows"]}
    assert sorted(n for n, x in inc_rows.items() if x["class"].startswith("current self-energy")) == names
    # colour-tag ledger
    ledger = []
    for n in names:
        row = rows[n]
        if row["scaleless_block"]:
            ledger.append({"route": n, "tag": "zero (scaleless)", "status": "exact zero", "in_all14": True})
            continue
        x = row["colour_exact"]["x_CF_TF"]
        y = row["colour_exact"]["y_CA_TF"]
        for tag, val in (("CF_TF", x), ("CA_TF", y)):
            if val == ["0", "0"]:
                continue
            if tag == "CF_TF":
                status = "public (C_F T_F projection of the six)"
                assert ids[n] in public6
            else:
                status = "new"
            ledger.append({"route": n, "tag": tag, "coefficient": val, "status": status, "in_all14": True})
    keys = [(e["route"], e["tag"]) for e in ledger]
    assert len(keys) == len(set(keys)), "duplicate fragment"
    pub = [k for k, e in zip(keys, ledger) if e["status"].startswith("public")]
    new = [k for k, e in zip(keys, ledger) if e["status"] == "new"]
    zero = [k for k, e in zip(keys, ledger) if e["status"] == "exact zero"]
    assert set(pub) | set(new) | set(zero) == set(keys) and not (set(pub) & set(new))
    covered = {k[0] for k in keys}
    assert covered == set(names), "missing route"
    # public bookkeeping agrees with exact colour
    for i, m in public6.items():
        n = m["graph_name"]
        c = rows[n]["colour_exact"]
        if m["colour"]["residual"] == "0":
            assert c["y_CA_TF"] == ["0", "0"] and c["x_CF_TF"] == ["1", "0"]
        else:
            assert m["colour"]["residual"] == "-C_A T_F/2" and c["y_CA_TF"] == ["-1/2", "0"] and c["x_CF_TF"] == ["1", "0"]
    groups = {
        "public_whole (pure C_F T_F, entirely in the public six)": sorted(n for n in names if (n, "CF_TF") in pub and (n, "CA_TF") not in new),
        "public_CF_plus_new_CA_fragment (-C_A T_F/2)": sorted(n for n in names if (n, "CF_TF") in pub and (n, "CA_TF") in new),
        "genuinely_new_contributing (pure C_A T_F)": sorted(n for n in names if (n, "CA_TF") in new and (n, "CF_TF") not in pub),
        "exact_scaleless_zero": scaleless}
    assert groups["public_whole (pure C_F T_F, entirely in the public six)"] == ["D091", "D092", "D099", "D100"]
    assert groups["public_CF_plus_new_CA_fragment (-C_A T_F/2)"] == ["D093", "D101"]
    assert groups["genuinely_new_contributing (pure C_A T_F)"] == ["D014", "D017", "D031", "D033", "D036", "D038"]
    # five-flavour copies by flavour-blind structural key
    key1 = {CP.norm_key(r): r["id"] for r in A["routes"]}
    five = collections.defaultdict(list)
    for r in Fv["routes"]:
        p = key1.get(CP.norm_key(r))
        if p in ids.values():
            fl = sorted({abs(f["pdg"]) for f in r["fermions"] if not f["external"] and abs(f["pdg"]) in CP.LIGHT})
            five[p].append({"id": r["id"], "name": r["name"], "closed_flavours": fl})
    by_name = {}
    for n in names:
        lst = sorted(five[ids[n]], key=lambda x: x["closed_flavours"])
        assert [x["closed_flavours"] for x in lst] == [[1], [2], [3], [4], [5]], (n, lst)
        by_name[n] = lst
    n5 = sum(len(v) for v in by_name.values())
    assert n5 == 70
    res = {
        "schema": "qqbar-light-gluon-polarization14-census/1",
        "inputs": {"one": {"path": "benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz",
                           **K.PINS["benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz"]},
                   "five": {"path": "benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-five.json.gz",
                            **K.PINS["benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-five.json.gz"]}},
        "selection": "census_partners.analyse class 'coupled', q and qbar on one vertex, and no loop-momentum-dependent edge touching the q qbar vertex or a top-line vertex",
        "coupled_with_q_qbar_on_one_vertex_but_loop_on_top_line": sorted(skipped),
        "one_flavour_routes": len(A["routes"]), "coupled_one_flavour": coupled,
        "current_self_energies": len(names), "nonzero": [n for n in names if not rows[n]["scaleless_block"]],
        "scaleless_native_proven": scaleless,
        "type_counts": dict(sorted(collections.Counter(rows[n]["type"] for n in names).items())),
        "all_one_particle_irreducible": all(rows[n]["one_particle_irreducible"] for n in names),
        "rows": rows,
        "colour_tag_ledger": ledger,
        "ledger_checks": {"fragments": len(keys), "duplicates": 0, "missing_routes": 0,
                          "public_fragments": len(pub), "new_fragments": len(new), "zero_routes": len(zero),
                          "identity": "all14 = published C_F T_F projection of six (6 fragments) + entire new C_A T_F (8 fragments), each once; zeros 2"},
        "groups": groups,
        "overlap_with_evaluated_sets": overlap,
        "evaluated_set_sizes": {k: len(v) for k, v in sets.items()},
        "five_flavour_copies": by_name, "five_flavour_copy_count": n5,
        "five_flavour_note": "five-flavour names differ from one-flavour names; copies are matched by flavour-blind structure (census_partners.norm_key)",
    }
    K.write_json(K.HERE / out, res)
    return res


if __name__ == "__main__":
    r = main(*(sys.argv[1:] or []))
    print({k: r[k] for k in ("coupled_one_flavour", "current_self_energies", "type_counts", "groups", "five_flavour_copy_count")})
