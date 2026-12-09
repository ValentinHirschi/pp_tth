"""Native census of qqbar single-light two-loop graphs: find the light bubble on the s-channel
bridge gluon sewn to a one-loop open-top-current (Higgs on open top line).  Standard library only.
  python -B census.py NATIVE_ONE.json NATIVE_FIVE.json OUT.json
"""
import collections, gzip, hashlib, json, math, sys

LIGHT = {1, 2, 3, 4, 5}


def load(path):
    with gzip.open(path, "rt") if str(path).endswith(".gz") else open(path) as stream:
        return json.load(stream)


def loop_dirs(edges):
    dirs = set()
    for e in edges:
        k, l = e["coeff"][:2]
        g = math.gcd(k, l)
        if g:
            s = 1 if k > 0 or (k == 0 and l > 0) else -1
            dirs.add((s * k // g, s * l // g))
    return dirs


def factorizes(loops):
    d = loop_dirs(loops)
    if len(d) != 2:
        return False
    (a, b), (c, e) = d
    return abs(a * e - b * c) == 1


def classify(r):
    E = {e["edge"]: e for e in r["edges"]}
    ext = r["external_vertices"]
    closed = [f for f in r["fermions"] if not f["external"]]
    nlight = [f for f in closed if abs(f["pdg"]) in LIGHT]
    ntop = [f for f in closed if abs(f["pdg"]) == 6]
    out = {"id": r["id"], "name": r["name"], "weight": r["weight"],
           "light_traces": len(nlight), "top_traces": len(ntop), "ghost_traces": len(r.get("ghosts", []))}
    if (len(nlight), len(ntop), out["ghost_traces"]) != (1, 0, 0):
        out["class"] = "other-trace-content"
        return out
    loops = [e for e in r["edges"] if any(e["coeff"][:2])]
    out["factorized"] = factorizes(loops)
    lf = nlight[0]
    light_edges = lf["edges"]
    out["light_len"] = len(light_edges)
    lverts = set()
    for i in light_edges:
        lverts |= {E[i]["source"], E[i]["target"]}
    # gluons attached to the light trace
    att = [e for e in r["edges"] if e["edge"] not in light_edges and e["pdg"] == 21 and
           ({e["source"], e["target"]} & lverts)]
    out["light_attachments"] = [(e["edge"], e["coeff"]) for e in att]
    qv = ext[0]
    out["incoming_vertex_shared"] = ext[0] == ext[1]
    # other loop content (edges carrying loop momentum, not light)
    other = [e for e in loops if e["edge"] not in light_edges]
    out["other_loop_pdgs"] = sorted({abs(e["pdg"]) for e in other})
    top_edges = [e for e in r["edges"] if abs(e["pdg"]) == 6]
    out["top_line_edges"] = len(top_edges)
    out["higgs_vertex_on_top"] = r["vertices"][str(ext[4])] == "V_141"
    sq = lambda c: tuple(c[2:6])
    # bridge-bubble: light bubble whose both attachments are tree gluons with momentum +-(p1+p2)
    tree_s = [e for e in att if not any(e["coeff"][:2]) and sq(e["coeff"]) in {(1, 1, 0, 0), (-1, -1, 0, 0)} and e["coeff"][4:6] == [0, 0]]
    bubble_on_s = len(light_edges) == 2 and len(att) == 2 and len(tree_s) == 2
    out["bubble_on_s_bridge"] = bubble_on_s
    if bubble_on_s:
        # which ends: one at the incoming quark vertex, the other in the open-top-current loop?
        ends = []
        for e in tree_s:
            far = e["target"] if e["source"] in lverts else e["source"]
            ends.append(far)
        out["bubble_far_vertices"] = ends
        out["bubble_to_incoming_vertex"] = qv in ends
        top_loop = [e for e in other]
        out["second_loop_has_top"] = any(abs(e["pdg"]) == 6 for e in top_loop)
        out["second_loop_touches_incoming"] = any(abs(e["pdg"]) in LIGHT for e in top_loop)
    if not out["factorized"]:
        out["class"] = "coupled"
    elif bubble_on_s and out["incoming_vertex_shared"] and out["higgs_vertex_on_top"] and out["bubble_to_incoming_vertex"] and out["second_loop_has_top"] and not out["second_loop_touches_incoming"] and set(out["other_loop_pdgs"]) <= {6, 21}:
        out["class"] = "bridge-bubble x open-top-current"
    elif bubble_on_s and out.get("second_loop_touches_incoming") and not out["second_loop_has_top"]:
        out["class"] = "bridge-bubble x incoming-quark-vertex"
    elif bubble_on_s:
        out["class"] = "bridge-bubble x other"
    else:
        out["class"] = "factorized-other"
    return out


def main(one, five, outp):
    A = load(one)
    F = load(five)
    rows = [classify(r) for r in A["routes"]]
    cnt = collections.Counter(r["class"] for r in rows)
    sel = [r for r in rows if r["class"] == "bridge-bubble x open-top-current"]
    rows5 = [classify(r) for r in F["routes"]]
    sel5 = [r for r in rows5 if r["class"] == "bridge-bubble x open-top-current"]
    res = {"input_sha256": {"one": hashlib.sha256(open(one, 'rb').read()).hexdigest(),
                            "five": hashlib.sha256(open(five, 'rb').read()).hexdigest()},
           "one_flavour_counts": dict(cnt), "five_flavour_counts": dict(collections.Counter(r["class"] for r in rows5)),
           "selected_one": sel, "selected_five": sel5, "all_one": rows}
    json.dump(res, open(outp, "w"), indent=1)
    print(json.dumps(res["one_flavour_counts"]), json.dumps(res["five_flavour_counts"]))
    print(len(sel), len(sel5))
    for r in sel:
        print(r["name"], r["id"], r["weight"], r["light_len"], r["top_line_edges"], r["other_loop_pdgs"])


if __name__ == "__main__":
    main(*sys.argv[1:4])
