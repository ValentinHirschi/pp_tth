"""Remove the s-channel light bubble, then match the remaining labelled directed graph."""
import argparse
from collections import Counter
import gzip
import itertools
import json
from pathlib import Path


def read(path):
    with gzip.open(path, "rt") if str(path).endswith(".gz") else open(path) as f:
        return json.load(f)


def stripped(route):
    traces = [f for f in route["fermions"] if not f["external"] and abs(f["pdg"]) in range(1, 6)]
    if len(traces) != 1 or len(traces[0]["edges"]) != 2:
        raise ValueError("expected a single two-propagator light bubble")
    light = [e for e in route["edges"] if e["edge"] in traces[0]["edges"]]
    vertices = {e[k] for e in light for k in ("source", "target")}
    incident = [e for e in route["edges"] if e not in light and vertices & {e["source"],e["target"]}]
    if len(vertices) != 2 or len(incident) != 2 or vertices & set(route["external_vertices"]):
        raise ValueError("invalid light-bubble boundary")
    ends = []
    for e in incident:
        if e["pdg"] != 21 or e["slot"] is not None or e["coeff"] not in ([0,0,1,1,0,0], [0,0,-1,-1,0,0]):
            raise ValueError("gluon attachment does not carry the s-channel momentum")
        ends.append(next(iter({e["source"],e["target"]} - vertices)))
    incoming = route["external_vertices"][:2]
    if incoming[0] != incoming[1] or incoming[0] not in ends or len(set(ends)) != 2:
        raise ValueError("s-channel bubble does not meet the external massless current")
    return {
        "vertices": {k:v for k,v in route["vertices"].items() if int(k) not in vertices},
        "external_vertices": route["external_vertices"],
        "edges": [e for e in route["edges"] if e not in light + incident] +
                 [{"pdg": 21, "source":ends[0], "target":ends[1], "slot":None}],
    }


def signature(route):
    verts = {int(k):(v,tuple(i for i,n in enumerate(route["external_vertices"]) if n == int(k)))
             for k,v in route["vertices"].items()}
    labels = sorted(set(verts.values()))
    groups = [sorted(k for k in verts if verts[k] == lab) for lab in labels]
    possible = []
    for order in itertools.product(*(itertools.permutations(group) for group in groups)):
        rank = {v:i for i,v in enumerate(itertools.chain.from_iterable(order))}
        edges = []
        for e in route["edges"]:
            a,b = rank[e["source"]],rank[e["target"]]
            p = e["pdg"]
            if p == 21:
                a,b = sorted((a,b))
            elif p < 0:
                a,b = b,a
            edges.append((abs(p), e["slot"] is not None, a,b))
        possible.append(tuple(sorted(edges)))
    return (tuple((lab,len(group)) for lab,group in zip(labels,groups,strict=True)),min(possible))


def match(one, two, selected):
    by_sig = {}
    for r in one:
        by_sig.setdefault(signature(r),[]).append(r)
    rows = []
    for r in two:
        if r["id"] not in selected:
            continue
        matches = by_sig.get(signature(stripped(r)),[])
        if len(matches) != 1:
            raise ValueError(f"{r['name']} has {len(matches)} directed matches")
        m=matches[0]
        rows.append({"two_loop":r["name"],"two_loop_id":r["id"],"one_loop":m["name"],"one_loop_id":m["id"]})
    if len(rows)!=len(selected) or len(set(r["one_loop_id"] for r in rows))!=len(rows):
        raise ValueError("graph map is incomplete or many-to-one")
    return rows


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("one_loop");ap.add_argument("two_loop");ap.add_argument("census");ap.add_argument("output",type=Path)
    a=ap.parse_args()
    source=read(a.one_loop); one=source["channels"]["qqbar"]["routes"] if "channels" in source else source
    rows=match(one,read(a.two_loop)["routes"],{r["id"] for r in read(a.census)["selected_one"]})
    a.output.write_text(json.dumps(rows,indent=1,sort_keys=True)+"\n")
