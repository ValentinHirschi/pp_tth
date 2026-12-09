"""Select graphs from the native full directed inventory and identify their exact light siblings."""
import gzip
import hashlib
import itertools
import json
import math
from collections import Counter, defaultdict
from functools import lru_cache

from files import FULL, LIGHT, load_json

FULL_SHA256 = "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994"


@lru_cache(maxsize=1)
def load_full():
    raw = gzip.decompress(FULL.read_bytes())
    if hashlib.sha256(raw).hexdigest() != FULL_SHA256:
        raise ValueError("wrong full native gg census")
    return json.loads(raw)


def cycle(route):
    return [f for f in route["fermions"] if not f["external"]]


def factorizes(edges):
    primitive = set()
    for edge in edges:
        k, l = edge["coeff"][:2]
        divisor = math.gcd(k, l)
        if divisor:
            if k < 0 or (k == 0 and l < 0):
                divisor = -divisor
            primitive.add((k // divisor, l // divisor))
    if len(primitive) != 2:
        return False
    (a, b), (c, d) = primitive
    return abs(a*d - b*c) == 1


def classify(route):
    traces = cycle(route)
    if len(traces) != 1 or abs(traces[0]["pdg"]) != 6:
        return None
    edges = route["edges"]
    fact = not any(e["coeff"][0] and e["coeff"][1] for e in edges)
    if fact != factorizes(edges):
        raise ValueError("native and unimodular tests disagree at " + route["id"])
    if not fact:
        return "nonfactorised"
    closed = set(traces[0]["edges"])
    vertices = {e[v] for e in edges if e["edge"] in closed for v in ("source","target")}
    if route["external_vertices"][4] in vertices:
        return "closed_H"
    other = [e for e in edges if any(e["coeff"][:2]) and e["edge"] not in closed]
    if any(abs(e["pdg"]) == 6 for e in other):
        return "open_top_current"
    if not other or any(abs(e["pdg"]) not in (21,9000005) for e in other):
        raise ValueError("unexpected second-loop content")
    return "ghost" if route["ghosts"] else "pure_gluon"


def diagram(route):
    """Fixed external legs and directed fermion/FP flow. Ignore loop routing and vertex numbering."""
    closed = set(cycle(route)[0]["edges"])
    endpoints = {e[v] for e in route["edges"] if e["edge"] in closed for v in ("source","target")}
    classes = defaultdict(list)
    for label, vertex in route["vertices"].items():
        v = int(label)
        legs = tuple(i for i, dst in enumerate(route["external_vertices"]) if dst == v)
        classes[("closed-fermion-gluon" if v in endpoints else vertex, legs)].append(v)
    groups = sorted(classes)
    first = tuple((group,len(classes[group])) for group in groups)
    forms=[]
    for perm in itertools.product(*(itertools.permutations(classes[g]) for g in groups)):
        m={v:i for i,v in enumerate(itertools.chain.from_iterable(perm))}
        edges=[]
        for e in route["edges"]:
            a,b=m[e["source"]],m[e["target"]]
            p=e["pdg"]
            if p==21:
                a,b=sorted((a,b))
            elif p<0:
                a,b=b,a
            particle=1 if e["edge"] in closed else abs(p)
            edges.append((particle,a,b))
        forms.append(tuple(sorted(edges)))
    return first,min(forms)


def select():
    data=load_full()
    rows=data["routes"]
    if len(rows)!=5678 or len({r["id"] for r in rows})!=len(rows):
        raise ValueError("invalid directed inventory")
    totals=Counter()
    traces=Counter()
    selected=[]
    open_ids=[]
    massless=load_json(LIGHT)["factorized"]
    partners={diagram(r):r for r in rows if r["id"] in massless}
    if len(partners)!=28:
        raise ValueError("directed light diagrams are not distinct")
    scaleless=set(data["singular_sectors"]["proven_scaleless_ids"])
    for row in rows:
        cls=classify(row)
        if cls is None:
            continue
        totals[cls]+=1
        traces[len(row["ghosts"])]+=1
        if cls=="open_top_current":
            open_ids.append(row["id"])
        if cls not in ("ghost","pure_gluon"):
            continue
        shape={2:"bubble",3:"triangle"}[len(cycle(row)[0]["edges"])]
        light=partners[diagram(row)]
        selected.append(dict(name=row["name"],id=row["id"],subset=cls,closed_top=shape,
                             light_id=light["id"],light_name=light["name"],weight=row["weight"],
                             proven_scaleless_in_inventory=row["id"] in scaleless))
    selected.sort(key=lambda g:(g["subset"]=="ghost",g["closed_top"],g["name"]))
    if len({r["light_id"] for r in selected})!=28 or totals!=dict(nonfactorised=778,closed_H=180,open_top_current=33,pure_gluon=16,ghost=12) or traces!={0:969,1:50}:
        raise ValueError("incomplete census or mismatched light partners")
    return dict(counts=dict(totals),ghost_multiplicity=dict(traces),graphs=selected,open33=sorted(open_ids))
