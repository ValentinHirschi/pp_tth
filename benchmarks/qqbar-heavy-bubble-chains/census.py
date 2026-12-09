"""Classification of the 156 single-heavy (one closed top trace, no closed light trace) one-flavour q qbar two-loop
routes and selection of the 23 top-bubble chains.  Standard library only.

Inputs (all shipped or public):
  fixtures/routes-single-heavy.json.gz            the 156 route records, verbatim from the (private, under-audit)
                                                  728-route one-flavour inventory, plus one double-heavy route used
                                                  only as a negative control
  ../qqbar-bridge-partners/census_partners.py     public block/spine analyser (analyse, kind)
  ../qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz   the public 87 light routes (sibling map, disjointness)
  ../../double_heavy_double_virtual/fixtures/census.json      the public double-heavy census (disjointness)

Rules.  closed-Higgs: the external Higgs vertex lies on the closed top trace.  Chain: census_partners.analyse finds
an s-channel chain (all blocks joined by loop-independent gluons on p1 + p2) and its spine contains a closed
two-edge top bubble 'Bt'.  coupled: some block carries both loop momenta.  Every chain must have exactly one closed
top trace with two edges, no light trace, the Higgs off the trace, weight (-1)^(closed fermion + ghost loops) x
ExternalFermionOrderingSign(-1)/AutG(2 for a gluon bubble, else 1), and a unique light sibling among the public 87
(same multigraph with the top bubble replaced by a light bubble, same weight, spine with Bt -> Bq).

  python -B census.py [--inject NAME ...]      prints the classification; --inject adds routes to the class
                                               (negative control: each injected route must be rejected)
"""
import collections
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "benchmarks/qqbar-bridge-partners"))
import census_partners as CP  # noqa: E402

LIGHT = {1, 2, 3, 4, 5}
FIX = HERE / "fixtures/routes-single-heavy.json.gz"
LIGHT87 = ROOT / "benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz"
DH = ROOT / "double_heavy_double_virtual/fixtures/census.json"
CHAIN_BUCKET = "top-bubble chain on the s-channel gluon"


class CensusError(Exception):
    pass


def require(ok, msg):
    if not ok:
        raise CensusError(msg)


def load(p):
    b = gzip.open(p, "rb").read() if str(p).endswith(".gz") else open(p, "rb").read()
    return json.loads(b), hashlib.sha256(b).hexdigest()


def closed_top_edges(r):
    s = set()
    for f in r["fermions"]:
        if not f["external"] and abs(f["pdg"]) == 6:
            s |= set(f["edges"])
    return s


def higgs_on_closed_top(r):
    H = r["external_vertices"][4]
    top = closed_top_edges(r)
    vs = {v for e in r["edges"] if e["edge"] in top for v in (e["source"], e["target"])}
    return H in vs


def closed_top_shares_loop(r):
    top = closed_top_edges(r)
    in_top = {i for e in r["edges"] if e["edge"] in top for i in (0, 1) if e["coeff"][i]}
    others = {i for e in r["edges"] if e["edge"] not in top for i in (0, 1) if e["coeff"][i]}
    return bool(in_top & others) or len(in_top) > 1


def iso_form(r):
    """labelled multigraph: closed quark traces (top or light) -> 'closed' edges, closed-loop qqg/ttg vertices merged,
    vertices labelled by kind and external roles; momentum routing ignored"""
    closed = set()
    for f in r["fermions"]:
        if not f["external"] and (abs(f["pdg"]) == 6 or abs(f["pdg"]) in LIGHT):
            closed |= set(f["edges"])
    legs = collections.defaultdict(list)
    for e in r["edges"]:
        legs[e["source"]].append(abs(e["pdg"]))
        legs[e["target"]].append(abs(e["pdg"]))
    cv = {v for e in r["edges"] if e["edge"] in closed for v in (e["source"], e["target"])}
    lab = {}
    for v, n in r["vertices"].items():
        k = CP.kind(n, legs[int(v)])
        if int(v) in cv and k in ("ttg", "qqg"):
            k = "closed-qqg"
        lab[int(v)] = (k, tuple(i for i, xv in enumerate(r["external_vertices"]) if xv == int(v)))
    E = []
    for e in r["edges"]:
        typ = "closed" if e["edge"] in closed else {21: "g", 9000005: "gh", -9000005: "gh"}.get(e["pdg"], "f%d" % abs(e["pdg"]))
        a, b = e["source"], e["target"]
        if e["pdg"] < 0:
            a, b = b, a
        if typ == "g":
            a, b = min(a, b), max(a, b)
        E.append((a, b, typ))
    return lab, E


def isomorphic(r1, r2):
    l1, e1 = iso_form(r1)
    l2, e2 = iso_form(r2)
    if sorted(l1.values()) != sorted(l2.values()) or len(e1) != len(e2):
        return False
    v1 = sorted(l1, key=lambda v: (l1[v], v))
    target = collections.Counter((b, c, t) for b, c, t in e2 if t != "g")
    tg = collections.Counter((min(b, c), max(b, c)) for b, c, t in e2 if t == "g")

    def ok(m, full=False):
        cnt, cg = collections.Counter(), collections.Counter()
        for a, b, t in e1:
            if a in m and b in m:
                if t == "g":
                    x, y = m[a], m[b]
                    cg[(min(x, y), max(x, y))] += 1
                else:
                    cnt[(m[a], m[b], t)] += 1
        if full:
            return cnt == target and cg == tg
        return all(target[k] >= n for k, n in cnt.items()) and all(tg[k] >= n for k, n in cg.items())

    def bt(i, m, used):
        if i == len(v1):
            return ok(m, full=True)
        v = v1[i]
        for w in l2:
            if w not in used and l2[w] == l1[v]:
                m[v] = w
                used.add(w)
                if ok(m) and bt(i + 1, m, used):
                    return True
                used.discard(w)
                del m[v]
        return False
    return bt(0, {}, set())


def bucket(x):
    if x["higgs_on_closed_top"]:
        return "closed-Higgs"
    if x["class"].startswith("chain:") and "Bt" in x.get("spine", []):
        return CHAIN_BUCKET
    if x["class"] == "coupled":
        return "coupled" if x["closed_top_shares_loop"] else "coupled (other)"
    return x["class"]


def group_of(spine):
    if spine[-1] == "T1":
        return "a_top_current"
    if spine[0] == "Vq1-A":
        return "b_incoming_vertex_abelian"
    if spine[0] == "Vq1-NA":
        return "b_incoming_vertex_nonabelian"
    if "Bg" in spine:
        return "b_gluon_bubble"
    if "Bgh" in spine:
        return "b_ghost_bubble"
    return "?"


def run(inject=()):
    A, fx_sha = load(FIX)
    one, one_sha = load(LIGHT87)
    dh, dh_sha = load(DH)
    routes = A["routes"]
    by_id = {r["id"]: r for r in routes}
    by_name = {r["name"]: r for r in routes + A["negative_control_routes"]["routes"]}
    require(len(by_id) == len(routes), "duplicate directed id among the route records")
    tc = A["source"]["trace_counts"]
    expect = sum(v for k, v in tc.items() if k.startswith("light0_top1"))
    rows = []
    for r in routes:
        x = CP.analyse(r)
        x.update({"trace_class": r["trace_class"], "higgs_on_closed_top": higgs_on_closed_top(r),
                  "closed_top_shares_loop": closed_top_shares_loop(r)})
        x["bucket"] = bucket(x)
        rows.append(x)
    require(all(x["trace_class"].startswith("light0_top1") for x in rows), "a shipped route is not single-heavy")
    require(len(rows) == expect == 156, "single-heavy count %d, inventory header %d" % (len(rows), expect))
    part = collections.Counter(x["bucket"] for x in rows)
    cls = [x for x in rows if x["bucket"] == CHAIN_BUCKET]
    for nm in inject:
        r = by_name[nm]
        x = CP.analyse(r)
        x.update({"trace_class": r["trace_class"], "higgs_on_closed_top": higgs_on_closed_top(r),
                  "closed_top_shares_loop": closed_top_shares_loop(r)})
        cls.append(x)
        by_id.setdefault(r["id"], r)
    # K2: structure and weight of each chain
    for x in cls:
        r = by_id[x["id"]]
        require("spine" in x and x["class"].startswith("chain:"), "%s: not an s-channel chain (%s)" % (x["name"], x["class"]))
        require(x["trace_class"].startswith("light0_top1"), "%s: not single-heavy n_l^0 (%s)" % (x["name"], x["trace_class"]))
        tops = [f for f in r["fermions"] if not f["external"] and abs(f["pdg"]) == 6]
        lights = [f for f in r["fermions"] if not f["external"] and abs(f["pdg"]) in LIGHT]
        require(len(tops) == 1 and len(tops[0]["edges"]) == 2 and not lights, "%s: closed top trace is not a bubble" % x["name"])
        require(not x["higgs_on_closed_top"], "%s: Higgs on the closed top loop" % x["name"])
        require(x.get("s_channel_only", False), "%s: chain not on the s-channel momentum" % x["name"])
        nloops = len(r["fermions"]) - sum(1 for f in r["fermions"] if f["external"]) + len(r.get("ghosts", []))
        want = ("InternalFermionLoopSign(-1)*" if nloops % 2 else "") + "ExternalFermionOrderingSign(-1)/AutG(%d)" % (2 if "Bg" in x["spine"] else 1)
        require(r["weight"] == want, "%s: weight %s != %s" % (x["name"], r["weight"], want))
    require(len({x["id"] for x in cls}) == len(cls), "duplicate id in the class")
    # K3: disjointness
    dh_ids = set(re.findall(r"(?<![0-9a-f])[0-9a-f]{32}(?![0-9a-f])", json.dumps(dh)))
    light_ids = {r["id"] for r in one["routes"]}
    cls_ids = {x["id"] for x in cls}
    require(not (cls_ids & dh_ids), "class intersects the public double-heavy census")
    require(not (cls_ids & light_ids), "class intersects the public 87 light routes")
    # sibling map
    sib = {}
    for x in cls:
        m = [r for r in one["routes"] if isomorphic(by_id[x["id"]], r)]
        require(len(m) == 1, "%s: %d light siblings (need exactly one)" % (x["name"], len(m)))
        L = CP.analyse(m[0])
        require([("Bq" if s == "Bt" else s) for s in x["spine"]] == L.get("spine"), "%s: sibling spine differs" % x["name"])
        require(m[0]["weight"] == by_id[x["id"]]["weight"], "%s: weight differs from its light sibling" % x["name"])
        sib[x["id"]] = {"light_id": m[0]["id"], "light_name": m[0]["name"], "light_spine": L["spine"]}
    require(len({v["light_id"] for v in sib.values()}) == len(sib), "two heavy graphs map to one light sibling")
    spines = collections.Counter("|".join(x["spine"]) for x in cls)
    return {
        "inputs_sha256_uncompressed": {"fixtures/routes-single-heavy.json.gz": fx_sha,
                                       "benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz": one_sha,
                                       "double_heavy_double_virtual/fixtures/census.json": dh_sha},
        "full_inventory": {k: A["source"][k] for k in ("full_inventory_sha256", "full_inventory_routes", "trace_counts", "status")},
        "single_heavy_total": len(rows),
        "partition_of_156": dict(sorted(part.items())),
        "class_size": len(cls),
        "class_spines": dict(sorted(spines.items())),
        "class": [{"id": x["id"], "name": x["name"], "spine": x["spine"], "group": group_of(x["spine"]),
                   "weight": by_id[x["id"]]["weight"], "trace_class": x["trace_class"], **sib[x["id"]]}
                  for x in sorted(cls, key=lambda y: y["name"])],
        "public_light_siblings": {"top_current_11": sum(1 for v in sib.values() if v["light_spine"][-1] == "T1"),
                                  "partners_12": sum(1 for v in sib.values() if v["light_spine"][-1] != "T1")},
        "disjoint_from": {"public_double_heavy_census_ids": len(dh_ids), "public_light_routes": len(light_ids)},
        "all_156": [{"id": x["id"], "name": x["name"], "trace_class": x["trace_class"], "class": x["class"],
                     "spine": x.get("spine"), "bucket": x["bucket"]} for x in sorted(rows, key=lambda y: y["name"])],
    }


if __name__ == "__main__":
    inj = sys.argv[2:] if len(sys.argv) > 1 and sys.argv[1] == "--inject" else []
    try:
        d = run(inj)
    except CensusError as e:
        print("CENSUS REJECTED:", e)
        sys.exit(1)
    print(json.dumps({k: d[k] for k in ("single_heavy_total", "partition_of_156", "class_size", "class_spines",
                                        "public_light_siblings", "disjoint_from")}, indent=1))
