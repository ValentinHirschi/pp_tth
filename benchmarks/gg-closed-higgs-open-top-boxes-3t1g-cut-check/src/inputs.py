"""Public, byte-pinned inputs of the 3t1g cut check (standard library only).

Everything is read from files tracked in this repository:

* the two events (exact binary64 JSON numbers):
    - authors1TeV: the bytes of point-authors-1TeV.json carried in
      benchmarks/gg-single-heavy-closed-higgs-vp/fixtures/replay-inputs.json.gz (sha256 06dd1bc1...);
    - archived (500 GeV): benchmarks/two-loop-complete-mixed-gg.json, point "archived" (sha256 7cdb1c72...);
* the labelled two-loop gg census checks/two-loop-gg-full-labelled.json, i.e. the gunzipped bytes of
  benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz (sha256 274c5418...);
* the public Class-A classifier (benchmarks/gg-closed-higgs-open-top-self-energy/census_classA.py), which
  re-derives the D_box_3t1g membership;
* the released Class-D package at ae36ad8 (benchmarks/gg-closed-higgs-open-top-boxes): results.json,
  comparisons.json, fixtures/census24.json and fixtures/review/*.json.gz.

The private investigation read the same bytes from host paths; the sha256 values below are the ones recorded in
its pre-comparison protocol (fixtures/investigation/protocol/pre_comparison_protocol.json).
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

PKG = Path(__file__).resolve().parents[1]
REPO = PKG.parents[1]
RELEASE = REPO / "benchmarks/gg-closed-higgs-open-top-boxes"
VP52 = REPO / "benchmarks/gg-single-heavy-closed-higgs-vp/fixtures"
SH33 = "checks/native-campaign/single-heavy-factorised-top-current-20261209/results/point-authors-1TeV.json"

PINS = {
    "point-authors-1TeV.json": "06dd1bc112469adf78f1d8fbb0826606a2b94d29213524f826a35579d99346aa",
    "benchmarks/two-loop-complete-mixed-gg.json": "7cdb1c72437e8450e39c38fb271a792c32f1c9ee9c77b22cec5de4bc81425318",
    "checks/two-loop-gg-full-labelled.json": "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994",
    "benchmarks/gg-closed-higgs-open-top-self-energy/census_classA.py":
        "3617eac5bc0aac885d5aeec306b282f7923d3b2048c6fd7a6ee5259e6d3a051e",
}

# The four direct calculations (one per closed-loop-reversal pair) and their partners.
# placement: 1 = closed top triangle on g1 (q = p1 - pH), 2 = on g2 (q = p2 - pH).
# ord: 1 = t(p3) -> q -> g -> tbar(p4), 2 = t(p3) -> g -> q -> tbar(p4).
PAIRS = [
    {"ids": ["D4813", "D4836"], "placement": 1, "placement_name": "g1H", "ord": 1,
     "open_top_order": "t(p3) -> q -> g2 -> tbar(p4)"},
    {"ids": ["D4819", "D4842"], "placement": 1, "placement_name": "g1H", "ord": 2,
     "open_top_order": "t(p3) -> g2 -> q -> tbar(p4)"},
    {"ids": ["D4794", "D4838"], "placement": 2, "placement_name": "g2H", "ord": 1,
     "open_top_order": "t(p3) -> q -> g1 -> tbar(p4)"},
    {"ids": ["D4800", "D4846"], "placement": 2, "placement_name": "g2H", "ord": 2,
     "open_top_order": "t(p3) -> g1 -> q -> tbar(p4)"},
]
DIRECT = [p["ids"][0] for p in PAIRS]
PARTNER = {p["ids"][0]: p["ids"][1] for p in PAIRS}
ALL8 = sorted(g for p in PAIRS for g in p["ids"])
EVENTS = ("authors1TeV", "archived")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def _checked(name, b):
    if sha(b) != PINS[name]:
        raise SystemExit(f"public input differs from its pin: {name}")
    return b


def point_bytes(event):
    if event == "authors1TeV":
        inp = json.loads(gzip.decompress((VP52 / "replay-inputs.json.gz").read_bytes()))
        return _checked("point-authors-1TeV.json", inp[SH33].encode())
    if event == "archived":
        return _checked("benchmarks/two-loop-complete-mixed-gg.json",
                        (REPO / "benchmarks/two-loop-complete-mixed-gg.json").read_bytes())
    raise ValueError(event)


def point(event):
    """The event as parsed JSON (binary64 numbers exactly as in the file): momenta_GeV, mt_GeV, mh_GeV."""
    doc = json.loads(point_bytes(event))
    if event == "archived":
        doc = [x for x in doc["points"] if x["point"] == "archived"][0]
    return {"momenta_GeV": doc["momenta_GeV"], "mt_GeV": doc["mt_GeV"], "mh_GeV": doc["mh_GeV"]}


def labelled_census():
    b = gzip.decompress((REPO / "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz").read_bytes())
    return json.loads(_checked("checks/two-loop-gg-full-labelled.json", b))


def classA_3t1g_ids():
    """Route hashes of D_box_3t1g re-derived by the public Class-A classifier."""
    p = REPO / "benchmarks/gg-closed-higgs-open-top-self-energy"
    _checked("benchmarks/gg-closed-higgs-open-top-self-energy/census_classA.py", (p / "census_classA.py").read_bytes())
    sys.path.insert(0, str(p))
    try:
        import census_classA as CA  # noqa: E402  (public, pinned above)
        return sorted(CA.select()["partition"]["D_box_3t1g"])
    finally:
        sys.path.remove(str(p))


def _directed_structure(r):
    """Open-top edges and directed closed-top edges of one 3t1g route, labelled by external legs.

    Same construction as the private investigation's verify_fixture_furry_mapping (01_run_independent_campaign.py).
    """
    ext_v = r["external_vertices"]  # g1, g2, t, tbar, H
    emap = {e["edge"]: e for e in r["edges"]}
    ctl = [f for f in r["fermions"] if len(f["external"]) == 0]
    otl = [f for f in r["fermions"] if len(f["external"]) > 0]
    if len(ctl) != 1 or len(otl) != 1:
        raise SystemExit(f"{r['name']}: expected one closed and one open top line")
    ctl, otl = ctl[0], otl[0]
    ctl_vs = {emap[eid][k] for eid in ctl["edges"] if eid in emap for k in ("source", "target")}
    g_on_ctl = "g1" if ext_v[0] in ctl_vs else "g2"
    bridges = [e for e in r["edges"] if e["pdg"] == 21 and ((e["source"] in ctl_vs) != (e["target"] in ctl_vs))]
    if len(bridges) != 1:
        raise SystemExit(f"{r['name']}: expected exactly one gluon q between the two top lines")
    bridge = bridges[0]
    b_open_v = bridge["target"] if bridge["source"] in ctl_vs else bridge["source"]
    b_ctl_v = bridge["source"] if bridge["source"] in ctl_vs else bridge["target"]
    other_g_v = ext_v[1] if g_on_ctl == "g1" else ext_v[0]
    ol = {ext_v[2]: "t", ext_v[3]: "tbar", other_g_v: ("g2" if g_on_ctl == "g1" else "g1"), b_open_v: "q"}
    cl = {ext_v[4]: "H", (ext_v[0] if g_on_ctl == "g1" else ext_v[1]): g_on_ctl, b_ctl_v: "q"}
    open_edges = sorted((ol[emap[eid]["source"]], ol[emap[eid]["target"]]) for eid in otl["edges"] if eid in emap)
    ctl_edges = sorted((cl[emap[eid]["source"]], cl[emap[eid]["target"]]) for eid in ctl["edges"] if eid in emap)
    return g_on_ctl + "H", open_edges, ctl_edges


EXPECTED_OPEN = {1: [("g", "tbar"), ("q", "g"), ("t", "q")], 2: [("g", "q"), ("q", "tbar"), ("t", "g")]}


def directed_pairs():
    """Directed IDs, Class-D 3t1g selection and closed-loop reversal, from the public census.

    For each pair: same placement, identical directed open-top edge list (the open order the C++ `ord` encodes),
    and the closed-top edge list of the partner equal to the exact reversal of the first.  Raises on any mismatch.
    """
    lab = labelled_census()
    by_name = {r["name"]: r for r in lab["routes"]}
    c24 = json.loads((RELEASE / "fixtures/census24.json").read_text())["routes"]
    rel3 = sorted(r["id"] for r in c24 if r["class"] == "D_box_3t1g")
    pub3 = classA_3t1g_ids()
    ours = sorted(by_name[g]["id"] for g in ALL8)
    if not (pub3 == rel3 == ours):
        raise SystemExit("D_box_3t1g membership differs between classifier, released census24 and the 8 IDs")
    names_rel = sorted(r["name"] for r in c24 if r["class"] == "D_box_3t1g")
    if names_rel != ALL8:
        raise SystemExit("released census24 3t1g names differ from the 8 IDs")
    out = []
    for pr in PAIRS:
        g1, g2 = pr["ids"]
        pl1, o1, c1 = _directed_structure(by_name[g1])
        pl2, o2, c2 = _directed_structure(by_name[g2])
        gname = "g2" if pr["placement"] == 1 else "g1"
        exp_open = sorted(tuple(gname if x == "g" else x for x in e) for e in EXPECTED_OPEN[pr["ord"]])
        ok = {
            "placement_matches": pl1 == pl2 == pr["placement_name"],
            "open_top_edges_identical": o1 == o2,
            "open_top_order_matches_ord": o1 == exp_open,
            "closed_top_exact_reversal": c2 == sorted((b, a) for a, b in c1),
            "closed_top_not_self_reversed": c1 != c2,
        }
        if not all(ok.values()):
            raise SystemExit(f"directed structure check failed for {g1}/{g2}: {ok}")
        out.append({
            "ids": [g1, g2],
            "route_hashes": [by_name[g1]["id"], by_name[g2]["id"]],
            "placement": pl1,
            "ord": pr["ord"],
            "open_top_order": pr["open_top_order"],
            "open_top_edges": [list(e) for e in o1],
            "closed_top_dir_first": [list(e) for e in c1],
            "closed_top_dir_partner": [list(e) for e in c2],
            "checks": ok,
        })
    return {"class_D_3t1g_route_hashes": pub3, "pairs": out}


def release_json(name):
    return json.loads((RELEASE / name).read_text())


def review_fixture(name):
    return json.loads(gzip.decompress((RELEASE / "fixtures/review" / name).read_bytes()))
