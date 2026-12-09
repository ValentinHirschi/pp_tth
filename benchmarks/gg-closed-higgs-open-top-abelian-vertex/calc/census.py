"""Independent census, topology, partition and exact SU(3) colour derivation for the 28 Class-B graphs.

Reads ONLY the pinned public native census (benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz)
and uses exact rational SU(3) Fierz reduction (no floating point, no producer imports).
"""
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from itertools import count
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]  # portable: <repo>/benchmarks/<package>/calc/<module>.py
CEN_PATH = REPO / "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz"
CEN_RAW_SHA256 = "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994"

EXT = ("g1", "g2", "t", "tbar", "H")
LIGHT_PDG = {1, 2, 3, 4, 5}
N_C = 3

# ---- Exact SU(3) Fierz algebra (independent implementation) ----
_uid = count()


def _fresh(p):
    return f"{p}_{next(_uid)}"


def _cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def _cconj(a):
    return (a[0], -a[1])


def _conj_facs(facs):
    out = []
    for k, v in facs:
        if k == "T":
            out.append(("T", (v[0], v[2], v[1])))
        else:
            out.append((k, v))
    return out


def _rename(facs, sfx):
    ext = {"A", "B", "i", "j"}
    return [(k, tuple(x if x in ext else f"{x}{sfx}" for x in v)) for k, v in facs]


def colour_scalar(facs):
    """Exact Gaussian-rational reduction of a fully contracted SU(3) tensor."""
    # 1. Expand f^{abc} = -2i [Tr(T^a T^b T^c) - Tr(T^b T^a T^c)]
    stack = [((Fr(1), Fr(0)), list(facs))]
    no_f = []
    while stack:
        c, fs = stack.pop()
        idx = next((n for n, f in enumerate(fs) if f[0] == "f"), None)
        if idx is None:
            no_f.append((c, fs))
            continue
        a, b, cc = fs[idx][1]
        rest = fs[:idx] + fs[idx + 1:]
        for sgn, (x, y) in ((1, (a, b)), (-1, (b, a))):
            u, v, w = _fresh("u"), _fresh("v"), _fresh("w")
            tr = [("T", (x, u, v)), ("T", (y, v, w)), ("T", (cc, w, u))]
            stack.append((_cmul(c, (Fr(0), Fr(-2 * sgn))), rest + tr))

    total = (Fr(0), Fr(0))
    for c, fs in no_f:
        # 2. Eliminate adjoint deltas D(a, b)
        mult = 1
        while True:
            idx = next((n for n, f in enumerate(fs) if f[0] == "D"), None)
            if idx is None:
                break
            a, b = fs[idx][1]
            fs = fs[:idx] + fs[idx + 1:]
            if a == b:
                mult *= N_C * N_C - 1
            else:
                fs = [(k, tuple(a if x == b else x for x in v)) for k, v in fs]
        # 3. Fierz T^a_{ij} T^a_{kl} = 1/2 (d_{il} d_{kj} - 1/N d_{ij} d_{kl})
        fstack = [(Fr(mult), fs)]
        val = Fr(0)
        while fstack:
            fc, ffs = fstack.pop()
            adj = defaultdict(list)
            for n, (k, v) in enumerate(ffs):
                if k == "T":
                    adj[v[0]].append(n)
            if not adj:
                # Count fundamental delta loops
                parent = {}

                def find(x):
                    while parent.setdefault(x, x) != x:
                        x = parent[x]
                    return x

                for k, (u, v) in ffs:
                    assert k == "d"
                    parent[find(u)] = find(v)
                nloops = len({find(x) for x in parent})
                val += fc * (N_C ** nloops)
                continue
            _, pos = next(iter(adj.items()))
            assert len(pos) == 2
            (_, (_, i1, j1)), (_, (_, k1, l1)) = ffs[pos[0]], ffs[pos[1]]
            rest = [f for n, f in enumerate(ffs) if n not in pos]
            fstack.append((fc * Fr(1, 2), rest + [("d", (i1, l1)), ("d", (k1, j1))]))
            fstack.append((-fc * Fr(1, 2 * N_C), rest + [("d", (i1, j1)), ("d", (k1, l1))]))
        total = (total[0] + c[0] * val, total[1] + c[1] * val)
    return total


BASIS = [
    [("T", ("A", "i", "k0")), ("T", ("B", "k0", "j"))],
    [("T", ("B", "i", "k1")), ("T", ("A", "k1", "j"))],
    [("D", ("A", "B")), ("d", ("i", "j"))],
]


def colour_inner(x, y):
    return colour_scalar(_rename(_conj_facs(x), "_L") + _rename(y, "_R"))


GRAM = [[colour_inner(a, b)[0] for b in BASIS] for a in BASIS]
assert GRAM == [[Fr(16, 3), Fr(-2, 3), Fr(4)], [Fr(-2, 3), Fr(16, 3), Fr(4)], [Fr(4), Fr(4), Fr(24)]]


def colour_coords(facs):
    rhs = [colour_inner(e, facs) for e in BASIS]

    def det3(m):
        return (
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        )

    D = det3(GRAM)
    coords = []
    for col in range(3):
        parts = []
        for comp in (0, 1):
            m = [[(rhs[r][comp] if c == col else GRAM[r][c]) for c in range(3)] for r in range(3)]
            parts.append(det3(m) / D)
        coords.append(tuple(parts))
    # Verify exact zero residual <R|R> = <C|C> - c^dag G c == 0
    cc = colour_inner(facs, facs)
    q = (Fr(0), Fr(0))
    for x in range(3):
        for y in range(3):
            t = _cmul(_cmul(_cconj(coords[x]), (GRAM[x][y], Fr(0))), coords[y])
            q = (q[0] + t[0], q[1] + t[1])
    assert cc == q, f"Non-zero colour residual: {cc} != {q}"
    return coords


def route_colour_factors(route):
    """Extract colour factors directly from census route vertices/edges (exact V_36 edge order!)."""
    legs = {str(v): [] for v in route["vertices"]}
    for e in route["edges"]:
        n = e["edge"]
        for v, sgn in ((str(e["source"]), -1), (str(e["target"]), 1)):
            flow = None
            if abs(e["pdg"]) == 6:
                flow = "out" if (sgn == -1) == (e["pdg"] > 0) else "in"
            legs[v].append(("t" if abs(e["pdg"]) == 6 else "g", f"c{n}", flow))
    ext = route["external_vertices"]
    legs[str(ext[0])].append(("g", "A", None))
    legs[str(ext[1])].append(("g", "B", None))
    legs[str(ext[2])].append(("t", "i", "out"))
    legs[str(ext[3])].append(("t", "j", "in"))
    fac = []
    for v, typ in route["vertices"].items():
        L = legs[v]
        if typ == "V_137":
            g = next(x for x in L if x[0] == "g")
            o = next(x for x in L if x[0] == "t" and x[2] == "out")
            i = next(x for x in L if x[0] == "t" and x[2] == "in")
            fac.append(("T", (g[1], o[1], i[1])))
        elif typ == "V_141":
            o = next(x for x in L if x[0] == "t" and x[2] == "out")
            i = next(x for x in L if x[0] == "t" and x[2] == "in")
            fac.append(("d", (o[1], i[1])))
        elif typ == "V_36":
            # IMPORTANT: V_36 legs order in legs[v] matches route edge order + external leg order!
            fac.append(("f", tuple(x[1] for x in L)))
        else:
            raise ValueError(typ)
    return fac, legs


def norm_vec(v):
    v = tuple(v)
    for x in v:
        if x != 0:
            return v if x > 0 else tuple(-y for y in v)
    return v


def derive():
    raw = gzip.decompress(CEN_PATH.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == CEN_RAW_SHA256
    cen = json.loads(raw)
    routes = cen["routes"]
    assert len(routes) == 5678

    # Full ledger & disjointness check
    ledger = Counter()
    sets = defaultdict(set)
    b28 = []

    for r in routes:
        closed_f = [f for f in r["fermions"] if not f["external"]]
        tops = [f for f in closed_f if abs(f["pdg"]) == 6]
        lights = [f for f in closed_f if abs(f["pdg"]) in LIGHT_PDG]
        if len(tops) != 1:
            ledger["not_single_top"] += 1
            continue
        if lights:
            ledger["light_trace"] += 1
            continue
        if any(e["coeff"][0] != 0 and e["coeff"][1] != 0 for e in r["edges"]):
            ledger["nonfactorised_778"] += 1
            sets["nonfactorised_778"].add(r["id"])
            continue
        top_edges = set(tops[0]["edges"])
        top_verts = {e[k] for e in r["edges"] if e["edge"] in top_edges for k in ("source", "target")}
        if r["external_vertices"][4] not in top_verts:
            ledger["open_H_61"] += 1
            sets["open_H_61"].add(r["id"])
            continue
        li_set = {i for e in r["edges"] if e["edge"] in top_edges for i in (0, 1) if e["coeff"][i] != 0}
        assert len(li_set) == 1
        li = li_set.pop()
        sec = [e for e in r["edges"] if e["coeff"][1 - li] != 0 and e["edge"] not in top_edges]
        if not any(abs(e["pdg"]) == 6 for e in sec):
            ledger["closed_H_other_88"] += 1
            sets["closed_H_other_88"].add(r["id"])
            continue
        nt = sum(abs(e["pdg"]) == 6 for e in sec)
        ng = sum(abs(e["pdg"]) == 21 for e in sec)
        if len(sec) == 2 and nt == 1 and ng == 1:
            cls = "A_self_energy_8"
        elif len(sec) == 3 and nt == 2 and ng == 1:
            cls = "B_abelian_vertex_28"
        elif len(sec) == 3 and nt == 1 and ng == 2:
            cls = "C_nonabelian_vertex_32"
        elif len(sec) == 4:
            cls = f"D_box_{nt}t{ng}g"
        else:
            raise ValueError(f"Unexpected sec: {len(sec)} {nt} {ng}")
        ledger[cls] += 1
        sets[cls].add(r["id"])
        if cls != "B_abelian_vertex_28":
            continue

        # Detailed topology extraction for Class B
        sec_ids = {e["edge"] for e in sec}
        sec_verts = {e[k] for e in sec for k in ("source", "target")}
        ext_map = defaultdict(list)
        for idx, ev in enumerate(r["external_vertices"]):
            ext_map[ev].append(EXT[idx])

        # Identify apex (gluon vertex of triangle) and two fermion corners (out_v, in_v along fermion arrow!)
        # Trace open fermion line from external t (ext[2]) to external tbar (ext[3]):
        # Edge pdg=+6 flows source -> target; pdg=-6 flows target -> source.
        # In the fermion chain (against arrow: from t to tbar), outgoing fermion is at ext[2] (t),
        # incoming fermion is at ext[3] (tbar).
        apex = None
        corners = []
        for v in sorted(sec_verts):
            inc_sec = [e for e in sec if v in (e["source"], e["target"])]
            if sum(abs(e["pdg"]) == 6 for e in inc_sec) == 2:
                apex = v
            else:
                corners.append(v)

        # Find direction of fermion arrow across the two top edges of sec:
        # For a top edge e: arrow goes from arrow_in -> arrow_out:
        #   if pdg == +6: arrow goes source -> target (wait: let's verify against ext[2]=t, ext[3]=tbar!)
        #   Let's check from route_colour_factors:
        #     at source (sgn=-1): flow="out" if pdg>0 else "in" -> wait! In route_colour_factors:
        #     ("T", (g, o, i)) has o="out" at source if pdg>0!
        #     Wait: external t (ext[2]) has flow="out", external tbar (ext[3]) has flow="in"!
        #     At a vertex V_137, (T^g)_{o,i} connects outgoing fermion leg o to incoming fermion leg i.
        #     For an internal edge with pdg=+6: it leaves `target` (flow="in" at target? Wait: at sgn=+1,
        #     (sgn==-1)==(pdg>0) is False => flow="in" at target, flow="out" at source!).
        #     So for pdg=+6, the colour/Dirac chain goes: (ext t "out") -> T -> edge(pdg=+6: "in" at target, "out" at source) -> ... -> (ext tbar "in")!
        #     Let's double check! At the vertex of ext[2] (t, which has flow="out"), the internal edge attached to it must have flow="in" at that vertex!
        #     Let's verify this directly on the actual route edges!

        open_top_edges = [e for e in r["edges"] if abs(e["pdg"]) == 6 and e["edge"] not in top_edges]
        # Build oriented adjacency along the fermion chain from t (ext[2]) to tbar (ext[3]):
        # An edge e enters vertex v as "in" if (v == source and pdg < 0) or (v == target and pdg > 0),
        # and leaves vertex w as "out" at the other endpoint!
        # Wait: in (T^g)_{o,i}, reading left-to-right from ubar(t) to v(tbar), we enter at "out" (o) and exit at "in" (i)!
        # So walking from ubar(t) -> v(tbar): at each vertex v we arrive on an "out" leg, pick the edge that has "in" at v,
        # follow that edge to its other end w (where that edge has "out"), and repeat until reaching ext[3] (tbar, "in")!
        v_cur = r["external_vertices"][2]
        chain_verts = [v_cur]
        chain_edges = []
        used_e = set()
        while True:
            nxt = None
            for e in open_top_edges:
                if e["edge"] in used_e:
                    continue
                if e["target"] == v_cur and e["pdg"] > 0:
                    nxt = (e, e["source"], +1)  # momentum flows along arrow (source->target = toward t)?
                    break
                if e["source"] == v_cur and e["pdg"] < 0:
                    nxt = (e, e["target"], -1)
                    break
            if nxt is None:
                break
            e, w, sgn_flow = nxt
            used_e.add(e["edge"])
            chain_edges.append(e)
            chain_verts.append(w)
            v_cur = w
        assert v_cur == r["external_vertices"][3], f"Open top chain did not reach tbar: {r['name']}"
        assert len(chain_edges) == len(open_top_edges), f"Missed open top edges: {r['name']}"

        # In chain_verts (ordered from t to tbar): apex is between out_corner (closer to t) and in_corner (closer to tbar)!
        idx_apex = chain_verts.index(apex)
        out_corner = chain_verts[idx_apex - 1]
        in_corner = chain_verts[idx_apex + 1]
        assert set([out_corner, in_corner]) == set(corners)

        # Compute exact closed-top cycle (in fermion flow order, starting at H)
        top_edge_list = [e for e in r["edges"] if e["edge"] in top_edges]
        # Walk closed top in Dirac trace order (same "out"->"in" convention, i.e. following in-leg at each vertex)
        hv = r["external_vertices"][4]
        cyc_verts = [hv]
        cyc_edges = []
        vc = hv
        for _ in range(len(top_edge_list)):
            nxt = None
            for e in top_edge_list:
                if e["target"] == vc and e["pdg"] > 0:
                    nxt = (e, e["source"])
                    break
                if e["source"] == vc and e["pdg"] < 0:
                    nxt = (e, e["target"])
                    break
            assert nxt is not None
            cyc_edges.append(nxt[0])
            vc = nxt[1]
            cyc_verts.append(vc)
        assert vc == hv

        # Determine closed-top external/bridge attachments around the cycle
        cyc_attach = []
        for v in cyc_verts[:-1]:
            att = [x for x in ext_map[v]]
            for e in r["edges"]:
                if e["edge"] not in top_edges and v in (e["source"], e["target"]):
                    att.append(f"q{norm_vec(e['coeff'][2:6])}")
            cyc_attach.append(tuple(sorted(att)))

        # Determine gluon at apex
        apex_ext = [x for x in ext_map[apex] if x in ("g1", "g2")]
        apex_int = [e for e in r["edges"] if e["edge"] not in sec_ids and apex in (e["source"], e["target"])]
        if apex_ext:
            gluon_type = apex_ext[0]
            gluon_q = (1, 0, 0, 0) if gluon_type == "g1" else (0, 1, 0, 0)
            direct_from_closed = False
        else:
            assert len(apex_int) == 1
            qe = apex_int[0]
            gluon_q = norm_vec(qe["coeff"][2:6])
            other_v = qe["target"] if qe["source"] == apex else qe["source"]
            direct_from_closed = other_v in top_verts
            gluon_type = f"int_q{gluon_q}"

        n_ggg = sum(1 for t in r["vertices"].values() if t == "V_36")
        n_closed = len(top_edges)
        closed_ext = sorted(x for v in top_verts for x in ext_map[v])

        # Classify parent family (matching MadLoop closed-Higgs classes!)
        if n_closed == 4:
            parent_class = "Box"
            vertex_class = "K_onshell_box"
        elif n_ggg == 1 and closed_ext == ["H"]:
            parent_class = "TriangleS"
            vertex_class = "K_onshell_TriangleS"
        elif n_ggg == 1:
            parent_class = "TriangleR1" if closed_ext == ["H", "g1"] else "TriangleR2"
            vertex_class = f"K_onshell_{parent_class}"
        else:
            parent_class = "ComptonR1" if closed_ext == ["H", "g1"] else "ComptonR2"
            vertex_class = f"Compton_{parent_class}_{'bridge_R' if direct_from_closed else 'beam_g'}"

        # Exact colour coordinates of full 2-loop route
        facs, vlegs = route_colour_factors(r)
        coords = colour_coords(facs)

        # Exact colour ratio = -1/6 relative to 1-loop parent (contract the Abelian vertex triangle!)
        tri_g = next(e for e in sec if abs(e["pdg"]) == 21)
        tri_g_lab = f"c{tri_g['edge']}"
        tri_top_labs = {f"c{e['edge']}" for e in sec if abs(e["pdg"]) == 6}
        # t_apex is the unique T whose BOTH fundamental indices are in tri_top_labs!
        t_apex = next(f for f in facs if f[0] == "T" and f[1][1] in tri_top_labs and f[1][2] in tri_top_labs)
        t_gluon_pair = [f for f in facs if f[0] == "T" and f[1][0] == tri_g_lab]
        assert len(t_gluon_pair) == 2
        t_left = next(f for f in t_gluon_pair if f[1][2] == t_apex[1][1])
        t_right = next(f for f in t_gluon_pair if f[1][1] == t_apex[1][2])
        parent_facs = [f for f in facs if f not in (t_apex, t_left, t_right)]
        parent_facs.append(("T", (t_apex[1][0], t_left[1][1], t_right[1][2])))
        p_coords = colour_coords(parent_facs)
        for x in range(3):
            for comp in (0, 1):
                assert coords[x][comp] == Fr(-1, 6) * p_coords[x][comp], (
                    f"Colour ratio != -1/6 for {r['name']}: {coords} vs {p_coords}"
                )

        # Record V_36 leg ordering if present (crucial for f^{abc} vs Lorentz sign!)
        v36_info = None
        if n_ggg == 1:
            v36 = next(v for v, t in r["vertices"].items() if t == "V_36")
            v36_info = {"vertex": int(v36), "legs_order": [x[1] for x in vlegs[v36]]}

        b28.append({
            "name": r["name"],
            "id": r["id"],
            "weight": r["weight"],
            "parent_class": parent_class,
            "vertex_class": vertex_class,
            "is_onshell_K": (len(chain_edges) == 2),  # only the 2 loop top edges! (no off-shell top propagator)
            "direct_from_closed": direct_from_closed,
            "n_closed": n_closed,
            "closed_ext": closed_ext,
            "closed_cycle": [list(x) for x in cyc_attach],
            "n_ggg": n_ggg,
            "v36_info": v36_info,
            "gluon_type": gluon_type,
            "gluon_q": list(gluon_q),
            "open_chain_n_edges": len(chain_edges),
            "out_corner_is_ext_t": (out_corner == r["external_vertices"][2]),
            "in_corner_is_ext_tbar": (in_corner == r["external_vertices"][3]),
            "colour_coords": [[str(c[0]), str(c[1])] for c in coords],
            "parent_colour_coords": [[str(c[0]), str(c[1])] for c in p_coords],
            "colour_ratio_to_parent": "-1/6",
        })

    # Verify strict pairwise disjointness of all census subsets
    all_keys = list(sets.keys())
    for i in range(len(all_keys)):
        for j in range(i + 1, len(all_keys)):
            inter = sets[all_keys[i]] & sets[all_keys[j]]
            assert not inter, f"Overlap between {all_keys[i]} and {all_keys[j]}: {inter}"

    b28.sort(key=lambda d: (d["parent_class"], d["vertex_class"], d["name"]))

    # Group into orientation / Furry pairs
    # Two routes are Furry partners iff they have the same topology except reversed closed_cycle!
    pair_map = defaultdict(list)
    for d in b28:
        cyc = tuple(tuple(x) for x in d["closed_cycle"])
        rev = (cyc[0],) + tuple(reversed(cyc[1:]))
        canon_cyc = min(cyc, rev)
        key = (d["parent_class"], d["vertex_class"], canon_cyc, d["out_corner_is_ext_t"], d["in_corner_is_ext_tbar"])
        pair_map[key].append(d["name"])
    pairs = sorted(sorted(v) for v in pair_map.values())
    assert len(pairs) == 14 and all(len(p) == 2 for p in pairs), f"Expected 14 pairs: {pairs}"

    out = {
        "native_census_sha256": CEN_RAW_SHA256,
        "ledger": dict(sorted(ledger.items())),
        "total_class_B": len(b28),
        "partitions": {
            "by_onshell_K_vs_Compton": {
                "onshell_K_12": [d["name"] for d in b28 if d["is_onshell_K"]],
                "offshell_Compton_16": [d["name"] for d in b28 if not d["is_onshell_K"]],
            },
            "by_direct_closed_gluon": {
                "direct_16": [d["name"] for d in b28 if d["direct_from_closed"]],
                "non_direct_12": [d["name"] for d in b28 if not d["direct_from_closed"]],
            },
            "by_parent_class": {
                pc: [d["name"] for d in b28 if d["parent_class"] == pc]
                for pc in sorted(set(d["parent_class"] for d in b28))
            },
            "by_vertex_class": {
                vc: [d["name"] for d in b28 if d["vertex_class"] == vc]
                for vc in sorted(set(d["vertex_class"] for d in b28))
            },
            "furry_orientation_pairs_14": pairs,
        },
        "colour_verification": "ALL 28 routes verified exact C_route = (-1/6) * C_parent with <R|R>=0 in exact Gaussian rationals",
        "routes": b28,
    }
    return out


if __name__ == "__main__":
    print(json.dumps(derive()["ledger"]))
