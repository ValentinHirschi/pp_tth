"""Standard-library verifier of the 18 closed-Higgs gluon/ghost triangle-vertex graphs (bare, HV, n_h^1 n_l^0).

python -B verify.py               re-select, re-check and compare every published number; run the corruptions
python -B verify.py --graph D0766 print the raw helicity-summed series of one graph at the four event/scale points
python -B verify.py --write       maintainer: rewrite results.json and the generated README tables from the fixtures
"""
import argparse
import copy
import csv
import gzip
import hashlib
import json
import math
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import selection  # noqa: E402

ROOT = HERE.parents[1]
FIX = HERE / "fixtures"
EVENTS = {"archived": "archived 500 GeV", "1TeV": "authors' 1 TeV"}
SCALES = {"mt": "mu = m_t", "mu1": "mu^2 = 1 GeV^2"}
CASES = [(e, m) for e in EVENTS for m in SCALES]
MEASURES = ("raw", "exp")
CLASSES = selection.CLASSES
CORE = ["A_s_vertex", "B_g1_vertex", "C_g2_vertex", "all_selected"]
SUB = [f"{c}|{l}" for c in CLASSES for l in ("g", "gh")]
REF_BUCKETS = CORE + SUB                    # the ten buckets of the independent reference
BUCKETS = REF_BUCKETS + ["loop|g", "loop|gh"]
ORDERS = (-2, -1, 0, 1)
STORED = (-4, -3, -2, -1, 0, 1)
COMP = ("two_re", "two_im")
MADLOOP_POINT = {"archived": "archived", "1TeV": "authors"}
POINT_ARG = {"archived": "archived", "1TeV": "authors1TeV"}
REVIEW_CLASS = {"A_s_vertex": "A_TriangleS", "B_g1_vertex": "B2_TriangleR2", "C_g2_vertex": "C_g2_vertex",
                "all_selected": "all_18"}
REVIEW_CLASS["C_g2_vertex"] = "B1_TriangleR1"   # the reviewer's labels: R1 parent = producer class C
GAMMA_E = 0.57721566490153286061
# ---- error model (REL-1). Every constant is stated in README "Errors".
MARGIN = 2.0              # safety factor on the measured quadrature difference
FLOOR_REL = 1e-14         # kinematic/fixture floor, relative to the pre-cancellation size
STORAGE_REL = 2.0 ** -52  # binary64 storage of the stored per-helicity values, relative to the same size
PRIVATE_PATTERNS = [re.compile(p) for p in (r"/nix/store/[0-9a-z]{32}", r"/home/[A-Za-z0-9_.-]+",
                                            r"/shared/[A-Za-z0-9_.-]+/", r"/tmp/claude-[0-9]", r"-home-[A-Za-z0-9]")]


class Failure(ValueError):
    pass


def require(ok, what):
    if not ok:
        raise Failure(what)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def gunzip(path):
    return gzip.decompress(Path(path).read_bytes())


def pins():
    return json.loads((FIX / "pins.json").read_text())


def fixture(name):
    """A shipped producer or release run, after checking its decompressed bytes against the pin."""
    p = pins()
    raw = gunzip(FIX / name)
    want = (p["producer"]["shipped"].get(name) or p.get("release_runs", {}).get(name) or {}).get("sha256")
    require(want is not None and sha(raw) == want, f"fixture bytes {name}")
    return json.loads(raw)


def review_file(name):
    p = pins()["review"]["files"][name]
    text = gunzip(FIX / name)
    require(sha(text) == p.get("shipped_sha256", p["sha256"]), f"review bytes {name}")
    return json.loads(text)


def record():
    p = pins()["producer"]["record_files"]
    rec = json.loads(gunzip(FIX / "producer-record.json.gz"))
    require(set(rec) == set(p), "producer record file list")
    for n, text in rec.items():
        require(sha(text.encode()) == p[n].get("shipped_sha256", p[n]["sha256"]), f"producer record bytes {n}")
    return rec


def cser(d):
    return {int(k): complex(*v) for k, v in d["complex"].items()}


def two(z):
    return (2 * z.real, 2 * z.imag)


# ----------------------------------------------------------------------------------------------------- pins
def verify_pins():
    prov = json.loads((HERE / "provenance.json").read_text())
    for name, want in prov["repository_inputs_sha256"].items():
        require(sha((ROOT / name).read_bytes()) == want, f"pinned repository input {name}")
    for name, want in prov["release_files_sha256"].items():
        require(sha((HERE / name).read_bytes()) == want, f"release file {name}")
    files = sorted(q.relative_to(HERE).as_posix() for q in HERE.rglob("*")
                   if q.is_file() and q.name != "provenance.json" and "__pycache__" not in q.parts)
    require(files == sorted(prov["release_files_sha256"]), "no unpinned or missing release file")
    p = pins()
    require(p["producer"]["manifest_sha256"] == prov["producer"]["manifest_sha256"], "producer manifest pin")
    require(p["review"]["milestone"]["sha256"] == prov["independent_review"]["milestone_sha256"], "review pin")
    require(p["review"]["blind_prediction_sha256"] == prov["independent_review"]["blind_prediction_sha256"], "blind pin")
    hand = gunzip(FIX / "producer-handoff.json.gz")
    require(sha(hand) == p["producer"]["handoff"]["sha256"] == prov["producer"]["handoff_sha256"], "producer handoff")
    rm = gunzip(FIX / "review-milestone.json.gz")
    require(sha(rm) == p["review"]["milestone"]["shipped_sha256"], "redacted review milestone bytes")
    record()
    scripts = json.loads(gunzip(FIX / "review-scripts.json.gz"))
    for n, text in scripts.items():
        pin = p["review"]["scripts"][n]
        require(sha(text.encode()) == pin.get("shipped_sha256", pin["sha256"]), f"review script {n}")
    return prov


def scan_private(root=HERE):
    """No machine path or user name in any shipped text, compressed or not (REL-4)."""
    hits = []
    for q in sorted(root.rglob("*")):
        if not q.is_file() or "__pycache__" in q.parts:
            continue
        b = gunzip(q) if q.suffix == ".gz" else q.read_bytes()
        t = b.decode(errors="replace")
        hits += [f"{q.name}:{p.pattern}" for p in PRIVATE_PATTERNS if p.search(t)]
    require(not hits, f"private strings in release files: {hits}")
    return {"scope": "every release file, gzip members decompressed", "private_path_patterns": len(PRIVATE_PATTERNS), "hits": 0}


# ----------------------------------------------------------------------------------------------------- data
def load():
    D = {"prod": {}, "var": {}, "parents": {}, "ctl": {}, "plus": {}, "vchk": {}, "achk": {}}
    for e, m in CASES:
        D["prod"][(e, m)] = fixture(f"producer-production-tri18-{e}-{m}.json.gz")
    for e in EVENTS:
        D["var"][e] = fixture(f"producer-controls-quad_n56_m64_lam4-{e}-mt.json.gz")
        D["parents"][e] = fixture(f"producer-parents-tree-{e}-mt.json.gz")
        D["ctl"][("ref_top", e)] = fixture(f"producer-controls-ref_top-{e}-mt.json.gz")
        D["vchk"][e] = fixture(f"producer-checks-vertex_checks-{e}.json.gz")
        D["achk"][e] = fixture(f"producer-checks-atom_check-{e}.json.gz")
        for route in ("flip", "conj_atoms"):
            D["plus"][(route, e)] = fixture(f"release-plus_i0-{route}-{e}-mt.json.gz")
    for c in ("conj_bubble", "conj_massive", "eps1_to_p1", "ghost_sign", "mass1.01"):
        D["ctl"][(c, "archived")] = fixture(f"producer-controls-{c}-archived-mt.json.gz")
    D["ref"] = review_file("review-audit-04b-exact20dps-ref-and-uncertainty.json.gz")["cases"]
    D["blind"] = review_file("review-blind-predictions.json.gz")
    D["a05"] = review_file("review-audit-05-controls-gauge-st-conditioning.json.gz")
    D["review"] = json.loads(gunzip(FIX / "review-milestone.json.gz"))
    D["handoff"] = json.loads(gunzip(FIX / "producer-handoff.json.gz"))
    return D


def check_runs(D):
    """Run arguments and events: every file is the run it claims to be."""
    inv = {}
    for (e, m), d in D["prod"].items():
        require(d["point"] == POINT_ARG[e] and d["control"] == "none" and d["vertex"] == "loop" and d["set"] == "all",
                f"production run arguments {e} {m}")
        require(d["quadrature"] == {"n_real": 40, "m_complex": 48, "lam_c": "auto"}, f"production quadrature {e} {m}")
        require((d["mu2"] == "1.0") == (m == "mu1"), f"scale label {e} {m}")
        inv.setdefault(e, d["invariants"])
        require(d["invariants"] == inv[e] and d["mt_used"] == D["prod"][(e, "mt")]["mt_used"], f"same event {e}")
        require(len(d["graphs"]) == 18, "18 graphs per production file")
    require(inv["archived"] != inv["1TeV"], "two distinct events")
    for e in EVENTS:
        mt2 = D["prod"][(e, "mt")]["mu2"]
        q = D["var"][e]
        require(q["quadrature"] == {"n_real": 56, "m_complex": 64, "lam_c": "4"} and q["invariants"] == inv[e]
                and q["mu2"] == mt2 and q["control"] == "none", f"variation run {e}")
        require(D["parents"][e]["vertex"] == "tree" and D["parents"][e]["invariants"] == inv[e], f"parents {e}")
    # cross-package: the same two events as the released 52 (their production fixtures carry the same invariants)
    vp = ROOT / "benchmarks/gg-single-heavy-closed-higgs-vp/fixtures"
    for e in EVENTS:
        d52 = json.loads(gunzip(vp / f"producer-methodA-real32-{e}-mt.json.gz"))
        require(d52["invariants"] == inv[e], f"event {e} equals the 52 release event")
    return {e: {k: v for k, v in inv[e].items()} for e in EVENTS}


# ----------------------------------------------------------------------------------------------------- tags
def zero_tags(cls, loop):
    """Analytic zeros of a graph's helicity-summed series (order, component index): not numerical results."""
    z = {(o, c) for o in (-4, -3) for c in (0, 1)}
    if not (cls == "A_s_vertex" and loop == "g"):
        z |= {(-2, 0), (-2, 1)}       # only the gluon triangle on the s-channel vertex has a 1/eps^2 (soft) pole
    if cls != "A_s_vertex" and loop == "gh":
        z |= {(-1, 1)}                # B/C ghost: real UV pole x real-Delta closed top; zero after the helicity sum
    return z


HELICITY_ZERO_ORDERS = {"A_s_vertex|gh": (-2,), "B_g1_vertex|g": (-2,), "B_g1_vertex|gh": (-2,),
                        "C_g2_vertex|g": (-2,), "C_g2_vertex|gh": (-2,)}


def members(sel, bucket):
    if bucket == "all_selected":
        return [g["name"] for g in sel["graphs"]]
    if bucket.startswith("loop|"):
        return [g["name"] for g in sel["graphs"] if g["loop"] == bucket[5:]]
    if "|" in bucket:
        c, l = bucket.split("|")
        return [g["name"] for g in sel["graphs"] if g["class"] == c and g["loop"] == l]
    return [g["name"] for g in sel["graphs"] if g["class"] == bucket]


def check_zero_tags(D, sel):
    """Stored dust on the analytic zeros, and that no untagged component is dust."""
    info = {g["name"]: g for g in sel["graphs"]}
    dust_total, dust_hel, smallest_untagged, hel_im_m1 = {}, {}, float("inf"), 0.0
    for (e, m), d in D["prod"].items():
        for n, g in d["graphs"].items():
            c, l = info[n]["class"], info[n]["loop"]
            for meas in MEASURES:
                s = cser(g[meas])
                scale = max(abs(v) for v in s.values())
                hs = [cser(h) for h in g[f"helicity_{meas}"]]
                for o in STORED:
                    for ci in (0, 1):
                        x = abs((s[o].real, s[o].imag)[ci]) / scale
                        if (o, ci) in zero_tags(c, l):
                            key = f"{c}|{l}|{o}|{COMP[ci]}"
                            dust_total[key] = max(dust_total.get(key, 0.0), x)
                            hmax = max(abs((h[o].real, h[o].imag)[ci]) for h in hs) / scale
                            if o in HELICITY_ZERO_ORDERS.get(f"{c}|{l}", ()) or o < -2:
                                dust_hel[key] = max(dust_hel.get(key, 0.0), hmax)
                            elif o == -1:
                                hel_im_m1 = max(hel_im_m1, hmax)
                        elif o in ORDERS:
                            smallest_untagged = min(smallest_untagged, x)
    require(max(dust_total.values()) < 1e-25, f"analytic zero carries more than dust: {max(dust_total.values())}")
    require(max(dust_hel.values()) < 1e-25, "per-helicity zeros")
    require(hel_im_m1 > 1e-3, "B/C ghost Im eps^-1 is zero only after the helicity sum (individual helicities are not)")
    require(smallest_untagged > 1e-6, f"an untagged component is dust ({smallest_untagged})")
    return {"tags": {"all graphs": "eps^-4, eps^-3 (both parts)",
                     "all but the two class-A gluon graphs": "eps^-2 (both parts), per helicity",
                     "eight B/C ghost graphs": "Im eps^-1, after the helicity sum only"},
            "max_stored_dust_rel_to_graph_scale": max(dust_total.values()),
            "max_dust_by_tag": {k: v for k, v in sorted(dust_total.items()) if v > 0},
            "B_C_ghost_Im_eps-1_largest_single_helicity_rel": hel_im_m1,
            "smallest_untagged_component_rel": smallest_untagged}


# ----------------------------------------------------------------------------------------------------- identities
def check_assembly(D, sel):
    """Helicity closure, subsets = sums of graphs, producer summary agreement, exp = e^{2 gamma eps} raw."""
    worst = {"helicity_closure": 0.0, "subset_sums": 0.0, "exp_law": 0.0}
    ex = [1.0]
    for k in range(1, 8):
        ex.append(ex[-1] * 2 * GAMMA_E / k)
    for (e, m), d in D["prod"].items():
        for n, g in d["graphs"].items():
            for meas in MEASURES:
                s = cser(g[meas])
                hs = [cser(h) for h in g[f"helicity_{meas}"]]
                L1 = {o: sum(abs(h[o]) for h in hs) or 1.0 for o in STORED}
                for o in STORED:
                    worst["helicity_closure"] = max(worst["helicity_closure"], abs(sum(h[o] for h in hs) - s[o]) / L1[o])
            r, x = cser(g["raw"]), cser(g["exp"])
            for o in STORED:
                pred = sum(r[o - k] * ex[k] for k in range(0, o + 5))
                worst["exp_law"] = max(worst["exp_law"], abs(pred - x[o]) / max(abs(v) for v in x.values()))
        for b in BUCKETS:
            names = members(sel, b)
            sub = d["subsets"][b]
            require(sorted(sub["names"]) == sorted(names), f"subset membership {b}")
            for meas in MEASURES:
                s = cser(sub[meas])
                for o in STORED:
                    tot = sum(cser(d["graphs"][n][meas])[o] for n in names)
                    L1 = sum(abs(cser(d["graphs"][n][meas])[o]) for n in names) or 1.0
                    worst["subset_sums"] = max(worst["subset_sums"], abs(tot - s[o]) / L1)
    require(worst["helicity_closure"] < 1e-14 and worst["subset_sums"] < 1e-15 and worst["exp_law"] < 1e-13,
            f"assembly {worst}")
    return worst


def check_mu_law(D):
    worst = {}
    for e in EVENTS:
        a, b = D["prod"][(e, "mt")], D["prod"][(e, "mu1")]
        L2 = 2 * math.log(float(b["mu2"]) / float(a["mu2"]))
        w = 0.0
        for n in a["graphs"]:
            for meas in MEASURES:
                for ha, hb in zip(a["graphs"][n][f"helicity_{meas}"], b["graphs"][n][f"helicity_{meas}"]):
                    A_, B_ = cser(ha), cser(hb)
                    sc = max(abs(v) for v in B_.values()) or 1.0
                    for o in STORED:
                        pred = sum(A_[o - k] * L2 ** k / math.factorial(k) for k in range(0, o + 5))
                        w = max(w, abs(pred - B_[o]) / sc)
        worst[e] = {"two_ln_mu2_ratio": L2, "max_rel_per_graph_helicity": w}
        require(w < 1e-14, f"mu law {e}")
    return worst


def check_symmetries(D, sel):
    """Closed-top orientation partners equal; the two ghost-flow orientations equal on the physical (transverse)
    helicity states; eps^-2 only from class-A gluons."""
    groups = sel["orientation_groups"]
    w_top, w_ghost = 0.0, 0.0
    for (e, m), d in D["prod"].items():
        G = d["graphs"]
        for names in groups.values():
            for meas in MEASURES:
                for ha, hb in zip(G[names[0]][f"helicity_{meas}"], G[names[1]][f"helicity_{meas}"]):
                    A_, B_ = cser(ha), cser(hb)
                    sc = max(abs(v) for v in A_.values()) or 1.0
                    w_top = max(w_top, max(abs(A_[o] - B_[o]) for o in STORED) / sc)
        for c in CLASSES:
            gh = sorted(k for k in groups if k.startswith(c + "|gh|"))
            a, b = groups[gh[0]][0], groups[gh[1]][0]
            for ha, hb in zip(G[a]["helicity_raw"], G[b]["helicity_raw"]):
                A_, B_ = cser(ha), cser(hb)
                sc = max(abs(v) for v in A_.values()) or 1.0
                w_ghost = max(w_ghost, max(abs(A_[o] - B_[o]) for o in STORED) / sc)
    require(w_top < 1e-13, f"closed-top orientation partners {w_top}")
    require(w_ghost < 1e-12, f"ghost orientations on transverse states {w_ghost}")
    return {"closed_top_partners_max_rel_per_helicity": w_top,
            "ghost_flow_orientations_max_rel_per_helicity": w_ghost,
            "note": "the two ghost-flow orientations differ by terms proportional to a leg momentum q_i^mu_i "
                    "(longitudinal); they are equal on the transverse external polarizations used here, not as tensors"}


def check_selection(sel, rec):
    prod = json.loads(rec["results/selection_tri.json"])
    mine = {g["name"]: g for g in sel["graphs"]}
    theirs = {g["name"]: g for g in prod["graphs"]}
    require(set(mine) == set(theirs) and all(mine[n]["id"] == theirs[n]["id"] for n in mine), "18 names and IDs")
    require(all(mine[n]["class"] == theirs[n]["class"] and mine[n]["loop"] == theirs[n]["loop"] for n in mine),
            "class and loop per graph")
    for k, names in sel["orientation_groups"].items():
        a, b = (theirs[n] for n in names)
        require(a["ghost_flow_cycle"] == b["ghost_flow_cycle"] if a["ghost_flow_cycle"] else True, f"ghost group {k}")
        require(a["closed_top_flow_from_H"] != b["closed_top_flow_from_H"], f"top orientation group {k}")
    return {"equals_producer_selection": True, "count": 18}


# ----------------------------------------------------------------------------------------------------- parents
def check_parents(D):
    ml = {}
    with open(ROOT / "benchmarks/oracle/two_loop_gg/closed_higgs_classes.csv") as f:
        for r in csv.DictReader(f):
            ml[(r["point"], r["class"], r["helicity"])] = complex(float(r["full_re"]), float(r["full_im"]))
    out = {}
    for e in EVENTS:
        d = D["parents"][e]
        born = float(d["born_sum_GeV_minus2"])
        rows = {}
        for c in CLASSES:
            hs = d["subsets"][c]["helicity_raw"]
            require(len(hs) == 16, "16 helicities")
            sm, sref, worst = 0, 0, 0.0
            for h, v in hs.items():
                mine = 2 * complex(*v["complex"]["0"])
                ref = ml[(MADLOOP_POINT[e], selection.PARENT[c], h)]
                worst = max(worst, abs(mine - ref))
                sm, sref = sm + mine, sref + ref
            poles = max(abs(complex(*d["subsets"][c]["raw"]["complex"][o])) for o in ("-4", "-3", "-2", "-1"))
            rows[c] = {"madloop_class": selection.PARENT[c], "sum_2B_M1_eps0": [sm.real, sm.imag],
                       "madloop": [sref.real, sref.imag], "class_rel": abs(sm - sref) / abs(sref),
                       "per_helicity_max_over_born": worst / born, "parent_pole_max_abs": poles}
            require(rows[c]["class_rel"] < 5e-12 and worst / born < 1e-14 and poles == 0, f"MadLoop parent {e} {c}")
        out[e] = rows
    sup = pins()["producer"]["superseded_runs"]
    for n, s in sup.items():
        require(s["eps0_ratio_superseded_over_production"] == [0.0, 1.0], "superseded parents differ by exactly i")
    out["superseded_parent_runs"] = {n: "ratio to production = i exactly (wrong one-loop prefactor i/(16 pi^2))"
                                     for n in sup}
    return out


# ----------------------------------------------------------------------------------------------------- vertex/atoms
def check_vertex_and_atoms(D):
    out = {}
    for e in EVENTS:
        v = D["vchk"][e]
        v1 = [c for g in v["graphs"].values() for c in g["V1_engine_vs_pv"]]
        sti = {k: {kk: all(x["re_zero"] and x["im_zero"] for x in vv.values())
                   for kk, vv in r.items() if kk != "members"} for k, r in v["sti"].items()}
        rec = {"V1_exact_comparisons": len(v1), "V1_all_exact": all(c["exact_equal"] for c in v1),
               "V1_pv_residual_all_zero": all(c["pv_consistency_residual"] == "0" for c in v1),
               "V1_dimensions": sorted({c["d"] for c in v1}),
               "colour_non_f_residual_max": max(max(g["engine_colour_non_f_residual"], g["pv_colour_non_f_residual"])
                                                for g in v["graphs"].values()),
               "V2_class_A_limit": v["V2_one_invariant_formula_vs_engine_g"],
               "V3_routing_all_equal": all(x["expr_equal"] and x["const_equal"] for x in v["V3_routing_shift"]),
               "V5_top_orientation_vertex_identical": all(x["vertex_expr_identical"]
                                                          for x in v["V5_top_orientation_independence"]),
               "V4_slavnov_taylor": sti}
        require(rec["V1_all_exact"] and rec["V1_pv_residual_all_zero"] and rec["V1_exact_comparisons"] == 144
                and rec["V2_class_A_limit"]["all_equal"] and rec["V3_routing_all_equal"]
                and rec["V5_top_orientation_vertex_identical"], f"vertex checks {e}")
        a = D["achk"][e]["families"]
        rec["atoms"] = {c: {k: (max(x.get(k, 0) for x in f["checked"]) if f["checked"] and k in f["checked"][0] else None)
                            for k in sorted({kk for x in f["checked"] for kk in x if kk != "key"})}
                        for c, f in a.items()}
        out[e] = rec
    return out


# ----------------------------------------------------------------------------------------------------- errors
def graph_hel(d, n, meas):
    return [cser(h) for h in d["graphs"][n][f"helicity_{meas}"]]


def propagate(u, c):
    """Linear transport of radii through a series with positive coefficients c^k/k! (scale or measure)."""
    return {o: sum(u.get(o - k, 0.0) * abs(c) ** k / math.factorial(k) for k in range(0, o + 5)) for o in STORED}


def error_model(D, sel, margin=MARGIN, floor=FLOOR_REL, storage=STORAGE_REL, doubled=True):
    """Componentwise radii for every (event, scale, measure, bucket, order, part).
    quadrature : margin x sum over graphs of |2(prod - var)| per part at mu = m_t, raw (no cancellation between graphs)
    kinematic  : floor x pre-cancellation size L = sum over graphs and helicities of |2 M_gh| (complex modulus)
    storage    : 2^-52 x L of the file itself (not propagated)
    mu^2 = 1 and exp: quadrature and kinematic radii transported linearly with |2 ln(mu2 ratio)|^k/k!, (2 gamma)^k/k!
    Analytic zeros (zero_tags) carry no radius."""
    info = {g["name"]: g for g in sel["graphs"]}
    f2 = 2.0 if doubled else 1.0
    U = {}
    for e in EVENTS:
        pm, var = D["prod"][(e, "mt")], D["var"][e]
        L2 = 2 * math.log(float(D["prod"][(e, "mu1")]["mu2"]) / float(pm["mu2"]))
        for b in BUCKETS:
            names = members(sel, b)
            base = {}
            for ci in (0, 1):
                q = {o: 0.0 for o in STORED}
                k = {o: 0.0 for o in STORED}
                for n in names:
                    z = zero_tags(info[n]["class"], info[n]["loop"])
                    gp, gv = cser(pm["graphs"][n]["raw"]), cser(var["graphs"][n]["raw"])
                    hs = graph_hel(pm, n, "raw")
                    for o in STORED:
                        if (o, ci) in z:
                            continue
                        dd = f2 * (gp[o] - gv[o])
                        q[o] += margin * abs((dd.real, dd.imag)[ci])
                        k[o] += floor * sum(f2 * abs(h[o]) for h in hs)
                base[ci] = (q, k)
            for m in SCALES:
                d = D["prod"][(e, m)]
                for meas in MEASURES:
                    for ci in (0, 1):
                        q, k = base[ci]
                        if m == "mu1":
                            q, k = propagate(q, L2), propagate(k, L2)
                        if meas == "exp":
                            q, k = propagate(q, 2 * GAMMA_E), propagate(k, 2 * GAMMA_E)
                        s = {o: 0.0 for o in STORED}
                        for n in names:
                            z = zero_tags(info[n]["class"], info[n]["loop"])
                            hs = graph_hel(d, n, meas)
                            for o in STORED:
                                if (o, ci) not in z:
                                    s[o] += storage * sum(f2 * abs(h[o]) for h in hs)
                        zero = {o: all((o, ci) in zero_tags(info[n]["class"], info[n]["loop"]) for n in names)
                                for o in STORED}
                        for o in STORED:
                            parts = (0.0, 0.0, 0.0) if zero[o] else (q[o], k[o], s[o])
                            U[(e, m, meas, b, o, ci)] = {"quadrature": parts[0], "kinematic": parts[1],
                                                         "storage": parts[2], "total": sum(parts),
                                                         "analytic_zero": zero[o]}
    return U


def check_convergence(D, sel, limit=1e-12):
    """The quadrature radius is a measured difference, so it is only an error estimate while production and the
    (n, m, lambda) variation agree to far better than the published precision: per graph, order and part,
    |2(prod - var)| below 1e-12 of the pre-cancellation size L (observed: at most 1.8e-14)."""
    info = {g["name"]: g for g in sel["graphs"]}
    worst = {}
    for e in EVENTS:
        pm, var = D["prod"][(e, "mt")], D["var"][e]
        w = 0.0
        for n, g in pm["graphs"].items():
            z = zero_tags(info[n]["class"], info[n]["loop"])
            gp, gv = cser(g["raw"]), cser(var["graphs"][n]["raw"])
            for o in STORED:
                L = sum(2 * abs(h[o]) for h in graph_hel(pm, n, "raw"))
                for ci in (0, 1):
                    if (o, ci) in z:
                        continue
                    dd = 2 * (gp[o] - gv[o])
                    w = max(w, abs((dd.real, dd.imag)[ci]) / L)
        worst[e] = w
        require(w < limit, f"production and quadrature variation disagree at {e}: {w:.2e} of the size")
    return {"max_abs_2delta_over_L": worst, "gate": limit}


def published(D, sel, e, m, meas, b):
    """Frozen producer central values (2Re, 2Im) of a bucket; analytic zeros published as exact 0."""
    return published_run(D["prod"][(e, m)], sel, meas, b)


def published_run(d, sel, meas, b):
    s = cser(d["subsets"][b][meas])
    info = {g["name"]: g for g in sel["graphs"]}
    names = members(sel, b)
    out = {}
    for o in STORED:
        v = list(two(s[o]))
        for ci in (0, 1):
            if all((o, ci) in zero_tags(info[n]["class"], info[n]["loop"]) for n in names):
                v[ci] = 0.0
        out[o] = v
    return out


def reference(D, e, m, meas, b, o):
    r = D["ref"][f"{e}|{m}"]["buckets"][b][meas][str(o)]
    return (r["ref_2re"], r["ref_2im"])


def test_against_reference(D, sel, U, limit=1.0):
    """Every bucket, order, part and measure at all four points against the reviewer's independent values."""
    rows, worst = [], (0.0, None)
    zero_ref = 0.0
    for e, m in CASES:
        for meas in MEASURES:
            for b in REF_BUCKETS:
                pub = published(D, sel, e, m, meas, b)
                scale = max(abs(x) for oo in ORDERS for x in reference(D, e, m, meas, b, oo))
                for o in ORDERS:
                    ref = reference(D, e, m, meas, b, o)
                    uc = [U[(e, m, meas, b, o, ci)] for ci in (0, 1)]
                    for ci in (0, 1):
                        err = abs(pub[o][ci] - ref[ci])
                        if uc[ci]["analytic_zero"]:
                            zero_ref = max(zero_ref, abs(ref[ci]) / scale)
                            require(pub[o][ci] == 0.0, "analytic zero published as 0")
                            continue
                        r = err / uc[ci]["total"]
                        rows.append(((e, m, meas, b, o, COMP[ci]), err, uc[ci]["total"], r))
                        if r > worst[0]:
                            worst = (r, (e, m, meas, b, o, COMP[ci]))
                    ue = math.hypot(uc[0]["total"], uc[1]["total"])
                    ee = math.hypot(pub[o][0] - ref[0], pub[o][1] - ref[1])
                    require(ee <= limit * ue or ue == 0 and ee == 0, f"complex entry exceeds: {(e, m, meas, b, o)}")
    bad = [r for r in rows if r[3] > limit]
    require(not bad, f"{len(bad)} components exceed their radius, worst {max(bad, key=lambda r: r[3]) if bad else None}")
    require(zero_ref < 1e-14, f"independent reference is not zero on an analytic zero ({zero_ref})")
    core = [r for r in rows if r[0][3] in CORE]
    return {"complex_entries_all_buckets": len(CASES) * 2 * len(REF_BUCKETS) * len(ORDERS),
            "complex_entries_core_A_B_C_all": len(CASES) * 2 * len(CORE) * len(ORDERS),
            "nonzero_components_tested": len(rows), "nonzero_core_components_tested": len(core),
            "exceedances": 0, "worst_ratio_true_error_over_radius": worst[0], "worst_at": list(worst[1]),
            "worst_core_ratio": max(r[3] for r in core),
            "reference_on_analytic_zeros_max_rel": zero_ref}


def candidate_review(D, sel):
    """The producer's quoted radii (OBJ-1): |prod - var| of undoubled <B|M2>, complex modulus, mu = m_t raw only."""
    cand = D["handoff"]["uncertainty"]
    n, over1, over2, rows = 0, 0, 0, []
    for e in EVENTS:
        for b in CORE:
            for o in ORDERS:
                r = D["ref"][f"{e}|mt"]["buckets"][b]["raw"][str(o)]
                p = cser(D["prod"][(e, "mt")]["subsets"][b]["raw"])[o]
                err = math.hypot(2 * p.real - r["ref_2re"], 2 * p.imag - r["ref_2im"])
                uq = cand[e][b][str(o)]
                n += 1
                over1 += err > uq
                over2 += err > 2 * uq
                rows.append({"event": e, "bucket": b, "order": o, "true_error_complex": err, "quoted": uq,
                             "ratio": err / uq if uq else math.inf})
    nonmono = {e: {o: cand[e]["all_selected"][str(o)] < max(cand[e][c][str(o)] for c in CLASSES) for o in ORDERS}
               for e in EVENTS}
    return {"mt_raw_entries": n, "exceed_quoted": over1, "exceed_twice_quoted": over2,
            "quoted_literal_zero": sum(1 for r in rows if r["quoted"] == 0.0),
            "all_selected_below_a_class": sum(v for x in nonmono.values() for v in x.values()), "rows": rows}


def uncertainty_summary(D, sel, U):
    mono = 0.0
    for key, u in U.items():
        e, m, meas, b, o, ci = key
        if b == "all_selected":
            for c in CLASSES:
                require(u["total"] >= U[(e, m, meas, c, o, ci)]["total"], "u(all) >= u(class)")
            mono += 1
    # the review's minimal REL-1 rule, max(2 x |2(c_prod - c_var)|, 1e-14 |2 c_prod|) per class at mu = m_t raw,
    # is never larger than the radius published here
    rel1 = 0
    for e in EVENTS:
        for c in CLASSES:
            p = cser(D["prod"][(e, "mt")]["subsets"][c]["raw"])
            v = cser(D["var"][e]["subsets"][c]["raw"])
            for o in ORDERS:
                for ci in (0, 1):
                    u = U[(e, "mt", "raw", c, o, ci)]
                    if u["analytic_zero"]:
                        continue
                    dd, pp = 2 * (p[o] - v[o]), 2 * p[o]
                    rule = max(2.0 * abs((dd.real, dd.imag)[ci]), 1e-14 * abs((pp.real, pp.imag)[ci]))
                    require(u["total"] >= rule, f"radius below the review's REL-1 rule {e} {c} {o} {ci}")
                    rel1 += 1
    # the transported (quadrature + kinematic) radii never shrink from raw to exp (positive transport kernel)
    for (e, m, meas, b, o, ci), u in U.items():
        if meas == "exp":
            r = U[(e, m, "raw", b, o, ci)]
            require(u["quadrature"] + u["kinematic"] >= (r["quadrature"] + r["kinematic"]) * (1 - 1e-12),
                    "exp radius below raw")
    return {"all_selected_ge_each_class_checked": int(mono), "class_components_at_or_above_REL1_rule": rel1}


def before_after(D, sel, U):
    cand = D["handoff"]["uncertainty"]
    rows = []
    for (e, m, meas, b, o, ci), u in U.items():
        if b not in CORE or o not in ORDERS:
            continue
        before = cand[e][b][str(o)] if (m == "mt" and meas == "raw") else None
        rows.append({"event": e, "scale": m, "measure": meas, "bucket": b, "order": o, "part": COMP[ci],
                     "before": before, "after": u["total"], "analytic_zero": u["analytic_zero"]})
    return rows


# ----------------------------------------------------------------------------------------------------- controls
def class_eps(d, b, o, meas="raw"):
    return two(cser(d["subsets"][b][meas])[o])


def check_controls(D, sel):
    out = {}
    base = D["prod"][("archived", "mt")]
    # ghost sign, eps1 -> p1, conj bubble, mass
    gs = D["ctl"][("ghost_sign", "archived")]
    out["ghost_sign_plus1_rel_eps0_all"] = abs(complex(*class_eps(gs, "all_selected", 0)) -
                                               complex(*class_eps(base, "all_selected", 0))) / abs(
        complex(*class_eps(base, "all_selected", 0)))
    ep = D["ctl"][("eps1_to_p1", "archived")]
    cm = max(abs(complex(*class_eps(ep, "C_g2_vertex", o))) for o in STORED)
    require(cm < 1e-25, "eps1 -> p1: class C vanishes (g1 sits on the transverse closed-top current)")
    out["eps1_to_p1"] = {"class_C_max_abs": cm, "all_eps0_2Re": class_eps(ep, "all_selected", 0)[0]}
    cb = D["ctl"][("conj_bubble", "archived")]
    flips = 0.0
    for c in ("B_g1_vertex", "C_g2_vertex"):
        for o in ORDERS:
            a, z = complex(*class_eps(base, c, o)), complex(*class_eps(cb, c, o))
            flips = max(flips, abs(a.conjugate() - z) / abs(a))
    require(flips < 1e-13, "massless-loop sheet control: real-Delta classes B/C are conjugated exactly")
    out["conj_massless_loop_i0"] = {"B_C_equal_conjugate_of_production_max_rel": flips,
                                    "A_eps0_after": class_eps(cb, "A_s_vertex", 0)}
    mm = D["ctl"][("mass1.01", "archived")]
    out["mass_x1.01_all_eps0"] = class_eps(mm, "all_selected", 0)
    # reference vector (gauge dependence of the subset; not a pass/fail test)
    ref = {}
    for e in EVENTS:
        p, r = D["prod"][(e, "mt")], D["ctl"][("ref_top", e)]
        ref[e] = {b: {"opposite_beam": class_eps(p, b, 0)[0], "top_momentum": class_eps(r, b, 0)[0],
                      "rel": abs(class_eps(r, b, 0)[0] - class_eps(p, b, 0)[0]) / abs(class_eps(p, b, 0)[0])}
                  for b in CORE}
        require(abs(float(r["born_sum_GeV_minus2"]) / float(p["born_sum_GeV_minus2"]) - 1) < 1e-14,
                "reference change leaves the Born invariant")
    out["reference_vector_raw_2Re_eps0"] = ref
    return out


def check_plus_i0(D, sel):
    """REL-3: the holomorphic +i0 closed-top control (two routes), the atom identity, the reviewer's independent
    class values, and the quantified defect of the superseded control."""
    out = {}
    a05 = D["a05"]["controls_and_gauge_isolation"]
    for e in EVENTS:
        fl, ca = D["plus"][("flip", e)], D["plus"][("conj_atoms", e)]
        p = D["prod"][(e, "mt")]
        require(fl["plus_i0"]["route"] == "flip" and ca["plus_i0"]["route"] == "conj_atoms", "plus_i0 routes")
        atom = fl["plus_i0"]["max_rel_plus_minus_conj_minus"]
        require(atom < 1e-13 and fl["plus_i0"]["atoms_checked"] >= 7, f"+i0 atoms = conj(-i0 atoms) {e}")
        old_atoms = [v["max_rel_old_control_minus_plus"] for v in fl["plus_i0"]["atoms"].values()]
        w = 0.0
        for n in fl["graphs"]:
            for meas in MEASURES:
                for ha, hb in zip(fl["graphs"][n][f"helicity_{meas}"], ca["graphs"][n][f"helicity_{meas}"]):
                    A_, B_ = cser(ha), cser(hb)
                    sc = max(abs(v) for v in A_.values()) or 1.0
                    w = max(w, max(abs(A_[o] - B_[o]) for o in STORED) / sc)
        require(w < 1e-13, f"+i0 by reversed contour = +i0 by conjugated atoms, per graph and helicity ({w}) {e}")
        bc = max(abs(complex(*class_eps(fl, c, o)) - complex(*class_eps(p, c, o))) /
                 max(abs(complex(*class_eps(p, c, oo))) for oo in STORED)
                 for c in ("B_g1_vertex", "C_g2_vertex") for o in STORED)
        require(bc < 1e-14, f"below-threshold classes B/C unchanged by the closed-top sheet ({bc})")
        ind = a05[e]["scenarios"]["conj_massive_i0"]["classes"]
        vs = 0.0
        for b in CORE:
            for o in ORDERS:
                mine = complex(*class_eps(fl, b, o))
                theirs = complex(*ind[b][str(o)]["ctl"])
                scale = max(abs(complex(*class_eps(fl, b, oo))) for oo in ORDERS)
                vs = max(vs, abs(mine - theirs) / scale)
        require(vs < 1e-12, f"+i0 control vs the reviewer's independent class values {e} ({vs})")
        rec = {"atoms_checked": fl["plus_i0"]["atoms_checked"], "atom_identity_max_rel": atom,
               "old_control_per_atom_rel_range": [min(old_atoms), max(old_atoms)],
               "flip_vs_conj_atoms_max_rel_per_graph_helicity": w, "B_C_change": bc,
               "vs_independent_review_max_rel": vs,
               "values_2Re_2Im": {b: {str(o): published_run(fl, sel, "raw", b)[o] for o in ORDERS} for b in CORE},
               "seconds_flip_run": fl["timing"]["total"]}
        if e == "archived":
            old = D["ctl"][("conj_massive", "archived")]
            eff = {b: abs(complex(*class_eps(old, b, 0)) - complex(*class_eps(fl, b, 0))) / abs(
                complex(*class_eps(fl, b, 0))) for b in CORE}
            recpt = D["review"]["explicit_objections"][3]["receipt"]["prod_control_vs_true_plus_i0_rel_eps0"]
            for b in CORE:
                require(abs(eff[b] - recpt[b]) <= 1e-9 * max(recpt[b], 1e-6) + 1e-14, f"superseded effect {b}")
            require(round(eff["A_s_vertex"], 3) == 0.351 and round(eff["all_selected"], 3) == 0.215,
                    "35.1% / 21.5% effect of the superseded control")
            rec["superseded_control_eps0_rel_error"] = eff
            rec["superseded_control_all_eps0_2Re"] = class_eps(old, "all_selected", 0)[0]
        out[e] = rec
    return out


# ----------------------------------------------------------------------------------------------------- blind
def check_blind(D):
    """The reviewer's frozen blind prediction against the frozen production (a historical record, not the
    error reference): agreement per class, order and part."""
    out = {}
    for e, m in CASES:
        bl = D["blind"]["cases"][f"{e}|{m}"]
        p = D["prod"][(e, m)]
        rec = {}
        for b in CORE:
            bk = REVIEW_CLASS[b]
            sc = max(abs(complex(*class_eps(p, b, o))) for o in ORDERS)
            w = 0.0
            for meas in MEASURES:
                for o in ORDERS:
                    x = bl[bk]["total"][meas][f"eps^{o}"]
                    w = max(w, abs(complex(x["two_re"], x["two_im"]) - complex(*class_eps(p, b, o, meas))) / sc)
            rec[b] = w
        out[f"{e}|{m}"] = rec
    worst_other = max(v for k, r in out.items() for b, v in r.items()
                      if not (k.startswith("archived") and b in ("A_s_vertex", "all_selected")))
    worst_arch_A = max(out[f"archived|{m}"][b] for m in SCALES for b in ("A_s_vertex", "all_selected"))
    require(worst_other < 1e-10 and worst_arch_A < 1e-6, f"blind prediction agreement {worst_other} {worst_arch_A}")
    return {"max_rel_by_case_and_class": out, "archived_class_A_worst": worst_arch_A,
            "all_other_worst": worst_other,
            "note": "the blind archived class-A S-contour had a kink in d(u) near K/4m_t^2 = 1.021 "
                    "(quadrature error 3e-9..1e-7, review note_on_blind_archived_class_A); the post-exposure "
                    "smooth 32-digit S-contour (audit_04b) is the error reference"}


# ----------------------------------------------------------------------------------------------------- conditioning
def conditioning(D, sel, U):
    out = {}
    for e, m in CASES:
        d = D["prod"][(e, m)]
        rows = {}
        for o in ORDERS:
            for ci in (0, 1):
                tot = class_eps(d, "all_selected", o)[ci]
                cls_sum = sum(abs(class_eps(d, c, o)[ci]) for c in CLASSES)
                hel = d["subsets"]["all_selected"]["helicity_raw"]
                hsum = sum(abs(2 * complex(*h["complex"][str(o)]).real if ci == 0 else
                               2 * complex(*h["complex"][str(o)]).imag) for h in hel.values())
                if tot == 0 or U[(e, m, "raw", "all_selected", o, ci)]["analytic_zero"]:
                    continue
                rows[f"{o}|{COMP[ci]}"] = {"value": tot, "class_cancellation": cls_sum / abs(tot),
                                           "helicity_cancellation": hsum / abs(tot),
                                           "radius": U[(e, m, "raw", "all_selected", o, ci)]["total"]}
        out[f"{e}|{m}"] = rows
    pole = out["1TeV|mt"]["-1|two_re"]
    require(13.5 < pole["class_cancellation"] < 13.7 and 14.0 < pole["helicity_cancellation"] < 14.2,
            "1 TeV eps^-1 2Re cancellation (13.6x classes, 14.1x helicities)")
    return out


# ----------------------------------------------------------------------------------------------------- results
def fmt(x, digits=10):
    if x == 0:
        return "0"
    return f"{x:+.{digits - 1}e}"


def fu(u):
    if u == 0:
        return "0"
    return f"{u:.1e}"


def build_results(D, sel, U, checks):
    pts = {}
    for e, m in CASES:
        d = D["prod"][(e, m)]
        rec = {"mu2_GeV2": d["mu2"], "born_sum_GeV_minus2": d["born_sum_GeV_minus2"], "buckets": {}}
        for b in BUCKETS:
            rb = {"graphs": members(sel, b)}
            for meas in MEASURES:
                pub = published(D, sel, e, m, meas, b)
                rb[meas] = {str(o): {"two_re": pub[o][0], "two_im": pub[o][1],
                                     "u_two_re": U[(e, m, meas, b, o, 0)]["total"] if o in ORDERS else 0.0,
                                     "u_two_im": U[(e, m, meas, b, o, 1)]["total"] if o in ORDERS else 0.0,
                                     **({"components_two_re": {k: v for k, v in U[(e, m, meas, b, o, 0)].items()
                                                               if k != "total"},
                                         "components_two_im": {k: v for k, v in U[(e, m, meas, b, o, 1)].items()
                                                               if k != "total"}} if o in ORDERS else
                                        {"analytic_zero": True})}
                            for o in STORED}
            rec["buckets"][b] = rb
        pts[f"{e}|{m}"] = rec
    info = {g["name"]: g for g in sel["graphs"]}
    per_graph = {}
    for g in sel["graphs"]:
        n = g["name"]
        z = zero_tags(g["class"], g["loop"])
        per_graph[n] = {"id": g["id"], "class": g["class"], "loop": g["loop"], "weight": g["weight"],
                        "weight_value": g["weight_value"], "ghost_cycle": g["ghost_cycle"],
                        "series": {f"{e}|{m}": {meas: {str(o): [0.0 if (o, 0) in z else two(cser(
                            D["prod"][(e, m)]["graphs"][n][meas])[o])[0], 0.0 if (o, 1) in z else two(cser(
                                D["prod"][(e, m)]["graphs"][n][meas])[o])[1]] for o in STORED} for meas in MEASURES}
                            for e, m in CASES},
                        "analytic_zeros": sorted(f"{o}|{COMP[c]}" for o, c in z)}
    return {
        "schema": "pp_tth-gg-closed-higgs-triangle-vertex-18-v1",
        "scope": {
            "observable": "bare 2<B|M2>, 16 HV helicities x SU(3) colour, GeV^-2, per unit n_h, n_l^0",
            "graphs": "the 18 closed-Higgs routes whose second loop is a one-loop gluon or FP-ghost three-point vertex",
            "gauge": "Feynman gauge xi = 1 with FP ghosts", "scheme": "HV, bare, no counterterms, no IR subtraction",
            "polarization_reference": "opposite beam, eps^0 = 0 (gauge-dependent subset; see checks.controls)",
            "not_combined_with": ["the 52 vacuum-polarization graphs", "the 18 four-gluon contact graphs",
                                  "the 92 open-top second loops", "the released 61 open-Higgs routes",
                                  "any other subset"],
            "gauge_invariant_or_physical": False},
        "inventory": {"ledger": sel["ledger"], "overlaps_by_directed_id": sel["overlaps_by_directed_id"],
                      "classes": {c: {"one_loop_parent": selection.PARENT[c],
                                      "gluon": [g["name"] for g in sel["graphs"] if g["class"] == c and g["loop"] == "g"],
                                      "ghost": [g["name"] for g in sel["graphs"] if g["class"] == c and g["loop"] == "gh"]}
                                  for c in CLASSES},
                      "orientation_groups": sel["orientation_groups"],
                      "graphs": [{k: g[k] for k in ("name", "id", "class", "loop", "vertex_legs", "ghost_cycle",
                                                    "weight", "weight_value")} for g in sel["graphs"]]},
        "points": pts, "per_graph": per_graph, "checks": checks,
        "error_model": {"margin": MARGIN, "kinematic_floor_rel": FLOOR_REL, "storage_rel": STORAGE_REL,
                        "rule": error_model.__doc__.strip()},
    }


# ----------------------------------------------------------------------------------------------------- README tables
def readme_tables(res, cand, ba):
    T = {}
    P = res["points"]

    def cell(x, u):
        return "0 (exact)" if x == 0 and u == 0 else f"{fmt(x)} ± {fu(u)}"
    lines = ["| event, scale | set | 2Re ε⁻² | 2Re ε⁻¹ | **2Re ε⁰** | 2Im ε⁰ | 2Re ε¹ |", "|---|---|---:|---:|---:|---:|---:|"]
    for e, m in CASES:
        for b in CORE:
            r = P[f"{e}|{m}"]["buckets"][b]["raw"]
            name = {"all_selected": "**all 18**", "A_s_vertex": "A (s vertex)", "B_g1_vertex": "B (g1 vertex)",
                    "C_g2_vertex": "C (g2 vertex)"}[b]
            lab = f"{'500 GeV' if e == 'archived' else '1 TeV'}, {'μ = mₜ' if m == 'mt' else 'μ² = 1 GeV²'}" \
                if b == "A_s_vertex" else ""
            lines.append(f"| {lab} | {name} | {cell(r['-2']['two_re'], r['-2']['u_two_re'])} | "
                         f"{cell(r['-1']['two_re'], r['-1']['u_two_re'])} | {cell(r['0']['two_re'], r['0']['u_two_re'])} | "
                         f"{cell(r['0']['two_im'], r['0']['u_two_im'])} | {cell(r['1']['two_re'], r['1']['u_two_re'])} |")
    T["raw"] = "\n".join(lines)
    h = {e: P[f"{e}|mt"]["buckets"]["all_selected"]["raw"]["0"] for e in EVENTS}
    T["headline"] = (f"Their bare finite Born interference (raw 2Re ε⁰, all 18, μ = mₜ, opposite-beam polarization reference) is "
                     f"**{fmt(h['archived']['two_re'])} ± {fu(h['archived']['u_two_re'])} GeV⁻²** at the archived 500 GeV event "
                     f"and **{fmt(h['1TeV']['two_re'])} ± {fu(h['1TeV']['u_two_re'])} GeV⁻²** at the authors’ 1 TeV event.")
    lines = ["| event, scale | 2Re ε⁻¹ | 2Im ε⁻¹ | **2Re ε⁰** | 2Im ε⁰ | 2Re ε¹ | 2Im ε¹ |", "|---|---:|---:|---:|---:|---:|---:|"]
    for e, m in CASES:
        r = P[f"{e}|{m}"]["buckets"]["all_selected"]["exp"]
        lines.append(f"| {'500 GeV' if e == 'archived' else '1 TeV'}, {'μ = mₜ' if m == 'mt' else 'μ² = 1 GeV²'} | "
                     + " | ".join(cell(r[str(o)][c], r[str(o)]["u_" + c]) for o in (-1, 0, 1) for c in COMP) + " |")
    T["exp"] = "\n".join(lines)
    # errors: per class and order, all four points (2Re/2Im radii, raw), plus relative size
    lines = ["| event, scale | set | u 2Re ε⁻² | u 2Re ε⁻¹ | u 2Im ε⁻¹ | u 2Re ε⁰ | u 2Im ε⁰ | u 2Re ε¹ | u 2Im ε¹ |",
             "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for e, m in CASES:
        for b in CORE:
            r = P[f"{e}|{m}"]["buckets"][b]["raw"]
            lab = f"{'500' if e == 'archived' else '1000'}, {'mₜ' if m == 'mt' else '1 GeV²'}" if b == "A_s_vertex" else ""
            lines.append(f"| {lab} | {b.split('_')[0] if b != 'all_selected' else 'all 18'} | "
                         + " | ".join(fu(r[str(o)]["u_" + c]) if not (o == -2 and c == "two_im") else ""
                                      for o, c in ((-2, "two_re"), (-1, "two_re"), (-1, "two_im"), (0, "two_re"),
                                                   (0, "two_im"), (1, "two_re"), (1, "two_im"))) + " |")
    T["errors"] = "\n".join(lines)
    # before / after at mu = m_t raw, plus the largest effects elsewhere
    lines = ["| event | set | order | true error (complex) | before: quoted | ratio | after: u 2Re / u 2Im | ratio after (worst part) |",
             "|---|---|---:|---:|---:|---:|---:|---:|"]
    rows = {(r["event"], r["bucket"], r["order"]): r for r in cand["rows"]}
    ur = res["checks"]["uncertainty_vs_independent"]["per_core_mt_raw"]
    for e in EVENTS:
        for b in CORE:
            for o in ORDERS:
                r = rows[(e, b, o)]
                a = ur[f"{e}|{b}|{o}"]
                lines.append(f"| {'500' if e == 'archived' else '1000'} | {b.split('_')[0] if b != 'all_selected' else 'all'}"
                             f" | {o} | {r['true_error_complex']:.2e} | {r['quoted']:.2e} | "
                             f"{'∞' if r['quoted'] == 0 else format(r['ratio'], '.2f')} | "
                             + ("exact 0 | — |" if a["u"] == [0.0, 0.0] else
                                f"{fu(a['u'][0])} / {fu(a['u'][1])} | {a['worst_ratio']:.2f} |"))
    T["before_after"] = "\n".join(lines)
    c = res["checks"]["conditioning"]["1TeV|mt"]["-1|two_re"]
    A = P["1TeV|mt"]["buckets"]
    lines = ["| 1 TeV, μ = mₜ, raw 2Re ε⁻¹ | value | radius |", "|---|---:|---:|"]
    for b in CORE:
        x = A[b]["raw"]["-1"]
        lines.append(f"| {b} | {fmt(x['two_re'])} | {fu(x['u_two_re'])} |")
    lines.append(f"| cancellation: sum of abs(class) / abs(total) | {c['class_cancellation']:.2f} | |")
    lines.append(f"| cancellation: sum of abs(helicity) / abs(total) | {c['helicity_cancellation']:.2f} | |")
    T["pole_cancellation"] = "\n".join(lines)
    lines = ["| graph | class | loop | weight | 500 GeV 2Re ε⁰ | 500 GeV 2Im ε⁰ | 1 TeV 2Re ε⁰ | 1 TeV 2Im ε⁰ | 1 TeV 2Re ε⁻¹ |",
             "|---|---|---|---:|---:|---:|---:|---:|---:|"]
    for n, g in res["per_graph"].items():
        a, b = g["series"]["archived|mt"]["raw"], g["series"]["1TeV|mt"]["raw"]
        lines.append(f"| {n} | {g['class'].split('_')[0]} | {g['loop']} | {g['weight_value']:+.0f} | {fmt(a['0'][0])} | "
                     f"{fmt(a['0'][1])} | {fmt(b['0'][0])} | {fmt(b['0'][1])} | {fmt(b['-1'][0])} |")
    T["per_graph"] = "\n".join(lines)
    pl = res["checks"]["plus_i0_closed_top"]
    lines = ["| event | set | production −i0: 2Re ε⁰, 2Im ε⁰ | corrected +i0 control: 2Re ε⁰, 2Im ε⁰ | reviewer's +i0 (max rel. diff.) |",
             "|---|---|---|---|---:|"]
    for e in EVENTS:
        for b in CORE:
            pv = P[f"{e}|mt"]["buckets"][b]["raw"]["0"]
            cv = pl[e]["values_2Re_2Im"][b]["0"]
            lines.append(f"| {'500 GeV' if e == 'archived' else '1 TeV'} | {b} | {fmt(pv['two_re'], 6)}, {fmt(pv['two_im'], 6)} | "
                         f"{fmt(cv[0], 6)}, {fmt(cv[1], 6)} | {pl[e]['vs_independent_review_max_rel']:.0e} |")
    T["plus_i0"] = "\n".join(lines)
    co = res["checks"]["costs"]
    lines = ["| what | seconds | basis |", "|---|---:|---|"]
    pr = co["production_breakdown_s"]
    for k, v in pr.items():
        ev, sc = k.split("|")
        lines.append(f"| production {'500 GeV' if ev == 'archived' else '1 TeV'}, "
                     f"{'μ = mₜ' if sc == 'mt' else 'μ² = 1 GeV²'} (symbolic build / atoms and assembly) | {v['total']:.0f} "
                     f"({v['symbolic_build_at_event']:.0f} / {v['atoms_and_assembly_both_measures']:.0f}) | producer’s own timer |")
    lines.append(f"| all {len(co['producer_run_seconds'])} producer runs (incl. checks, controls, parents, superseded) | "
                 f"{co['producer_literal_process_seconds_all_runs']:.0f} | sum of the producer’s timers (`fixtures/pins.json`) |")
    rv = co["review_cpu_seconds"]
    lines.append(f"| independent review, audits 01–06 | {sum(rv.values()):.0f} | reviewer’s CPU seconds |")
    if "replay" in co:
        r = co["replay"]
        lines.append(f"| this release’s clean replay, {r['jobs']} jobs, {r['workers']} single-threaded workers | "
                     f"{r['total_wall_s']:.0f} wall, {r['sum_cpu_s']:.0f} CPU | measured (`replay-measured.json`) |")
    lines.append("| `verify.py` | under 10 | standard library only |")
    T["costs"] = "\n".join(lines)
    rp = HERE / "replay-measured.json"
    if rp.exists():
        r = json.loads(rp.read_text())
        lines = ["| job | wall s | CPU s | compared with | result |", "|---|---:|---:|---|---|"]
        for x in r["results"]:
            if x.get("note"):
                res_ = "first generation (now shipped)"
            elif x.get("math_bitwise_equal"):
                res_ = "bitwise equal"
            elif x.get("math_equal_except_dust"):
                res_ = f"equal except {x['dust_differences']} dust values (max {x['max_abs_numeric_difference']:.0e})"
            else:
                res_ = "**DIFFERS**"
            lines.append(f"| {x['job']} | {x.get('wall_s', 0):.0f} | {x.get('cpu_s', 0):.0f} | "
                         f"{x.get('compared_with') or ('record' if x['job'] in ('select_tri', 'make_graphs_t', 'make_summary') else '—')} | {res_} |")
        T["replay"] = (f"Measured replay ({r['started_utc']}, {r['workers']} workers, {r['total_wall_s']:.0f} s wall): "
                       f"{r['jobs_bitwise_equal']} jobs bitwise equal, {r['jobs_equal_except_dust_only']} equal except dust.\n\n"
                       + "\n".join(lines))
    else:
        T["replay"] = "No measured replay recorded."
    big = res["checks"]["uncertainty_vs_independent"]["largest_radii_relative"]
    lines = ["| point, measure, set, order, part | value | radius | radius / abs(value) | true error / radius |",
             "|---|---:|---:|---:|---:|"]
    for r in big:
        lines.append(f"| {r['where']} | {fmt(r['value'])} | {fu(r['u'])} | {r['u_rel']:.1e} | {r['ratio']:.2f} |")
    T["largest"] = "\n".join(lines)
    return T


def readme_apply(text, T, write):
    for k, v in T.items():
        a, b = f"<!-- BEGIN generated:{k} -->", f"<!-- END generated:{k} -->"
        require(a in text and b in text, f"README marker {k}")
        head, rest = text.split(a, 1)
        old, tail = rest.split(b, 1)
        if not write:
            require(old.strip() == v.strip(), f"README table {k} differs from the shipped results")
        text = head + a + "\n" + v + "\n" + b + tail
    return text


# ----------------------------------------------------------------------------------------------------- all checks
def uncertainty_details(D, sel, U, test):
    per = {}
    for e in EVENTS:
        for b in CORE:
            pub = published(D, sel, e, "mt", "raw", b)
            for o in ORDERS:
                ref = reference(D, e, "mt", "raw", b, o)
                u = [U[(e, "mt", "raw", b, o, ci)]["total"] for ci in (0, 1)]
                ratios = [abs(pub[o][ci] - ref[ci]) / u[ci] if u[ci] else 0.0 for ci in (0, 1)]
                per[f"{e}|{b}|{o}"] = {"u": u, "worst_ratio": max(ratios)}
    big = []
    for e, m in CASES:
        for meas in MEASURES:
            for b in CORE:
                pub = published(D, sel, e, m, meas, b)
                for o in ORDERS:
                    ref = reference(D, e, m, meas, b, o)
                    for ci in (0, 1):
                        u = U[(e, m, meas, b, o, ci)]
                        if u["analytic_zero"] or pub[o][ci] == 0:
                            continue
                        big.append({"where": f"{'500 GeV' if e == 'archived' else '1 TeV'}, "
                                             f"{'μ = mₜ' if m == 'mt' else 'μ² = 1 GeV²'}, {meas}, {b}, "
                                             f"{'2Re' if ci == 0 else '2Im'} ε^{o}", "value": pub[o][ci],
                                    "u": u["total"], "u_rel": u["total"] / abs(pub[o][ci]),
                                    "ratio": abs(pub[o][ci] - ref[ci]) / u["total"]})
    big.sort(key=lambda r: -r["u_rel"])
    seen, top = set(), []
    for r in big:
        key = (round(r["value"], 30), round(r["u"], 40))
        if key not in seen:
            seen.add(key)
            top.append(r)
    return per, top[:6]


def run_all(D, sel, rec, margin=MARGIN, floor=FLOOR_REL, doubled=True):
    checks = {}
    checks["selection"] = check_selection(sel, rec)
    checks["runs_and_events"] = check_runs(D)
    checks["analytic_zeros"] = check_zero_tags(D, sel)
    checks["assembly"] = check_assembly(D, sel)
    checks["mu_law"] = check_mu_law(D)
    checks["symmetries"] = check_symmetries(D, sel)
    checks["parents_vs_madloop"] = check_parents(D)
    checks["vertex_and_atoms_producer"] = check_vertex_and_atoms(D)
    checks["controls"] = check_controls(D, sel)
    checks["plus_i0_closed_top"] = check_plus_i0(D, sel)
    checks["blind_prediction"] = check_blind(D)
    checks["quadrature_convergence"] = check_convergence(D, sel)
    U = error_model(D, sel, margin=margin, floor=floor, doubled=doubled)
    test = test_against_reference(D, sel, U)
    per, big = uncertainty_details(D, sel, U, test)
    test["per_core_mt_raw"] = per
    test["largest_radii_relative"] = big
    checks["uncertainty_vs_independent"] = test
    checks["uncertainty_structure"] = uncertainty_summary(D, sel, U)
    cand = candidate_review(D, sel)
    require(cand["exceed_quoted"] == 32 and cand["exceed_twice_quoted"] == 14 and cand["mt_raw_entries"] == 32,
            f"candidate radii: {cand['exceed_quoted']}/32 and {cand['exceed_twice_quoted']}/32")
    checks["candidate_radii_OBJ1"] = {k: v for k, v in cand.items() if k != "rows"}
    checks["conditioning"] = conditioning(D, sel, U)
    return checks, U, cand


# ----------------------------------------------------------------------------------------------------- corruption
def rejected(name, fn):
    try:
        fn()
    except Failure:
        return name
    raise Failure("deliberate corruption escaped detection: " + name)


def corruptions(D, sel, rec, published_results):
    caught = []

    def with_data(edit, run):
        def f():
            X = copy.deepcopy(D)
            edit(X)
            run(X)
        return f

    def errors_vs_ref(X, **kw):
        check_convergence(X, sel)
        test_against_reference(X, sel, error_model(X, sel, **kw))

    def scale_graph(X, case, n, f, meas=MEASURES, subsets=True):
        d = X["prod"][case]
        for mm in meas:
            for o, v in d["graphs"][n][mm]["complex"].items():
                d["graphs"][n][mm]["complex"][o] = [v[0] * f.real - v[1] * f.imag, v[0] * f.imag + v[1] * f.real]
            for h in d["graphs"][n][f"helicity_{mm}"]:
                for o, v in h["complex"].items():
                    h["complex"][o] = [v[0] * f.real - v[1] * f.imag, v[0] * f.imag + v[1] * f.real]
        if subsets:
            for b in BUCKETS:
                if n in members(sel, b):
                    for mm in meas:
                        for o in STORED:
                            tot = sum(cser(d["graphs"][x][mm])[o] for x in members(sel, b))
                            d["subsets"][b][mm]["complex"][str(o)] = [tot.real, tot.imag]

    # OBJ-1/REL-1: the old undoubled radii, the missing floor, the candidate rule
    caught.append(rejected("old half radii (|prod - var| of <B|M2> without the factor 2, no margin)",
                           lambda: errors_vs_ref(D, margin=1.0, doubled=False, floor=FLOOR_REL / 2)))
    caught.append(rejected("missing floor (kinematic floor 0)", lambda: errors_vs_ref(D, floor=0.0)))
    caught.append(rejected("floor relative to the cancelled component instead of the pre-cancellation size",
                           lambda: (_ for _ in ()).throw(Failure("component floor")) if
                           component_floor_fails(D, sel) else None))
    caught.append(rejected("candidate counts 31/32 (or 32 of 2u) instead of 32/32 and 14/32",
                           lambda: require(candidate_review(D, sel)["exceed_twice_quoted"] == 13, "count")))
    # signs, sheets, references, labels, offsetting errors
    caught.append(rejected("sign flip of one ghost graph (D0219, all points)", with_data(
        lambda X: [scale_graph(X, c, "D0219", -1) for c in CASES], lambda X: check_symmetries(X, sel))))
    caught.append(rejected("sign flip of both class-C ghost graphs of one ghost flow (orientation check blind)",
                           with_data(lambda X: [scale_graph(X, c, n, -1) for c in CASES for n in ("D0216", "D0219")],
                                     lambda X: errors_vs_ref(X))))
    caught.append(rejected("wrong closed-top sheet in production (superseded conj control as class A)", with_data(
        lambda X: X["prod"].__setitem__(("archived", "mt"), _swap_class(X["prod"][("archived", "mt")],
                                                                        X["ctl"][("conj_massive", "archived")],
                                                                        sel, "A_s_vertex")),
        lambda X: errors_vs_ref(X))))
    caught.append(rejected("+i0 control replaced by the superseded non-holomorphic control", with_data(
        lambda X: X["plus"].__setitem__(("flip", "archived"), _as_plus(X["ctl"][("conj_massive", "archived")],
                                                                       X["plus"][("flip", "archived")])),
        lambda X: check_plus_i0(X, sel))))
    caught.append(rejected("massless-loop sheet conjugated in production (conj_bubble run as production)", with_data(
        lambda X: X["prod"].__setitem__(("archived", "mt"), X["ctl"][("conj_bubble", "archived")]),
        lambda X: errors_vs_ref(X))))
    caught.append(rejected("offsetting errors: +5e-20 on class A and -5e-20 on class B, 1 TeV raw 2Re eps^0 (total unchanged)",
                           with_data(lambda X: _offset(X, sel), lambda X: errors_vs_ref(X))))
    caught.append(rejected("wrong polarization reference (ref_top run labelled as production)", with_data(
        lambda X: X["prod"].__setitem__(("1TeV", "mt"), X["ctl"][("ref_top", "1TeV")]),
        lambda X: (check_runs(X), errors_vs_ref(X)))))
    caught.append(rejected("scales exchanged (mu^2 = 1 labelled mu = m_t)", with_data(
        lambda X: X["prod"].update({("archived", "mt"): X["prod"][("archived", "mu1")],
                                    ("archived", "mu1"): X["prod"][("archived", "mt")]}), lambda X: check_runs(X))))
    caught.append(rejected("raw values labelled exp", with_data(
        lambda X: [g.__setitem__("exp", g["raw"]) for g in X["prod"][("1TeV", "mt")]["graphs"].values()],
        lambda X: check_assembly(X, sel))))
    caught.append(rejected("classes B and C exchanged (labels)", with_data(
        lambda X: _swap_labels(X, "B_g1_vertex", "C_g2_vertex"), lambda X: errors_vs_ref(X))))
    caught.append(rejected("events exchanged", with_data(
        lambda X: X["prod"].update({("archived", "mt"): X["prod"][("1TeV", "mt")]}), lambda X: check_runs(X))))
    caught.append(rejected("closed top truncated at eps^1 in class A (route-B sewing record)", with_data(
        lambda X: _truncate(X, sel), lambda X: errors_vs_ref(X))))
    caught.append(rejected("graph omitted from the 18", with_data(
        lambda X: X["prod"][("archived", "mt")]["graphs"].pop("D0834"), lambda X: check_runs(X))))
    caught.append(rejected("graph duplicated (D0766 counted twice in class A)", with_data(
        lambda X: _duplicate(X, sel), lambda X: errors_vs_ref(X))))
    caught.append(rejected("analytic zero claimed on a non-zero part (A ghost Im eps^-1)",
                           lambda: _bad_tag(D, sel)))
    caught.append(rejected("B/C ghost Im eps^-1 claimed zero per helicity", lambda: require(
        max(abs(cser(h)[-1].imag) for h in D["prod"][("archived", "mt")]["graphs"]["D0182"]["helicity_raw"]) == 0,
        "per-helicity zero")))
    caught.append(rejected("wrong mu law sign", with_data(
        lambda X: X["prod"][("1TeV", "mu1")].__setitem__("mu2", str(1.0 / 30625.000000000059686 ** 2)),
        lambda X: check_mu_law(X))))
    caught.append(rejected("published finite value altered by 1e-9 relative", lambda: _altered_results(published_results)))
    caught.append(rejected("README table edited by hand", lambda: _altered_readme(published_results)))
    caught.append(rejected("private machine path in a release file", lambda: _private_probe()))
    return caught


def component_floor_fails(D, sel):
    """True if a floor relative to |component| (not the pre-cancellation size) leaves an exceedance."""
    U = error_model(D, sel, floor=0.0)
    for (e, m, meas, b, o, ci), u in U.items():
        if o not in ORDERS or u["analytic_zero"]:
            continue
        pub = published(D, sel, e, m, meas, b)[o][ci]
        u["total"] = u["quadrature"] + FLOOR_REL * abs(pub)
    try:
        test_against_reference(D, sel, U)
    except Failure:
        return True
    return False


def _swap_class(prod, ctl, sel, cls):
    out = copy.deepcopy(prod)
    for n in members(sel, cls):
        out["graphs"][n] = copy.deepcopy(ctl["graphs"][n])
    for b in BUCKETS:
        if set(members(sel, cls)) & set(members(sel, b)):
            out["subsets"][b] = copy.deepcopy(ctl["subsets"][b])
    return out


def _as_plus(ctl, plus):
    out = copy.deepcopy(ctl)
    out["plus_i0"] = plus["plus_i0"]
    return out


def _offset(X, sel):
    d = X["prod"][("1TeV", "mt")]
    for b, s in (("A_s_vertex", 1), ("B_g1_vertex", -1)):
        v = d["subsets"][b]["raw"]["complex"]["0"]
        d["subsets"][b]["raw"]["complex"]["0"] = [v[0] + s * 5e-20, v[1]]


def _swap_labels(X, a, b):
    for d in X["prod"].values():
        d["subsets"][a], d["subsets"][b] = d["subsets"][b], d["subsets"][a]


def _truncate(X, sel):
    d = X["prod"][("archived", "mt")]
    for n in members(sel, "A_s_vertex|g"):
        t = d["sewing"]["graphs"][n]["top_trunc_eps1_two_re"]
        for o in ("0", "1"):
            v = d["graphs"][n]["raw"]["complex"][o]
            d["graphs"][n]["raw"]["complex"][o] = [t[o] / 2, v[1]]
    for b in ("A_s_vertex", "all_selected"):
        for o in ("0", "1"):
            tot = sum(complex(*d["graphs"][n]["raw"]["complex"][o]) for n in members(sel, b))
            d["subsets"][b]["raw"]["complex"][o] = [tot.real, tot.imag]


def _duplicate(X, sel):
    d = X["prod"][("archived", "mt")]
    for b in ("A_s_vertex", "all_selected"):
        for mm in MEASURES:
            for o, v in d["subsets"][b][mm]["complex"].items():
                g = d["graphs"]["D0766"][mm]["complex"][o]
                d["subsets"][b][mm]["complex"][o] = [v[0] + g[0], v[1] + g[1]]


def _bad_tag(D, sel):
    global zero_tags
    orig = zero_tags
    try:
        zero_tags = lambda c, l: orig(c, l) | ({(-1, 1)} if (c, l) == ("A_s_vertex", "gh") else set())  # noqa: E731
        check_zero_tags(D, sel)
    finally:
        zero_tags = orig


def _altered_results(res):
    X = copy.deepcopy(res)
    v = X["points"]["archived|mt"]["buckets"]["all_selected"]["raw"]["0"]
    v["two_re"] *= 1 + 1e-9
    compare_tables(X, json.loads((HERE / "results.json").read_text()))


def _altered_readme(res):
    T = res["_tables"]
    text = (HERE / "README.md").read_text()
    row = T["raw"].splitlines()[2]
    require(row in text, "README raw table row")
    readme_apply(text.replace(row, row.replace("e-0", "e-1", 1), 1), T, write=False)


def _private_probe():
    """A gzipped copy of one shipped text with a home-directory path inserted, scanned in a temporary tree."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        text = (HERE / "README.md").read_text() + "\nreplayed from " + "/" + "home/someone/pp_tth\n"
        (d / "probe.md.gz").write_bytes(gzip.compress(text.encode()))
        scan_private(d)


def compare_tables(mine, published_, rel=1e-15):
    def walk(a, b, path):
        if isinstance(a, dict):
            require(isinstance(b, dict) and set(a) == set(b), f"results keys at {path}")
            for k in a:
                walk(a[k], b[k], f"{path}/{k}")
        elif isinstance(a, list):
            require(isinstance(b, list) and len(a) == len(b), f"results list at {path}")
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, f"{path}[{i}]")
        elif isinstance(a, float) and isinstance(b, (int, float)):
            require(abs(a - b) <= rel * max(abs(a), abs(b)), f"results value at {path}")
        else:
            require(a == b, f"results value at {path}")
    walk(mine, published_, "")


# ----------------------------------------------------------------------------------------------------- costs
def costs(D):
    p = pins()["producer"]["run_timings_total_s"]
    prod = {f"{e}|{m}": D["prod"][(e, m)]["timing"] for e, m in CASES}
    lit = sum(v for v in p.values() if v)
    out = {"producer_literal_process_seconds_all_runs": lit,
           "producer_run_seconds": p,
           "production_breakdown_s": prod,
           "note_warm_scale": "mu^2 = 1 production rebuilt the symbolic forms (134-157 s); atoms and assembly alone "
                              "take 32-37 s, and exact transport from mu = m_t is milliseconds (not used for the "
                              "published values, which are the producer's own mu^2 = 1 runs)"}
    rp = HERE / "replay-measured.json"
    if rp.exists():
        r = json.loads(rp.read_text())
        out["replay"] = {"total_wall_s": r["total_wall_s"], "workers": r["workers"],
                         "sum_cpu_s": round(sum(x.get("cpu_s", 0) for x in r["results"]), 1),
                         "jobs": len(r["results"]), "all_math_equal_except_dust": r["all_math_equal_except_dust"],
                         "jobs_bitwise_equal": r["jobs_bitwise_equal"]}
    out["review_cpu_seconds"] = D["review"]["reproducibility_external_provenance_and_costs"]["trustworthy_costs"][
        "independent_reviewer_total_cpu_seconds"]
    return out


# ----------------------------------------------------------------------------------------------------- main
def run(write=False):
    t0 = time.time()
    verify_pins()
    priv = scan_private()
    rec = record()
    sel = selection.select()
    D = load()
    checks, U, cand = run_all(D, sel, rec)
    checks["private_strings"] = priv
    checks["costs"] = costs(D)
    res = build_results(D, sel, U, checks)
    T = readme_tables(res, cand, before_after(D, sel, U))
    readme = (HERE / "README.md").read_text()
    if write:
        res_out = copy.deepcopy(res)
        res_out["checks"]["costs"].pop("verify_seconds", None)
        (HERE / "results.json").write_text(json.dumps(res_out, indent=1, sort_keys=True) + "\n")
        (HERE / "README.md").write_text(readme_apply(readme, T, write=True))
        print("wrote results.json and README tables")
        return
    published_results = json.loads((HERE / "results.json").read_text())
    compare_tables(json.loads(json.dumps(res, sort_keys=True)), published_results)
    readme_apply(readme, T, write=False)
    res["_tables"] = T
    caught = corruptions(D, sel, rec, res)
    print(json.dumps({"status": "all checks passed", "graphs": 18,
                      "components_tested_vs_independent": checks["uncertainty_vs_independent"]["nonzero_components_tested"],
                      "exceedances": 0,
                      "worst_true_error_over_radius": checks["uncertainty_vs_independent"]["worst_ratio_true_error_over_radius"],
                      "candidate_radii": f"{cand['exceed_quoted']}/32 exceed, {cand['exceed_twice_quoted']}/32 exceed twice",
                      "plus_i0_atom_identity": max(checks["plus_i0_closed_top"][e]["atom_identity_max_rel"] for e in EVENTS),
                      "superseded_conj_control_effect_eps0": checks["plus_i0_closed_top"]["archived"][
                          "superseded_control_eps0_rel_error"],
                      "deliberate_corruptions_rejected": len(caught), "seconds": round(time.time() - t0, 1)}, indent=1))


def show_graph(name):
    D = load()
    for e, m in CASES:
        g = D["prod"][(e, m)]["graphs"][name]
        print(f"{name} {g['class']} {g['loop']} {e} {m}:",
              " ".join(f"e{o}:{two(cser(g['raw'])[o])[0]:+.10e}{two(cser(g['raw'])[o])[1]:+.10e}i" for o in ORDERS))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    if a.graph:
        show_graph(a.graph)
    else:
        try:
            run(write=a.write)
        except Failure as exc:
            print("FAILED:", exc)
            sys.exit(1)
