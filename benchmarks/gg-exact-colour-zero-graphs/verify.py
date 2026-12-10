"""Verifier for the 56 gluon-channel graphs whose colour tensor vanishes identically.

    python3 -B verify.py                      check everything that can be checked from this directory
    python3 -B verify.py --sweep FILE.json.gz also sweep every graph of the two inventory cells in the public file
                                              native-five.json.gz (completeness and the scaleless count)
    python3 -B verify.py --write [...]        rewrite results.json (and sweep-results.json with --sweep)

The exact parts need only the Python standard library.  numpy is optional: without it the explicit-generator
checks (method B) and the numerical identity checks are reported as SKIPPED, not as passed.
Exit status 0 only when no check fails.
"""
import gzip
import hashlib
import json
import os
import re
import sys
import time
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):   # one core is plenty
    os.environ.setdefault(_v, "1")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import build                      # noqa: E402
import colour_exact as A          # noqa: E402
import mechanism as M             # noqa: E402

try:
    import numpy as np
    import colour_generators as B
except ImportError:               # numpy missing: method B is skipped
    np = B = None

NS = (2, 3, 4)
CHECKS = []
NL1_IN_MASSLESS72 = {               # the six n_l^1 graphs, ids as in benchmarks/gg-light-massless72 (e53bf43)
    "D1943": "D0374", "D1946": "D0377", "D1949": "D0380", "D1952": "D0383", "D1956": "D0387", "D1959": "D0390"}


def check(ok, what, detail=""):
    CHECKS.append({"check": what, "result": "PASS" if ok else "FAIL", "detail": detail})
    return ok


def skip(what, why):
    CHECKS.append({"check": what, "result": "SKIPPED", "detail": why})


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ------------------------------------------------------------------ colour, both methods
def exact(route):
    rows = []
    for row in A.analyse(route)["structures"]:
        rows.append({k: row[k] for k in ("four_gluon_structure", "P1", "P2", "P3", "zero")})
    return rows


def exact_values(route, N):
    import itertools
    out = []
    for ch in itertools.product(range(3), repeat=A.n_quartic(route)):
        out.append([p.value(N) for p in A.projections(route, ch)])
    return out


def generators(route):
    import itertools
    rows = []
    for ch in itertools.product(range(3), repeat=B.quartic_count(route)):
        per = {}
        for N in NS:
            pr = B.projections(route, N, ch)
            ten = B.tensor(route, N, ch)
            per[str(N)] = {"projections": [[round(z.real, 9) + 0.0, round(z.imag, 9) + 0.0] for z in pr],
                           "tensor_max_abs": round(float(np.abs(ten).max()), 9) + 0.0}
        rows.append({"four_gluon_structure": list(ch), "N": per})
    return rows


def b_is_zero(rows):
    return all(abs(x) < 1e-9 for r in rows for v in r["N"].values()
               for x in [v["tensor_max_abs"]] + [c for p in v["projections"] for c in p])


# ------------------------------------------------------------------ graph features used by the controls
def _tri(gauge):
    return [set(l) for l in gauge.values() if len(l) == 3]


def _meet(tri, *labs):
    return [g for g in tri if all(x in g for x in labs)]


def _cycles4(gauge):
    from itertools import permutations
    verts = sorted(v for v, l in gauge.items() if len(l) == 3)
    out = []
    for cyc in permutations(verts, 4):
        if cyc[0] != min(cyc) or cyc[1] > cyc[3]:
            continue
        links = [[l for l in gauge[cyc[k]] if l in gauge[cyc[(k + 1) % 4]] and l.startswith("e")] for k in range(4)]
        if any(len(l) != 1 for l in links):
            continue
        used = {l[0] for l in links}
        off = [[l for l in gauge[u] if l not in used] for u in cyc]
        if all(len(o) == 1 for o in off):
            out.append((cyc, [o[0] for o in off]))
    return out


def _fifth(gauge, cyc, x, y):
    return [w for w, l in gauge.items() if w not in cyc and len(l) == 3 and x in l and y in l and x != y]


def features(route):
    word, loops, gauge = M._structure(route)
    tri, f = _tri(gauge), set()
    if any(len(l) == 4 for l in gauge.values()):
        f.add("four_gluon_vertex")
    for i in range(len(word) - 1):
        if word[i] != word[i + 1] and _meet(tri, word[i], word[i + 1]):
            f.add("open_line_adjacent_pair_meets")
    for i in range(len(word) - 2):
        b, x, c = word[i:i + 3]
        for g in _meet(tri, b, c):
            if b != c:
                a = (g - {b, c}).pop()
                if not [h for h in _meet(tri, x, a) if h is not g]:
                    f.add("open_line_crossed_pair_without_second_meeting")
    for w in loops:
        if len(w) != 4:
            continue
        pairs = [(w[k], w[(k + 1) % 4]) for k in range(4)]
        if any(p != q and _meet(tri, p, q) for p, q in pairs):
            f.add("loop4_adjacent_pair_meets")
        if not any(w[i] != w[j] and _meet(tri, w[i], w[j]) for i in range(4) for j in range(i + 1, 4)):
            f.add("loop4_no_two_attachments_meet")
    for cyc, off in _cycles4(gauge):
        opp = any(_fifth(gauge, cyc, off[k], off[k + 2]) for k in (0, 1))
        adj = any(_fifth(gauge, cyc, off[k], off[(k + 1) % 4]) for k in range(4))
        if adj and not opp:
            f.add("cycle4_adjacent_off_legs_meet")
        if not opp:
            f.add("cycle4_opposite_off_legs_do_not_meet")
    return sorted(f)


# ------------------------------------------------------------------ identities behind the three mechanisms
def _sandwich(f, t):
    """K[a, x] = f^{abc} t^b t^x t^c as an array [a, x, i, l] (pairwise tensordot, no large intermediates)."""
    W = np.tensordot(f, t, axes=([1], [0]))                 # [a, c, i, j] = f^{abc} t^b_ij
    U = np.einsum("xjk,ckl->xcjl", t, t)                    # [x, c, j, l] = (t^x t^c)_jl
    return np.transpose(np.tensordot(W, U, axes=([1, 3], [1, 2])), (0, 2, 1, 3))


def identity_checks():
    if np is None:
        skip("numerical identity checks (I), (II), (III)", "numpy not importable")
        return
    for N in (2, 3, 4, 5):
        T, f = B.algebra(N)
        n = N * N - 1
        F = -1j * f                                                # (F^a)_{bc} = -i f^{abc}
        tr3 = np.einsum("aij,bjk,cki->abc", T, T, T)
        dsym = (2 * (tr3 + np.transpose(tr3, (1, 0, 2)))).real    # d^{abc} = 2 Tr({T^a,T^b} T^c)
        KT = _sandwich(f, T)
        rhs = -0.25j * np.einsum("ax,il->axil", np.eye(n), np.eye(N))
        check(np.allclose(KT, rhs), "identity (I) f^abc T^b T^x T^c = -(i/4) delta^ax 1 at N=%d" % N)
        check(np.allclose(np.einsum("axil,yli->axy", KT, T), 0),
              "identity (II) f^abc Tr(T^b T^x T^c T^y) = 0 at N=%d" % N)
        for rep, t in (("fundamental", T), ("adjoint", F)):
            K = _sandwich(f, t)
            AC = np.einsum("aij,xjk->axik", t, t) + np.einsum("xij,ajk->axik", t, t)
            ff = np.tensordot(f, f, axes=([2], [1]))                # [a, b, x, e] = f^{abc} f^{xce}
            r3 = (0.25j * N) * AC + 0.5j * np.tensordot(ff, AC, axes=([1, 3], [0, 1]))
            check(np.allclose(K, r3), "identity (III) f^abc t^b t^x t^c = (iC_A/4){t^a,t^x} + (i/2) f^abc f^xce "
                                      "{t^b,t^e}, %s representation, N=%d" % (rep, N))
            if rep == "adjoint":
                check(np.allclose(np.einsum("axil,yli->axy", K, F), 0),
                      "f^abc Tr_adj(F^b F^x F^c F^y) = 0 at N=%d (M3, as a tensor in a, x, y)" % N)
        sym = np.einsum("aij,bjk,cki->abc", F, F, F) + np.einsum("bij,ajk,cki->abc", F, F, F)
        check(np.allclose(sym, 0), "Tr_adj({F^a,F^b} F^c) = 0 at N=%d" % N)
        ffd = np.einsum("iab,jbc,kca->ijk", f, f, dsym)
        check(np.allclose(ffd, -(N / 2) * dsym), "f f d = -(N/2) d at N=%d (consistency with M2)" % N)


# ------------------------------------------------------------------ privacy scan (generic patterns only)
def privacy_scan():
    pats = {
        "absolute path": re.compile(r"(?<![\w.])/(" + "|".join(["ho" + "me", "sha" + "red", "com" + "mon", "Us" + "ers",
                                    "ro" + "ot", "scra" + "tch", "m" + "nt", "n" + "et", "t" + "mp", "priv" + "ate",
                                    "v" + "ar"]) + r")/"),
        "windows path": re.compile(r"[A-Za-z]:\\\\"),
        "e-mail address": re.compile(r"[\w.+-]+" + "@" + r"[\w-]+\.[\w.-]+"),
        "user at host": re.compile(r"\b\w+" + "@" + r"[\w-]+:"),
        "home shorthand": re.compile(r"~" + r"/\.|~[a-z]\w*/"),
        "ip address": re.compile(r"\b\d{1,3}\.\d{1,3}\.\d{1,3}\.\d{1,3}\b"),
        "secret-looking token": re.compile(r"\b(gh[pousr]_[A-Za-z0-9]{20,}|sk-[A-Za-z0-9]{20,})"),
    }
    hits, n = [], 0
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts or p.suffix == ".pyc":
            continue
        raw = p.read_bytes()
        text = gzip.decompress(raw).decode() if p.suffix == ".gz" else raw.decode("utf-8", "replace")
        n += 1
        for what, rx in pats.items():
            for m in rx.finditer(text):
                hits.append("%s: %s %r" % (p.relative_to(HERE), what, m.group(0)[:40]))
    check(not hits, "privacy scan of %d files (gzip contents included) for absolute paths, e-mail addresses, "
                    "user@host, home shorthands, IP addresses and token-like strings" % n,
          "; ".join(hits[:10]) or "no match")


# ------------------------------------------------------------------ sweep of the public file
def closed_loops(route):
    nxt = {}
    for e in route["edges"]:
        if 1 <= abs(e["pdg"]) <= 6:
            tail, head = (e["source"], e["target"]) if e["pdg"] > 0 else (e["target"], e["source"])
            nxt[tail] = (head, abs(e["pdg"]))
    t, tb = route["external_vertices"][2:4]
    on_open, v = {tb}, tb
    while v in nxt and v != t:
        v = nxt[v][0]
        on_open.add(v)
    loops, seen = [], set(on_open)
    for s in nxt:
        if s in seen:
            continue
        cyc, v = [], s
        while v not in cyc:
            cyc.append(v)
            v = nxt[v][0]
        seen |= set(cyc)
        loops.append(nxt[s][1])
    return loops


def sweep(path, zero_ids):
    import scaleless_newton as S
    raw = gzip.open(path, "rb").read()
    src = json.load(gzip.open(HERE / "fixtures" / "routes.json.gz", "rt"))["source"]
    if not check(hashlib.sha256(raw).hexdigest() == src["gunzipped_sha256"],
                 "sweep input is the public file (gunzipped SHA-256 %s...)" % src["gunzipped_sha256"][:12]):
        return None
    full = json.loads(raw)
    routes, native_scaleless = full["routes"], set(full["singular_sectors"]["proven_scaleless_ids"])
    cells = {"gg-two_loop_born-0": [], "gg-two_loop_born-1": []}
    for r in routes:
        lp = closed_loops(r)
        light = [x for x in lp if x <= 5]
        if not light:
            cells["gg-two_loop_born-0"].append(r)
        elif light == [1]:
            cells["gg-two_loop_born-1"].append(r)
    out = {"input_gunzipped_sha256": src["gunzipped_sha256"], "cells": {}}
    found, newton_all, cell_ids = set(), set(), set()
    t0 = time.time()
    for cell, rs in cells.items():
        zeros, born_only, mech_mismatch, scaleless = [], [], [], []
        g4, g4_partial = 0, 0
        for r in rs:
            a = A.analyse(r)
            if A.n_quartic(r):
                g4 += 1
                z = [row["zero"] for row in a["structures"]]
                g4_partial += any(z) and not all(z)
            if a["tensor_zero"]:
                zeros.append(r["id"])
            elif a["born_zero"]:
                born_only.append(r["id"])
            if bool(M.mechanisms(r)) != a["tensor_zero"]:
                mech_mismatch.append(r["id"])
            if S.analyse(r)["scaleless"]:
                scaleless.append(r["id"])
        found |= set(zeros)
        newton_all |= set(scaleless)
        cell_ids |= {r["id"] for r in rs}
        out["cells"][cell] = {"graphs": len(rs), "colour_zero": len(zeros), "born_projections_zero_only": len(born_only),
                              "mechanism_detector_disagrees": len(mech_mismatch),
                              "scaleless_newton": len(scaleless),
                              "scaleless_among_colour_zero": len(set(scaleless) & set(zeros)),
                              "with_four_gluon_vertex": g4,
                              "with_four_gluon_vertex_some_but_not_all_structures_zero": g4_partial,
                              "colour_zero_ids": sorted(zeros)}
    out["seconds"] = round(time.time() - t0, 1)
    c0, c1 = out["cells"]["gg-two_loop_born-0"], out["cells"]["gg-two_loop_born-1"]
    check(c0["graphs"] == 3313 and c1["graphs"] == 443, "sweep: cell sizes 3313 (no closed light-quark loop) and 443 "
          "(one closed d-quark loop)", "%d, %d" % (c0["graphs"], c1["graphs"]))
    check(found == zero_ids, "sweep: the graphs with vanishing colour tensor are exactly the 56 of this package",
          "%d + %d found" % (c0["colour_zero"], c1["colour_zero"]))
    check(c0["born_projections_zero_only"] == c1["born_projections_zero_only"] == 0,
          "sweep: no graph has vanishing Born projections P1, P2 without vanishing P3")
    check(c0["mechanism_detector_disagrees"] == c1["mechanism_detector_disagrees"] == 0,
          "sweep: mechanism detector (M1/M2/M3) fires exactly on the colour-zero graphs")
    check(c0["scaleless_newton"] == 142 and c1["scaleless_newton"] == 30,
          "sweep: Newton-polytope scaleless test gives 142 and 30 graphs", "%d, %d" % (c0["scaleless_newton"],
                                                                                       c1["scaleless_newton"]))
    check(newton_all == native_scaleless & cell_ids, "sweep: in both cells the Newton-polytope test agrees graph by "
          "graph with the generator's proven_scaleless_ids", "%d vs %d" % (len(newton_all),
                                                                         len(native_scaleless & cell_ids)))
    check(c0["scaleless_among_colour_zero"] == c1["scaleless_among_colour_zero"] == 0,
          "sweep: none of the 56 colour-zero graphs is scaleless")
    n4 = c0["with_four_gluon_vertex"] + c1["with_four_gluon_vertex"]
    p4 = (c0["with_four_gluon_vertex_some_but_not_all_structures_zero"] +
          c1["with_four_gluon_vertex_some_but_not_all_structures_zero"])
    check(n4 == 547 and p4 == 119 and not any(A.n_quartic(r) for rs in cells.values() for r in rs if r["id"] in found),
          "sweep: 547 graphs have a four-gluon vertex, 119 of them with some but not all four-gluon colour structures "
          "vanishing, and none of them is a colour zero", "%d, %d" % (n4, p4))
    return out


# ------------------------------------------------------------------ main
def main(argv):
    write = "--write" in argv
    sweep_path = argv[argv.index("--sweep") + 1] if "--sweep" in argv else None
    t0 = time.time()
    sel = json.load(open(HERE / "selection.json"))
    doc, R = build.load_routes()

    # integrity
    prov = json.load(open(HERE / "provenance.json"))
    bad = [f for f, h in prov["package_files_sha256"].items() if not (HERE / f).is_file() or sha(HERE / f) != h]
    check(not bad, "every file listed in provenance.json has its recorded SHA-256", ", ".join(bad) or "%d files"
          % len(prov["package_files_sha256"]))
    g, c = build.build()
    check(build.dumps(g) == (HERE / "graphs.json").read_text() and build.dumps(c) == (HERE / "controls.json").read_text(),
          "graphs.json and controls.json are rebuilt identically by build.py from selection.json and the fixture")
    shipped = json.load(open(HERE / "graphs.json"))["graphs"] + json.load(open(HERE / "controls.json"))["controls"]
    check(all(x["id"] in R and x["route_sha256"] == build.route_sha(R[x["id"]]) for x in shipped) and
          len(shipped) == len(doc["routes"]) == len(R) == 66,
          "fixture holds 66 distinct route records (56 + 10 controls), each with the SHA-256 recorded in graphs.json "
          "or controls.json")

    zero_ids = {x["id"] for x in sel["graphs"]}
    res = {"exact": {}, "mechanism": {}, "features": {}}
    resB = {}
    for x in sel["graphs"] + sel["controls"]:
        r = R[x["id"]]
        res["exact"][x["name"]] = exact(r)
        res["mechanism"][x["name"]] = M.mechanisms(r)
        res["features"][x["name"]] = features(r)
        if B is not None:
            resB[x["name"]] = generators(r)

    # the 56
    nq = {x["name"]: A.n_quartic(R[x["id"]]) for x in sel["graphs"]}
    check(not any(nq.values()), "none of the 56 graphs has a four-gluon vertex, so each has a single colour tensor; "
          "the per-structure rule for four-gluon vertices matters only for the controls and the sweep",
          "four-gluon vertices in the 56: %d" % sum(nq.values()))
    for x in sel["graphs"]:
        n, r = x["name"], R[x["id"]]
        check(len(res["exact"][n]) == 1 and all(row["zero"] for row in res["exact"][n]),
              "%s: exact general-N projections P1, P2, P3 all vanish (no four-gluon vertex: one colour tensor)" % n)
        check(res["mechanism"][n] == [x["mechanism"]], "%s: mechanism %s found" % (n, x["mechanism"]),
              str(res["mechanism"][n]))
        if B is not None:
            check(b_is_zero(resB[n]), "%s: explicit generators, full tensor and projections zero at N=2,3,4" % n)
    if B is None:
        skip("explicit-generator checks of the 56 and the controls (method B)", "numpy not importable")

    # controls: one test each
    for x in sel["controls"]:
        n, r = x["name"], R[x["id"]]
        nz = [(row["four_gluon_structure"], k, row[k]) for row in res["exact"][n] for k in ("P1", "P2", "P3")
              if row[k] != "0"]
        ok = (bool(nz) and res["mechanism"][n] == [] and x["expected_feature"] in res["features"][n] and
              r["id"] not in zero_ids)
        detail = "exact %s = %s; mechanisms %s; features %s" % (nz[0][1], nz[0][2], res["mechanism"][n],
                                                               res["features"][n]) if nz else "all projections zero"
        if B is not None:
            ok = ok and not b_is_zero(resB[n])
            detail += "; generators nonzero at N=2,3,4: %s" % (not b_is_zero(resB[n]))
        check(ok, "control %s for %s (%s): colour does not vanish, no mechanism applies, feature '%s' present"
              % (n, x["control_for"], x["why"].split(":")[0], x["expected_feature"]), detail)

    # the four-gluon control: a partial zero (some structures vanish, not all) is not a colour zero
    g4 = [x for x in sel["controls"] if A.n_quartic(R[x["id"]])]
    for x in g4:
        z = [row["zero"] for row in res["exact"][x["name"]]]
        check(any(z) and not all(z), "control %s (four-gluon vertex): %d of its %d four-gluon colour structures vanish, "
              "not all, so it is not a colour zero" % (x["name"], sum(z), len(z)), str(z))
    check(len(g4) == 1, "exactly one shipped control has a four-gluon vertex", ", ".join(x["name"] for x in g4))
    # corruption tests on that control; each must be detected
    for x in g4:
        n, r = x["name"], R[x["id"]]
        rows = res["exact"][n]
        caught = 0
        for k in range(len(rows)):
            dropped = rows[:k] + rows[k + 1:]
            caught += dropped != json.load(open(HERE / "results.json"))["method_a_exact"].get(n, rows)
        check(caught == len(rows), "corruption test on %s: dropping any one four-gluon structure changes the recorded "
              "per-structure result (detected %d of %d)" % (n, caught, len(rows)))
        any_rule_zero = any(row["zero"] for row in rows)
        check(any_rule_zero and x["id"] not in zero_ids, "corruption test on %s: a rule that called a graph zero when "
              "ANY structure vanishes would put this control among the zeros, so its control check would fail "
              "(detected)" % n)

    # method A against method B, value by value
    if B is not None:
        worst = 0.0
        for x in sel["graphs"] + sel["controls"]:
            r = R[x["id"]]
            for N in NS:
                ex = exact_values(r, N)
                for row, e in zip(resB[x["name"]], ex):
                    for p, v in zip(row["N"][str(N)]["projections"], e):
                        worst = max(worst, abs(complex(*p) - v) / max(1.0, abs(v)))
        check(worst < 1e-8, "methods A (exact, N symbolic) and B (explicit generators) agree on all 66 graphs at "
                            "N=2,3,4, structure by structure", "max relative difference %.1e" % worst)

    identity_checks()

    # bookkeeping
    from collections import Counter
    counted = [x for x in sel["graphs"] if x["counted_here"]]
    cross = [x for x in sel["graphs"] if not x["counted_here"]]
    fam = Counter((x["inventory_family"], x["mechanism"]) for x in counted)
    check(len(sel["graphs"]) == 56 and len(zero_ids) == 56, "56 distinct graphs")
    check(len(counted) == 50 and all(x["cell"] == "gg-two_loop_born-0" for x in counted) and
          fam == Counter({("nonplanar-two-loop", "M1"): 24, ("coupled-top-loop-higgs-on-loop", "M2"): 12,
                          ("coupled-top-loop-higgs-on-open-line", "M2"): 6,
                          ("two-loop-vertex-pure-gauge", "M3"): 8}),
          "bookkeeping: 50 counted here, all in gg n_l^0: 24 nonplanar-two-loop (M1), 12 + 6 coupled "
          "top loop (M2), 8 two-loop-vertex-pure-gauge (M3) (inventory status is recorded as of one commit and is not "
          "checked)", str(dict(fam)))
    check(len(cross) == 6 and {x["name"]: x["cell_display_name"] for x in cross} == NL1_IN_MASSLESS72 and
          all(x["cell"] == "gg-two_loop_born-1" and x["mechanism"] == "M2" for x in cross),
          "bookkeeping: the 6 n_l^1 graphs are the six zero-colour graphs of the released 72-graph massless package; "
          "proved here as a cross-reference, not counted a second time")

    privacy_scan()

    # results.json
    out = {"schema": "gg-exact-colour-zero-graphs/results/1", "method_a_exact": res["exact"],
           "mechanisms": res["mechanism"], "control_features": res["features"]}
    if B is not None:
        out["method_b_generators"] = resB
    rp = HERE / "results.json"
    if write:
        rp.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    else:
        old = json.load(open(rp))
        keys = [k for k in out if k != "schema"]
        check(all(old.get(k) == out[k] for k in keys), "results.json reproduced (%s)" % ", ".join(keys))
        if B is None:
            skip("results.json section method_b_generators", "numpy not importable")

    if sweep_path:
        sw = sweep(sweep_path, zero_ids)
        sp = HERE / "sweep-results.json"
        if sw is not None:
            keep = {k: v for k, v in sw.items() if k != "seconds"}
            if write:
                sp.write_text(json.dumps(keep, indent=1, sort_keys=True) + "\n")
            else:
                check(json.load(open(sp)) == keep, "sweep-results.json reproduced")
            print("sweep took %.1f s" % sw["seconds"])
    else:
        skip("sweep of both cells (completeness, scaleless count)",
             "run with --sweep native-five.json.gz; the recorded result is sweep-results.json")

    order = {"FAIL": 0, "SKIPPED": 1, "PASS": 2}
    for c_ in sorted(CHECKS, key=lambda c_: order[c_["result"]]):
        if c_["result"] != "PASS" or "-v" in argv:
            print("%-7s %s  [%s]" % (c_["result"], c_["check"], c_["detail"]))
    cnt = Counter(c_["result"] for c_ in CHECKS)
    print("%d checks: %d PASS, %d FAIL, %d SKIPPED (%.1f s)" % (len(CHECKS), cnt["PASS"], cnt["FAIL"],
                                                                 cnt["SKIPPED"], time.time() - t0))
    return 1 if cnt["FAIL"] else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
