#!/usr/bin/env python3
"""Standard-library verifier of the Class-A open-top self-energy release (8 closed-Higgs gg -> t tbar H routes).

python -B verify.py            recompute everything from the fixtures and the pinned public inputs, compare with
                               results.json, run the targeted corruptions, exit 0 only if every check passes
python -B verify.py --write    (maintainer) regenerate results.json from the same computation
python -B verify.py --no-corruptions   skip the corruption suite

Nothing here imports the producer engine, mpmath or numpy.  See README.md for the observable, conventions, scope and
the error model.
"""
import argparse
import copy
import csv
import gzip
import hashlib
import json
import math
import sys
import time
from decimal import Decimal as Dm
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(HERE))
import census_classA as CA  # noqa: E402
import colour_exact as CE  # noqa: E402
import numerics as N  # noqa: E402
from numerics import Cx, dec, smul, sadd, fmt  # noqa: E402

CF = Fr(4, 3)
EVENTS = ("archived", "authors1TeV", "sqrt750")
RELEASED_EVENTS = ("archived", "authors1TeV")
ORDERS = (-2, -1, 0, 1)
CLASS_A = {"D5249": "92ec9774615149726e9df9d971c02c09", "D5272": "f00f0b2d999f0bd84e45baa779a9909f",
           "D5296": "d1dfdce73081112ed9975c9f29b12409", "D5308": "1a7401ee9fd61cdc21989011620a3f7f",
           "D5411": "af4ef812e50f21e4a4926db643780787", "D5425": "8b75293fe241ab3681df436256551b95",
           "D5532": "f3fc20e0e2545a4c342f96dd67e46477", "D5543": "4faf6939245156acf0b8b9cff036bbe3"}
# public inputs (git 2268296), raw-byte sha256
PUBLIC = {
    "gg-single-heavy-closed-higgs-vp/selection.py": "72e4ff4c9a3c36befd536a947823865b77ee099ffcb48e657d9ce5fb80a079f2",
    "gg-factorized-top-current/fixtures/native-five.json.gz": "3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c",
    "gg-single-heavy-open-current/fixtures/membership.json.gz": "89457fc842a5fcb6d2e08674fa624da9e109318631f99297d8f464d4cfa98dce",
    "gg-single-heavy-gluon-ghost/results.json": "258b91985e2cac4c0feec20e98d7858125b8fed0ecf3fe390745061e8007f74e",
    "gg-single-heavy-gluon-ghost/fixtures/points.json": "9ded8d36767d7d58fc5eca40a967aab0a79d081b2591543993d42d139a973fa2",
    "oracle/two_loop_gg/closed_higgs_classes.csv": "85c2ea0c926f7cec5d7e958d6314bae0329b6317d99e9439d4a82e94f12218f3",
}
CENSUS_RAW_SHA256 = "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994"
BLIND_SHA256 = "cf44befed566ad574f97bd43ac3b99e2e07a4a1c7a8c26c4959ea71c81d0974f"
REVIEW_SHA256 = "c8448c0531b4eb68d215024e76be484e8b099813ad9da6bba6c739b65360dc40"
EPS64 = Dm(2) ** -53


def sha(b):
    return hashlib.sha256(b).hexdigest()


class Report:
    def __init__(self):
        self.checks = {}
        self.fail = []

    def req(self, name, ok, detail=None):
        self.checks[name] = {"ok": bool(ok), **({"detail": detail} if detail is not None else {})}
        if not ok:
            self.fail.append(name)


def rel(a, b):
    a, b = abs(a), abs(b)
    return a / b if b else (Dm(0) if a == 0 else Dm("Infinity"))


def fnum(x, digits=4):
    if isinstance(x, Dm):
        if x.is_infinite():
            return "inf"
        return fmt(x, digits)
    return x


# ---------------------------------------------------------------- loading
def load_inputs():
    pins = json.loads((HERE / "fixtures/pins.json").read_text())
    runs_raw = gzip.decompress((HERE / "fixtures/runs.json.gz").read_bytes())
    orig_raw = gzip.decompress((HERE / "fixtures/original-producer.json.gz").read_bytes())
    review = {}
    for name in pins["review"]:
        review[name] = gzip.decompress((HERE / "fixtures/review" / (name + ".gz")).read_bytes())
    public = {k: (BENCH / k).read_bytes() for k in PUBLIC}
    return {"pins": pins, "runs_raw": runs_raw, "runs": json.loads(runs_raw)["runs"], "orig_raw": orig_raw,
            "orig": json.loads(orig_raw), "review_raw": review,
            "review": {k: json.loads(v) for k, v in review.items()}, "public_raw": public}


# ---------------------------------------------------------------- kinematics
def points(public_raw):
    txt = public_raw["gg-single-heavy-gluon-ghost/fixtures/points.json"].decode()
    flt = json.loads(txt)
    out = {}
    for name in EVENTS:
        p = flt[name]
        fm = [[Fr(c) for c in v] for v in p["momenta_GeV"]]  # IEEE-754 values, exactly
        mt = Fr(p["mt"])
        p5c = [fm[0][k] + fm[1][k] - fm[2][k] - fm[3][k] for k in range(4)]
        out[name] = {"fm": fm, "mt": mt, "p5_closure": p5c, "p5_json_residual": [p5c[k] - fm[4][k] for k in range(4)]}
    return out


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


# ---------------------------------------------------------------- colour
def parent_factors(fs, se_vertices_labels):
    """Remove T^d_{o k} T^d_{k i} of the self-energy (gluon label d) and join the open top line: delta_{o i}."""
    g = se_vertices_labels
    Ts = [f for f in fs if f[0] == "T" and f[1][0] == g]
    assert len(Ts) == 2
    (_, (_, o1, k1)), (_, (_, o2, k2)) = Ts
    if k1 == o2:
        new = ("d", (o1, k2))
    else:
        assert k2 == o1
        new = ("d", (o2, k1))
    return [f for f in fs if f not in Ts] + [new]


def se_gluon_label(route, detail_vertices):
    for e in route["edges"]:
        if e["pdg"] == 21 and {e["source"], e["target"]} == set(detail_vertices):
            return f"c{e['edge']}"
    raise ValueError("self-energy gluon")


# ---------------------------------------------------------------- core pipeline
class Ctx:
    """Everything the checks depend on; corruptions mutate a deep copy."""

    def __init__(self, inp, sel):
        self.inp = inp
        self.sel = sel
        self.runs = inp["runs"]
        self.switch = {}


SE_CACHE = {}
CCACHE = {}


def se_coeffs(p2, m2, mu2):
    key = (str(p2), str(m2), str(mu2))
    if key not in SE_CACHE:
        a, b, err = N.se_series(p2, m2, mu2, False)
        SE_CACHE[key] = (a, b, err)
    return SE_CACHE[key]


def series_cx(d, lo=-4, hi=3):
    return {int(k): Cx.of(v) for k, v in d.items() if lo <= int(k) <= hi}


def compute(ctx, rep):
    sw = ctx.switch
    inp = ctx.inp
    out = {"events": {}}
    pins = inp["pins"]
    # ---- 0. pins of public inputs and review evidence
    for k, want in PUBLIC.items():
        got = sha(inp["public_raw"][k])
        rep.req(f"pin:{k}", got == want, got[:16])
    raw = gzip.decompress(inp["public_raw"]["gg-factorized-top-current/fixtures/native-five.json.gz"])
    rep.req("pin:census_raw_sha256", sha(raw) == CENSUS_RAW_SHA256)
    rep.req("pin:runs_fixture", sha(inp["runs_raw"]) == pins["runs_json_sha256"])
    rep.req("pin:original_fixture", sha(inp["orig_raw"]) == pins["original_json_sha256"])
    for name, meta in pins["review"].items():
        rep.req(f"pin:review:{name}", sha(inp["review_raw"][name]) == meta["sha256"])
    rep.req("pin:review_milestone", pins["review"]["independent-review.json"]["sha256"] == REVIEW_SHA256)
    rep.req("pin:blind_predictions", pins["review"]["audit_03_blinded_predictions.json"]["sha256"] == BLIND_SHA256)
    # ---- 1. census
    sel = ctx.sel
    A = {a["name"]: a for a in sel["classA"]}
    rep.req("census:partition_8_28_32_8_8_8", sel["partition_counts"] == {
        "A_open_top_self_energy_internal": 8, "B_abelian_top_vertex_triangle": 28, "C_nonabelian_top_vertex_triangle": 32,
        "D_box_1t3g": 8, "D_box_2t2g": 8, "D_box_3t1g": 8}, sel["partition_counts"])
    rep.req("census:classA_ids", {k: v["id"] for k, v in A.items()} == CLASS_A)
    S = {k: set(v) for k, v in sel["sets"].items()}
    ids8 = set(CLASS_A.values())
    other84 = S["second_loop_open_top_92"] - ids8
    disj = {k: len(ids8 & S[k]) for k in ("vp52", "gauge_ghost_triangles_18", "four_gluon_contacts_18", "released_33",
                                          "released_28", "released_61", "nonfactorised_778")}
    disj["other_84"] = len(ids8 & other84)
    rep.req("census:disjoint", all(v == 0 for v in disj.values()), disj)
    rep.req("census:61_eq_33_plus_28", S["released_61"] == S["released_33"] | S["released_28"] and not S["released_33"] & S["released_28"]
            and len(S["released_33"]) == 33 and len(S["released_28"]) == 28 and S["released_61"] == S["open_H_61_census"])
    rep.req("census:inside_92_and_180", ids8 <= S["second_loop_open_top_92"] <= S["closed_H_180"] and len(S["closed_H_180"]) == 180
            and len(S["nonfactorised_778"]) == 778 and len(S["vp52"]) == 52)
    pairs = {}
    for a in A.values():
        pairs.setdefault((tuple(a["dressed_momentum_p1p2p3p4"]), a["closed_beam"]), []).append(a["name"])
    rep.req("census:4_orientation_pairs", len(pairs) == 4 and all(len(v) == 2 for v in pairs.values()))
    rep.req("census:weights", all(a["weight"] == "InternalFermionLoopSign(-1)*ExternalFermionOrderingSign(1)/AutG(1)" for a in A.values()))
    out["census"] = {"ledger": sel["ledger"], "partition_counts": sel["partition_counts"], "overlaps_of_the_8": disj,
                     "released_61_is_33_plus_28": True, "orientation_pairs": {f"{q}|closed_{b}": v for (q, b), v in pairs.items()},
                     "classA": [{k: a[k] for k in ("name", "id", "weight", "closed_top_externals", "closed_beam", "open_beam", "beam_at",
                                                   "dressed_momentum_p1p2p3p4")} for a in sel["classA"]]}
    # ---- 2. exact colour
    Gx = CE.gram()
    G = [[N.gauss_rat(g) for g in row] for row in Gx]
    rep.req("colour:gram", [[g[0] for g in row] for row in Gx] == [[Fr(16, 3), Fr(-2, 3), 4], [Fr(-2, 3), Fr(16, 3), 4], [4, 4, 24]])
    col = {}
    for nm, a in A.items():
        cfull, res = CE.coordinates(a["colour_factors"])
        _, det = CA.classify92(a["route"])
        gl = se_gluon_label(a["route"], det["self_energy_vertices"])
        cpar, res2 = CE.coordinates(parent_factors(a["colour_factors"], gl))
        rep.req(f"colour:{nm}:in_basis", res == (0, 0) and res2 == (0, 0))
        rep.req(f"colour:{nm}:CF_times_parent", all(cfull[x] == (cpar[x][0] * CF, cpar[x][1] * CF) for x in range(3)))
        col[nm] = {"full": cfull, "parent": cpar}
    if sw.get("colour") == "lstsq":
        r0 = ctx.runs["archived-mt-exact-closure-n72"]["graphs"]
        col = {nm: {w: [(Fr(z[0]), Fr(z[1])) for z in r0[nm][f"colour_{w}_lstsq"]] for w in ("full", "parent")} for nm in col}
    if sw.get("gram") == "b64":
        G = [[Cx.of(z) for z in row] for row in ctx.runs["archived-mt-exact-closure-n72"]["gram_b64"]]
    out["colour"] = {"gram": [[str(g[0]) for g in row] for row in Gx],
                     "coordinates_full": {nm: [str(z[0]) if not z[1] else f"{z[0]}+{z[1]}i" for z in c["full"]] for nm, c in col.items()},
                     "full_over_parent": "4/3 = C_F exactly for all 8"}
    # binary64 colour diagnostics (the original producer path)
    r0 = ctx.runs["archived-mt-exact-closure-n72"]
    dc_max = Dm(0)
    for nm in col:
        for x in range(3):
            z = r0["graphs"][nm]["colour_full_lstsq"][x]
            dc_max = max(dc_max, abs(dec(Fr(z[0])) - dec(col[nm]["full"][x][0])), abs(dec(Fr(z[1])) - dec(col[nm]["full"][x][1])))
    dG_max = max(abs(dec(Fr(r0["gram_b64"][x][y][0])) - dec(Gx[x][y][0])) for x in range(3) for y in range(3))
    out["colour"]["binary64_lstsq_max_coordinate_error"] = fnum(dc_max)
    out["colour"]["binary64_gram_max_error"] = fnum(dG_max)
    # ---- 3. MadLoop oracle rows
    ml = {}
    for r in csv.DictReader(inp["public_raw"]["oracle/two_loop_gg/closed_higgs_classes.csv"].decode().splitlines()):
        ml[(r["point"], r["class"], r["helicity"])] = r
    pts = points(inp["public_raw"])
    pre1 = Dm(1) / (16 * N.PI ** 2)
    pre2 = Cx(0, Dm(1) / (16 * N.PI ** 2) ** 2)
    if sw.get("drop_16pi2"):
        pre2 = pre2 * (16 * N.PI ** 2)
    e2g = N.exp_series(2 * N.EULER, 6)
    for E in EVENTS:
        ev = {}
        R = ctx.runs[f"{E}-mt-exact-closure-n72"]
        P = pts[E]
        m = dec(P["mt"])
        m2 = m * m
        rep.req(f"{E}:run_convention", R["p5"] == "closure" and R["mom"] == "b64" and R["colour"] == "exact" and R["n"] == 72
                and all(Fr(x) == 0 for x in R["p5_residual"]) and Fr(R["mt"]) == P["mt"])
        inv_ok = True
        fm = P["fm"]
        Pv = [fm[2][k] + fm[3][k] for k in range(4)]
        for k, v in (("s", 2 * mdot(fm[0], fm[1])), ("K", mdot(Pv, Pv)), ("p1P", mdot(fm[0], Pv)), ("p2P", mdot(fm[1], Pv))):
            inv_ok &= Fr(R["invariants"][k]) == v
        rep.req(f"{E}:invariants_exact_from_public_momenta", inv_ok)
        hl = R["helicities"]
        born = [[Cx.of(z) for z in b] for b in R["born"]]
        if sw.get("born_perturb") and E == "archived":
            born[3][0] = born[3][0] * (1 + Dm("1e-12"))
        # Born vs MadLoop per helicity
        mlp = {"archived": "archived", "authors1TeV": "authors", "sqrt750": "sqrt750"}[E]
        worst = Dm(0)
        bsum = Cx()
        for ih, h in enumerate(hl):
            bb = sum((born[ih][x].conj() * G[x][y] * born[ih][y] for x in range(3) for y in range(3)), Cx())
            bsum = bsum + bb
            worst = max(worst, rel(bb.re - dec(ml[(mlp, "Box", h)]["born"]), dec(ml[(mlp, "Box", h)]["born"])))
        worst = max(worst, rel(bsum.re - dec(ml[(mlp, "Box", "sum")]["born"]), dec(ml[(mlp, "Box", "sum")]["born"])))
        rep.req(f"{E}:born_vs_madloop", worst < Dm("1e-13"), fnum(worst))
        ev["born_vs_madloop_max_rel"] = fnum(worst)
        ev["born_sum_GeV-2"] = fmt(bsum.re, 20)
        # ---- graphs
        names = sorted(A)
        if sw.get("drop_graph"):
            names = [n for n in names if n != "D5543"]
        Tg, Wg, Pg, Ug = {}, {}, {}, {}
        se_info = {}
        kap_all = {}
        uv_worst, ident_worst = Dm(0), Dm(0)
        for nm in names:
            a = A[nm]
            g = R["graphs"][nm]
            q = a["dressed_momentum_p1p2p3p4"]
            pv = [sum(q[i] * fm[i][k] for i in range(4)) for k in range(4)]
            p2f = mdot(pv, pv)
            p2 = dec(p2f)
            if sw.get("p2_perturb") and nm == "D5249":
                p2 = p2 * (1 + Dm("1e-20"))
            rep.req(f"{E}:{nm}:dressed_p2", rel(p2 - dec(g["dressed_p2"]), p2) < Dm("1e-28") and p2 < m2)
            rep.req(f"{E}:{nm}:colour_matches_run", [[Fr(z[0]), Fr(z[1])] for z in g["colour_full_exact"]] ==
                    [list(z) for z in CE.coordinates(a["colour_factors"])[0]])
            a_s, b_s, err = se_coeffs(p2, m2, m2)
            a_s, b_s = dict(a_s), dict(b_s)
            if sw.get("se_sign"):
                a_s = {k: -v for k, v in a_s.items()}
                b_s = {k: -v for k, v in b_s.items()}
            if sw.get("drop_mass_term"):
                b_s = {k: Cx() for k in b_s}
            if sw.get("D_to_4"):
                # control: a = 2 B1', b = 4 B0 (D -> 4 in the self-energy Dirac algebra); recover B from a/(2-2eps), b/(4-2eps)
                B1 = {}
                B0 = {}
                for k in sorted(a_s):
                    B1[k] = (a_s[k] + B1.get(k - 1, Cx()) * 2) / 2
                    B0[k] = (b_s[k] + B0.get(k - 1, Cx()) * 2) / 4
                a_s = {k: B1[k] * 2 for k in B1}
                b_s = {k: B0[k] * 4 for k in B0}
            se_info[nm] = {"p2": p2, "a": a_s, "b": b_s, "err": err}
            # producer's coefficients (mp.quad, 30 digits)
            pkey = next(k for k in R["se"] if k.endswith("|raw") and abs(dec(k.split("|")[0]) - p2) < abs(p2) * Dm("1e-20"))
            pa = {int(k): dec(v) for k, v in R["se"][pkey]["a"].items()}
            pb = {int(k): dec(v) for k, v in R["se"][pkey]["b"].items()}
            se_info[nm]["producer_dev"] = max(max(abs(pa[k] - a_s[k].re) for k in (-1, 0, 1, 2)),
                                              max(abs(pb[k] - b_s[k].re) for k in (-1, 0, 1, 2)))
            ca, cb = N.se_closed_form(p2, m2, m2, False)
            rep.req(f"{E}:{nm}:se_closed_form", sw.get("se_sign") or sw.get("drop_mass_term") or sw.get("D_to_4") or
                    max(abs(ca[k] - a_s[k].re) + abs(cb[k] - b_s[k].re) for k in (-1, 0)) < Dm("1e-45"))
            kap = {key: [series_cx(h, 0 if not sw.get("eps_m1_kappa") else -1) for h in g["kappa"][key]] for key in g["kappa"]}
            if sw.get("eps_m1_kappa") and nm == "D5249":
                kap["phys|SpS|raw"][0][-1] = Cx("1e-12", 0)
            if sw.get("kappa_perturb") and nm == "D5272" and E == "archived":
                kap["phys|SpS|raw"][5][1] = kap["phys|SpS|raw"][5][1] * (1 + Dm("1e-20"))
            if sw.get("kappa_im") and nm == "D5272" and E == "archived":
                kap["phys|SpS|raw"][5][0] = kap["phys|SpS|raw"][5][0] + Cx(0, abs(kap["phys|SpS|raw"][5][0]) * Dm("1e-18"))
            if sw.get("helicity_swap") and nm == "D5308" and E == "authors1TeV":
                for key in kap:
                    kap[key][2], kap[key][3] = kap[key][3], kap[key][2]
            if sw.get("wrong_partner") and nm == "D5543":  # its true partner D5532 is Furry-identical; use another pair's graph
                kap = {key: [series_cx(h, 0) for h in R["graphs"]["D5411"]["kappa"][key]] for key in R["graphs"]["D5411"]["kappa"]}
            kap_all[nm] = kap
            cfull = [N.gauss_rat(z) for z in col[nm]["full"]]
            cpar = [N.gauss_rat(z) for z in col[nm]["parent"]]
            mm = m
            den = p2 - m2
            Tg[nm], Wg[nm], Pg[nm], Ug[nm] = [], [], [], []
            for ih in range(16):
                bc = sum((born[ih][x].conj() * G[x][y] * cfull[y] for x in range(3) for y in range(3)), Cx())
                bcp = sum((born[ih][x].conj() * G[x][y] * cpar[y] for x in range(3) for y in range(3)), Cx())
                FS, FM = kap["phys|SpS|raw"][ih], kap["phys|SmS|raw"][ih]
                KS, KU = kap["phys|S|raw"][ih], kap["phys|U|raw"][ih]
                rep_neg = min(FS) < 0 or min(FM) < 0 or min(KS) < 0
                if rep_neg:
                    rep.req(f"{E}:{nm}:kappa_starts_at_eps0", False)

                def assemble(fs, fmm):
                    t = {}
                    for i, av in a_s.items():
                        for j, x in fs.items():
                            if i + j <= 2:
                                t[i + j] = t.get(i + j, Cx()) + av * x
                    for i, bv in b_s.items():
                        for j, x in fmm.items():
                            if i + j <= 2:
                                t[i + j] = t.get(i + j, Cx()) - bv * x
                    return {k: pre2 * bc * v for k, v in t.items()}
                T = assemble(FS, FM)
                Tg[nm].append(T)
                Wg[nm].append(assemble(kap["ward_closed|SpS|raw"][ih], kap["ward_closed|SmS|raw"][ih]))
                Pg[nm].append({k: bcp * v * pre1 for k, v in KS.items()})
                # error-propagation magnitudes: |pre2 bc| sum |a_i||k_j| (for export rounding) and SE quadrature
                mag = {}
                for i, av in a_s.items():
                    for j, x in FS.items():
                        if i + j <= 2:
                            mag[i + j] = mag.get(i + j, Dm(0)) + abs(av) * abs(x)
                for i, bv in b_s.items():
                    for j, x in FM.items():
                        if i + j <= 2:
                            mag[i + j] = mag.get(i + j, Dm(0)) + abs(bv) * abs(x)
                sem = {}
                for i in a_s:
                    for j in FS:
                        if i + j <= 2:
                            sem[i + j] = sem.get(i + j, Dm(0)) + err[i] * (abs(FS[j]) + abs(FM.get(j, Cx())))
                sc = abs(pre2) * abs(bc)
                Ug[nm].append({"mag": {k: v * sc for k, v in mag.items()}, "se": {k: v * sc for k, v in sem.items()},
                               "bc_abs": abs(bc), "scale": sc})
                # route-2 identities: SpS, SmS from S and U (all orders 0..3)
                for k in KS:
                    k1 = KU[k] * den / Cx(0, mm)
                    kp = KS[k] * den / I_ - k1 * mm
                    sps = -((p2 + m2) * kp + k1 * (2 * mm * p2)) / (den * den)
                    sms = -(k1 * (p2 + m2) + kp * (2 * mm)) * mm / (den * den)
                    ident_worst = max(ident_worst, rel(abs(sps - FS.get(k, Cx())) + abs(sms - FM.get(k, Cx())), abs(FS.get(k, Cx())) + abs(FM.get(k, Cx()))))
                # UV-pole operator: T_{-1} = (C_F/16pi^2)(-1 + 3 m d/dm) M1|eps^0, d/dm on the dressed propagator only,
                # by a Richardson central difference of S(m) = i(pslash + m)/(p^2 - m^2) in terms of kappa_pslash, kappa_1
                k1 = KU[0] * den / Cx(0, mm)
                kp = KS[0] * den / I_ - k1 * mm

                def kS(mv):
                    return (kp + k1 * mv) * I_ / (p2 - mv * mv)
                hstep = mm * Dm("1e-9")
                d1 = (kS(mm + hstep) - kS(mm - hstep)) / (2 * hstep)
                d2 = (kS(mm + 2 * hstep) - kS(mm - 2 * hstep)) / (4 * hstep)
                dk = (d1 * 4 - d2) / 3
                M1 = bcp * KS[0] * pre1
                dM1 = bcp * dk * pre1
                rhs = (M1 * -1 + dM1 * (3 * mm)) * (dec(CF) / (16 * N.PI ** 2))
                Ug[nm][-1]["uv"] = (rhs, M1 * (-1) * (dec(CF) / (16 * N.PI ** 2)), dM1 * (3 * mm) * (dec(CF) / (16 * N.PI ** 2)))
                uv_worst = max(uv_worst, rel(T.get(-1, Cx()) - rhs, rhs))
        rep.req(f"{E}:route2_identities", ident_worst < Dm("1e-26"), fnum(ident_worst))
        ev["route1_vs_route2_identity_max_rel"] = fnum(ident_worst)
        ev["uv_pole_operator_max_rel_per_graph_helicity"] = fnum(uv_worst)
        rep.req(f"{E}:uv_pole_operator", uv_worst < Dm("1e-20"), fnum(uv_worst))
        rep.req(f"{E}:all8_graphs_present", sorted(names) == sorted(CLASS_A))
        ev["se_producer_mpquad_max_abs_deviation"] = fnum(max(v["producer_dev"] for v in se_info.values()))
        ev["se_tanh_sinh_error_estimate_max"] = fnum(max(max(v["err"].values()) for v in se_info.values()))
        ev["dressed_p2_GeV2"] = {nm: fmt(se_info[nm]["p2"], 25) for nm in names}
        # structural eps^-2 zero
        m2_max = max(abs(T.get(-2, Cx())) for nm in names for T in Tg[nm])
        rep.req(f"{E}:eps-2_structural_zero", m2_max == 0, fnum(m2_max))
        # ---- compare with the producer's own assembly (same kappa, producer a,b) and its exp-measure run
        dmax_raw = dmax_exp = Dm(0)
        for nm in names:
            for ih in range(16):
                pr = series_cx(R["graphs"][nm]["raw_helicity"][ih])
                pe = series_cx(R["graphs"][nm]["exp_helicity"][ih])
                Te = {k: v for k, v in smul(e2g, Tg[nm][ih], hi=1).items()}
                if sw.get("measure_swap"):
                    Te = dict(Tg[nm][ih])
                for k in ORDERS:
                    sc = abs(Tg[nm][ih].get(0, Cx())) + abs(Tg[nm][ih].get(-1, Cx()))
                    dmax_raw = max(dmax_raw, abs(Tg[nm][ih].get(k, Cx()) - pr.get(k, Cx())) / sc)
                    dmax_exp = max(dmax_exp, abs(Te.get(k, Cx()) - pe.get(k, Cx())) / sc)
        rep.req(f"{E}:assembly_vs_producer_raw", dmax_raw < Dm("1e-23"), fnum(dmax_raw))
        rep.req(f"{E}:exp_measure_eq_e2gamma_raw", dmax_exp < Dm("1e-23"), fnum(dmax_exp))
        ev["assembly_vs_producer_raw_max_rel"] = fnum(dmax_raw)
        ev["exp_transport_vs_producer_exp_run_max_rel"] = fnum(dmax_exp)
        # ---- Ward (closed gluon eps -> p) on orientation pairs
        wmax = Dm(0)
        wsingle = Dm(0)
        for (qq, b), mem in pairs.items():
            mem = [x for x in mem if x in names]
            for ih in range(16):
                tot = {}
                for nm in mem:
                    tot = sadd(tot, Wg[nm][ih])
                    wsingle = max(wsingle, max(abs(v) for v in Wg[nm][ih].values()))
                phys = sadd(Tg[mem[0]][ih], Tg[mem[-1]][ih]) if len(mem) == 2 else Tg[mem[0]][ih]
                wmax = max(wmax, max(abs(tot.get(k, Cx())) for k in (-1, 0, 1)) / max(abs(phys.get(k, Cx())) for k in (-1, 0, 1)))
        rep.req(f"{E}:ward_closed_gluon_pairs", wmax < Dm("1e-20"), fnum(wmax))
        ev["ward_closed_gluon_pair_max_rel"] = fnum(wmax)
        # ---- MadLoop one-loop parents (ComptonR1 = closed g1, ComptonR2 = closed g2), eps^0, per helicity
        mlw = Dm(0)
        mls = Dm(0)
        for beam, cls in (("g1", "ComptonR1"), ("g2", "ComptonR2")):
            mem = [nm for nm in names if A[nm]["closed_beam"] == (beam if not sw.get("beam_swap") else ("g2" if beam == "g1" else "g1"))]
            tot = Cx()
            for ih, h in enumerate(hl):
                mine = sum((Pg[nm][ih][0] * 2 for nm in mem), Cx())
                tot = tot + mine
                r = ml[(mlp, cls, h)]
                ref = Cx(dec(r["full_re"]), dec(r["full_im"]))
                mlw = max(mlw, abs(mine - ref) / dec(ml[(mlp, "Box", "sum")]["born"]))
            r = ml[(mlp, cls, "sum")]
            mls = max(mls, rel(abs(tot - Cx(dec(r["full_re"]), dec(r["full_im"]))), dec(r["full_re"])))
        rep.req(f"{E}:parents_vs_madloop", mlw < Dm("1e-13") and mls < Dm("1e-10"), [fnum(mlw), fnum(mls)])
        ev["parent_vs_madloop_max_abs_per_helicity_over_born"] = fnum(mlw)
        ev["parent_vs_madloop_class_sum_max_rel"] = fnum(mls)
        par = {}
        for gname in ["closed_g1", "closed_g2"] + [f"graph:{nm}" for nm in names]:
            mem = [nm for nm in names if gname == f"graph:{nm}" or gname == f"closed_{A[nm]['closed_beam']}"]
            tot = {}
            for nm in mem:
                for ih in range(16):
                    tot = sadd(tot, Pg[nm][ih])
            par[gname] = {str(k): {"two_re": fmt(2 * tot[k].re, 25), "two_im_numerical_residual": fmt(2 * tot[k].im, 3)} for k in sorted(tot) if k <= 2}
        ev["one_loop_parents_2B_M1_raw_mu_mt_parent_colour"] = par
        ctx_ev = {"Tg": Tg, "Ug": Ug, "names": names, "se": se_info, "R": R, "pairs": pairs, "m2": m2, "Pg": Pg, "born": born}
        out["events"][E] = ev
        ctx.__dict__.setdefault("ev", {})[E] = ctx_ev
    return out


I_ = Cx(0, 1)


# ---------------------------------------------------------------- sums, errors, transport
def groups(A, names):
    g = {"all8": list(names)}
    for nm in names:
        a = A[nm]
        g.setdefault(f"closed_{a['closed_beam']}", []).append(nm)
        g.setdefault(f"beam_at_{a['beam_at']}", []).append(nm)
        q = a["dressed_momentum_p1p2p3p4"]
        lab = "".join(("+" if c > 0 else "-") + f"p{i + 1}" for i, c in enumerate(q) if c).lstrip("+")
        g.setdefault(f"pair:{lab}|closed_{a['closed_beam']}", []).append(nm)
        g[f"graph:{nm}"] = [nm]
    return g


_RS = {}


def run_series(run, nm, tag="raw"):
    key = (id(run), nm, tag)
    if key not in _RS:
        _RS[key] = ([series_cx(h) for h in run["graphs"][nm][f"{tag}_helicity"]], run)
    return _RS[key][0]


def transport_series(E, ctx, scale, measure):
    """Exact multiplicative transport of a two-loop raw series at mu = m_t: (mu^2/m_t^2)^{2 eps} [e^{2 gamma eps}]."""
    t = {0: Dm(1)}
    if scale == "mu1":
        L = (Dm(1) / ctx.ev[E]["m2"]).ln()
        if ctx.switch.get("mu_sign"):
            L = -L
        t = N.exp_series(2 * L, 6)
    if measure == "exp":
        t = smul(t, N.exp_series(2 * N.EULER, 6), hi=6)
    return t


def apply_t(t, s, hi=1):
    out = {}
    for i, x in t.items():
        for j, y in s.items():
            if i + j <= hi:
                out[i + j] = out.get(i + j, Cx()) + y * x
    return out


def apply_t_abs(t, u, hi=1):
    out = {}
    for i, x in t.items():
        for j, y in u.items():
            if i + j <= hi:
                out[i + j] = out.get(i + j, Dm(0)) + y * abs(x)
    return out


def errors_and_values(ctx, rep, out):
    """Central values, componentwise errors (linear, no cancellation), sensitivities, before/after tests."""
    A = {a["name"]: a for a in ctx.sel["classA"]}
    res = {"values": {}, "helicity_all8": {}, "graph_helicity_mt_raw": {}, "error_budget": {}, "sensitivity": {},
           "before_after": {}, "amplification": {}, "shift_from_original": {}}
    orig = ctx.inp["orig"]
    for E in EVENTS:
        evc = ctx.ev[E]
        names, Tg = evc["names"], evc["Tg"]
        runs = ctx.runs
        n56 = runs[f"{E}-mt-exact-closure-n56"]
        d40 = runs[f"{E}-mt-exact-closure-n72-dps40"]
        prod = runs[f"{E}-mt-exact-closure-n72"]
        # componentwise per graph x helicity x order x (re, im) at mu = m_t, raw
        U = {}
        for nm in names:
            q56, q40, pr = run_series(n56, nm), run_series(d40, nm), run_series(prod, nm)
            U[nm] = []
            for ih in range(16):
                u = {}
                for k in ORDERS:
                    c = Tg[nm][ih].get(k, Cx())
                    terms = {
                        "quadrature_n72_vs_n56": (abs(pr[ih].get(k, Cx()).re - q56[ih].get(k, Cx()).re), abs(pr[ih].get(k, Cx()).im - q56[ih].get(k, Cx()).im)),
                        "precision_dps30_vs_dps40": (abs(pr[ih].get(k, Cx()).re - q40[ih].get(k, Cx()).re), abs(pr[ih].get(k, Cx()).im - q40[ih].get(k, Cx()).im)),
                        "self_energy_quadrature": (evc["Ug"][nm][ih]["se"].get(k, Dm(0)),) * 2,
                        "export_rounding_30_digits": (evc["Ug"][nm][ih]["mag"].get(k, Dm(0)) * Dm("1e-29"),) * 2,
                    }
                    if k == -2:
                        terms = {kk: (Dm(0), Dm(0)) for kk in terms}  # structural zero
                    if ctx.switch.get("shrink_u"):
                        terms = {kk: (v[0] * Dm("1e-6"), v[1] * Dm("1e-6")) for kk, v in terms.items()}
                    u[k] = terms
                U[nm].append(u)
        gr = groups(A, names)
        ref = runs[f"{E}-mt-exact-closure-n72-reftop"]
        js = runs[f"{E}-mt-exact-json-n72"]
        dj = runs[f"{E}-mt-exact-json-dec-n72"]
        jf = runs.get(f"{E}-mt-exact-jsonfull-dec-n72")
        mu1 = runs[f"{E}-mu1-exact-closure-n72"]
        # mu1 rebuild check of exact transport
        tmu = transport_series(E, ctx, "mu1", "raw")
        wmu = Dm(0)
        for nm in names:
            r1 = run_series(mu1, nm)
            for ih in range(16):
                tt = apply_t(tmu, Tg[nm][ih])
                sc = max(abs(v) for v in r1[ih].values())
                wmu = max(wmu, max(abs(tt.get(k, Cx()) - r1[ih].get(k, Cx())) for k in ORDERS) / sc)
        rep.req(f"{E}:mu_transport_vs_mu1_rebuild", wmu < Dm("1e-23"), fnum(wmu))
        out["events"][E]["mu_transport_vs_mu1_rebuild_max_rel"] = fnum(wmu)
        # helicity sums per graph first (transport and |t|-propagation are linear), then transport once
        TERMS = list(U[names[0]][0][ORDERS[0]])
        GS = {}
        for nm in names:
            rr, rj, rd, rp_ = run_series(ref, nm), run_series(js, nm), run_series(dj, nm), run_series(prod, nm)
            rf = run_series(jf, nm) if jf else rp_
            g = {"V": {k: Cx() for k in ORDERS}, "imabs_raw": [], "u": {term: ({k: Dm(0) for k in ORDERS}, {k: Dm(0) for k in ORDERS}) for term in TERMS},
                 "d": {lab: {k: Cx() for k in ORDERS} for lab in ("ref", "js", "dj", "jf")}}
            for ih in range(16):
                for k in ORDERS:
                    g["V"][k] = g["V"][k] + Tg[nm][ih].get(k, Cx())
                    for term in TERMS:
                        g["u"][term][0][k] += U[nm][ih][k][term][0]
                        g["u"][term][1][k] += U[nm][ih][k][term][1]
                    for lab, run_ in (("ref", rr), ("js", rj), ("dj", rd), ("jf", rf)):
                        g["d"][lab][k] = g["d"][lab][k] + (run_[ih].get(k, Cx()) - rp_[ih].get(k, Cx()))
            GS[nm] = g
        for scale in ("mt", "mu1"):
            for meas in ("raw", "exp"):
                key = f"{E}|{scale}|{meas}"
                t = transport_series(E, ctx, scale, meas)
                GT = {}
                for nm in names:
                    g = GS[nm]
                    imabs = {k: Dm(0) for k in ORDERS}
                    for ih in range(16):
                        tv = apply_t(t, Tg[nm][ih])
                        for k in ORDERS:
                            imabs[k] += abs(tv.get(k, Cx()).im)
                    GT[nm] = {"V": apply_t(t, g["V"]), "imabs": imabs,
                              "u": {term: (apply_t_abs(t, g["u"][term][0]), apply_t_abs(t, g["u"][term][1])) for term in TERMS},
                              "d": {lab: apply_t(t, g["d"][lab]) for lab in g["d"]}}
                vals = {}
                for gname, mem in gr.items():
                    V = {k: sum((GT[nm]["V"].get(k, Cx()) for nm in mem), Cx()) for k in ORDERS}
                    imabs = {k: sum(GT[nm]["imabs"][k] for nm in mem) for k in ORDERS}
                    Ure = {k: sum(GT[nm]["u"][term][0].get(k, Dm(0)) for nm in mem for term in TERMS) for k in ORDERS}
                    Uim = {k: sum(GT[nm]["u"][term][1].get(k, Dm(0)) for nm in mem for term in TERMS) for k in ORDERS}
                    budget = {term: {k: sum(GT[nm]["u"][term][0].get(k, Dm(0)) + GT[nm]["u"][term][1].get(k, Dm(0)) for nm in mem) for k in ORDERS} for term in TERMS}
                    sref, sjs, sdj, sjf = ({k: sum((GT[nm]["d"][lab].get(k, Cx()) for nm in mem), Cx()) for k in ORDERS} for lab in ("ref", "js", "dj", "jf"))
                    ent = {}
                    conv = {}
                    for k in ORDERS:
                        v = V[k]
                        conv[k] = max(abs(sjs[k].re), abs(sdj[k].re), abs(sjf[k].re))
                        # helicity-summed interference is real (parity-conjugate helicity pairs, no cuts): structural zero,
                        # the numerical residual must lie inside the propagated Im error
                        if not abs(v.im) <= Uim[k] + Dm("1e-45"):
                            rep.req(f"{key}|{gname}|{k}:structural_2Im_zero", False, fnum(abs(v.im)))
                        ent[str(k)] = {"two_re": fmt(2 * v.re, 25) if k != -2 else "0",
                                       "u_two_re": fmt(2 * Ure[k], 2) if k != -2 else "0",
                                       "two_im": "0", "u_two_im": fmt(2 * Uim[k], 2) if k != -2 else "0",
                                       "two_im_numerical_residual": fmt(2 * v.im, 3),
                                       "sum_abs_helicity_two_im": fmt(2 * imabs[k], 3),
                                       "rel_u": fnum(Ure[k] / abs(v.re), 2) if v.re else "structural zero",
                                       "s_p5_closure_minus_json_two_re": fmt(-2 * sjs[k].re, 2),
                                       "s_decimal_minus_binary64_two_re": fmt(2 * (sdj[k].re - sjs[k].re), 2),
                                       "s_reviewer_convention_minus_release_two_re": fmt(2 * sjf[k].re, 2) if jf else "n/a",
                                       "s_conv_two_re": fmt(2 * conv[k], 2) if k != -2 else "0",
                                       "u_with_convention_two_re": fmt(2 * (Ure[k] + conv[k]), 2) if k != -2 else "0",
                                       "ref_top_minus_nominal_two_re": fmt(2 * sref[k].re, 4),
                                       "ref_top_rel_change": fnum(rel(sref[k].re, v.re), 3) if k != -2 else "structural zero"}
                        if k == -2:
                            rep.req(f"{key}|{gname}|eps-2_zero", v.re == 0 and v.im == 0)
                    vals[gname] = ent
                    ctx.__dict__.setdefault("env", {})[(key, gname)] = {k: (V[k], Ure[k], Uim[k], conv[k]) for k in ORDERS}
                    if gname == "all8":
                        res["error_budget"][key] = {term: {str(k): fmt(2 * x, 2) for k, x in d.items()} for term, d in budget.items()}
                res["values"][key] = vals
                # all8 per helicity, complex (individual helicities carry genuine 2Im from spinor phases)
                hel = {}
                for ih, h in enumerate(ctx.runs[f"{E}-mt-exact-closure-n72"]["helicities"]):
                    tot = {k: sum((Tg[nm][ih].get(k, Cx()) for nm in names), Cx()) for k in ORDERS}
                    ure = {k: sum(U[nm][ih][k][term][0] for nm in names for term in TERMS) for k in ORDERS}
                    uim = {k: sum(U[nm][ih][k][term][1] for nm in names for term in TERMS) for k in ORDERS}
                    tot, ure, uim = apply_t(t, tot), apply_t_abs(t, ure), apply_t_abs(t, uim)
                    hel[h] = {str(k): {"two_re": fmt(2 * tot.get(k, Cx()).re, 20), "two_im": fmt(2 * tot.get(k, Cx()).im, 20),
                                       "u_two_re": fmt(2 * ure[k], 2), "u_two_im": fmt(2 * uim[k], 2)} for k in ORDERS if k != -2}
                res["helicity_all8"][key] = hel
        res["graph_helicity_mt_raw"][E] = {nm: [{str(k): [fmt(2 * Tg[nm][ih].get(k, Cx()).re, 20), fmt(2 * Tg[nm][ih].get(k, Cx()).im, 20)]
                                                 for k in (-1, 0, 1)} for ih in range(16)] for nm in names}
        ctx.ev[E]["U"] = U
    return res


def before_after(ctx, rep, res):
    """Original (binary64 lstsq colour, JSON p5, n40) vs exact colour; derived 'before' model and the quoted u_abs."""
    A = {a["name"]: a for a in ctx.sel["classA"]}
    orig = ctx.inp["orig"]
    ba = {}
    gb = [[Cx.of(z) for z in row] for row in ctx.runs["archived-mt-exact-closure-n72"]["gram_b64"]]
    Gx = CE.gram()
    G = [[N.gauss_rat(g) for g in row] for row in Gx]
    dG = [[abs(gb[x][y] - G[x][y]) for y in range(3)] for x in range(3)]
    for E in RELEASED_EVENTS:
        evc = ctx.ev[E]
        names = evc["names"]
        lst = ctx.runs[f"{E}-mt-lstsq-json"]
        exj40 = ctx.runs[f"{E}-mt-exact-json"]
        exj72 = ctx.runs[f"{E}-mt-exact-json-n72"]
        cen = ctx.runs[f"{E}-mt-exact-closure-n72"]
        n56 = ctx.runs[f"{E}-mt-exact-closure-n56"]
        okey = {"archived": "archived-mt", "authors1TeV": "authors1TeV-mt"}[E]
        og = orig["production"][okey]["graphs"]
        # 1. reproduction: our lstsq/json/n40 rerun == frozen binary64 production
        wrep = Dm(0)
        for nm in names:
            for ih in range(16):
                a_ = series_cx(lst["graphs"][nm]["raw_helicity"][ih])
                b_ = series_cx(og[nm]["helicity_raw"][ih])
                for k in ORDERS:
                    wrep = max(wrep, rel(abs(a_.get(k, Cx()) - b_.get(k, Cx())), abs(b_.get(k, Cx())) + Dm("1e-300")) if abs(b_.get(k, Cx())) else abs(a_.get(k, Cx())))
        rep.req(f"{E}:original_reproduced_binary64", wrep < Dm("3e-16"), fnum(wrep))
        # 2. derived componentwise 'before' model vs actual |original - truth| (same convention: JSON p5, b64)
        #    u_before = |pre2 * sum(a k - b k)| * sum_xy |B_x| (|dG_xy||c_y| + |G_xy||dc_y| + |dG||dc|)   [colour]
        #             + |T(n40) - T(n72)| (quadrature, measured)  + |x| 2^-53 (binary64 storage)  + after-terms
        born = [[Cx.of(z) for z in b] for b in exj72["born"]]
        worst_ratio = Dm(0)
        under = 0
        cnt = 0
        shifts = {}
        sub_ub = {}
        for nm in names:
            cl = [Cx.of(z) for z in cen["graphs"][nm]["colour_full_lstsq"]]
            ce = [Cx(dec(Fr(z[0])), dec(Fr(z[1]))) for z in cen["graphs"][nm]["colour_full_exact"]]
            dc = [abs(cl[y] - ce[y]) for y in range(3)]
            t40 = run_series(exj40, nm)
            t72 = run_series(exj72, nm)
            for ih in range(16):
                bcx = sum((born[ih][x].conj() * G[x][y] * ce[y] for x in range(3) for y in range(3)), Cx())
                dbc = sum(abs(born[ih][x]) * (dG[x][y] * abs(ce[y]) + abs(G[x][y]) * dc[y] + dG[x][y] * dc[y]) for x in range(3) for y in range(3))
                o = series_cx(og[nm]["helicity_raw"][ih])
                for k in (-1, 0, 1):
                    truth = t72[ih].get(k, Cx())
                    actual = abs(o.get(k, Cx()) - truth)
                    ub = (abs(truth) / abs(bcx)) * dbc + abs(t40[ih].get(k, Cx()) - t72[ih].get(k, Cx())) + abs(o.get(k, Cx())) * EPS64 * 2
                    for sub in ("all8", f"closed_{A[nm]['closed_beam']}"):
                        sub_ub[(sub, k)] = sub_ub.get((sub, k), Dm(0)) + ub
                    cnt += 1
                    r = actual / ub if ub else Dm(0)
                    worst_ratio = max(worst_ratio, r)
                    under += r > 1
        rep.req(f"{E}:derived_before_model_covers_original", under == 0, {"entries": cnt, "max_actual_over_u": fnum(worst_ratio)})
        # same model propagated linearly to the subsets (mu = m_t, raw) against the frozen 20-digit subset values
        qs = orig["summary_points"][f"{'archived' if E == 'archived' else '1TeV'}|mt"]["subsets"]
        sub_rows = []
        for (sub, k), ub in sub_ub.items():
            mem = [nm for nm in names if sub == "all8" or f"closed_{A[nm]['closed_beam']}" == sub]
            truth = sum((h.get(k, Cx()) for nm in mem for h in run_series(exj72, nm)), Cx())
            d = abs(dec(qs[sub]["raw"]["two_re_20digits"][str(k)]) - 2 * truth.re)
            sub_rows.append(float(d / (2 * ub + abs(2 * truth.re) * Dm("1e-20"))))  # + 20-digit print rounding
        rep.req(f"{E}:derived_before_model_covers_original_subsets", max(sub_rows) <= 1, max(sub_rows))
        blind = ctx.inp["review"]["audit_03_blinded_predictions.json"]["predictions"]
        bq = []
        for scale in ("mt", "mu1"):
            for meas in ("raw", "exp"):
                q = orig["summary_points"][f"{'archived' if E == 'archived' else '1TeV'}|{scale}"]["subsets"]
                for sub, bkey in (("all8", "all8"), ("closed_g1", "R1"), ("closed_g2", "R2")):
                    for k in (-1, 0, 1):
                        d = abs(dec(q[sub][meas]["two_re_20digits"][str(k)]) - dec(blind[f"{E}|{scale}|{meas}"][bkey][str(k)]["two_re"]))
                        bq.append((float(d / dec(q[sub][meas]["u_abs_linear_correlated"][str(k)])),
                                   float(d / dec(q[sub][meas]["u_abs_quadrature_for_comparison"][str(k)])), f"{scale}|{meas}|{sub}|eps^{k}"))
        # 3. quoted producer u_abs / u_quad (flat model) vs truth in the same convention, per subset and order
        quoted = orig["summary_points"]
        rows = []
        for scale in ("mt", "mu1"):
            for meas in ("raw", "exp"):
                t = transport_series(E, ctx, scale, meas)
                for sub in ("all8", "closed_g1", "closed_g2"):
                    mem = [nm for nm in names if sub == "all8" or f"closed_{A[nm]['closed_beam']}" == sub]
                    truth = {k: Cx() for k in ORDERS}
                    for nm in mem:
                        for h in run_series(exj72, nm):
                            for k, v in apply_t(t, h).items():
                                if k in truth:
                                    truth[k] = truth[k] + v
                    q = quoted[f"{'archived' if E == 'archived' else '1TeV'}|{scale}"]["subsets"][sub][meas]
                    for k in (-1, 0, 1):
                        o = dec(q["two_re_20digits"][str(k)])
                        d = abs(o - 2 * truth[k].re)
                        ulin = dec(q["u_abs_linear_correlated"][str(k)])
                        uq = dec(q["u_abs_quadrature_for_comparison"][str(k)])
                        rows.append({"entry": f"{E}|{scale}|{meas}|{sub}|eps^{k}", "abs_shift": fmt(d, 3),
                                     "over_u_lin": float(d / ulin), "over_u_quad": float(d / uq),
                                     "rel_shift": fnum(rel(d, 2 * truth[k].re), 3)})
        ba[E] = {"original_reproduction_max_rel": fnum(wrep), "derived_before_model": {"entries": cnt, "undercovers": under,
                                                                                        "max_actual_over_u": fnum(worst_ratio),
                                                                                        "subsets_max_actual_over_u": max(sub_rows)},
                 "quoted_u_vs_blind_reviewer_convention": {"entries": len(bq), "u_lin_undercovers": sum(x[0] > 1 for x in bq),
                                                           "u_quad_undercovers": sum(x[1] > 1 for x in bq),
                                                           "max_over_u_lin": max(x[0] for x in bq), "max_over_u_quad": max(x[1] for x in bq),
                                                           "u_quad_undercover_entries": [x[2] for x in bq if x[1] > 1]},
                 "quoted_u_vs_truth_same_convention": {"entries": len(rows), "u_lin_undercovers": sum(r["over_u_lin"] > 1 for r in rows),
                                                       "u_quad_undercovers": sum(r["over_u_quad"] > 1 for r in rows),
                                                       "max_over_u_lin": max(r["over_u_lin"] for r in rows),
                                                       "max_over_u_quad": max(r["over_u_quad"] for r in rows),
                                                       "worst": sorted(rows, key=lambda r: -r["over_u_quad"])[:6]}}
    res["before_after"] = ba


def shift_decomposition(ctx, rep, res):
    """original (frozen, 20 digits) -> exact colour -> n72 -> closure p5 -> independent a,b = release, all8 two_re."""
    A = {a["name"]: a for a in ctx.sel["classA"]}
    out = {}
    for E in RELEASED_EVENTS:
        evc = ctx.ev[E]
        names = evc["names"]

        def tot(run, scale, meas, sub="all8"):
            t = transport_series(E, ctx, scale, meas)
            s = {k: Cx() for k in ORDERS}
            for nm in names:
                if sub != "all8" and f"closed_{A[nm]['closed_beam']}" != sub:
                    continue
                for h in (run_series(run, nm) if run is not None else evc["Tg"][nm]):
                    for k, v in apply_t(t, h).items():
                        if k in s:
                            s[k] = s[k] + v
            return s
        q = ctx.inp["orig"]["summary_points"]
        for scale in ("mt", "mu1"):
            for meas in ("raw", "exp"):
                for sub in ("all8", "closed_g1", "closed_g2"):
                    steps = [("original_binary64_frozen", None), ("rerun_lstsq_json_n40", ctx.runs[f"{E}-mt-lstsq-json"]),
                             ("exact_colour_json_n40", ctx.runs[f"{E}-mt-exact-json"]), ("exact_colour_json_n72", ctx.runs[f"{E}-mt-exact-json-n72"]),
                             ("exact_colour_closure_n72_producer_ab", ctx.runs[f"{E}-mt-exact-closure-n72"]), ("release", None)]
                    vals = {}
                    o = q[f"{'archived' if E == 'archived' else '1TeV'}|{scale}"]["subsets"][sub][meas]["two_re_20digits"]
                    for lab, run in steps:
                        if lab == "original_binary64_frozen":
                            vals[lab] = {k: dec(o[str(k)]) for k in (-1, 0, 1)}
                        elif lab == "release":
                            s = tot(None, scale, meas, sub)
                            vals[lab] = {k: 2 * s[k].re for k in (-1, 0, 1)}
                        else:
                            s = tot(run, scale, meas, sub)
                            vals[lab] = {k: 2 * s[k].re for k in (-1, 0, 1)}
                    labs = [s[0] for s in steps]
                    ent = {}
                    for k in (-1, 0, 1):
                        ent[str(k)] = {"original": fmt(vals[labs[0]][k], 20), "release": fmt(vals["release"][k], 25),
                                       "total_shift": fmt(vals["release"][k] - vals[labs[0]][k], 3),
                                       "total_rel_shift": fnum(rel(vals["release"][k] - vals[labs[0]][k], vals["release"][k]), 3),
                                       "steps": {f"{labs[i]}->{labs[i + 1]}": fmt(vals[labs[i + 1]][k] - vals[labs[i]][k], 3)
                                                 for i in range(len(labs) - 1)}}
                    out[f"{E}|{scale}|{meas}|{sub}"] = ent
    res["shift_from_original"] = out


def amplification(ctx, rep, res):
    """Cancellation anatomy of the all8 total (mu = m_t, raw): helicity, graph, colour channel, UV split."""
    A = {a["name"]: a for a in ctx.sel["classA"]}
    out = {}
    Gx = CE.gram()
    G = [[N.gauss_rat(g) for g in row] for row in Gx]
    for E in EVENTS:
        evc = ctx.ev[E]
        names, Tg = evc["names"], evc["Tg"]
        born = evc["born"]
        ent = {}
        for k in (-1, 0, 1):
            total = sum((Tg[nm][ih].get(k, Cx()) for nm in names for ih in range(16)), Cx())
            s_hel = sum(abs(sum((Tg[nm][ih].get(k, Cx()) for nm in names), Cx())) for ih in range(16))
            s_gr = sum(abs(sum((Tg[nm][ih].get(k, Cx()) for ih in range(16)), Cx())) for nm in names)
            # colour channels: c = c_sym + c_anti with c_sym = ((c0+c1)/2, (c0+c1)/2, c2), c_anti = ((c0-c1)/2, -(c0-c1)/2, 0)
            ch = {"sym": Cx(), "antisym": Cx()}
            s_all = Dm(0)
            for nm in names:
                if nm not in CCACHE:
                    CCACHE[nm] = CE.coordinates(A[nm]["colour_factors"])[0]
                c = [N.gauss_rat(z) for z in CCACHE[nm]]
                cs = [(c[0] + c[1]) / 2, (c[0] + c[1]) / 2, c[2]]
                ca = [(c[0] - c[1]) / 2, (c[1] - c[0]) / 2, Cx()]
                for ih in range(16):
                    bc = sum((born[ih][x].conj() * G[x][y] * c[y] for x in range(3) for y in range(3)), Cx())
                    v = Tg[nm][ih].get(k, Cx())
                    for lab, cc in (("sym", cs), ("antisym", ca)):
                        bcc = sum((born[ih][x].conj() * G[x][y] * cc[y] for x in range(3) for y in range(3)), Cx())
                        part = v * bcc / bc
                        ch[lab] = ch[lab] + part
                        s_all += abs(part)
            e = {"two_re": fmt(2 * total.re, 12), "helicity": fnum(s_hel / abs(total), 4), "graph": fnum(s_gr / abs(total), 4),
                 "colour_channel": fnum((abs(ch["sym"]) + abs(ch["antisym"])) / abs(total), 4),
                 "sym_two_re": fmt(2 * ch["sym"].re, 6), "antisym_two_re": fmt(2 * ch["antisym"].re, 6),
                 "total_graph_x_helicity_x_channel": fnum(s_all / abs(total), 4),
                 "digits_lost_log10": f"{math.log10(float(s_all / abs(total))):.2f}"}
            if k == -1:
                uvm = sum((evc["Ug"][nm][ih]["uv"][1] for nm in names for ih in range(16)), Cx())
                uvd = sum((evc["Ug"][nm][ih]["uv"][2] for nm in names for ih in range(16)), Cx())
                e["uv_split_minus_M1_two_re"] = fmt(2 * uvm.re, 6)
                e["uv_split_3m_dM1_two_re"] = fmt(2 * uvd.re, 6)
                e["uv_cancellation"] = fnum((abs(uvm) + abs(uvd)) / abs(total), 4)
            ent[str(k)] = e
        out[E] = ent
    res["amplification"] = out


def anchors(ctx, rep, res):
    """Sign / normalization anchors of -i Sigma with negative controls: MS-bar Z_2 Z_m, on-shell mass (Tarrach, Gray et
    al.), optical theorem.  Controls: overall sign flip, dropped 1/16pi^2."""
    m = Dm(1733) / 10
    m2 = m * m
    out = {}
    # (i) MS-bar counterterms: bare pole sigma_{-1} = a_{-1} pslash - b_{-1} m must cancel against
    #     i(delta_2 pslash - (delta_2 + delta_m) m),  delta_2 = -C_F/(16pi^2 eps), delta_m = -3 C_F/(16pi^2 eps)
    a, b, _ = se_coeffs(Dm(-40000), m2, m2)
    sgn = -1 if ctx.switch.get("se_sign") else 1
    f16 = (16 * N.PI ** 2) if ctx.switch.get("drop_16pi2") else Dm(1)
    bare_ps, bare_m = a[-1].re * sgn * f16, -b[-1].re * sgn * f16
    ct_ps, ct_m = Dm(-1), Dm(4)
    out["msbar_pole_cancellation"] = {"bare_pslash": fmt(bare_ps, 6), "bare_m": fmt(bare_m, 6), "ct_pslash": "-1", "ct_m": "+4",
                                      "residual": fmt(abs(bare_ps + ct_ps) + abs(bare_m + ct_m), 3)}
    rep.req("anchor:msbar_Z2_Zm_pole_cancellation", abs(bare_ps + ct_ps) + abs(bare_m + ct_m) < Dm("1e-50"))
    # (ii) on-shell mass shift, exp measure, mu = m: (b - a)(p^2 -> m^2) = 3/eps + 4 + (8 + pi^2/4) eps
    a, b, _ = N.se_series(m2 * (1 - Dm(10) ** -45), m2, m2, True, kmax=1)
    ba = {k: (b[k] - a[k]).re * sgn * f16 for k in (-1, 0, 1)}
    want = {-1: Dm(3), 0: Dm(4), 1: 8 + N.PI ** 2 / 4}
    dev = max(abs(ba[k] - want[k]) for k in want)
    out["onshell_mass_shift_Tarrach_Gray"] = {"computed": [fmt(ba[k], 12) for k in (-1, 0, 1)], "literature": ["3", "4", fmt(want[1], 12)],
                                              "max_abs_dev": fmt(dev, 3)}
    rep.req("anchor:onshell_mass_Tarrach_Gray", dev < Dm("1e-40"), fmt(dev, 3))
    # (iii) optical theorem at p^2 = s = 4 m^2 for a fermion of mass M = sqrt(s):
    #   2 Im M_fwd = (C_F/16pi^2) 8 (s Im a_0 - M m Im b_0)   vs   int dPhi_2 sum|M|^2 = (C_F/8pi)(1 - m^2/s)(4(s + m^2) - 16 m M)
    s = 4 * m2
    M = s.sqrt()
    a, b, _ = N.se_series(s, m2, m2, False, kmax=0)
    lhs = Dm(1) / (16 * N.PI ** 2) * 8 * (s * a[0].im - M * m * b[0].im) * sgn * f16
    rhs = (1 - m2 / s) * (4 * (s + m2) - 16 * m * M) / (8 * N.PI)
    out["optical_theorem"] = {"two_Im_forward": fmt(lhs, 15), "phase_space": fmt(rhs, 15), "rel": fnum(rel(lhs - rhs, rhs), 3)}
    rep.req("anchor:optical_theorem", rel(lhs - rhs, rhs) < Dm("1e-40"), fnum(rel(lhs - rhs, rhs), 3))
    # (iv) review evidence (verified bytes): spacelike Ward-Takahashi identity and the reviewer's own controls
    a5 = ctx.inp["review"]["audit_05_sign_ward_and_replay.json"]
    rv = ctx.inp["review"]["independent-review.json"]["sign_and_normalization_anchors"]
    w = rv["spacelike_abelian_ward_takahashi_identity"]
    out["review_evidence_wti"] = {"wti_eps0_rel_residual": w["wti_eps_0_rel_residual"], "sign_flip": w["sign_flip_wti_rel_residual"],
                                  "drop_16pi2": w["drop_16pi2_wti_rel_residual"], "audit_05_keys": sorted(a5)[:8]}
    rep.req("anchor:review_wti_evidence", Dm(w["wti_eps_0_rel_residual"]) < Dm("1e-30") and Dm(w["sign_flip_wti_rel_residual"]) == 2)
    res["anchors"] = out


def review_comparison(ctx, rep, res):
    """The reviewer's frozen 42-digit blind predictions (decimal JSON momenta, JSON p5 in Born and closed loop) against the
    release (binary64, closure) and our decimal/JSON-p5 run; sqrt750 against the reviewer's new-point anchor."""
    blind = ctx.inp["review"]["audit_03_blinded_predictions.json"]["predictions"]
    A = {a["name"]: a for a in ctx.sel["classA"]}
    out = {}
    cover, cover_num = [], []
    for E in RELEASED_EVENTS:
        evc = ctx.ev[E]
        names = evc["names"]
        dj = ctx.runs[f"{E}-mt-exact-json-dec-n72"]
        for scale in ("mt", "mu1"):
            for meas in ("raw", "exp"):
                key = f"{E}|{scale}|{meas}"
                bp = blind[key]
                t = transport_series(E, ctx, scale, meas)
                rows = {}
                for sub, bkey in (("all8", "all8"), ("closed_g1", "R1"), ("closed_g2", "R2")):
                    mem = [nm for nm in names if sub == "all8" or f"closed_{A[nm]['closed_beam']}" == sub]
                    for lab, src in (("release", None), ("decimal_json_p5_run", dj)):
                        s = {k: Cx() for k in ORDERS}
                        for nm in mem:
                            for h in (evc["Tg"][nm] if src is None else run_series(src, nm)):
                                for k, v in apply_t(t, h).items():
                                    if k in s:
                                        s[k] = s[k] + v
                        for k in (-1, 0, 1):
                            b = dec(bp[bkey][str(k)]["two_re"])
                            rows[f"{sub}|{lab}|eps^{k}"] = fnum(rel(2 * s[k].re - b, b), 3)
                # per graph (release, mt raw only)
                if scale == "mt" and meas == "raw":
                    gw = Dm(0)
                    for nm in names:
                        s = {k: sum((h.get(k, Cx()) for h in evc["Tg"][nm]), Cx()) for k in (-1, 0, 1)}
                        for k in (-1, 0, 1):
                            gw = max(gw, rel(2 * s[k].re - dec(bp["by_graph"][nm][str(k)]["two_re"]), dec(bp["by_graph"][nm][str(k)]["two_re"])))
                    rows["per_graph_max_rel"] = fnum(gw, 3)
                    hw = Dm(0)
                    hl = ctx.runs[f"{E}-mt-exact-closure-n72"]["helicities"]
                    for ih, h in enumerate(hl):
                        tot = sadd({}, {})
                        for nm in names:
                            tot = sadd(tot, evc["Tg"][nm][ih])
                        for k in (-1, 0, 1):
                            bb = bp["by_helicity"][h][str(k)]
                            ref = Cx(dec(bb["two_re"]), dec(bb["two_im"]))
                            hw = max(hw, rel(abs(tot.get(k, Cx()) * 2 - ref), abs(ref)))
                    rows["per_helicity_complex_max_rel"] = fnum(hw, 3)
                # coverage: blind (42 digits) within u + s_conv of the release, subsets and orders
                for sub, bkey in (("all8", "all8"), ("closed_g1", "R1"), ("closed_g2", "R2")):
                    V = ctx.env[(key, sub)]
                    for k in (-1, 0, 1):
                        b = dec(bp[bkey][str(k)]["two_re"])
                        v, ure, uim, cv = V[k]
                        r = abs(2 * v.re - b) / (2 * (ure + cv))
                        cover.append((float(r), f"{key}|{sub}|eps^{k}"))
                        r2 = abs(2 * v.re - b) / (2 * ure)
                        cover_num.append((float(r2), f"{key}|{sub}|eps^{k}"))
                if jf_run := ctx.runs.get(f"{E}-mt-exact-jsonfull-dec-n72"):
                    for sub, bkey in (("all8", "all8"), ("closed_g1", "R1"), ("closed_g2", "R2")):
                        mem = [nm for nm in names if sub == "all8" or f"closed_{A[nm]['closed_beam']}" == sub]
                        s = {k: Cx() for k in ORDERS}
                        for nm in mem:
                            for h in run_series(jf_run, nm):
                                for k, v in apply_t(t, h).items():
                                    if k in s:
                                        s[k] = s[k] + v
                        for k in (-1, 0, 1):
                            b = dec(bp[bkey][str(k)]["two_re"])
                            rows[f"{sub}|reviewer_convention_run|eps^{k}"] = fnum(rel(2 * s[k].re - b, b), 3)
                out[key] = rows
    cover.sort(reverse=True)
    cover_num.sort(reverse=True)
    out["blind_within_u_plus_s_conv"] = {"entries": len(cover), "max_ratio": cover[0][0], "at": cover[0][1],
                                         "exceedances": sum(r > 1 for r, _ in cover)}
    out["blind_within_numerical_u_only"] = {"entries": len(cover_num), "exceedances": sum(r > 1 for r, _ in cover_num),
                                            "note": "expected: the blind uses another input convention (decimal momenta, JSON p5, m_H from the JSON scalar)"}
    rep.req("review:blind_within_u_plus_s_conv", cover[0][0] <= 1, cover[0])
    # sqrt750 (reviewer audit_06): not a release event; reproduction check only
    a6 = ctx.inp["review"]["audit_06_newpoint_sqrt750.json"]
    evc = ctx.ev["sqrt750"]
    names = evc["names"]
    dj = ctx.runs["sqrt750-mt-exact-json-dec-n72"]
    rows = {}
    for scale, bkey in (("mt", "all8_mt_raw"), ("mu1", "all8_mu1_raw")):
        t = transport_series("sqrt750", ctx, scale, "raw")
        for lab, src in (("binary64_closure", None), ("decimal_json_p5", dj)):
            s = {k: Cx() for k in ORDERS}
            for nm in names:
                for h in (evc["Tg"][nm] if src is None else run_series(src, nm)):
                    for k, v in apply_t(t, h).items():
                        if k in s:
                            s[k] = s[k] + v
            for k in (-1, 0, 1):
                b = dec(a6[bkey][str(k)]["two_re"])
                rows[f"all8|{scale}|raw|{lab}|eps^{k}"] = fnum(rel(2 * s[k].re - b, b), 3)
    for sub, bkey in (("closed_g1", "R1_mt_raw"), ("closed_g2", "R2_mt_raw")):
        mem = [nm for nm in names if f"closed_{A[nm]['closed_beam']}" == sub]
        for k in (-1, 0, 1):
            s = sum((h.get(k, Cx()) for nm in mem for h in evc["Tg"][nm]), Cx())
            b = dec(a6[bkey][str(k)]["two_re"])
            rows[f"{sub}|mt|raw|binary64_closure|eps^{k}"] = fnum(rel(2 * s.re - b, b), 3)
    worst = max(Dm(v) for v in rows.values())
    rep.req("sqrt750:reproduces_reviewer_anchor", worst < Dm("1e-13"), fnum(worst))
    out["sqrt750_vs_reviewer_audit_06"] = rows
    # error coverage after the fix: release vs blind must agree within u + convention sensitivity (archived)
    res["review_comparison"] = out


def after_tests(ctx, rep, res):
    """The released componentwise u against independent re-evaluations of the same convention: the n88 rule (1 TeV) and
    the dps-40 run; a structurally different check: the release vs the producer's own assembly."""
    out = {}
    E = "authors1TeV"
    evc = ctx.ev[E]
    r88 = ctx.runs[f"{E}-mt-exact-closure-n88"]
    r72 = ctx.runs[f"{E}-mt-exact-closure-n72"]
    worst = Dm(0)
    cnt = 0
    for nm in evc["names"]:
        h88 = run_series(r88, nm)
        h72 = run_series(r72, nm)  # same (producer) a, b in both: the difference is quadrature + rounding only
        for ih in range(16):
            for k in (-1, 0, 1):
                d = h88[ih].get(k, Cx()) - h72[ih].get(k, Cx())
                u = evc["U"][nm][ih][k]
                ure = sum(v[0] for v in u.values())
                uim = sum(v[1] for v in u.values())
                for dd, uu in ((abs(d.re), ure), (abs(d.im), uim)):
                    cnt += 1
                    worst = max(worst, dd / uu if uu else Dm(0))
    out["authors1TeV_n88_vs_release_componentwise"] = {"entries": cnt, "max_diff_over_u": fnum(worst, 3)}
    rep.req("after:n88_within_u", worst <= 1, fnum(worst, 3))
    res["after_tests"] = out


# ---------------------------------------------------------------- driver
def full(inp, sel, switch=None):
    ctx = Ctx(inp, sel)
    ctx.switch = switch or {}
    rep = Report()
    try:
        out = compute(ctx, rep)
        res = errors_and_values(ctx, rep, out)
        before_after(ctx, rep, res)
        shift_decomposition(ctx, rep, res)
        amplification(ctx, rep, res)
        anchors(ctx, rep, res)
        review_comparison(ctx, rep, res)
        after_tests(ctx, rep, res)
        out.update(res)
    except Exception as e:  # a corruption may break the pipeline itself: that counts as rejection
        rep.req("pipeline_completed", False, f"{type(e).__name__}: {e}")
        out = None
    return rep, out


CORRUPTIONS = {
    "se_sign_flip": {"switch": {"se_sign": True}},
    "drop_1_over_16pi2": {"switch": {"drop_16pi2": True}},
    "se_drop_mass_term": {"switch": {"drop_mass_term": True}},
    "se_D_to_4_algebra": {"switch": {"D_to_4": True}},
    "colour_binary64_lstsq": {"switch": {"colour": "lstsq"}},
    "gram_binary64": {"switch": {"gram": "b64"}},
    "drop_graph_D5543": {"switch": {"drop_graph": True}},
    "wrong_partner_graph_D5543_as_D5411": {"switch": {"wrong_partner": True}},
    "helicity_swap": {"switch": {"helicity_swap": True}},
    "kappa_1e-20": {"switch": {"kappa_perturb": True}},
    "kappa_imaginary_1e-18": {"switch": {"kappa_im": True}},
    "eps_m2_injected": {"switch": {"eps_m1_kappa": True}},
    "measure_swap": {"switch": {"measure_swap": True}},
    "mu_transport_sign": {"switch": {"mu_sign": True}},
    "born_1e-12": {"switch": {"born_perturb": True}},
    "beam_class_swap": {"switch": {"beam_swap": True}},
    "dressed_p2_1e-20": {"switch": {"p2_perturb": True}},
    "u_shrunk_1e-6": {"switch": {"shrink_u": True}},
    "census_id_tampered": {"data": "census"},
    "review_bytes_tampered": {"data": "review"},
    "p5_convention_json": {"data": "p5"},
    "fixture_bytes_tampered": {"data": "runs"},
}


def corrupt_inputs(inp, sel, what):
    inp = dict(inp)
    sel = copy.deepcopy(sel) if what == "census" else sel
    if what == "census":
        sel["classA"][0]["id"] = "0" * 32
    elif what == "review":
        rr = dict(inp["review_raw"])
        rr["audit_03_blinded_predictions.json"] = rr["audit_03_blinded_predictions.json"].replace(b"8.31043893308547344099e-7", b"8.31043893308547344098e-7", 1)
        inp["review_raw"] = rr
    elif what == "p5":
        runs = copy.deepcopy(inp["runs"])
        for E in EVENTS:
            runs[f"{E}-mt-exact-closure-n72"]["p5"] = "json"
        inp["runs"] = runs
    elif what == "runs":
        inp["runs_raw"] = inp["runs_raw"][:-2] + b" }"
    return inp, sel


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--no-corruptions", action="store_true")
    a = ap.parse_args()
    t0 = time.perf_counter()
    inp = load_inputs()
    t_load = time.perf_counter() - t0
    t1 = time.perf_counter()
    sel = CA.select()
    t_census = time.perf_counter() - t1
    t2 = time.perf_counter()
    rep, out = full(inp, sel)
    t_main = time.perf_counter() - t2
    summary = {"verified": not rep.fail, "failed": rep.fail, "n_checks": len(rep.checks)}
    if out is not None:
        out["checks"] = rep.checks
        stored = HERE / "results.json"
        canon = json.dumps(out, indent=1, sort_keys=True) + "\n"
        if a.write:
            stored.write_text(canon)
        else:
            same = stored.exists() and stored.read_text() == canon
            summary["results_json_reproduced"] = same
            if not same:
                rep.fail.append("results.json differs from the recomputation")
    t3 = time.perf_counter()
    if not a.no_corruptions:
        cres = {}
        for name, spec in CORRUPTIONS.items():
            if "switch" in spec:
                r, _ = full(inp, sel, spec["switch"])
            else:
                i2, s2 = corrupt_inputs(inp, sel, spec["data"])
                r, _ = full(i2, s2)
            cres[name] = {"rejected": bool(r.fail), "first_failures": r.fail[:3]}
        summary["corruptions"] = {"total": len(cres), "rejected": sum(v["rejected"] for v in cres.values()),
                                  "not_rejected": [k for k, v in cres.items() if not v["rejected"]], "detail": cres}
        if summary["corruptions"]["not_rejected"]:
            rep.fail.append("corruption not rejected")
    summary["seconds"] = {"load": round(t_load, 3), "census": round(t_census, 3), "main": round(t_main, 3),
                          "corruptions": round(time.perf_counter() - t3, 3), "total": round(time.perf_counter() - t0, 3)}
    summary["verified"] = not rep.fail
    summary["failed"] = rep.fail
    print(json.dumps(summary, indent=1, default=str))
    sys.exit(0 if not rep.fail else 1)


if __name__ == "__main__":
    main()
