"""Offline verifier of the gg n_l^0 four-gluon-vertex one-loop-product graphs D3630, D3634, D3651, D3658 (stdlib only).

    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest            every package file listed with its sha256; shipped contents match the provenance
  pins                producer and reviewer files have the sha256 their records cite; record cross-citations; public events
  release_values      released values = the producer's step-2 record = route T|FQ of the producer's Rust output (exact);
                      stable ids, factor pairs, blocks, m_t agree with the public stage-2 events
  u_rule              every u and u component recomputed from the producer's Rust output (lib T vs N, +-1 ulp variants,
                      O(eps) route FQ vs AMF, floor 1e-12 G)
  structural_zeros    graph orders eps^-4..eps^-2 exactly zero; eps^-1 and eps^0 nonzero
  step1               step-1 values = route T of the step-1 output; step-1 u recomputed; |step 1 - step 2| at eps^-1
  p6                  +-1 ulp sensitivities recomputed from the step-1 output; the P6 labels quote them
  q2_and_oeps         Q2 recomputed from the two O(eps) routes; the reviewer's pySecDec scalar triangle at O(eps) vs both
  reviewer_comparison the reviewer's pre-registered comparison C recomputed for all 576 values from the reviewer's frozen
                      value files and the producer's records; equals the reviewer's comparison file row by row
  reviewer_negatives  the reviewer's negative controls N1, N2, N3a, N3b recomputed
  review_record       the review's verdict facts (release table, A1 Ward numbers behind deviation R1, tests file)
  release_table       statuses and labels = the review's; R1/Q2/P6 label placement; identity vs the dashboard snapshot
  hygiene             no private paths, user names, account labels, worker directories or keys in any shipped file
  readme              README names every graph, id, label and required disclosure
Each negative control changes one input in memory and must make a stated check fail for the stated item only.
"""
import argparse
import copy
import gzip
import hashlib
import json
import re
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GRAPHS = ["D3630", "D3634", "D3651", "D3658"]
EV = ["archived", "1TeV"]
ORD7 = [-4, -3, -2, -1, 0, 1, 2]
ORD5 = [-4, -3, -2, -1, 0]
EVENTS = "benchmarks/gg-nl0-one-loop-products-stage2/fixtures/events.json"
EVENTS_SHA = "59512d210b1d032ae0ef36d19ef51e146fb3b06b1459abbe1fd73706565a6200"
SHORT = {"D3630": "Q2; R1", "D3651": "Q2; R1", "D3634": "Q2; P6 NinjaRS <= 1.9e-11 G at archived; R1",
         "D3658": "Q2; P6 TIRust 1.2e-13 G + NinjaRS 9.8e-11 G at archived; R1"}
README_STATEMENTS = ["576/576", "R1", "approved", "Q2", "P6", "pySecDec", "float_roundtrip", "not run under rusage",
                     "ε¹ is not delivered", "python3 -B -I verify.py", "Claude Opus 5.5", "claude-opus-5-5", "partial-with-label",
                     "release with label", "archived 500 GeV", "1 TeV", "structural zeros", "6.8e-16", "3.7e-14"]
_L = "|".join(a + a for a in "CJOQLHAEPFGNIKBMD")
PRIV_RE = re.compile(("/sh" + "ared/|/ho" + "me/|/com" + "mon/|/t" + "mp/|~" + "/|claude-acc" + "ount|native-camp" + "aign|"
                      "chec" + "ks/|wck" + "ey|licen[cs]e.?key|(?<![A-Za-z0-9])(" + _L + "|Ne" + "on)(?![A-Za-z0-9])|\\x40[A-Za-z]").encode())
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")
# the user and host names are matched by sha256 of 8-letter words so that neither appears in this file
NAME_SHA = {"c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc", "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0"}
WORD8_RE = re.compile(rb"[a-z]{8}")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def private(b):
    if PRIV_RE.search(b):
        return True
    if any(hashlib.sha256(w).hexdigest() in NAME_SHA for w in set(WORD8_RE.findall(b.lower()))):
        return True
    return any(re.search(rb"[a-z]", m) and re.search(rb"[A-Z]", m) and re.search(rb"[0-9]", m) for m in SUFFIX_RE.findall(b))


def c(z):
    return complex(z[0], z[1])


class Ctx:
    def __init__(self):
        self.override = {}
        self.prov = self.j("fixtures/provenance.json")
        self.rv = self.j("fixtures/release-values.json")
        self.rt = self.j("fixtures/release-table.json")
        self.ident = self.j("fixtures/identity.json")
        self.s1 = self.j("fixtures/records/producer-step1.json")
        self.s2 = self.j("fixtures/records/producer-step2.json")
        self.rev = self.j("fixtures/records/independent-review.json")
        self.gf = {e: self.j(f"fixtures/producer/step2/graphs-final-{e}.json") for e in EV}
        self.gm = {e: self.j(f"fixtures/producer/step1/graphs-main-{e}.json") for e in EV}
        self.fq = {e: self.j(f"fixtures/producer/step2/fq-v2-{e}.json") for e in EV}
        self.amf = {e: self.j(f"fixtures/producer/step2/amf-v2-{e}.json") for e in EV}
        self.q2 = self.j("fixtures/producer/step2/q2.json")
        self.dv = {e: self.j(f"fixtures/review/final2/values-{e}.json") for e in EV}
        self.cmpx = self.j("fixtures/review/compare.redacted.json")
        self.psd = self.j("fixtures/review/psd-values.redacted.json")
        self.tests = self.j("fixtures/review/tests.json")
        self.events = json.loads((ROOT / EVENTS).read_bytes())

    def raw(self, rel):
        if rel in self.override:
            return self.override[rel]
        p = HERE / rel
        if not p.is_file() and (HERE / (rel + ".gz")).is_file():
            p = HERE / (rel + ".gz")
        b = p.read_bytes()
        return gzip.decompress(b) if p.suffix == ".gz" else b

    def j(self, rel):
        return json.loads(self.raw(rel))


# ============================================================================================ checks
def check_manifest(ctx, out):
    lines = (HERE / "MANIFEST.sha256").read_text().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines if ln.strip()}
    files = {str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts}
    files -= {"MANIFEST.sha256", "results.json"}
    mism = sorted(k for k, h in listed.items() if (HERE / k).is_file() and sha((HERE / k).read_bytes()) != h)
    unl, miss = sorted(files - set(listed)), sorted(set(listed) - files)
    content = ctx.prov["shipped_content_sha256"]
    cbad = sorted(k for k, h in content.items() if sha(ctx.raw(k[:-3] if k.endswith(".gz") else k)) != h)
    out["manifest"] = {"pass": not (mism or unl or miss or cbad), "compared": len(listed) + len(content),
                       "measured": {"files": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss,
                                    "provenance_content_mismatches": cbad, "results_json": "checked by regeneration, not by hash"}}
    return mism + unl + miss + cbad


def check_pins(ctx, out):
    bad, n = [], 0
    s1, s2, rv = ctx.s1["record"], ctx.s2["record"], ctx.rev["record"]
    recs = ctx.prov["records"]
    orig = {"producer_step1": ctx.s1["original_sha256"], "producer_step2": ctx.s2["original_sha256"],
            "independent_review": ctx.rev["original_sha256"]}
    for k, v in recs.items():
        n += 1
        if orig[k] != v["sha256"]:
            bad.append("record extract " + k)
    for what, got, want in [("step-2 record cites step 1", s2["step1_record"]["sha256"], orig["producer_step1"]),
                            ("review cites step 1", rv["mm_records"]["step1"]["sha256"] if "mm_records" in rv else None, orig["producer_step1"]),
                            ("review cites step 2", rv["mm_records"]["step2"]["sha256"] if "mm_records" in rv else None, orig["producer_step2"]),
                            ("step-1 prereg", s1["preregistration"]["sha256"], ctx.prov["preregistration"]["sha256"]),
                            ("step-2 prereg", s2["preregistration"]["sha256"], ctx.prov["preregistration"]["sha256"]),
                            ("review cites prereg", rv["mm_records"]["preregistration"]["sha256"], ctx.prov["preregistration"]["sha256"])]:
        n += 1
        if got != want:
            bad.append(what)
    for sh, info in ctx.prov["producer_files"].items():
        n += 1
        rel = sh[:-3] if sh.endswith(".gz") else sh
        b = ctx.raw(rel)
        if "sha256" in info:
            p = info["producer_path"]
            cited = s2["code"]["outputs"].get(p) if p.startswith("out/step2/") else s1["code"]["outputs_sha256"].get(p)
            if not (sha(b) == info["sha256"] == cited):
                bad.append(rel)
        else:
            if not (info["original_sha256"] == ctx.prov["preregistration"]["sha256"] and info["original_sha256"].encode() in b.split(b"\n", 1)[0]):
                bad.append(rel)
    fs = rv["files_sha256"]
    for sh, info in ctx.prov["reviewer_files"].items():
        n += 1
        rel = sh[:-3] if sh.endswith(".gz") else sh
        b = ctx.raw(rel)
        key = "<private directory>/" + info["reviewer_path"]
        if "sha256" in info:
            if not (sha(b) == info["sha256"] and fs.get(key) == info["sha256"]):
                bad.append(rel)
        else:
            want = rv["preregistration"]["sha256"] if info["reviewer_path"] == "PREREG.md" else fs.get(key)
            head = json.loads(b).get("original_sha256") if rel.endswith(".json") else b.split(b"\n", 1)[0].decode()
            if not (info["original_sha256"] == want and want and want in head):
                bad.append(rel)
    for ln in ctx.raw("fixtures/review/final2/FROZEN.sha256").decode().splitlines():
        h, p = ln.split("  ", 1)
        if p.startswith("out/final2/"):
            n += 1
            if sha(ctx.raw("fixtures/review/final2/" + p.split("/")[-1])) != h:
                bad.append("FROZEN " + p)
    n += 1
    eb = (ROOT / EVENTS).read_bytes()
    if not (sha(eb) == EVENTS_SHA == s1["inputs"]["events"][1] == ctx.prov["public_inputs"][EVENTS]):
        bad.append("public events")
    out["pins"] = {"pass": not bad, "compared": n, "measured": {"items": n, "mismatches": bad}}
    return bad


def mt_of(ctx, e):
    ev = ctx.events[e]
    return ev["mt_GeV"] if "mt_GeV" in ev else float(Fraction(ev["mt"]))


def block_names(ctx):
    return sorted(ctx.rv["graphs"][GRAPHS[0]]["events"]["archived"]["blocks"])


def check_release_values(ctx, out):
    bad, n = [], 0
    s2 = ctx.s2["record"]["graphs"]
    for g in GRAPHS:
        r = ctx.rv["graphs"][g]
        ids = {r["stable_id"], s2[g]["stable_id"], ctx.rt["graphs"][g]["stable_id"]} | {ctx.gf[e]["graphs"][g]["stable_id"] for e in EV}
        if len(ids) != 1 or r["factor_pair"] != s2[g]["factor_pair"] or r["cell"] != "gg-two_loop_born-0":
            bad.append(g + ": identity")
        for e in EV:
            if ctx.gf[e]["mt_GeV"] != mt_of(ctx, e) or ctx.gm[e]["mt_GeV"] != mt_of(ctx, e):
                bad.append(e + ": m_t")
            T = ctx.gf[e]["graphs"][g]["routes"]["T|FQ"]
            if T["complete_max_order"] != 0 or T["orders"] != ORD7:
                bad.append(f"{g}|{e}: route orders")
            bl = r["events"][e]["blocks"]
            if sorted(bl) != sorted(T["blocks"]) or sorted(bl) != sorted(s2[g]["events"][e]["blocks"]) or len(bl) != 8:
                bad.append(f"{g}|{e}: blocks")
                continue
            for b in bl:
                for i, o in enumerate(ORD5):
                    n += 1
                    v = bl[b]["value"][i]
                    if not (v == s2[g]["events"][e]["blocks"][b]["value"][i] == T["blocks"][b][ORD7.index(o)]):
                        bad.append(f"{g}|{e}|{b}|{o}")
            if r["events"][e]["max_abs_f"] != max(abs(c(z)) for x in bl.values() for z in x["value"]):
                bad.append(f"{g}|{e}: max_abs_f")
    out["release_values"] = {"pass": not bad, "compared": n,
                             "measured": {"values": n, "mismatches": bad[:20], "n_mismatches": len(bad),
                                          "m_t_GeV": {e: mt_of(ctx, e) for e in EV}}}
    return sorted({x.split("|")[0] if "|" in x else x for x in bad}) if bad else []


def u_components(R, b):
    T, N = R["T|FQ"], R["N|FQ"]
    vt = [T["blocks"][b][ORD7.index(o)] for o in ORD5]
    Gm = max(abs(c(z)) for z in vt)
    comp = {"lib_T_vs_N": [abs(c(T["blocks"][b][ORD7.index(o)]) - c(N["blocks"][b][ORD7.index(o)])) for o in ORD5],
            "ulp": [max(abs(c(R[v + "|FQ"]["blocks"][b][ORD7.index(o)]) - c((T if v[0] == "T" else N)["blocks"][b][ORD7.index(o)]))
                        for v in ("T_ulpp", "T_ulpm", "N_ulpp", "N_ulpm")) for o in ORD5],
            "oeps_FQ_vs_AMF": [abs(c(T["blocks"][b][ORD7.index(o)]) - c(R["T|AMF"]["blocks"][b][ORD7.index(o)])) for o in ORD5],
            "floor": [1e-12 * Gm] * 5}
    u = [sum(comp[k][i] for k in comp if k != "floor") + comp["floor"][i] for i in range(5)]
    return comp, u, Gm


def check_u_rule(ctx, out):
    bad, n, share = [], 0, {"lib_T_vs_N": 0, "ulp": 0, "oeps_FQ_vs_AMF": 0, "floor": 0}
    umax = 0.0
    for g in GRAPHS:
        for e in EV:
            R = ctx.gf[e]["graphs"][g]["routes"]
            for b, x in ctx.rv["graphs"][g]["events"][e]["blocks"].items():
                comp, u, Gm = u_components(R, b)
                for i, o in enumerate(ORD5):
                    n += 1
                    if x["u"][i] != u[i] or any(x["u_components"][k][i] != comp[k][i] for k in comp):
                        bad.append(f"{g}|{e}|{b}|{o}")
                    share[max(comp, key=lambda k: comp[k][i])] += 1
                    umax = max(umax, u[i] / Gm)
    out["u_rule"] = {"pass": not bad, "compared": n,
                     "measured": {"entries": n, "mismatches": bad[:20], "n_mismatches": len(bad), "largest_component_count": share,
                                  "max_u_over_G": umax,
                                  "rule": "u = lib_T_vs_N + ulp + oeps_FQ_vs_AMF + 1e-12 G (G = max |value| of the block), exact float recomputation"}}
    return bad


def check_structural_zeros(ctx, out):
    bad, n = [], 0
    for g in GRAPHS:
        for e in EV:
            for b, x in ctx.rv["graphs"][g]["events"][e]["blocks"].items():
                for i, o in enumerate(ORD5):
                    n += 1
                    z = x["value"][i]
                    if (o <= -2) != (z == [0.0, 0.0]):
                        bad.append(f"{g}|{e}|{b}|{o}")
    out["structural_zeros"] = {"pass": not bad, "compared": n,
                               "measured": {"entries": n, "violations": bad, "rule": "eps^-4..eps^-2 exactly 0; eps^-1, eps^0 nonzero"}}
    return bad


def check_step1(ctx, out):
    bad, n, mx = [], 0, 0.0
    s1 = ctx.s1["record"]["graphs"]
    for g in GRAPHS:
        for e in EV:
            R = ctx.gm[e]["graphs"][g]["routes"]
            T, N = R["T"], R["N"]
            ordA = [-4, -3, -2, -1, 0]
            for b, x in s1[g]["events"][e]["blocks"].items():
                vt = [T["blocks"][b][ordA.index(o)] for o in ORD5[:4]]
                vn = [N["blocks"][b][ordA.index(o)] for o in ORD5[:4]]
                Gm = max(abs(c(z)) for z in vt)
                upre = [max(abs(c(a) - c(m)), 1e-12 * Gm) for a, m in zip(vt, vn)]
                ulp = []
                for o in ORD5[:4]:
                    dev = 0.0
                    for v in ("T_ulpp", "T_ulpm", "N_ulpp", "N_ulpm"):
                        base = T if v.startswith("T") else N
                        dev = max(dev, abs(c(R[v]["blocks"][b][ordA.index(o)]) - c(base["blocks"][b][ordA.index(o)])))
                    ulp.append(dev)
                u = [max(a, d) for a, d in zip(upre, ulp)]
                n += 4
                if x["value"] != vt or x["u"] != u:
                    bad.append(f"{g}|{e}|{b}")
                v2 = ctx.rv["graphs"][g]["events"][e]["blocks"][b]["value"]
                G2 = max(abs(c(z)) for z in v2)
                mx = max(mx, abs(c(x["value"][3]) - c(v2[3])) / G2)
                if any(x["value"][i] != [0.0, 0.0] for i in range(3)):
                    bad.append(f"{g}|{e}|{b}: step-1 zeros")
    rec = ctx.s2["record"]["checks"]["record_A_consistency_eps_minus1_max_rel_to_G"]
    if mx != rec or mx > 2e-13:
        bad.append("step1 vs step2 at eps^-1")
    out["step1"] = {"pass": not bad, "compared": n,
                    "measured": {"values": n, "mismatches": bad, "max_abs_step1_minus_step2_over_G_eps-1": mx,
                                 "producer_record_states": rec,
                                 "note": "step 1 parsed event momenta without float_roundtrip (fixed in step 2); step-1 values are not released"}}
    return bad


def p6_measure(ctx):
    res = {}
    for e in EV:
        for g in GRAPHS:
            R = ctx.gm[e]["graphs"][g]["routes"]
            for v in ("T_ulpp", "T_ulpm", "N_ulpp", "N_ulpm"):
                base = R["T"] if v[0] == "T" else R["N"]
                worst = 0.0
                for b in base["blocks"]:
                    Gm = max(abs(c(base["blocks"][b][i])) for i in range(4))
                    for i in range(4):
                        worst = max(worst, abs(c(R[v]["blocks"][b][i]) - c(base["blocks"][b][i])) / Gm)
                res[(e, g, v)] = worst
    return res


def check_p6(ctx, out):
    bad = []
    m = p6_measure(ctx)
    tmax = max(v for k, v in m.items() if k[2][0] == "T")
    nmax = max(v for k, v in m.items() if k[2][0] == "N")
    wt = sorted([list(k) + [v] for k, v in m.items() if k[2][0] == "T" and v > 1e-13])
    wn = sorted([list(k) + [v] for k, v in m.items() if k[2][0] == "N" and v > 1e-12])
    fails = {f["rule"]: f for f in ctx.s1["record"]["failed_or_unmet_first"] if f["rule"].startswith("P6 (")}
    ft, fn = fails["P6 (TIRust, snapped, +-1 ulp)"], fails["P6 (NinjaRS, +-1 ulp on shift components)"]
    if ft["measured_max"] != tmax or sorted(map(list, ft["where"])) != [[a, b, cc, d] for a, b, cc, d in wt]:
        bad.append("P6 TIRust record")
    if fn["measured_max"] != nmax or sorted(map(list, fn["where"])) != [[a, b, cc, d] for a, b, cc, d in wn]:
        bad.append("P6 NinjaRS record")
    over = {x[1] for x in wt + wn}
    for g in GRAPHS:
        lab = [x for x in ctx.rt["graphs"][g]["labels"] if "P6" in x]
        if (g in over) != bool(lab):
            bad.append(g)
            continue
        if lab:
            t = lab[0]
            qt = re.search(r"TIRust ([0-9.]+e-[0-9]+) G", t)
            qn = re.search(r"NinjaRS up to ([0-9.]+e-[0-9]+) G", t)
            mt_ = max(v for k, v in m.items() if k[1] == g and k[2][0] == "T" and k[0] == "archived")
            mn_ = max(v for k, v in m.items() if k[1] == g and k[2][0] == "N" and k[0] == "archived")
            if qn is None or qn.group(1) != "%.1e" % mn_ or (mt_ > 1e-13) != (qt is not None) or (qt and qt.group(1) != "%.1e" % mt_):
                bad.append(g)
    out["p6"] = {"pass": not bad, "compared": len(m),
                 "measured": {"TIRust_max_over_G": tmax, "NinjaRS_max_over_G": nmax, "TIRust_over_1e-13": wt, "NinjaRS_over_1e-12": wn,
                              "graphs_with_P6_label": sorted(over), "mismatches": bad,
                              "rule": "max over blocks and graph orders eps^-4..eps^-1 of |variant - base| / G (step-1 output)"}}
    return bad


def q2_rows(ctx):
    KEYS = ["0000", "1000", "0100", "0010", "0001"]
    rows = []
    for e in EV:
        for t in ctx.fq[e]["triangles"]:
            a = [x for x in ctx.amf[e]["triangles"] if x.get("shifts") == t["shifts"] and x.get("m2") == t["m2"]][0]
            orders = a["orders"]
            i1, i0 = orders.index(1), orders.index(0)
            vd = min((x["verified_digits"] or 0) for x in a["integrals"])
            mags = [max(abs(complex(float(cc[0]), float(cc[1]))) for p, cc in x["coefficients"].items() if int(p) == 1) for x in a["integrals"]]
            c1, c2 = t["per_massless_corner"][0], t["per_massless_corner"][1]
            sc = max(abs(complex(*c1["moments"][k][1])) for k in KEYS)
            for k in KEYS:
                q = complex(*c1["moments"][k][1])
                qb = complex(*c2["moments"][k][1])
                r = complex(*a["moments_raw"][k][i1])
                u_fq = max(abs(q - qb), c1["diag"]["abs_err_JK"], 1e-14 * abs(q))
                u_amf = max(10.0 ** (-vd) * sum(mags) * (abs(r) / max(abs(complex(*a["moments_raw"]["0000"][i1])), 1e-300) + 1.0), 1e-14 * abs(r))
                d = abs(q - r)
                rows.append({"event": e, "users": t["users"], "moment": k, "FQ_eps1": [q.real, q.imag], "AMF_eps1": [r.real, r.imag],
                             "absdiff_eps1": d, "u_FQ": u_fq, "u_AMF": u_amf, "rel_to_scale": d / sc,
                             "pass": d <= u_fq + u_amf and d <= 1e-8 * sc})
    return rows


def check_q2_and_oeps(ctx, out):
    bad = []
    rows = q2_rows(ctx)
    shipped = ctx.q2["rows"]
    for r, s in zip(rows, shipped):
        if any(r[k] != s[k] for k in r):
            bad.append("q2 row %s %s %s" % (r["event"], "/".join(r["users"]), r["moment"]))
    if len(rows) != len(shipped):
        bad.append("q2 rows")
    fail = [r for r in rows if not r["pass"]]
    ratio = max(r["absdiff_eps1"] / (r["u_FQ"] + r["u_AMF"]) for r in rows)
    summ = ctx.s2["record"]["checks"]["Q2_route1_vs_route2_Oeps"]
    if summ["n_fail"] != len(fail) or summ["max_absdiff_over_combined_u"] != ratio or any(r["event"] != "1TeV" for r in fail):
        bad.append("Q2 summary")
    psd = ctx.psd["content"]
    pa, pf, t41 = 0.0, 0.0, {}
    for r in rows:
        if r["moment"] != "0000":
            continue
        for g in r["users"]:
            p = psd[f"{g} at {r['event']}"]["tri_c0"]["orders"]["1"]
            z = complex(p[0], p[1])
            da, df = abs(z - c(r["AMF_eps1"])), abs(z - c(r["FQ_eps1"]))
            pa, pf = max(pa, da), max(pf, df)
            if g in ("D3634", "D3658") and r["event"] == "1TeV":
                t41 = {"psd_minus_AMF": da, "psd_minus_FQ": df}
    if pa > 1e-14:
        bad.append("pySecDec vs AMF")
    out["q2_and_oeps"] = {"pass": not bad, "compared": len(rows) + 8,
                          "measured": {"q2_rows": len(rows), "q2_failing": [[r["event"], r["users"], r["moment"], r["absdiff_eps1"] / (r["u_FQ"] + r["u_AMF"])] for r in fail],
                                       "max_absdiff_over_combined_u": ratio, "max_absdiff_eps1": max(r["absdiff_eps1"] for r in rows),
                                       "pySecDec_scalar_C0_eps1_max_abs_vs_AMF": pa, "pySecDec_scalar_C0_eps1_max_abs_vs_FQ": pf,
                                       "T41_1TeV": t41, "mismatches": bad,
                                       "units": "m_t = 1, mu = m_t, measure d^Dl/(i pi^(D/2)); only the scalar moment 0000 is compared with pySecDec"}}
    return bad


NEG = ["N1_flip_gggg", "N2_drop_structure3", "N3a_eps1_moments_x(1+1e-4)", "N3b_eps1_moments_zero"]


def review_rows(ctx):
    rows, negs = [], {}
    mm2, mm1 = ctx.s2["record"]["graphs"], ctx.s1["record"]["graphs"]
    for ev in EV:
        dd = ctx.dv[ev]["graphs"]
        for g in GRAPHS:
            V = dd[g]["values"]
            for b in sorted(V["T"]["blocks"]):
                T = [c(z) for z in V["T"]["blocks"][b]]
                N = [c(z) for z in V["N"]["blocks"][b]]
                G = max(abs(z) for z in T)
                perr = [0.0] * 5
                for nm in ("tri_c0", "tri_kq1", "tri_kq2"):
                    for cc in (0, 1):
                        P = [c(z) for z in V[f"perr:{nm}:{cc}"]["blocks"][b]]
                        for k in range(5):
                            perr[k] += abs(P[k] - T[k])
                e = [abs(T[k] - N[k]) + (perr[k] if k == 4 else 0.0) for k in range(5)]
                for step, M, n in (("v2", mm2, 5), ("A", mm1, 4)):
                    mb = M[g]["events"][ev]["blocks"][b]
                    mv = [c(z) for z in mb["value"]]
                    u = mb["u"]
                    for k in range(n):
                        d = abs(T[k] - mv[k])
                        tol = max(3 * u[k], 3 * e[k], 1e-12 * G)
                        rows.append({"step": step, "graph": g, "event": ev, "block": b, "order": k - 4,
                                     "the reviewer": [T[k].real, T[k].imag], "the producer": [mv[k].real, mv[k].imag],
                                     "abs_diff": d, "diff_over_G": d / G, "u_producer": u[k], "e_reviewer": e[k], "T": tol,
                                     "agree": d <= tol, "u_covers": d <= u[k] + e[k], "u_alone_covers": d <= u[k]})
                mb = mm2[g]["events"][ev]["blocks"][b]
                mv = [c(z) for z in mb["value"]]
                u = mb["u"]
                for neg in NEG:
                    X = [c(z) for z in V[neg]["blocks"][b]]
                    r = [abs(X[k] - mv[k]) / max(3 * u[k], 3 * e[k], 1e-12 * G) for k in range(5)]
                    nn = negs.setdefault(neg, {"min_ratio_eps0": 1e300, "max_ratio_eps-1": 0, "min_ratio_any": 1e300})
                    nn["min_ratio_eps0"] = min(nn["min_ratio_eps0"], r[4])
                    nn["max_ratio_eps-1"] = max(nn["max_ratio_eps-1"], r[3])
                    nn["min_ratio_eps-1"] = min(nn.get("min_ratio_eps-1", 1e300), r[3])
    return rows, negs


def check_reviewer_comparison(ctx, out):
    rows, _ = review_rows(ctx)
    shipped = ctx.cmpx["content"]["per_value"]
    diff = [i for i, (a, b) in enumerate(zip(rows, shipped)) if a != b]
    notagree = ["%s|%s|%s|%s|%d" % (r["step"], r["graph"], r["event"], r["block"], r["order"]) for r in rows if not r["agree"]]
    notcov = [i for i, r in enumerate(rows) if not r["u_alone_covers"]]
    cC = ctx.rev["record"]["comparison_C"]
    mg = max(r["diff_over_G"] for r in rows)
    mu = max(r["abs_diff"] / r["u_producer"] for r in rows)
    bad = notagree + (["rows differ from the reviewer's comparison file"] if diff or len(rows) != len(shipped) else []) + \
        (["count"] if len(rows) != 576 or cC["n_values"] != 576 or cC["n_agree"] != 576 else []) + \
        (["u coverage"] if notcov else []) + (["max diff/G"] if mg != cC["max_diff_over_G"] else [])
    out["reviewer_comparison"] = {"pass": not bad, "compared": len(rows),
                                  "measured": {"values": len(rows), "agree": len(rows) - len(notagree), "u_producer_alone_covers": len(rows) - len(notcov),
                                               "max_abs_diff_over_G": mg, "max_abs_diff_over_u": mu,
                                               "max_abs_diff_over_T": max(r["abs_diff"] / r["T"] for r in rows),
                                               "rows_differing_from_reviewer_file": len(diff), "failures": bad[:20],
                                               "rule": "agree iff |reviewer - producer| <= T = max(3 u_producer, 3 e_reviewer, 1e-12 G) (pre-registered C)"}}
    return notagree if notagree else bad


def check_reviewer_negatives(ctx, out):
    _, negs = review_rows(ctx)
    rec = ctx.rev["record"]["negative_controls_D"]
    bad = [k for k in NEG if negs[k] != rec[k]]
    bad += [k for k in NEG if negs[k]["min_ratio_eps0"] < 100]
    bad += [k for k in NEG[:2] if negs[k]["min_ratio_eps-1"] < 100]
    out["reviewer_negatives"] = {"pass": not bad, "compared": len(NEG), "measured": {"ratios": negs, "mismatches": bad,
                                 "rule": "ratio = |X - producer| / T; must be >= 100 at eps^0 (all) and eps^-1 (N1, N2)"}}
    return bad


def check_review_record(ctx, out):
    r = ctx.rev["record"]
    bad = []
    a1 = r["checks"]["A1_ward"]
    t = ctx.tests
    tv = dict(t)
    tv["ward_ggg_ttbar_per_GeV_of_replaced_energy"] = max(x["worst_so_far_per_GeV_of_replaced_energy"] for x in t["ward_ggg_ttbar_trials"])
    for k in a1:
        if tv.get(k) != a1[k]:
            bad.append("tests.json " + k)
    unnorm = [a1["ward_born_archived"], a1["ward_born_1TeV"], a1["ward_ggg_ttbar"]]
    dimless = [a1["ward_born_archived_per_GeV_of_replaced_energy"], a1["ward_born_1TeV_per_GeV_of_replaced_energy"],
               a1["ward_ggg_ttbar_per_GeV_of_replaced_energy"]]
    if not (min(unnorm) > 1e-12 and "%.1e" % min(unnorm) == "1.4e-12" and "%.1e" % max(unnorm) == "5.6e-12" and max(dimless) <= 1.1e-14 * 1.02):
        bad.append("A1 numbers")
    if not (a1["N1_ward_ggg_ttbar_flipped_gggg"] > 100 and a1["N2_ward_ggg_ttbar_dropped_structure3"] > 100):
        bad.append("A1 negative controls")
    st = {g: r["release_table"][g]["status"] for g in GRAPHS}
    if set(st.values()) != {"release-with-label"}:
        bad.append("statuses")
    out["review_record"] = {"pass": not bad, "compared": len(a1) + 4,
                            "measured": {"statuses": st, "A1_unnormalised": unnorm, "A1_dimensionless_per_GeV": dimless,
                                         "A1_limit_preregistered": 1e-12, "mismatches": bad,
                                         "R1": "the A1 ratio as pre-registered is not dimensionless; the coordinator approved deviation R1"}}
    return bad


def check_release_table(ctx, out):
    bad = []
    rt, rv = ctx.rt["graphs"], ctx.rev["record"]["release_table"]
    if sorted(rt) != GRAPHS:
        bad.append("graphs")
    for g in GRAPHS:
        t, r = rt[g], rv[g]
        ok = (t["status"] == r["status"] == "release-with-label" and t["labels"] == r["labels"] and t["stable_id"] == r["stable_id"]
              and t["factor_pair"] == r["factor_pair"] and t["cell"] == r["cell"] == "gg-two_loop_born-0" and t["label_short"] == SHORT[g]
              and t["orders_released"] == ORD5 and t["orders_not_delivered"] == [1] and t["dashboard_proposed"] == "partial-with-label")
        ok = ok and sum("Q2" in x for x in t["labels"]) == 1 and sum("deviation R1" in x for x in t["labels"]) == 1
        ok = ok and t["stable_id"] == ctx.rv["graphs"][g]["stable_id"]
        idr = ctx.ident["dashboard_rows"].get(g)
        ok = ok and idr is not None and idr["graph_id"] == t["stable_id"] and idr["name"] == g and t["dashboard_before"] == idr["status"] == "not_started"
        if not ok:
            bad.append(g)
    if ctx.ident["same_name_or_id_elsewhere"]:
        bad.append("collision")
    out["release_table"] = {"pass": not bad, "compared": len(GRAPHS) * 12,
                            "measured": {"graphs": len(rt), "statuses": {g: rt[g]["status"] for g in GRAPHS},
                                         "labels_per_graph": {g: len(rt[g]["labels"]) for g in GRAPHS}, "mismatches": bad,
                                         "dashboard_snapshot": ctx.ident["dashboard_snapshot"]}}
    return bad


def check_hygiene(ctx, out, extra=None):
    hits, n = [], 0
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts or p.name in ("verify.py", "results.json"):
            continue
        n += 1
        b = p.read_bytes()
        if p.suffix == ".gz":
            b = gzip.decompress(b)
        if extra and p.name == extra[0]:
            b += extra[1]
        if private(b):
            hits.append(str(p.relative_to(HERE)))
    out["hygiene"] = {"pass": not hits, "compared": n, "measured": {"files": n, "hits": hits,
                      "not_scanned": "verify.py (holds the patterns), results.json (generated)"}}
    return hits


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    miss = [x for x in GRAPHS + [ctx.rt["graphs"][g]["stable_id"] for g in GRAPHS] + list(SHORT.values()) if x not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": 3 * len(GRAPHS) + len(README_STATEMENTS),
                     "measured": {"names_ids_labels_missing": miss, "statements_missing": missn}}
    return miss + missn


# ============================================================================================ negative controls
def controls(ctx):
    out = {}

    def ctl(name, target, change, must_fail, got, want):
        out[name] = {"target": target, "change": change, "check_that_must_fail": must_fail, "failures": got,
                     "failed_for_stated_reason": got == want}

    B = "mt|helicity|raw"
    c1 = copy.copy(ctx)
    c1.rv = copy.deepcopy(ctx.rv)
    z = c1.rv["graphs"]["D3634"]["events"]["archived"]["blocks"][B]["value"][4]
    z[0] *= 1 + 1e-9
    ctl("corrupt_one_value", ["D3634", "archived", B, "eps^0"], "Re x (1 + 1e-9)", "release_values, that graph only",
        check_release_values(c1, {}), ["D3634"])
    c1 = copy.copy(ctx)
    c1.rv = copy.deepcopy(ctx.rv)
    c1.rv["graphs"]["D3658"]["events"]["1TeV"]["blocks"]["1|helicity|exp"]["u"][3] *= 0.5
    ctl("shrink_one_u", ["D3658", "1TeV", "1|helicity|exp", "eps^-1"], "u x 0.5", "u_rule, that entry only",
        check_u_rule(c1, {}), ["D3658|1TeV|1|helicity|exp|-1"])
    c1 = copy.copy(ctx)
    c1.gf = dict(ctx.gf)
    c1.gf["archived"] = copy.deepcopy(ctx.gf["archived"])
    R = c1.gf["archived"]["graphs"]["D3658"]["routes"]
    for v in ("T_ulpp", "T_ulpm", "N_ulpp", "N_ulpm"):
        R[v + "|FQ"] = R[("T" if v[0] == "T" else "N") + "|FQ"]
    got = check_u_rule(c1, {})
    ctl("drop_ulp_variants", ["D3658", "archived"], "+-1 ulp variant routes replaced by their base routes (ulp component -> 0)",
        "u_rule, for exactly the entries of that graph-event with a nonzero ulp component",
        got, ["D3658|archived|%s|%d" % (b, o) for b in block_names(ctx) for i, o in enumerate(ORD5)
              if ctx.rv["graphs"]["D3658"]["events"]["archived"]["blocks"][b]["u_components"]["ulp"][i] > 0])
    c1 = copy.copy(ctx)
    c1.rv = copy.deepcopy(ctx.rv)
    c1.rv["graphs"]["D3651"]["events"]["1TeV"]["blocks"]["1|helicity_ref_top|raw"]["value"][2] = [1e-30, 0.0]
    ctl("nonzero_structural_zero", ["D3651", "1TeV", "1|helicity_ref_top|raw", "eps^-2"], "0 -> 1e-30", "structural_zeros",
        check_structural_zeros(c1, {}), ["D3651|1TeV|1|helicity_ref_top|raw|-2"])
    c1 = copy.copy(ctx)
    c1.events = copy.deepcopy(ctx.events)
    c1.events["1TeV"]["mt_GeV"] = 173.3
    ctl("wrong_m_t_at_1TeV", "1TeV", "m_t = 173.3 GeV instead of 175 GeV", "release_values (m_t)", check_release_values(c1, {}), ["1TeV: m_t"])
    c1 = copy.copy(ctx)
    c1.dv = dict(ctx.dv)
    c1.dv["1TeV"] = copy.deepcopy(ctx.dv["1TeV"])
    Vd = c1.dv["1TeV"]["graphs"]["D3630"]["values"]
    G = max(abs(c(z)) for z in Vd["T"]["blocks"]["mt|helicity_ref_top|exp"])
    for route in Vd:
        if not route.startswith("N1") and not route.startswith("N2") and not route.startswith("N3"):
            Vd[route]["blocks"]["mt|helicity_ref_top|exp"][4][1] += 1e-9 * G
    ctl("perturb_one_reviewer_value", ["D3630", "1TeV", "mt|helicity_ref_top|exp", "eps^0"], "Im + 1e-9 G in every reviewer route (T, N, pySecDec-error routes)",
        "reviewer_comparison, that value only", check_reviewer_comparison(c1, {}), ["v2|D3630|1TeV|mt|helicity_ref_top|exp|0"])
    c1 = copy.copy(ctx)
    c1.amf = dict(ctx.amf)
    c1.amf["1TeV"] = copy.deepcopy(ctx.amf["1TeV"])
    for t in c1.amf["1TeV"]["triangles"]:
        if "D3634" in t.get("users", []) or t.get("shifts") == [x for x in ctx.fq["1TeV"]["triangles"] if "D3634" in x["users"]][0]["shifts"]:
            i1 = t["orders"].index(1)
            t["moments_raw"]["0000"][i1][0] += 1e-12
    ctl("bias_AMF_scalar_eps1", ["T41", "1TeV", "moment 0000", "eps^1"], "Re + 1e-12", "q2_and_oeps (pySecDec vs AMF, and the Q2 rows)",
        check_q2_and_oeps(c1, {}), ["q2 row 1TeV D3634/D3658 0000", "Q2 summary", "pySecDec vs AMF"])
    c1 = copy.copy(ctx)
    c1.rt = copy.deepcopy(ctx.rt)
    c1.rt["graphs"]["D3630"]["labels"] = [x for x in c1.rt["graphs"]["D3630"]["labels"] if "R1" not in x]
    ctl("drop_R1_label", "D3630", "the R1 label removed", "release_table, that graph only", check_release_table(c1, {}), ["D3630"])
    c1 = copy.copy(ctx)
    c1.rt = copy.deepcopy(ctx.rt)
    c1.rt["graphs"]["D3658"]["labels"] = [x for x in c1.rt["graphs"]["D3658"]["labels"] if "P6" not in x]
    ctl("drop_P6_label", "D3658", "the P6 label removed", "p6, that graph only", check_p6(c1, {}), ["D3658"])
    c1 = copy.copy(ctx)
    c1.rt = copy.deepcopy(ctx.rt)
    g1, g2 = c1.rt["graphs"]["D3630"], c1.rt["graphs"]["D3651"]
    g1["stable_id"], g2["stable_id"] = g2["stable_id"], g1["stable_id"]
    ctl("swap_two_stable_ids", ["D3630", "D3651"], "release-table ids swapped", "release_table", check_release_table(c1, {}), ["D3630", "D3651"])
    c1 = copy.copy(ctx)
    rel = "fixtures/producer/step2/graphs-final-archived.json"
    b = bytearray(ctx.raw(rel))
    i = b.index(b"0.", len(b) // 2)
    b[i + 3] = ord("1") if b[i + 3] != ord("1") else ord("2")
    c1.override = {rel: bytes(b)}
    ctl("flip_one_byte_of_a_producer_file", rel, "one digit changed", "pins, that file only", check_pins(c1, {}), [rel])
    ctl("private_path_in_a_record", "records/producer-step2.json", "a home-directory path appended", "hygiene",
        check_hygiene(ctx, {}, ("producer-step2.json.gz", b" /ho" b"me/someone/x")), ["fixtures/records/producer-step2.json.gz"])
    return out


def run():
    ctx = Ctx()
    out = {}
    for f in (check_manifest, check_pins, check_release_values, check_u_rule, check_structural_zeros, check_step1, check_p6,
              check_q2_and_oeps, check_reviewer_comparison, check_reviewer_negatives, check_review_record, check_release_table,
              check_hygiene, check_readme):
        f(ctx, out)
    ctl = controls(ctx)
    return {"schema": "pp-tth/gg-nl0-gggg-one-loop-products/results/v1",
            "package": "gg n_l^0 four-gluon-vertex one-loop products D3630, D3634, D3651, D3658 (eps^-4..eps^0, both events, 8 blocks)",
            "checks": out, "controls": ctl,
            "summary": {"checks": len(out), "checks_passed": sum(1 for v in out.values() if v["pass"]),
                        "items_compared": sum(v["compared"] for v in out.values()),
                        "controls": len(ctl), "controls_failed_for_stated_reason": sum(1 for v in ctl.values() if v["failed_for_stated_reason"])}}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="write results.json (release steward)")
    a = ap.parse_args()
    res = run()
    text = json.dumps(res, indent=1, ensure_ascii=False) + "\n"
    for k, v in res["checks"].items():
        print("%-20s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", json.dumps(v.get("measured", ""), ensure_ascii=False)[:160]))
    for k, v in res["controls"].items():
        print("control %-34s %s" % (k, "fails as required" if v["failed_for_stated_reason"] else "DID NOT FAIL AS REQUIRED  " + json.dumps(v["failures"])[:200]))
    s = res["summary"]
    print("checks %d/%d passed, %d items compared; controls %d/%d failed for the stated reason"
          % (s["checks_passed"], s["checks"], s["items_compared"], s["controls_failed_for_stated_reason"], s["controls"]))
    ok = s["checks_passed"] == s["checks"] and s["controls_failed_for_stated_reason"] == s["controls"]
    path = HERE / "results.json"
    if a.write:
        path.write_text(text)
        print("wrote results.json sha256 %s" % hashlib.sha256(text.encode()).hexdigest())
    else:
        same = path.exists() and path.read_text() == text
        print("results.json regenerated identically (sha256 %s)" % hashlib.sha256(text.encode()).hexdigest() if same else "results.json DIFFERS from this run")
        ok = ok and same
    print("VERIFY: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
