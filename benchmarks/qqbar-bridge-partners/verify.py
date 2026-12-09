"""Verifier for the twelve q qbar -> t tbar H s-channel light-bubble partners.  Standard library only.

  python -B verify.py               # all checks on the shipped files
  python -B verify.py --self-test   # also prove that deliberate corruptions of results.json are rejected
  python -B verify.py --rerun DIR   # also compare fresh re-runs in DIR (see run.sh) with the shipped fixtures

Checks (results.json is tested on its own content; the rebuild check ties it to the shipped fixtures):
  files       every file listed in provenance.json has its recorded sha256
  rebuild     build.py regenerates results.json byte for byte from fixtures/
  census      12 unique directed IDs; 5 flavour copies each (pdg 1..5, flavour 1 = parent);
              60 unique copies; 87-route partition; disjoint from the 11 top-current chains
  sums        graphs -> groups -> selections -> total, per order, raw and exp
  zeros       eps^-4 and 2Im eps^-3 vanish (analytically exact) within delta
  poles       eps^-3 is scale independent, identical in raw and exp, and comes from the Abelian vertex only
  exp         exp = raw x exp(2 gamma_E eps) order by order
  scale       raw(mu^2 = m_t^2) = (m_t^2/1 GeV^2)^{2 eps} raw(mu^2 = 1 GeV^2) through eps^0
  analytic    native vs closed form per graph and per selection, within delta
  five        five-flavour total = 5 x one flavour; copies identical to parents
  positive    eps^0 decomposition by Pi_q order sums to the analytic eps^0 of each group
  oracle      every total within delta of the review's independent 60-digit oracle; delta floor >= 2e-15
  checks      controls pass with their thresholds; MadLoop, literature and Z3 comparisons
"""
import copy
import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build  # noqa: E402  (standard library only)

GAMMA_E = 0.57721566490153286060651209
ORD = build.ORDERS
PHYS = slice(0, 5)                      # eps^-4 .. eps^0
REL = 1e-14                             # relative slack for re-summation in binary64
FLAV = {1, 2, 3, 4, 5}


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


def cplx(d):
    return [complex(a, b) for a, b in zip(d["2Re"], d["2Im"])]


def scale_of(vals):
    return max(abs(x) for x in vals)


def check_files(prov):
    for rel, h in prov["package_sha256"].items():
        p = HERE / rel
        need(p.exists(), f"missing file {rel}")
        need(hashlib.sha256(p.read_bytes()).hexdigest() == h, f"sha256 mismatch {rel}")
    return len(prov["package_sha256"])


def check_rebuild(res_text):
    need(build.dumps(build.build()) == res_text, "results.json differs from build.py output")


def check_census(R, cen):
    ids = list(R["graphs"])
    need(len(ids) == 12 and len(set(ids)) == 12, "need 12 unique directed IDs")
    need(sorted(ids) == sorted(cen["partners_one"]), "graph IDs differ from census partners")
    groups = {}
    copies = []
    for gid, g in R["graphs"].items():
        groups[g["group"]] = groups.get(g["group"], 0) + 1
        fl = [c["flavour_pdg"] for c in g["five_flavour_copies"]]
        need(sorted(fl) == sorted(FLAV), f"{gid}: flavours {fl}")
        need([c["id"] for c in g["five_flavour_copies"] if c["flavour_pdg"] == 1] == [gid], f"{gid}: flavour-1 copy is not the parent")
        need(g["incoming_vertex_selection"] in (None, "abelian", "non_abelian"), "bad incoming selection label")
        need((g["incoming_vertex_selection"] is None) != (g["s_channel_bubble_selection"] is None), f"{gid}: must be in exactly one selection family")
        need(g["s_channel_only"] is True, f"{gid}: not s-channel only")
        copies += [c["id"] for c in g["five_flavour_copies"]]
    need(groups == {"incoming_vertex_abelian": 2, "incoming_vertex_nonabelian": 2, "gluon_bubble": 4, "ghost_bubble": 4},
         f"group counts {groups}")
    need(len(copies) == 60 and len(set(copies)) == 60, "need 60 unique five-flavour copies")
    cls = cen["one_flavour_classes"]
    need(sum(cls.values()) == 87 == cen["one_flavour_routes"], "87-route partition")
    need(cls["chain:Vq0|Bq|T1"] == 11 and cls["coupled"] == 56, "11 top-current chains and 56 coupled")
    t1 = {x["id"] for x in cen["bridge_bubble_one"] if x["class"] == "chain:Vq0|Bq|T1"}
    need(len(t1) == 11 and not (t1 & set(ids)), "12 overlap the 11 top-current chains")
    need(not cen["five_to_one_unmatched"], "unmatched five-flavour routes")
    for gid in ids:
        need(R["graphs"][gid]["born_diagram"] in ("H next to t", "H next to tbar"), "Born diagram label")


def check_values(R):
    n = 0
    for key, blk in R["values"].items():
        for conv in ("raw", "exp"):
            b = blk[conv]
            tot = cplx(b["total"]["central"])
            sc = scale_of(tot)
            dl = b["total"]["delta"]
            # graphs -> selections -> total
            for name, gs in build.SELECTIONS.items():
                sel = b["selections"][name]
                sg = [g for g in R["graphs"] if R["graphs"][g]["group"] in gs]
                need(sorted(sel["graphs"]) == sorted(sg), f"{key} {conv} {name}: graph list")
                s = [sum(c) for c in zip(*[cplx(b["graphs"][g]) for g in sg])]
                for o, (x, y) in enumerate(zip(s, cplx(sel["central"]))):
                    need(abs(x - y) <= REL * sc, f"{key} {conv} {name} eps^{ORD[o]}: graphs do not sum to selection")
                # native vs analytic within delta
                for o, (x, y) in enumerate(zip(cplx(sel["central"]), cplx(sel["analytic"]))):
                    need(abs((x - y).real) <= sel["delta"]["2Re"][o] * (1 + 1e-12) and abs((x - y).imag) <= sel["delta"]["2Im"][o] * (1 + 1e-12),
                         f"{key} {conv} {name} eps^{ORD[o]}: |native-analytic| > delta")
                    need(sel["delta"]["2Re"][o] <= 1e-12 * scale_of(cplx(sel["analytic"])) + 1e-30, f"{key} {conv} {name}: delta too large")
            for o, (x, y) in enumerate(zip(cplx(b["selections"]["all_12"]["central"]), tot)):
                need(abs(x - y) <= REL * sc, f"{key} {conv}: selections do not sum to total at eps^{ORD[o]}")
            for o, (x, y) in enumerate(zip(tot, cplx(b["total"]["analytic"]))):
                need(abs((x - y).real) <= dl["2Re"][o] * (1 + 1e-12) and abs((x - y).imag) <= dl["2Im"][o] * (1 + 1e-12),
                     f"{key} {conv} eps^{ORD[o]}: total outside delta of the closed form")
            # exact zeros (eps^-4; 2Im eps^-3)
            need(abs(tot[0].real) <= dl["2Re"][0] and abs(tot[0].imag) <= dl["2Im"][0], f"{key} {conv}: eps^-4 not zero")
            need(abs(tot[1].imag) <= dl["2Im"][1], f"{key} {conv}: 2Im eps^-3 not zero")
            # eps^-3 only from the Abelian vertex (soft double pole x UV pole)
            ab = cplx(b["selections"]["incoming_vertex_abelian"]["central"])
            need(abs(ab[1] - tot[1]) <= REL * sc + dl["2Re"][1], f"{key} {conv}: eps^-3 not purely Abelian")
            # five flavours
            t5 = cplx(b["five_flavour_total"])
            for o in range(5):
                need(abs(t5[o] - 5 * tot[o]) <= 5 * REL * sc, f"{key} {conv}: five-flavour total != 5 x one at eps^{ORD[o]}")
            n += 1
        need(blk["five_flavour_max_copy_minus_parent_raw"] <= REL * scale_of(cplx(blk["raw"]["total"]["central"])),
             f"{key}: five-flavour copies differ from parents")
        need(blk["five_flavour_graphs_evaluated"] == 60, f"{key}: 60 five-flavour graphs")
        need(blk["born_rel_diff_native_vs_traces"] <= 1e-14, f"{key}: native Born vs traces")
        for gid, r in blk["raw"]["graph_max_rel_native_minus_analytic"].items():
            need(r <= 1e-13, f"{key} {gid}: native vs closed form {r:.1e}")
        # exp = raw x exp(2 gamma_E eps)
        raw, ex = cplx(blk["raw"]["total"]["central"]), cplx(blk["exp"]["total"]["central"])
        dr, de = blk["raw"]["total"]["delta"], blk["exp"]["total"]["delta"]
        for o in range(len(ORD)):
            pred = sum(raw[o - j] * (2 * GAMMA_E) ** j / math.factorial(j) for j in range(0, o + 1))
            tol = sum(math.hypot(dr["2Re"][o - j], dr["2Im"][o - j]) * (2 * GAMMA_E) ** j / math.factorial(j) for j in range(o + 1)) \
                + math.hypot(de["2Re"][o], de["2Im"][o]) + REL * scale_of(raw)
            need(abs(pred - ex[o]) <= tol, f"{key}: exp != raw x exp(2 gamma_E eps) at eps^{ORD[o]}")
        # eps^-3 identical in raw and exp
        need(abs(raw[1] - ex[1]) <= dr["2Re"][1] + de["2Re"][1], f"{key}: eps^-3 differs between raw and exp")
    # scale conversion between mu^2 = m_t^2 and mu^2 = 1 GeV^2 (raw), through eps^0
    for ev in R["events"]:
        hi, lo = R["values"][f"{ev}|mu=mt"], R["values"][f"{ev}|mu2=1GeV2"]
        L = 2 * math.log(hi["mu2_GeV2"] / lo["mu2_GeV2"])
        a, b = cplx(hi["raw"]["total"]["central"]), cplx(lo["raw"]["total"]["central"])
        da, db = hi["raw"]["total"]["delta"], lo["raw"]["total"]["delta"]
        for o in range(5):
            pred = sum(b[o - j] * L ** j / math.factorial(j) for j in range(o + 1))
            tol = sum(math.hypot(db["2Re"][o - j], db["2Im"][o - j]) * abs(L) ** j / math.factorial(j) for j in range(o + 1)) \
                + math.hypot(da["2Re"][o], da["2Im"][o]) + REL * max(scale_of(a), scale_of(b)) * abs(L) ** 3
            need(abs(pred - a[o]) <= tol, f"{ev}: (mu^2)^(2eps) scale conversion fails at eps^{ORD[o]}")
        need(abs(a[1] - b[1]) <= da["2Re"][1] + db["2Re"][1], f"{ev}: eps^-3 is scale dependent")
    return n


def check_positive_order(R):
    for key, blk in R["values"].items():
        dec = blk["eps0_decomposition_raw"]
        b = blk["raw"]["selections"]
        sc = scale_of(cplx(blk["raw"]["total"]["central"]))
        for grp in ("incoming_vertex_abelian", "incoming_vertex_nonabelian", "gluon_bubble", "ghost_bubble"):
            s = sum(complex(v["2Re"], v["2Im"]) for v in dec[grp].values())
            a = cplx(b[grp]["analytic"])[4]
            need(abs(s - a) <= 1e-12 * sc, f"{key} {grp}: Pi_q-order decomposition does not sum to the analytic eps^0")
        po = blk["positive_order_term_raw"]
        x = sum(complex(dec[g]["Pi_q[-1] x X[1]"]["2Re"], dec[g]["Pi_q[-1] x X[1]"]["2Im"])
                for g in ("incoming_vertex_abelian", "incoming_vertex_nonabelian", "gluon_bubble", "ghost_bubble"))
        need(abs(x - complex(po["2Re"], po["2Im"])) <= REL * sc, f"{key}: positive-order total")
        t0 = cplx(blk["raw"]["total"]["central"])[4]
        need(abs(po["fraction_of_eps0_2Re"] - po["2Re"] / t0.real) <= 1e-12, f"{key}: positive-order fraction")


def check_oracle(R, orc):
    """Review R1: every total must lie within its delta of the independent 60-digit oracle, and the delta floor
    must be at least 2e-15 of the largest physical coefficient."""
    need(orc["source_sha256"] == R["review_oracle60_coverage"]["source_sha256"], "oracle fixture / results mismatch")
    need(len(orc["oracle60"]) == 8, "oracle covers 8 blocks")
    for key, o in orc["oracle60"].items():
        ev, slab, conv = key.split("|")
        t = R["values"][f"{ev}|{slab}"][conv]["total"]
        ana = cplx(t["analytic"])
        floor = 2e-15 * max(abs(v) for v in ana[1:5])
        for k, (re_, im_) in o.items():
            i = ORD.index(int(k.replace("eps^", "")))
            need(t["delta"]["2Re"][i] >= floor * (1 - 1e-12) and t["delta"]["2Im"][i] >= floor * (1 - 1e-12), f"{key} {k}: delta below 2e-15 floor")
            need(abs(t["central"]["2Re"][i] - re_) <= t["delta"]["2Re"][i] and abs(t["central"]["2Im"][i] - im_) <= t["delta"]["2Im"][i],
                 f"{key} {k}: native outside delta of the 60-digit oracle")


def check_controls_and_external(R):
    for ev, e in R["events"].items():
        need(e["controls_all_pass"] is True, f"{ev}: controls")
        nat, ana = e["controls"]["native"], e["controls"]["analytic"]
        must_change = [k for k in nat if k.startswith(("N1", "N3"))] + [k for k in ana if k[:2] in ("A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8")] \
            + [k for k in ana if k.startswith("A9") and "graph" in k]
        must_hold = [k for k in nat if k.startswith(("N2", "N4", "N5"))] + [k for k in ana if k.startswith("A0")] \
            + [k for k in ana if k.startswith("A9") and "sum" in k]
        for k in must_change:
            need((nat.get(k, ana.get(k))) > 1e-6, f"{ev}: control {k} not detected")
        for k in must_hold:
            need((nat.get(k, ana.get(k))) < 1e-12, f"{ev}: invariance {k} broken")
        need(len(must_change) >= 11 and len(must_hold) >= 5, f"{ev}: control set incomplete")
    x = R["external_checks"]
    lit = x["literature_form_factor_GHM2005"]
    need(set(lit) == {"-2", "-1", "0", "1"} and max(v["diff"] for v in lit.values()) < 1e-30, "literature form factor")
    z = x["z3_feynman_gauge_poles"]
    need(abs(z["gluon"] - 19 / 4) < 1e-13 and abs(z["ghost"] - 1 / 4) < 1e-13 and abs(z["quark"] + 2 / 3) < 1e-13, "Z3 poles")
    ml = x["madloop"]
    need(sorted(ml) == sorted(f"{f}|{e}" for f in ("vertex", "selfen") for e in ("archived", "authors1tev")),
         f"MadLoop rows {sorted(ml)}")
    for k, row in ml.items():
        need(row["helicities"] == 16 and row["born_rel_diff"] < 1e-14, f"MadLoop {k}: Born")
        need(len(row["orders"]) == 6, f"MadLoop {k}: orders")
        for o, v in row["orders"].items():
            if v["analytic_zero"]:
                need(v["max_abs_over_born_helicity"] < 1e-13, f"MadLoop {k} {o}: analytic zero not reproduced")
            else:
                need(v["max_rel_helicity"] < 1e-11, f"MadLoop {k} {o}: per-helicity rel {v['max_rel_helicity']:.1e}")


ORC = None


def run_all(R, cen):
    check_census(R, cen)
    n = check_values(R)
    check_positive_order(R)
    check_controls_and_external(R)
    check_oracle(R, ORC)
    return n


def self_test(R, cen):
    g0 = sorted(R["graphs"])[0]
    gv = [g for g in R["graphs"] if R["graphs"][g]["group"] == "incoming_vertex_nonabelian"][0]
    k0 = "archived|mu=mt"

    def m_sign(r):
        r["values"][k0]["raw"]["graphs"][g0]["2Re"][4] *= -1

    def m_total(r):
        r["values"][k0]["raw"]["total"]["central"]["2Re"][4] *= 1 + 1e-9

    def bump(r, key, conv, o, x, comp="2Re"):
        """Add x at order o consistently to one Abelian-vertex graph and every aggregate containing it."""
        v = r["values"][key][conv]
        ga = [g for g in r["graphs"] if r["graphs"][g]["group"] == "incoming_vertex_abelian"][0]
        v["graphs"][ga][comp][o] += x
        for name, gs in build.SELECTIONS.items():
            if "incoming_vertex_abelian" in gs:
                v["selections"][name]["central"][comp][o] += x
                v["selections"][name]["analytic"][comp][o] += x
        v["total"]["central"][comp][o] += x
        v["total"]["analytic"][comp][o] += x
        v["five_flavour_total"][comp][o] += 5 * x
        if conv == "raw" and "graphs_analytic" in v:
            v["graphs_analytic"][ga][comp][o] += x

    def m_exp(r):                          # consistent everywhere except exp != raw x exp(2 gamma_E eps)
        bump(r, k0, "exp", 3, 1e-9)

    def m_scale(r):                        # raw and exp consistent with each other, but not with mu^2 = m_t^2
        bump(r, "archived|mu2=1GeV2", "raw", 3, 1e-9)
        for j in range(0, 3):
            bump(r, "archived|mu2=1GeV2", "exp", 3 + j, 1e-9 * (2 * GAMMA_E) ** j / math.factorial(j))

    def m_dup(r):
        r["graphs"][g0]["five_flavour_copies"][1]["id"] = r["graphs"][g0]["five_flavour_copies"][2]["id"]

    def m_flav(r):
        r["graphs"][g0]["five_flavour_copies"][4]["flavour_pdg"] = 2

    def m_group(r):
        r["graphs"][gv]["group"] = "incoming_vertex_abelian"

    def m_delta(r):
        r["values"][k0]["raw"]["total"]["delta"]["2Re"][4] = 0.0
        r["values"][k0]["raw"]["total"]["analytic"]["2Re"][4] += 1e-18

    def m_zero(r):                         # consistent nonzero 2Im eps^-3 (analytically exact zero)
        bump(r, k0, "raw", 1, 1e-12, "2Im")

    def m_five(r):
        r["values"][k0]["raw"]["five_flavour_total"]["2Re"][4] *= 0.8

    def m_pos(r):
        r["values"][k0]["positive_order_term_raw"]["2Re"] *= 1.1

    def m_dec(r):
        r["values"][k0]["eps0_decomposition_raw"]["gluon_bubble"]["Pi_q[-1] x X[1]"]["2Re"] = 0.0

    def m_ctl(r):
        r["events"]["archived"]["controls"]["analytic"]["A6_one_loop_factors_truncated_at_eps0"] = 1e-9

    def m_inv(r):
        r["events"]["authors1tev"]["controls"]["native"]["N4_longitudinal_top_current_over_physical"] = 1e-3

    def m_born(r):
        r["values"][k0]["born_rel_diff_native_vs_traces"] = 1e-6

    def m_lit(r):
        r["external_checks"]["literature_form_factor_GHM2005"]["0"]["diff"] = 1e-6

    def m_madloop(r):
        r["external_checks"]["madloop"]["vertex|archived"]["orders"]["2Re_eps0"]["max_rel_helicity"] = 3e-9

    def m_oracle(r):                       # the producer's old delta rule at eps^0 (still >= |native - closed form|)
        t = r["values"]["archived|mu=mt"]["exp"]["total"]   # the block the review flagged
        a = cplx(t["analytic"])
        t["delta"]["2Re"][4] = max(abs(t["central"]["2Re"][4] - a[4].real), 4e-16 * max(abs(v) for v in a))   # producer's old rule

    def m_drop(r):
        del r["graphs"][g0]

    muts = {"graph sign": m_sign, "total eps^0": m_total, "exp normalisation": m_exp, "mu^2 = 1 eps^-1": m_scale,
            "duplicate five-flavour ID": m_dup, "flavour label": m_flav, "selection label": m_group,
            "zero delta": m_delta, "exact-zero order": m_zero, "five-flavour total": m_five,
            "positive-order total": m_pos, "positive-order decomposition": m_dec, "control A6 undetected": m_ctl,
            "invariance N4 broken": m_inv, "Born overlap": m_born, "literature": m_lit, "MadLoop": m_madloop, "delta floor (R1)": m_oracle, "dropped graph": m_drop}
    expect = {"delta floor (R1)": "2e-15 floor", "exp normalisation": "exp != raw", "mu^2 = 1 eps^-1": "scale conversion", "exact-zero order": "2Im eps^-3 not zero"}
    caught = {}
    for name, f in muts.items():
        r = copy.deepcopy(R)
        f(r)
        try:
            run_all(r, cen)
            caught[name] = None
        except (Fail, KeyError, IndexError, ValueError, ZeroDivisionError) as e:
            caught[name] = str(e)[:90]
    missed = [k for k, v in caught.items() if v is None or (k in expect and expect[k] not in v)]
    for k, v in caught.items():
        print(f"  self-test {k:32s} -> {'REJECTED: ' + v if v else 'MISSED'}")
    need(not missed, f"self-test corruptions not rejected: {missed}")
    return len(muts)


TIMING_KEYS = {"seconds", "block_seconds", "graphwise_wall", "total_wall", "total_cpu", "born_seconds"}


def _strip(d):
    if isinstance(d, dict):
        return {k: _strip(v) for k, v in d.items() if k not in TIMING_KEYS}
    if isinstance(d, list):
        return [_strip(x) for x in d]
    return d


def check_rerun(d):
    """Fresh outputs of run.sh must equal the shipped fixtures exactly (timings excluded)."""
    d = Path(d)
    pairs = {"census-partners.json": "census-partners.json"}
    for n in ("analytic", "archived-one", "authors1tev-one", "archived-five", "authors1tev-five",
              "controls-archived", "controls-authors1tev"):
        pairs[f"{n}.json"] = f"run-{n}.json.gz"
    done = []
    for mine, fx in pairs.items():
        if not (d / mine).exists():
            continue
        need(_strip(build.rd(d / mine)) == _strip(build.rd(HERE / "fixtures" / fx)), f"rerun {mine} differs from fixtures/{fx}")
        done.append(mine)
    need(done, f"no rerun outputs found in {d}")
    return done


def main(argv):
    res_text = (HERE / "results.json").read_text()
    R = json.loads(res_text)
    cen = build.rd(HERE / "fixtures" / "census-partners.json")
    global ORC
    ORC = build.rd(HERE / "fixtures" / "review-oracle60.json")
    prov = json.loads((HERE / "provenance.json").read_text())
    try:
        nf = check_files(prov)
        print(f"files: {nf} sha256 match")
        check_rebuild(res_text)
        print("rebuild: results.json identical to build.py output")
        n = run_all(R, cen)
        print(f"census, sums, zeros, poles, exp, scale, analytic, five, positive-order, controls, external, 60-digit oracle: pass ({n} event/scale/normalisation blocks)")
        if "--rerun" in argv:
            done = check_rerun(argv[argv.index("--rerun") + 1])
            print(f"rerun: {len(done)} fresh outputs identical to fixtures (timings excluded): {', '.join(done)}")
        if "--self-test" in argv:
            k = self_test(R, cen)
            print(f"self-test: {k} of {k} corruptions rejected")
    except Fail as e:
        print("FAIL:", e)
        return 1
    print("ALL PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
