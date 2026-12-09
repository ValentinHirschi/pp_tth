"""Complete grouped native-247 row on native masks 23 and 86 = T1 sectors 89 and 90, rows T1[20] and T1[21], at the 500 GeV point.

From the tracked exact Q(eps) coefficients (coefficients.json.gz), the fresh-field modular share ledgers (ledger.json.gz),
the literal T1 tables (paper-tables.json), the transport-free scalar anchor (anchor.json, written by scalar_anchor.py),
the sanitized producer/cluster/reviewer evidence (evidence.json.gz) and the tracked repository inputs (D0409 transports
s4/s0, the e951f88 native planar master bank and its events, the scalar-request kinematics, the released five-line
fixture and the released S95 fixture), this script

  * derives the crossing of native 247 onto T1 223, native 23 -> T1 sector 89 -> row 20 and native 86 -> T1 sector 90
    -> row 21, the 36 rows below T1 223, the source census {215, 183, 119} / {246, 215, 119}, the mids
    {55, 87, 151} / {87, 118, 214}, the D4-unreachable supersets and the routing;
  * checks the literal basis.m rows: X23 = (1 - 5 eps + 6 eps^2) UNIT23 = T1[20]/eps^2 (rootless, undotted) and
    X86 = c21 D3dot86 = T1[21]/eps^3 with c21 = qsq - v15 + v23 = s + t14 - 1 = Q^2 - (Q - p1)^2 exactly at all three
    events, and the archived four-vectors;
  * checks the CRT reconstruction threshold M > 2 H^2 of all four fits;
  * re-evaluates the exact coefficients modulo the ledger primes: complete class = sum of the same-order single-source
    shares (default, other pivoting, other 247 ordering), doubled / omitted / mixed-order counterexamples, non-feeding
    parents (exact zero shares), single-parent mid routing, dropped mids, and the modular pole files (the eps^-2 poles of
    the k-ordering 119 and 246 shares of X86 cancel; the complete coefficient starts at eps^-1);
  * compares the mid functions of 87, 151 and 214 exactly with the released five-line fixture;
  * contracts the complete class with the T1 masters (s4, s0, the e951f88 bank and the scalar anchor; both flavours,
    total/induced/direct, raw orders, exp(2 gamma_E eps), transport radii), with the explicit zeros and first poles;
  * regenerates the binary64 top-mass alternative series (float(173.3) in the explicit 1/m_t prefactor) and
    reproduces the reviewer's wrong constant as a corruption;
  * forms the signed spin / orientation ledger (total kind) and re-scores the reviewer's raw-packet induced/direct split;
  * runs the S95/D0409 convention control and the contraction-level negative controls, counts the public row union,
    compares with the producer and the reviewer, scans for private strings, and compares everything with the tracked
    projections.json (or writes one with --output).

Public code dependency: the exact-algebra, basis.m parser and crossing helpers of
reduction/sector247_common_native165/release.py and its build.py sanitizer (both pinned in provenance.json).

Run from anywhere (Python >= 3.11 with mpmath):
    python -B -I reduction/sector247_common_native23_86/release.py
    python -B -I reduction/sector247_common_native23_86/release.py --output OUT_DIR/projections.json
"""
import argparse
import ast
import gzip
import hashlib
import importlib.util
import json
import math
import re
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PKG = "reduction/sector247_common_native23_86"
DEP = "reduction/sector247_common_native165"


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


R165 = _load("native165_release", ROOT / DEP / "release.py")
B165 = _load("native165_build", ROOT / DEP / "build.py")
ReleaseError, check, digits, mpq, lines = R165.ReleaseError, R165.check, R165.digits, R165.mpq, R165.lines
rat, pmul, padd, radd, rmul_poly, rational_equal = R165.rat, R165.pmul, R165.padd, R165.radd, R165.rmul_poly, R165.rational_equal
laurent, mod_eval, with_exp = R165.laurent, R165.mod_eval, R165.with_exp
mp.mp.dps = 50

INPUTS = {
    "table": "benchmarks/two-loop-D0409-matched-masters.json",
    "alternate": "benchmarks/two-loop-D0409-independent-sources.json",
    "events": "benchmarks/oracle/native_planar/events.json",
    "bank_archived": "benchmarks/oracle/native_planar/bank-archived.json.gz",
    "bank_fresh": "benchmarks/oracle/native_planar/bank-fresh.json.gz",
    "bank_paper1": "benchmarks/oracle/native_planar/bank-paper1.json.gz",
    "requests": "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json",
    "five_line": "reduction/sector247_common_five_line/coefficients.json.gz",
    "s95": "reduction/fixtures/two-loop-gg-d0409-complete-95-ordinary.json.gz",
}
CODE_DEPENDENCIES = (f"{DEP}/release.py", f"{DEP}/build.py")
LOCAL = ("coefficients.json.gz", "ledger.json.gz", "paper-tables.json", "producer.json", "review.json", "anchor.json",
         "evidence.json.gz")
EVIDENCE_PRODUCER = "checks/native-campaign/gg-common-native23-86-Sfwrqqxk"
EVIDENCE_REVIEW = "checks/native-campaign/post-maintenance-20261209T0909Z/gg-common-native23-86-independent-20261209T1740Z"
EVIDENCE_MILESTONES = "checks/native-campaign/post-maintenance-20261209T0909Z/milestones"
MT_DEC = Q(1733, 10)
MT_BIN64 = Q(3048725841497293, 17592186044416)           # float(173.3).as_integer_ratio()
MT_FROZEN_WRONG = Q(4877960949324185, 281474976710656)   # the reviewer's hard-coded "binary64" constant (17.33 GeV)
FLAVOURS = ("n_l^1", "n_l^0")
KINDS = ("total", "induced", "direct")
SOURCES = ("s4", "s0", "bank", "anchor")
EVENTS = ("archived", "fresh", "paper1")
TOP = 247
# target -> (T1 row, T1 sector, eps power of the basis.m factor, raw direction name)
TARGETS = {"23": (20, 89, 2, "X23"), "86": (21, 90, 3, "X86")}
EXPECTED_LINE_MAP = {1: 1, 2: 4, 3: 5, 5: 7, 6: 8, 7: 2, 8: 3}
EXPECTED_CENSUS = {"23": {"sources": [215, 183, 119], "mids": [55, 87, 151], "unreachable": [31],
                          "routing": {55: [183, 119], 87: [215, 119], 151: [215, 183]}},
                   "86": {"sources": [246, 215, 119], "mids": [87, 118, 214], "unreachable": [94],
                          "routing": {87: [215, 119], 118: [246, 119], 214: [246, 215]}}}
MIDS = {"23": ("87", "151"), "86": ("87", "214")}
WORD = {"23": [1, 1, 1, 0, 1, 0, 0, 0, 0, 0, 0], "86": [0, 1, 2, 0, 1, 0, 1, 0, 0, 0, 0]}


# ----------------------------------------------------------------------------------------------- inputs
def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_inputs(root=ROOT, here=HERE):
    prov = json.loads((here / "provenance.json").read_text())
    pinned = prov["repository_inputs"]
    data = {"provenance": prov}
    for rel in CODE_DEPENDENCIES:
        check(sha256(root / rel) == pinned[rel], f"code dependency digest changed: {rel}")
    for key, rel in INPUTS.items():
        check(sha256(root / rel) == pinned[rel], f"input digest changed: {rel}")
        raw = (root / rel).read_bytes()
        data[key] = json.loads(gzip.decompress(raw) if rel.endswith(".gz") else raw)
    for name in LOCAL:
        check(sha256(here / name) == pinned[f"{PKG}/{name}"], f"release fixture digest changed: {name}")
        raw = (here / name).read_bytes()
        data[name.split(".")[0]] = json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)
    return data


def evidence(data, rel):
    f = data["evidence"]["files"][rel]
    if "duplicate_of" in f:
        f = data["evidence"]["files"][f["duplicate_of"]]
    return json.loads(f["text"]) if rel.endswith(".json") else f["text"]


def rec(data, q, f, col, kind, name=None):
    return data["coefficients"]["records"][f"{q}|{f}|{col}|{kind}|{name or TARGETS[q][3]}"]


# ----------------------------------------------------------------------------------------------- structure
def structure(data):
    tables = dict(data["paper-tables"], radicands={})
    cross = R165.crossing(dict(data, **{"paper-tables": tables}))
    lm = cross["map"]
    check(lm == EXPECTED_LINE_MAP, "line map differs")
    topo = {int(r): v for r, v in tables["topologies"].items()}
    check(len(topo) == 111, "basis.m must have 111 T1 rows")

    def tsec(v):
        check(all(x in (0, 1) for x in v[:8]) and v[8:] == [0, 0, 0], "T1 topology with dots or numerators")
        return sum(1 << i for i, x in enumerate(v[:8]) if x)

    sec = lambda m: sum(1 << (lm[k] - 1) for k in lines(m))
    check(4 not in lines(TOP) and sec(TOP) == 223, "native 247 does not map onto T1 223")
    below = sorted(r for r, v in topo.items() if tsec(v) & ~223 == 0 and tsec(v) != 223)
    check(len(below) == 36, f"{len(below)} T1 rows below T1 223")
    out = {"crossing": cross, "rows_below_T1_223": below, "targets": {}}
    cen = evidence(data, f"{EVIDENCE_PRODUCER}/census/census.json")
    for q, (row, tsector, _, _) in TARGETS.items():
        m = int(q)
        check(sec(m) == tsector, f"native {q} maps to T1 sector {sec(m)}")
        rows = sorted(r for r, v in topo.items() if tsec(v) == tsector)
        check(rows == [row], f"T1 sector {tsector} rows are {rows}")
        daughters = [TOP & ~(1 << (k - 1)) for k in lines(TOP)]
        sources = sorted((d for d in daughters if d & m == m), reverse=True)
        supersets = sorted(m | (1 << (k - 1)) for k in range(1, 9) if not m >> (k - 1) & 1)
        mids = [s for s in supersets if s & TOP == s]
        unreach = [s for s in supersets if s & TOP != s and s.bit_count() == 5]
        routing = {s: sorted((d for d in sources if d & s == s), reverse=True) for s in mids}
        e = EXPECTED_CENSUS[q]
        check(sources == e["sources"] and mids == e["mids"] and unreach == e["unreachable"] and routing == e["routing"],
              f"census of {q}: {sources} {mids} {unreach} {routing}")
        check(all(4 in lines(u) for u in unreach), "unreachable supersets must contain D4")
        cfg = evidence(data, f"{EVIDENCE_PRODUCER}/cfg/cfg{q}.json")
        check(sorted(map(int, cfg["sources"]), reverse=True) == sources, f"chain sources of {q} differ from the census")
        check({int(k): sorted(map(int, v["from"]), reverse=True) for k, v in cfg["mid"].items()} == routing,
              f"chain mid routing of {q} differs")
        ct = cen["targets"][q]
        check(ct["sources"] == sources and ct["T1_sector"] == tsector, f"producer census of {q} differs")
        check(sorted(int(x) for x in ct["five_line_masks_between"]) == mids, f"producer census mids of {q} differ")
        nm = data["coefficients"]["native_masters"][q]
        check(sorted(map(int, nm["chain_sources"]), reverse=True) == sources, f"fixture chain sources of {q} differ")
        check(nm["target"] == [[x if i != 2 else 1 for i, x in enumerate(WORD[q])]], f"native master of {q} is not UNIT{q}")
        check(nm["mid"][str(mids[0] if q == "23" else 118)] == [], "the k-triangle mid must be master-free")
        out["targets"][q] = {"native_lines": [f"D{k}" for k in lines(m)], "T1_rho": sorted(lm[k] for k in lines(m)),
                             "T1_sector": tsector, "T1_rows": rows, "six_line_daughters_of_247": daughters,
                             "sources_containing_target": sources, "five_line_supersets": supersets,
                             "mids_reachable_from_247": mids,
                             "unreachable_contain_D4": {str(u): "contains D4, which native 247 lacks" for u in unreach},
                             "routing": {str(k): v for k, v in routing.items()},
                             "native_master": nm["target"], "mid_masters": nm["mid"],
                             "nf247_word_cells_of_sources": {o: {str(s): cen["nf247"][o]["masks_all"][str(s)] for s in sources}
                                                             for o in ("k", "kalt")},
                             "feeding_observed_by_producer": evidence(data, f"{EVIDENCE_MILESTONES}/gg-common-native23-86.json")["census"]["feeding_actually_observed"]}
    return out


def literal_basis(data, st):
    tables = dict(data["paper-tables"], radicands={})
    table = data["table"]
    chart = [Q(x) for x in table["top_crossed_paper_chart"]]
    check(table["ordering"] == ["v12", "v23", "v34", "v45", "v15", "mt²", "q²"], "unexpected chart ordering")
    v12, v23, v34, v45, v15, mt2, qsq = chart
    c21 = qsq - v15 + v23
    check(c21 == Q(13514190191011047, 2251799813685248), "c21 differs from the released crossed-chart value")
    inv = {v: k for k, v in st["crossing"]["map"].items()}
    check(inv[5] == 3, "z5 must be native D3")
    _, t20 = R165.row_terms(tables, 20, chart)
    _, t21 = R165.row_terms(tables, 21, chart)
    check(len(t20) == 1 and len(t21) == 1, "rows 20 and 21 must be single monomials")
    (m20,), (m21,) = t20.values(), t21.values()
    check(not m20.roots and not m20.dots and m20.c == {2: 1, 3: -5, 4: 6}, "T1[20] != (1-3e)(1-2e) e^2 (rootless, undotted)")
    check(not m21.roots and m21.dots == {"z5": -1} and m21.c == {3: c21}, "T1[21] != e^3 (qsq - v15 + v23)/z5")
    for q, x in (("23", [[WORD["23"], ["1", "-5", "6"]]]), ("86", [[WORD["86"], [str(c21)]]])):
        for tag in ("", "-alt", "-kalt", "-spinT", "-plus246" if q == "23" else "-plus183",
                    "-from55only119" if q == "23" else "-from118only119"):
            cfg = evidence(data, f"{EVIDENCE_PRODUCER}/cfg/cfg{q}{tag}.json")["targets"][q]
            check(cfg["X"] == x and "Y" not in cfg, f"chain direction of cfg{q}{tag} is not the literal one")
    unc = [Q(x) for x in table["native_paper_chart"]]
    c21_unc = unc[6] - unc[4] + unc[1]
    check(c21_unc != c21, "uncrossed c21 must differ")
    events = {}
    for ev in EVENTS:
        e = data["events"][ev]
        h, s, t13, t14, t23_, t24 = (Q(x) for x in e["native"])
        ch = [Q(x) for x in e["chart"]]
        check([Q(x) for x in data[f"bank_{ev}"]["chart_v12_v23_v34_v45_v15_mt2_q2"]] == ch, f"{ev}: bank chart differs")
        ec21 = ch[6] - ch[4] + ch[1]
        Q2, Qp1 = s + t14 + t24 - 1, t24
        check(ec21 == s + t14 - 1 == Q2 - Qp1, f"{ev}: c21 != s + t14 - 1 = Q^2 - (Q-p1)^2")
        check(-(ch[6] + ch[1]) == 1 - Q2 < 0 < -ch[4] == 1 - Qp1, f"{ev}: triangle invariants A < 0 < B fail")
        events[ev] = {"c21": str(ec21), "s_plus_t14_minus_1": str(s + t14 - 1), "A_1_minus_Q2": str(1 - Q2),
                      "B_1_minus_Qp1sq": str(1 - Qp1), "v45_equals_s": ch[3] == s}
        check(ch[3] == s, f"{ev}: v45 != s")
    check([Q(x) for x in data["events"]["archived"]["chart"]] == chart, "archived event chart differs")
    pt = data["requests"]["point"]
    mom, mt = pt["external_momenta_GeV"], pt["top_mass_GeV"]

    def dot(u, v):
        return u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3]

    Qv = [mom[0][i] + mom[1][i] - mom[3][i] for i in range(4)]
    Qm = [Qv[i] - mom[0][i] for i in range(4)]
    f21 = (dot(Qv, Qv) - dot(Qm, Qm)) / mt ** 2
    rel = abs(f21 - float(c21)) / float(c21)
    check(rel < 1e-13, f"archived four-vectors give c21 off by {rel}")
    return {"T1[20]": tables["definitions"]["20"], "T1[21]": tables["definitions"]["21"],
            "X23": "(1 - 5 eps + 6 eps^2) UNIT23 = T1[20] / eps^2 (no root, no dot)",
            "X86": "c21 D3dot86 = T1[21] / eps^3, dot on z5 = rho5 = native D3, no root",
            "c21_crossed": str(c21), "c21_uncrossed_native_chart": str(c21_unc),
            "c21_identity": "c21 = qsq - v15 + v23 = s + t14 - 1 = Q^2 - (Q - p1)^2, Q = p1 + p2 - tbar (m_t = 1)",
            "events": events, "archived_four_vector_c21_relative_difference": f"{rel:.3g}",
            "roots": "none (rows 20 and 21 are rootless; no sheet choice of a square root enters)"}, chart, c21, c21_unc


# ----------------------------------------------------------------------------------------------- exact checks
def reconstruction(data):
    out, all_primes = {}, set()
    co = data["coefficients"]
    for tag, fit in co["fits"].items():
        q, kind = tag.split("|")
        crt = [int(p) for p in fit["crt_primes"]]
        extra = [int(p) for p in fit["stability_primes"] + fit["fresh_primes"]]
        check(len(set(crt)) == len(crt) and not set(crt) & set(extra), f"{tag}: CRT primes repeat or overlap held-out primes")
        M = math.prod(crt)
        recs = [r for k, r in co["records"].items() if k.split("|")[0] == q and (k.split("|")[2] == "16") == (kind == "main")]
        H = max(max(abs(x.numerator), x.denominator) for r in recs for p in ("re", "im") for x in rat(r[p])[0] + rat(r[p])[1])
        deg = max(len(rat(r[p])[i]) - 1 for r in recs for p in ("re", "im") for i in (0, 1))
        check(M.bit_length() == fit["recorded_crt_bits"], f"{tag}: CRT modulus has {M.bit_length()} bits")
        check(H.bit_length() <= fit["max_height_bits_all_functions"], f"{tag}: shipped height exceeds the recorded one")
        check(M > 2 * H * H, f"{tag}: symmetric rational reconstruction threshold M > 2 H^2 fails")
        check(deg <= max(fit["recorded_max_degrees"]) and fit["fit_points_per_prime"] >= 2 * deg + 1, f"{tag}: degrees")
        check(all(fit["fresh_primes_pass"].values()) and len(fit["fresh_primes_pass"]) == 4, f"{tag}: fresh primes")
        all_primes |= set(crt) | set(extra)
        out[tag] = {"crt_primes": len(crt), "crt_modulus_bits": M.bit_length(), "max_height_bits_shipped": H.bit_length(),
                    "max_height_bits_all_functions": fit["max_height_bits_all_functions"],
                    "nominal_excess_bits": M.bit_length() - 2 * fit["max_height_bits_all_functions"],
                    "log2_M_over_2H2_shipped": f"{math.log2(M) - 1 - 2 * math.log2(H):.4f}", "max_degree": deg,
                    "fit_points_per_prime": fit["fit_points_per_prime"], "holdout_points_per_prime": fit["holdout_points_per_prime"],
                    "stability_primes": len(fit["stability_primes"]), "fresh_primes": len(fit["fresh_primes"]),
                    "functions_in_fit": fit["functions"]}
    out["statement"] = ("M > 2 H^2 with H the largest recovered numerator/denominator: a reconstruction check conditional on "
                        "that height (plus held-out stability and fresh primes), not an a-priori bound.")
    return out, all_primes


def lowest_orders(data):
    by = {}
    for k, r in data["coefficients"]["records"].items():
        q, f, col, kind, name = k.split("|")
        if not name.startswith("X"):
            continue
        lo = min(min(laurent(*rat(r[p]), 0) or {99: 0}) for p in ("re", "im"))
        by.setdefault(q, {})[f"{f}|{col}|{kind}"] = lo
    for q, d in by.items():
        check(set(d.values()) == {-1}, f"raw X{q} coefficients must start at eps^-1: {d}")
    return {q: {"raw_coefficient_lowest_order": -1, "records": len(d),
                "canonical_lowest_order": -1 - TARGETS[q][2]} for q, d in by.items()}


def ledger_checks(data, fit_primes):
    co = data["coefficients"]["records"]
    L = data["ledger"]
    cache, out = {}, {}

    def exact(q, key, name, p, x):
        f, col, kind, part = key
        ck = (q, key, name, p, x)
        if ck not in cache:
            cache[ck] = mod_eval(rat(co[f"{q}|{f}|{col}|{kind}|{name}"]["re" if part == 0 else "im"]), x, p)
        return cache[ck]

    def shares(run):
        by = {}
        for k, v in run["shares"].items():
            p, x, (key, src, name) = ast.literal_eval(k)
            by[(p, x, key, name, src)] = v
        return by

    def compare(q, sums, names=None):
        g = {}
        for (p, x, key, name), v in sums.items():
            if names and name not in names:
                continue
            e = exact(q, key, name, p, x)
            d = g.setdefault(name, {"compared": 0, "equal": 0})
            d["compared"] += 1
            d["equal"] += int(e == v)
        return g

    def total(by, pick=lambda src: True, extra=None):
        acc = {}
        for (p, x, key, name, src), v in by.items():
            if pick(src):
                acc[(p, x, key, name)] = (acc.get((p, x, key, name), 0) + v) % p
        for (p, x, key, name, src), v in (extra or {}).items():
            acc[(p, x, key, name)] = (acc.get((p, x, key, name), 0) + v) % p
        return acc

    for q, (_, _, _, X) in TARGETS.items():
        srcs = [f"from{s}" for s in EXPECTED_CENSUS[q]["sources"]]
        runs = {k.split("|", 1)[1]: v for k, v in L["runs"].items() if k.startswith(q + "|")}
        base = shares(runs["default"])
        kalt = shares(runs["k_alt_ordering"])
        res = {}
        for name, run in runs.items():
            check(not set(run["primes"]) & fit_primes, f"{q} {name}: ledger prime used by a fit")
            by = shares(run)
            g = compare(q, total(by))
            rec_ = {k[4:]: v for k, v in run["groups_recorded"].items() if k.startswith("all:")}
            check(g == rec_, f"{q} {name}: recomputed {g} differs from the recorded chain groups {rec_}")
            r = {"config": run["config"], "mutate": run["mutate"], "groups": g,
                 "unchanged_functions": sorted(n for n, v in g.items() if v["equal"] == v["compared"]),
                 "changed_functions": sorted(n for n, v in g.items() if v["equal"] == 0)}
            if name in ("default", "alternate_pivoting", "k_alt_ordering") or name.startswith("nonfeeding"):
                check(all(v == {"compared": 96, "equal": 96} for v in g.values()) and len(g) == 5, f"{q} {name}: {g}")
            if name.startswith("nonfeeding"):
                extra = "from" + name[-3:]
                zs = [v for (p, x, key, nm, src), v in by.items() if src == extra]
                check(len(zs) == 480 and not any(zs), f"{q} {name}: non-feeding parent shares are not identically zero")
                r["nonfeeding_parent_shares_all_zero"] = f"{len(zs)}/{len(zs)}"
            if name.startswith("negative_double"):
                src = "from" + name[-3:]
                check(g[X]["equal"] == 0, f"{q} {name}: doubled source not detected on {X}")
                lin = total(base, extra={k: v for k, v in base.items() if k[4] == src})
                same = sum(1 for k, v in total(by).items() if lin[k] == v)
                check(same == len(lin), f"{q} {name}: doubled run is not the exact class plus one more {src} share")
                r["doubled_equals_exact_plus_one_default_share"] = f"{same}/{len(lin)}"
            if name.startswith("negative_mid"):
                check(g[X]["equal"] == 0, f"{q} {name}: single-parent mid routing not detected on {X}")
            res[name] = r
        # order dependence, mixed orderings and omitted parents (counterexamples), on X only
        dep, mixed, omit = {}, {}, {}
        for s in srcs:
            cells = [(k, v) for k, v in base.items() if k[3] == X and k[4] == s]
            dep[s] = {"compared": len(cells), "equal": sum(1 for k, v in cells if kalt[k] == v)}
            mix = total(base, pick=lambda src, s=s: src != s, extra={k: v for k, v in kalt.items() if k[4] == s})
            mixed[f"k_alt_{s}_with_default_others"] = compare(q, mix, {X})[X]
            omit[f"omit_{s}"] = compare(q, total(base, pick=lambda src, s=s: src != s), {X})[X]
        mix_all = compare(q, total(kalt), {X})[X]
        check(all(d["equal"] == 0 and d["compared"] == 96 for d in dep.values()), f"{q}: shares are not order dependent {dep}")
        check(all(d["equal"] == 0 for d in list(mixed.values()) + list(omit.values())), f"{q}: a counterexample closes")
        check(mix_all == {"compared": 96, "equal": 96}, f"{q}: the k-alt same-order sum does not close")
        drops = {k.split("|")[1]: v["error"] for k, v in L["drops"].items() if k.startswith(q + "|")}
        check(len(drops) == 3 and all("not covered by a mid plan" in (e or "") for e in drops.values()), f"{q}: drops {drops}")
        out[q] = {"runs": res, "shares_default_vs_k_alt_equal": dep, "mixed_order_counterexamples": mixed,
                  "omitted_parent_counterexamples": omit, "same_order_k_alt_sum": mix_all, "dropped_mids_rejected": drops}
    out["statement"] = ("single-source shares are order-dependent ledgers: only same-order sums over all feeding parents "
                        "equal the complete class; never add a share to the complete class or mix orderings")
    return out


def pole_checks(data):
    co = data["coefficients"]["records"]
    out = {}
    for stem, j in data["ledger"]["poles"].items():
        p = j["prime"]
        check(j["holdout_failures"] == [], f"{stem}: holdout failures")
        s = j["sum_of_shares_equals_all_laurent_coeffs"]
        check(s["checked"] == s["equal"] > 0, f"{stem}: share sums")
        tied = 0
        for key, by in j["keys"].items():
            f, col, kind, part, name = key.split("|")
            q = name[1:]
            lau = laurent(*rat(co[f"{q}|{f}|{col}|{kind}|{name}"]["re" if part == "0" else "im"]), -1)
            check(min(lau) == -1 == by["all"]["lowest_order"], f"{stem} {key}: lowest order")
            v = lau[-1]
            check(v.numerator * pow(v.denominator, -1, p) % p == by["all"]["pole_coeffs_mod_p"]["-1"] % p,
                  f"{stem} {key}: exact eps^-1 coefficient differs from the modular pole file")
            tied += 1
            for order in {o for d in by.values() for o in d["pole_coeffs_mod_p"]}:
                tot = sum(d["pole_coeffs_mod_p"].get(order, 0) for src, d in by.items() if src != "all") % p
                check(tot == by["all"]["pole_coeffs_mod_p"].get(order, 0) % p, f"{stem} {key}: shares do not sum at {order}")
        out[stem] = {"prime": p, "lowest_order_over_all_keys": j["lowest_order_over_all_keys"],
                     "exact_eps_minus1_coefficients_tied_to_fixture": tied,
                     "sum_of_shares_equals_all_laurent_coeffs": s}
    lo = out["poles-main-86"]["lowest_order_over_all_keys"]
    check(lo == {"all": -1, "from119": -2, "from215": -1, "from246": -2}, f"unexpected 86 pole pattern {lo}")
    out["statement"] = ("in the k ordering the from119 and from246 shares of X86 carry eps^-2 poles that cancel exactly "
                        "(mod p) in the complete class, which starts at eps^-1 like every other X coefficient; in k-alt "
                        "no share has an eps^-2 pole. A single share is therefore not even pole-correct.")
    return out


def mid_checks(data):
    five = data["five_line"]["targets"]
    out = {}
    for q, mids in MIDS.items():
        for mid in mids:
            recs, cps = five[mid]["records"], five[mid]["records_cprime"]
            main, spin = [0, 0], [0, 0]
            for f in FLAVOURS:
                for kind in ("total", "induced"):
                    for part in ("re", "im"):
                        for ab, un in (("A", "UNIT"), ("B", "DOT3")):
                            main[0] += 1
                            main[1] += rational_equal(rat(rec(data, q, f, 16, kind, f"{ab}{mid}")[part]),
                                                      rat(recs[f"{f}|16|{kind}|combined"][f"{un}_{part}"]))
            for (f, col), ref in ((("n_l^0", 19), recs["n_l^0|19|total|combined"]), (("n_l^1", 19), recs["n_l^1|19|total|combined"]),
                                  (("cprime", 1), cps["n_l^0|cprime1|total|combined"])):
                for part in ("re", "im"):
                    for ab, un in (("A", "UNIT"), ("B", "DOT3")):
                        spin[0] += 1
                        spin[1] += rational_equal(rat(rec(data, q, f, col, "total", f"{ab}{mid}")[part]), rat(ref[f"{un}_{part}"]))
            check(main == [16, 16] and spin == [12, 12], f"{q}: mid {mid} differs from the released five-line fixture")
            out[f"{q}|{mid}"] = {"column16_total_induced": f"{main[1]}/{main[0]}", "spin_col19_and_cprime": f"{spin[1]}/{spin[0]}"}
    return out


# ----------------------------------------------------------------------------------------------- masters
def t20_closed(e, s, sheet=-1):
    return (mp.gamma(1 + e) * mp.gamma(1 + 2 * e) * mp.gamma(1 - e) ** 2 * mp.gamma(1 - 2 * e) / mp.gamma(1 - 3 * e) / 2
            * mp.exp(-2 * e * (mp.log(s) + sheet * 1j * mp.pi)))


def master_tables(data, chart):
    t, a = data["table"], data["alternate"]
    check(a["native_event"] == t["native_event"], "the two transports use different events")
    alts = {r["published_row"]: {c["weight"]: c for c in r["coefficients"]} for r in a["canonical"]}
    out = {"s4": {}, "s0": {}}
    for r in t["canonical"]:
        row = r["published_row"]
        out["s4"][row] = {c["weight"]: (mp.mpc(c["re"], c["im"]), mp.mpf(c["absolute_error"])) for c in r["coefficients"]}
        out["s0"][row] = {w: (mp.mpc(c["alternate_re"], c["alternate_im"]), mp.mpf(c["alternate_error"])) for w, c in alts[row].items()}
    for ev in EVENTS:
        lab = {x["label"]: x for x in data[f"bank_{ev}"]["labels"]}
        out[f"bank_{ev}"] = {int(k[3:-1]): {w["weight"]: (mp.mpc(w["re"], w["im"]), mp.mpf(w["abs_error"])) for w in v["weights"]}
                             for k, v in lab.items() if k.startswith("T1[")}
        anc = data["anchor"]["events"][ev]
        out[f"anchor_{ev}"] = {row: {int(w): (mp.mpc(*v), mp.mpf(0)) for w, v in anc[f"T1[{row}]"].items()} for row in (20, 21)}
    out["bank"], out["anchor"] = out["bank_archived"], out["anchor_archived"]
    s = mpq(chart[3])
    out["closed_form"] = {20: {w: (c, mp.mpf(0)) for w, c in enumerate(mp.taylor(lambda e: t20_closed(e, s), 0, 6))}}
    out["wrong_sheet"] = {20: {w: (c, mp.mpf(0)) for w, c in enumerate(mp.taylor(lambda e: t20_closed(e, s, +1), 0, 6))},
                          21: {w: (v[0].conjugate(), mp.mpf(0)) for w, v in out["anchor"][21].items()}}
    for src in ("s4", "s0", "bank", "anchor"):
        for row in (20, 21):
            check(sorted(out[src].get(row, {}))[:5] == [0, 1, 2, 3, 4], f"{src}: T1[{row}] lacks a weight 0..4")
    zeros = {src: str(out[src][21][0][0]) for src in ("s4", "s0", "bank")}
    check(all(out[src][21][0][0] == 0 for src in ("s4", "s0", "bank")), f"T1[21] weight 0 must vanish exactly: {zeros}")
    check(abs(out["anchor"][21][0][0]) < mp.mpf("1e-26"), "anchor T1[21] weight 0 is not zero (to the anchor precision)")
    return out


def anchor_record(data, masters):
    out = {"method": ("transport-free: closed form for T1[20]; for T1[21] the massless dotted k-bubble analytically, "
                      "the l-triangle with the dotted-line Feynman parameter integrated in closed form (2F1) and the "
                      "massive-line parameter on a complex contour (causal -i0 sheet), Cauchy extraction in eps; "
                      "scalar_anchor.py (settings in anchor.json)"),
           "metric": "per weight |anchor - reference| / max(1, |reference|), maximum over weights 0..4", "events": {}}
    worst = mp.mpf(0)
    for ev in EVENTS:
        res = {}
        for row in (20, 21):
            anc = masters[f"anchor_{ev}"][row]
            refs = {"bank_e951f88": masters[f"bank_{ev}"][row]}
            if ev == "archived":
                refs |= {"s4": masters["s4"][row], "s0": masters["s0"][row]}
                if row == 20:
                    refs["closed_form_in_release_py"] = masters["closed_form"][20]
            r = {}
            for name, tab in refs.items():
                sc = max(abs(anc[w][0] - tab[w][0]) / max(1, abs(tab[w][0])) for w in range(5))
                r[f"max_scaled_vs_{name}"] = digits(sc, 4)
                worst = max(worst, sc)
            r["deformation_spread_max"] = data["anchor"]["events"][ev]["T1[21]_deformation_spread_max"] if row == 21 else "n/a (closed form)"
            if row == 21:
                check(mp.mpf(r["deformation_spread_max"]) < mp.mpf("1e-26"),
                      f"{ev}: the two contour deformations of T1[21] disagree ({r['deformation_spread_max']})")
            res[f"T1[{row}]"] = r
        out["events"][ev] = res
    check(worst < mp.mpf("1e-24"), f"scalar anchor differs from the masters by {worst}")
    out["max_scaled_difference_all"] = digits(worst, 4)
    out["sheet_control_at_eps_1_20"] = data["anchor"]["events"]["archived"]["sheet_control_at_eps_1_20"]
    for row in ("T1[20]", "T1[21]"):
        sc = out["sheet_control_at_eps_1_20"][row]
        check(mp.mpf(sc["causal_vs_s4_series_rel"]) < mp.mpf("1e-3") < mp.mpf(sc["wrong_sheet_vs_s4_series_rel"]),
              f"{row}: sheet control does not separate the sheets")
    out["scope"] = ("anchors the masters T1[20], T1[21], the causal sheet, c21 and the eps powers at three events (fresh "
                    "and paper1 against the e951f88 bank only); a master anchor, NOT a complete-247 coefficient anchor")
    return out


# ----------------------------------------------------------------------------------------------- contraction
class Contractor:
    def __init__(self, masters, mt=None, phase=-1, rows=None, powers=None):
        mt = MT_DEC if mt is None else mt
        self.m = masters
        self.phase = phase
        self.rows = rows or {q: TARGETS[q][0] for q in TARGETS}
        self.powers = powers or {q: TARGETS[q][2] for q in TARGETS}
        self.norm = (16 * mp.pi ** 2) ** 2 * mpq(mt)

    def series(self, q, r, shift=0):
        p = self.powers[q] + shift
        re_, im_ = laurent(*rat(r["re"]), p), laurent(*rat(r["im"]), p)
        return {k: (re_.get(k, Q(0)), im_.get(k, Q(0))) for k in sorted(set(re_) | set(im_))}

    def contract(self, q, ser, source, wmax=None, shift=0):
        row, p = self.rows[q], self.powers[q] + shift
        tab = self.m[source][row]
        top = max(tab) if wmax is None else wmax
        res = {}
        for n, (cr, ci) in ser.items():
            c = mp.mpc(mpq(cr), mpq(ci))
            for w in range(0, 1 - n + p):
                k = n + w - p
                check(w <= top, f"T1[{row}] weight {w} beyond the available range is needed (order {k})")
                v, err = tab[w]
                acc = res.setdefault(k, [mp.mpc(0), mp.mpf(0)])
                acc[0] += c * v
                acc[1] += abs(c) * err
        return res

    def born(self, z):
        return 2 * mp.re(self.phase * mp.j * z) / self.norm


def classes(data, q, f):
    tot, ind = rec(data, q, f, 16, "total"), rec(data, q, f, 16, "induced")
    direct = {p: [[str(x) for x in y] for y in radd(rat(tot[p]), rat(ind[p]), -1)] for p in ("re", "im")}
    return {"total": tot, "induced": ind, "direct": direct}


def born_entry(con, q, r, sources=SOURCES, shift=0):
    ser = con.series(q, r, shift)
    raw, rad = {}, {}
    for s in sources:
        res = con.contract(q, ser, s, shift=shift)
        raw[s] = {k: con.born(v) for k, (v, _) in sorted(res.items())}
        rad[s] = {k: e for k, (_, e) in res.items()}
    out = {s: {"raw": {str(k): digits(v) for k, v in raw[s].items()}, "finite_with_exp": digits(with_exp(raw[s]))} for s in sources}
    scale = 2 / con.norm
    if "s4" in sources:
        out["transport_radius_finite_raw_s4_table"] = digits(scale * rad["s4"].get(0, 0), 5)
        out["transport_radius_finite_exp_s4_table"] = digits(with_exp({k: scale * v for k, v in rad["s4"].items()}), 5)
        for s in sources:
            if s != "s4":
                out[f"s4_minus_{s}_finite_raw"] = digits(raw["s4"].get(0, 0) - raw[s].get(0, 0), 5)
                out[f"s4_minus_{s}_finite_exp"] = digits(with_exp(raw["s4"]) - with_exp(raw[s]), 5)
                out[f"s4_minus_{s}_max_all_orders"] = digits(max(abs(raw["s4"][k] - raw[s].get(k, 0)) for k in raw["s4"]), 5)
    return out, raw


def physics(data, con):
    phys, raw = {}, {}
    for q, (row, _, p, _) in TARGETS.items():
        phys[q] = {}
        for f in FLAVOURS:
            phys[q][f] = {}
            for kind, r in classes(data, q, f).items():
                entry, rr = born_entry(con, q, r)
                for s in ("s4", "s0", "bank"):
                    check(-4 not in rr[s] or rr[s][-4] == 0, f"{q} {f} {kind} {s}: Born eps^-4 must vanish exactly")
                    check(abs(rr[s][-3]) > mp.mpf("1e-9"), f"{q} {f} {kind} {s}: Born eps^-3 must be nonzero")
                entry["explicit_zeros_and_first_pole"] = (
                    "eps^-4: no term (raw coefficient starts at eps^-1, factor eps^-2); first nonzero pole eps^-3" if q == "23" else
                    "eps^-4: exactly 0 (coefficient eps^-1 times weight 0 of T1[21], which vanishes exactly in s4, s0 "
                    "and the bank); first nonzero pole eps^-3")
                entry["s4_minus_anchor_eps_minus4"] = digits(rr["s4"].get(-4, 0) - rr["anchor"].get(-4, 0), 3)
                phys[q][f][kind] = entry
                raw[(q, f, kind)] = rr["s4"]
    return phys, raw


def mass_control(data, con, raw):
    """Binary64 top mass in the explicit 1/m_t prefactor only; numerator packets, chart and masters fixed."""
    check(Q(173.3) == MT_BIN64, "float(173.3) changed?")
    ratio = MT_DEC / MT_BIN64
    wrong = MT_DEC / MT_FROZEN_WRONG
    alt_con = Contractor(con.m, mt=MT_BIN64)
    blind = data["review"]["blind_born_predictions_GeV_m2"]
    out = {"decimal_mt": str(MT_DEC), "binary64_mt_exact": str(MT_BIN64), "relative_change_of_prefactor": digits(ratio - 1, 18),
           "scope": ("only the explicit 1/m_t of the native phase -i/[(16 pi^2)^2 m_t] is changed; numerator packets, chart, "
                     "coefficients and masters are fixed binary64/exact inputs. This is not a bound on any other "
                     "degree-0/1 binary64 effect of the numerators."), "series": {}}
    worst_frozen = mp.mpf(0)
    for q, (row, _, _, _) in TARGETS.items():
        for f in FLAVOURS:
            for kind, r in classes(data, q, f).items():
                c = raw[(q, f, kind)]
                _, a = born_entry(alt_con, q, r, ("s4",))
                a = a["s4"]
                for k in c:
                    check(abs(a[k] - c[k] * mpq(ratio)) <= mp.mpf("1e-45") * max(1, abs(c[k])), "alternate series is not a rescaling")
                out["series"][f"{q}|{f}|{kind}"] = {
                    "binary64_raw": {str(k): digits(v) for k, v in a.items()}, "binary64_finite_exp": digits(with_exp(a)),
                    "signed_shift_raw": {str(k): digits(a[k] - c[k], 12) for k in c},
                    "signed_shift_finite_exp": digits(with_exp(a) - with_exp(c), 12)}
                b = blind[f.replace("^", "")][kind][f"T1_{row}"]
                for k in c:
                    fz = mp.mpf(b["binary64_mt"]["raw"][str(k)])
                    ref = c[k] * mpq(wrong)
                    scale = max(abs(v) for v in c.values()) * mpq(wrong)
                    worst_frozen = max(worst_frozen, abs(fz - ref) / scale)
    check(worst_frozen < mp.mpf("1e-14"), f"the frozen binary64 series is not the wrong-constant rescaling ({worst_frozen})")
    ms = data["review"]["milestone_mass_entries"]
    valid = {}
    for q, (row, _, _, _) in TARGETS.items():
        for f, key in (("n_l^0", "n_l0_raw0_GeV_m2"), ("n_l^1", "n_l1_raw0_GeV_m2")):
            mine = abs(mp.mpf(out["series"][f"{q}|{f}|total"]["signed_shift_raw"]["0"]))
            theirs = mp.mpf(ms[f"T1_{row}"][key])
            check(abs(mine - theirs) <= mp.mpf("1e-5") * mine, f"T1[{row}] {f}: milestone mass entry {theirs} vs {mine}")
            valid[f"T1[{row}] {f}"] = {"signed_shift_finite_raw": out["series"][f"{q}|{f}|total"]["signed_shift_raw"]["0"],
                                       "review_milestone_absolute": ms[f"T1_{row}"][key]}
    spin = data["review"]["spin_precision_audit"]
    spur = {}
    for q, (row, _, _, _) in TARGETS.items():
        b = blind["n_l0"]["total"][f"T1_{row}"]
        recomputed = abs(mp.mpf(b["decimal_mt"]["raw"]["0"]) - mp.mpf(b["binary64_mt"]["raw"]["0"]))
        frozen = mp.mpf(spin[f"T1[{row}]"]["D0496_mt_decimal_vs_binary64_abs_raw"])
        check(abs(recomputed - frozen) <= mp.mpf("1e-5") * frozen, f"T1[{row}]: spin-file mass entry not reproduced")
        spur[f"T1[{row}] n_l^0"] = {"spin_file_value": spin[f"T1[{row}]"]["D0496_mt_decimal_vs_binary64_abs_raw"],
                                    "reproduced_as_|central - central*(1733/10)/MT_FROZEN|": digits(recomputed, 6)}
    report = evidence(data, f"{EVIDENCE_REVIEW}/REVIEW_REPORT.md")
    m = re.search(r"decimal vs binary64 `m_t` \(raw\) \| `([^`]+)` \| `([^`]+)` \|", report)
    check(m is not None, "review report mass row not found")
    prose = [mp.mpf(x) for x in m.groups()]
    mine0 = [abs(mp.mpf(out["series"][f"{q}|n_l^0|total"]["signed_shift_raw"]["0"])) for q in TARGETS]
    check(all(abs(p_ - x) > mp.mpf("0.1") * x for p_, x in zip(prose, mine0)), "review prose mass row unexpectedly agrees")
    out["frozen_reviewer_constant"] = {
        "MT_FROZEN": str(MT_FROZEN_WRONG), "MT_FROZEN_GeV": digits(mpq(MT_FROZEN_WRONG), 20),
        "ratio_frozen_to_decimal_prefactor": digits(mpq(wrong), 25),
        "frozen_binary64_series_reproduced_as_wrong_rescaling_max_rel": digits(worst_frozen, 3),
        "status": "SUPERSEDED: blind_predictions.json binary64_mt series (all entries) use 17.33 GeV, not float(173.3)"}
    out["review_sources"] = {
        "valid": {"milestone uncertainty_and_spin_orientation_audit ... mt_decimal_vs_binary64 (absolute values)": valid,
                  "blind_predictions.json decimal_mt series": "valid (see comparisons.review_blind_decimal)"},
        "superseded": {"spin_precision_and_extra_checks.json D0496_mt_decimal_vs_binary64_abs_raw": spur,
                       "REVIEW_REPORT.md table row 'D0496 decimal vs binary64 m_t (raw)'": {
                           "values": list(m.groups()), "correct_absolute_n_l^0": [digits(x, 6) for x in mine0],
                           "status": "matches neither the correct shift nor the wrong constant; superseded"}},
        "note": "originals are kept byte-identical (hash-pinned in evidence.json.gz); only these statements are superseded"}
    return out


# ----------------------------------------------------------------------------------------------- spin
def spin_ledger(data, con, raw, rad):
    out = {}
    for q in TARGETS:
        def born(r):
            return born_entry(con, q, r, ("s4", "s0"))[1]

        def e2(r):
            return {p: [["0", "0"] + r[p][0], r[p][1]] for p in ("re", "im")}

        def summ(a, b, s=1, sc=None):
            return {p: [[str(x) for x in y] for y in radd(rat(a[p]), rat(b[p]) if sc is None else rmul_poly(rat(b[p]), sc), s)]
                    for p in ("re", "im")}

        packed, cp, orient = rec(data, q, "n_l^0", 19, "total"), rec(data, q, "cprime", 1, "total"), rec(data, q, "n_l^1", 19, "total")
        eff = {"n_l^0": {"P_minus_L68_full_spin_shift": summ(packed, e2(cp)), "packed_col19_2cprime_plus_3cprime_eps": packed,
                         "cprime_eps2": e2(cp), "col19_minus_(2+3eps)cprime_quantization": summ(packed, cp, -1, [Q(2), Q(3)])},
               "n_l^1": {"orientation_D0939_minus_D0937_col19": orient}}
        out[q] = {}
        for f, effs in eff.items():
            sub, radius = raw[(q, f, "total")][0], rad[(q, f)]
            out[q][f] = {}
            for name, r in effs.items():
                b = born(r)
                fin, ex = b["s4"].get(0, mp.mpf(0)), with_exp(b["s4"])
                out[q][f][name] = {"laurent_raw_s4": {str(k): digits(v, 12) for k, v in b["s4"].items()},
                                   "finite_raw": digits(fin, 12), "finite_exp": digits(ex, 12),
                                   "s4_minus_s0_finite_raw": digits(fin - b["s0"].get(0, 0), 3),
                                   "relative_to_column16_total_raw": digits(abs(fin / sub), 4),
                                   "over_master_transport_radius_raw": digits(abs(fin) / radius, 4)}
        c = born(cp)["s4"]
        lo = min(c)
        l67 = {k: (c.get(k, 0) + c.get(k - 1, 0)) / 2 for k in range(lo, 1)}
        l78 = {k: -(c.get(k, 0) + c.get(k - 1, 0) / 2) for k in range(lo, 1)}
        out[q]["n_l^0"]["L67_minus_L68"] = {"finite_raw": digits(l67[0], 12), "finite_exp": digits(with_exp(l67), 12)}
        out[q]["n_l^0"]["L78_minus_L68"] = {"finite_raw": digits(l78[0], 12), "finite_exp": digits(with_exp(l78), 12)}
    out["identities"] = ("P - L68 = c'(eps+1)(eps+2) = (2c' + 3c' eps) + c' eps^2 for the quadratic fit through D_s = 6, 7, 8; "
                         "L67 - L68 = c'(1+eps)/2; L78 - L68 = -c'(1+eps/2); all formed exactly before contraction")
    out["scope"] = ("total kind from the producer's exact spin fits; the induced/direct split exists only as the reviewer's "
                    "raw-packet evaluation (review_spin_split)")
    return out


def review_spin_split(data, spin):
    audit = data["review"]["spin_precision_audit"]
    out, worst_close, worst_agree = {}, mp.mpf(0), mp.mpf(0)
    for q, (row, _, _, _) in TARGETS.items():
        a = audit[f"T1[{row}]"]
        res = {"holdout_max_rel_err": a["holdout_max_rel_err"]}
        for label, src, mine in (("D0496_P_minus_L68", a["D0496_spin_split"], spin[q]["n_l^0"]["P_minus_L68_full_spin_shift"]),
                                 ("D0939_minus_D0937", a["D0939_minus_D0937_orientation_split"],
                                  spin[q]["n_l^1"]["orientation_D0939_minus_D0937_col19"])):
            get = (lambda k, m: mp.mpf(src[k]["P_minus_L68_full"][m])) if label.startswith("D0496") else (lambda k, m: mp.mpf(src[k][m]))
            r = {}
            for m in ("finite_raw", "finite_exp"):
                t, i, d = get("total", m), get("induced", m), get("direct", m)
                close = abs(i + d - t)
                agree = abs(t - mp.mpf(mine[m])) / abs(mp.mpf(mine[m]))
                worst_close, worst_agree = max(worst_close, close), max(worst_agree, agree)
                r[m] = {"total": digits(t, 10), "induced": digits(i, 10), "direct": digits(d, 10),
                        "induced_plus_direct_minus_total": digits(close, 3),
                        "opposite_signs": bool(i * d < 0), "cancellation_max_part_over_total": digits(max(abs(i), abs(d)) / abs(t), 3),
                        "review_total_vs_exact_producer_fit_relative": digits(agree, 3)}
            res[label] = r
        res["col17_vanishing_colour_total"] = a["D0496_vanishing_colour_col17_total"]["finite_raw"]
        res["cartesian_minus_route_A_absolute"] = a["D0496_cartesian_col16_minus_routeA_abs"]
        out[f"T1[{row}]"] = res
    check(worst_close < mp.mpf("1e-25"), f"review split does not close ({worst_close})")
    check(worst_agree < mp.mpf("1e-10"), f"review spin totals disagree with the exact fits ({worst_agree})")
    out["max_split_closure_GeV_minus2"] = digits(worst_close, 3)
    out["max_total_vs_exact_relative"] = digits(worst_agree, 3)
    out["column_labels"] = ("the reviewer indexes the D0496 packet columns 0-based: its 'col16' (Cartesian-level sum of all 48 "
                            "components), 'col17' (colour components that vanish exactly) and 'col18' (packed 2c', 3c') are "
                            "the packet's 17th, 18th and 19th columns, i.e. the producer's columns 17, 18 and 19")
    out["independence"] = {
        "independent_of_the_producer_chain": ("the reviewer's own below-247 eliminator (analytic k-bubble tensor integration, "
                                              "pruned k-triangle plans of its own, one-loop outer reducer) and analytic "
                                              "masters; 14 mpmath points plus 2 holdouts"),
        "shared_with_the_producer": ("the binary64 numerator packets (D0496, D0939-D0937), the upper eight-line chain "
                                     "(reduction/sector247_feed support), the kalt native-247 normal-form plan, the Born "
                                     "projectors and the archived chart"),
        "single_source": ("the induced/direct split of spin and orientation, the column-17 value and the Cartesian - route A "
                          "difference come only from this one reviewer run: there is no second evaluation of them"),
        "invalid": "the reviewer's binary64-mass probe (wrong constant; see mass_control)"}
    return out


# ----------------------------------------------------------------------------------------------- S95 convention control
def s95_control(data, masters, c21, c21_unc):
    d = data["s95"]
    fit, ph = d["fit"], d["physical"]

    def term(lbl, comp):
        c = [t for t in fit["terms"] if t["raw_master"] == lbl and t["component"] == comp]
        check(len(c) == 1, f"S95 term {lbl} {comp}")
        return [Q(x) for x in c[0]["numerator"]], [Q(x) for x in c[0]["denominator"]]

    pub = {r["canonical"]: {c["epsilon"]: c["physical"] for c in r["contributions"] if c["label"] == "complete"}
           for r in ph["canonical_rows"] if r["canonical"] in (20, 21)}
    lin = {x["raw"]: [Q(y) for y in x["denominator"]] for x in ph["linear_map_from_raw_directions_to_published_T1"]}
    check(lin["S89_unit"] == [0, 0, 1, -5, 6] and lin["S90_5"] == [0, 0, 0, c21], "S95 linear map differs from the literal rows")
    variants = {"literal": {"S89_unit": ([1, -5, 6], 20, 2), "S90_5": ([c21], 21, 3)},
                "swap_rows": {"S89_unit": ([1, -5, 6], 21, 2), "S90_5": ([c21], 20, 3)},
                "drop_(1-3e)(1-2e)": {"S89_unit": ([1], 20, 2), "S90_5": ([c21], 21, 3)},
                "c21_uncrossed_chart": {"S89_unit": ([1, -5, 6], 20, 2), "S90_5": ([c21_unc], 21, 3)},
                "eps_power_off_by_one": {"S89_unit": ([1, -5, 6], 20, 3), "S90_5": ([c21], 21, 2)},
                "wrong_causal_sheet": {"S89_unit": ([1, -5, 6], 20, 2, "wrong_sheet"), "S90_5": ([c21], 21, 3, "wrong_sheet")}}
    out = {}
    for vn, spec in variants.items():
        worst = mp.mpf(0)
        for lbl, (fac, row, p, *src) in spec.items():
            src = src[0] if src else "s4"
            (nr, dr), (ni, di) = term(lbl, "real"), term(lbl, "imaginary")
            ser = {}
            for part, (n, dd) in ((0, (nr, dr)), (1, (ni, di))):
                for k, v in laurent(n, pmul(dd, [Q(x) for x in fac]), p).items():
                    ser.setdefault(k, [Q(0), Q(0)])[part] = v
            tab = masters[src][row]
            true_row = 20 if lbl == "S89_unit" else 21
            for k in range(-4, 1):
                acc = mp.mpc(0)
                for n, (cr, ci) in ser.items():
                    w = k - n + p
                    if 0 <= w <= 4:
                        acc += mp.mpc(mpq(cr), mpq(ci)) * tab[w][0]
                if k not in pub[true_row]:
                    continue
                ref = mp.mpc(*pub[true_row][k]["decimal"])
                worst = max(worst, abs(acc - ref) / abs(ref) if abs(ref) > 0 else abs(acc))
        out[vn] = {"max_relative_difference": digits(worst, 4), "passed": bool(worst < mp.mpf("1e-14"))}
    check(out["literal"]["passed"] and not any(v["passed"] for k, v in out.items() if k != "literal"), f"S95 control {out}")
    for k, v in data["producer"]["s95_control"].items():
        check(bool(v["passed"]) == out[k]["passed"], f"S95 control {k} disagrees with the producer")
    return {"variants": out,
            "scope": ("the released S95 fixture (D0409 graph, sector 95 = native 215) is ANOTHER GRAPH: its exact raw S89_unit "
                      "and S90_5 weights through X23/X86 and the literal T1[20], T1[21] factors reproduce its published rows; "
                      "this fixes directions, factors, eps powers, chart, causal sheet and table, NOT the 247-row "
                      "coefficients of D0496 or D0937+D0939, and it is not a second Born event")}


# ----------------------------------------------------------------------------------------------- controls
def negative_controls(data, masters, base, c21, c21_unc):
    def finite(q, f, con=None, r=None, source="s4", shift=0):
        con = con or Contractor(masters)
        r = r or rec(data, q, f, 16, "total")
        return born_entry(con, q, r, (source,), shift)[1][source].get(0, mp.mpf(0))

    def scaled(r, num, den):
        return {p: [[str(x) for x in pmul(rat(r[p])[0], num)], [str(x) for x in pmul(rat(r[p])[1], den)]] for p in ("re", "im")}

    muts = {
        "flipped_native_phase": lambda q, f: finite(q, f, Contractor(masters, phase=1)),
        "swapped_rows_20_21": lambda q, f: finite(q, f, Contractor(masters, rows={"23": 21, "86": 20})),
        "eps_power_lowered_by_one": lambda q, f: finite(q, f, shift=-1),
        "eps_power_raised_by_one": lambda q, f: finite(q, f, shift=+1),
        "wrong_causal_sheet_masters": lambda q, f: finite(q, f, source="wrong_sheet"),
        "frozen_wrong_mass_constant": lambda q, f: finite(q, f, Contractor(masters, mt=MT_FROZEN_WRONG)),
        "dropped_induced_tails": lambda q, f: finite(q, f, r=classes(data, q, f)["direct"]),
        "dropped_(1-3e)(1-2e)_factor": lambda q, f: (finite(q, f, r=scaled(rec(data, q, f, 16, "total"), [Q(1)], [Q(1), Q(-5), Q(6)]))
                                                     if q == "23" else None),
        "c21_on_uncrossed_chart": lambda q, f: (finite(q, f, r=scaled(rec(data, q, f, 16, "total"), [c21], [c21_unc]))
                                                if q == "86" else None),
    }
    out = {}
    for name, fn in muts.items():
        out[name] = {}
        for q in TARGETS:
            try:
                v1, v0 = fn(q, "n_l^1"), fn(q, "n_l^0")
            except ReleaseError as e:
                out[name][q] = {"rejected": str(e)}
                continue
            if v1 is None:
                out[name][q] = {"inapplicable": "this direction does not contain the mutated factor (blind by construction)"}
                continue
            n1, n0 = (mp.mpf(base[q][f]["total"]["s4"]["raw"]["0"]) for f in FLAVOURS)
            rel = max(abs(v1 - n1) / abs(n1), abs(v0 - n0) / abs(n0))
            entry = {"n_l^1_finite_raw": digits(v1, 12), "n_l^0_finite_raw": digits(v0, 12), "max_relative_shift": digits(rel, 4)}
            if name == "wrong_causal_sheet_masters" and rel <= mp.mpf("1e-3"):
                # The Born observable is 2 Im(c M).  If the raw coefficient c is imaginary at every order, this is
                # Im(c) Re(M): invariant under M -> conj(M).  Measure that and demand the sheet at master level instead.
                ratio = max(abs(mpq(a)) / abs(mp.mpc(mpq(a), mpq(b))) for f in FLAVOURS
                            for a, b in Contractor(masters).series(q, rec(data, q, f, 16, "total")).values())
                row = TARGETS[q][0]
                mdiff = max(abs(masters["wrong_sheet"][row][w][0] - masters["s4"][row][w][0]) for w in range(1, 5))
                check(ratio < mp.mpf("1e-6") and mdiff > 1, f"negative control {name} on {q} was not detected ({rel})")
                entry |= {"blind_on_born": ("the raw coefficient is imaginary to max |Re c|/|c| = " + digits(ratio, 3)
                                            + " at every order, so 2 Im(c M) = Im(c) Re(M) does not see M -> conj(M); "
                                            "the sheet is fixed at master level instead"),
                          "master_level_max_abs_difference_weights_1_4": digits(mdiff, 4), "detected_at_master_level": True}
            else:
                check(rel > mp.mpf("1e-3"), f"negative control {name} on {q} was not detected ({rel})")
            out[name][q] = entry
    miss = {}
    for q, (row, _, p, _) in TARGETS.items():
        need = 1 + p          # raw coefficient from eps^-1: finite order needs weights 0..p+1
        for w in (need - 1, need):
            try:
                con = Contractor(masters)
                con.contract(q, con.series(q, rec(data, q, "n_l^0", 16, "total")), "s4", wmax=w - 1)
                miss[f"{q}|drop_weight_{w}"] = f"not needed (finite order uses weights 0..{need})" if w > need else "NOT DETECTED"
            except ReleaseError as e:
                miss[f"{q}|drop_weight_{w}"] = "rejected: " + str(e)
        check(miss[f"{q}|drop_weight_{need}"].startswith("rejected"), f"{q}: a missing top weight was not detected")
    out["missing_weights"] = miss
    out["eps_minus4_of_T1_21_is_blind"] = ("the eps^-4 Born coefficient of T1[21] multiplies weight 0, which vanishes "
                                           "exactly: no coefficient mutation can show up there; first sensitive order eps^-3")
    return out


# ----------------------------------------------------------------------------------------------- coverage
def coverage(data, st):
    u = data["provenance"]["public_row_union"]
    below = st["rows_below_T1_223"]
    public = sorted(u["public_rows_at_parent"])
    new = [TARGETS[q][0] for q in TARGETS]
    check(set(public) <= set(below), "public rows outside the 36")
    check(not set(public) & set(new), "rows 20/21 were already public")
    check(len(public) == u["public_count_at_parent"], "public count inconsistent")
    after = sorted(set(public) | set(new))
    private = sorted(set(after) | set(u["reviewed_not_public"]))
    check(len(after) == u["public_count_after_release"] and len(private) == u["private_union_count"], "union arithmetic")
    return {"parent": u["parent"], "public_rows_at_parent": public, "public_count_at_parent": f"{len(public)}/36",
            "new_directions": new, "public_rows_after_release": after, "public_count_after_release": f"{len(after)}/36",
            "reviewed_not_public": u["reviewed_not_public"], "private_reviewed_union_count": f"{len(private)}/36",
            "open_rows": sorted(set(below) - set(private)),
            "statement": ("only the two directions T1[20], T1[21] are new; rows of in-progress lanes are not counted; no "
                          "physical total is complete")}


# Other native targets still in private progress (redacted by build.py) must never be named in a shipped text.
# Native masks already named in public Git objects (or this release); any other "nativeN" token is a private lane.
PUBLIC_NATIVE_CORES = frozenset({"0", "23", "86", "23-86", "31", "33", "87", "165", "213", "215", "244", "247", "247-245", "254"})
NATIVE_TOKEN = r"(?:gg-common-)?native(\d+(?:-\d+(?![A-Za-z]))?)(?:-[A-Za-z0-9]+)?(?:-cluster)?(?:\.json)?"
# Scheduler jobs of concurrent private lanes, by SHA-256 of the decimal id only (the ids are not written anywhere).
CONCURRENT_JOB_SHA256 = frozenset({
    "f492973ec7b780f6b9557033dc8e00a75369859f3b65552f33e37d1429f59f83",
    "cd7493e48e462023c5028058b04a42268c40368d0435c4ee06aa1a5dd236625c",
    "c3358d782769e4204b2a718bdd9958f1c4e9eea3ccb0bf4b135ea508846bbae7",
    "64ecc8730f5810c4566a8a727f7bff1e548e0deb4610c6485209edc7eb27369a",
    "451748528df8b3d720fd4c85b334aa866a42c2d3ff4e195a0779636abe51a045",
})


def _private_native(match):
    return match.group(1) not in PUBLIC_NATIVE_CORES


def _concurrent_job(token):
    return hashlib.sha256(token.encode()).hexdigest() in CONCURRENT_JOB_SHA256


def privacy_scan(data, here=HERE):
    texts = {p.name: p.read_text() for p in sorted(here.iterdir()) if p.is_file() and p.suffix in (".py", ".md", ".json", ".sh")}
    for name in ("coefficients", "ledger"):
        texts[f"{name}.json.gz"] = json.dumps(data[name])
    texts["evidence.json.gz (index)"] = json.dumps({k: v for k, v in data["evidence"].items() if k != "files"}
                                                   | {"file_names": sorted(data["evidence"]["files"])})
    for rel, f in data["evidence"]["files"].items():
        if "text" in f:
            texts[rel] = f["text"]
    hits = {k: B165.privacy_hits(t)[:3] for k, t in texts.items()}
    hits = {k: v for k, v in hits.items() if v}
    check(not hits, f"privacy scan: {hits}")
    lanes = {k for k, t in texts.items() if any(_private_native(m) for m in re.finditer(NATIVE_TOKEN, t))
             or any(_concurrent_job(m.group(0)) for m in re.finditer(r"\b\d{8}\b", t))}
    check(not lanes, f"privacy scan: a concurrent private lane is named in {sorted(lanes)[:3]}")
    return {"texts_scanned": len(texts), "forbidden_patterns": len(B165.FORBIDDEN), "hits": 0,
            "concurrent_private_lanes_named": 0}


# ----------------------------------------------------------------------------------------------- comparisons
def compare_external(data, phys, spin):
    worst_p, n_p = mp.mpf(0), 0
    for q in TARGETS:
        pt = data["producer"]["targets"][q]
        for f in FLAVOURS:
            for kind in KINDS:
                mine, theirs = phys[q][f][kind], pt["born_column16"][f"{f}|{kind}"]
                scale = max(abs(mp.mpf(v)) for v in mine["s4"]["raw"].values())
                for b in ("s4", "s0"):
                    for k, v in theirs[f"born_{b}"].items():
                        worst_p = max(worst_p, abs(mp.mpf(mine[b]["raw"].get(k, "0")) - mp.mpf(v)) / scale)
                        n_p += 1
                    worst_p = max(worst_p, abs(mp.mpf(mine[b]["finite_with_exp"]) - mp.mpf(theirs[f"finite_exp_{b}"])) / scale)
                    n_p += 1
                for tag, src in (("born_column16_bank_masters", "bank"), ("born_column16_direct_masters", "anchor")):
                    ref = mp.mpf(pt[tag][f"{f}|{kind}"]["born_s4"]["0"])
                    tol = mp.mpf("1e-15")      # the producer quotes these at 16 digits; s4 - anchor is in the physics table
                    check(abs(mp.mpf(mine[src]["raw"]["0"]) - ref) <= tol * abs(ref), f"{q} {f} {kind}: {src} contraction vs producer")
                if kind != "direct":
                    rr = mp.mpf(theirs["bound_finite"])
                    check(abs(mp.mpf(mine["transport_radius_finite_raw_s4_table"]) - rr) <= mp.mpf("1e-3") * rr, f"{q} {f} {kind}: radius")
    check(worst_p < mp.mpf("1e-15"), f"producer comparison failed: {worst_p}")
    worst_s, n_s = mp.mpf(0), 0
    for q in TARGETS:
        ps = data["producer"]["targets"][q]["spin"]
        pairs = [(spin[q]["n_l^0"]["P_minus_L68_full_spin_shift"], ps["n_l^0"]["P_minus_L68_full_spin_shift|total"]),
                 (spin[q]["n_l^0"]["packed_col19_2cprime_plus_3cprime_eps"], ps["n_l^0"]["packed_col19|total"]),
                 (spin[q]["n_l^0"]["cprime_eps2"], ps["n_l^0"]["cprime_eps2|total"]),
                 (spin[q]["n_l^1"]["orientation_D0939_minus_D0937_col19"], ps["n_l^1"]["orientation_D0939_minus_D0937_col19|total"])]
        for mine, ref in pairs:
            for key in ("finite_raw", "finite_exp"):
                worst_s = max(worst_s, abs(mp.mpf(mine[key]) - mp.mpf(ref[key])) / abs(mp.mpf(ref[key])))
                n_s += 1
        cu = ps["n_l^0"]["cprime_unshifted|total"]
        for name in ("L67_minus_L68", "L78_minus_L68"):
            for m, key in (("finite_raw", f"{name}_finite_raw"), ("finite_exp", f"{name}_finite_exp")):
                worst_s = max(worst_s, abs(mp.mpf(spin[q]["n_l^0"][name][m]) - mp.mpf(cu[key])) / abs(mp.mpf(cu[key])))
                n_s += 1
    check(worst_s < mp.mpf("1e-10"), f"spin comparison failed: {worst_s}")
    blind = data["review"]["blind_born_predictions_GeV_m2"]
    worst_b, n_b, zeros = mp.mpf(0), 0, 0
    for q, (row, _, _, _) in TARGETS.items():
        for f in FLAVOURS:
            for kind in KINDS:
                mine = phys[q][f][kind]["s4"]
                b = blind[f.replace("^", "")][kind][f"T1_{row}"]["decimal_mt"]
                scale = max(abs(mp.mpf(v)) for v in mine["raw"].values())
                for k in ("-4", "-3", "-2", "-1", "0"):
                    t = mp.mpf(b["raw"][k])
                    if k == "-4":
                        check(t == 0 or abs(t) < mp.mpf("1e-60"), f"blind eps^-4 not zero for {q} {f} {kind}")
                        zeros += 1
                    worst_b = max(worst_b, abs(mp.mpf(mine["raw"].get(k, "0")) - t) / scale)
                    n_b += 1
                worst_b = max(worst_b, abs(mp.mpf(mine["finite_with_exp"]) - mp.mpf(b["finite_with_exp"])) / scale)
                n_b += 1
    check(worst_b < mp.mpf("1e-15"), f"review blind comparison failed: {worst_b}")
    return {"producer_values_compared": n_p, "producer_max_difference_relative_to_largest_order": digits(worst_p, 3),
            "spin_values_compared_with_producer": n_s, "spin_max_relative_difference": digits(worst_s, 3),
            "review_blind_decimal_values_compared": n_b, "review_blind_eps_minus4_zeros": zeros,
            "review_blind_max_difference_relative_to_largest_order": digits(worst_b, 3)}


def review_record(data):
    ind = evidence(data, f"{EVIDENCE_MILESTONES}/gg-common-native23-86-independent.json")
    files = data["evidence"]["files"]
    return {"receipt_sha256": files[f"{EVIDENCE_MILESTONES}/gg-common-native23-86-independent.json"]["original_sha256"],
            "frozen_blind_predictions_sha256": files[f"{EVIDENCE_REVIEW}/blind_predictions.json"]["original_sha256"],
            "blind_frozen_utc": data["review"]["blind_frozen_utc"],
            "verdict": ind["verdict"], "portable_publication_gates": ind["portable_publication_gates"],
            "boundaries_of_independence": ind["boundaries_of_independence"],
            "one_master_per_sector": ind["mathematical_and_combinatorial_audit"]["one_master_per_sector_proof"],
            "raw_two_loop_ibp_zero_checks": ind["mathematical_and_combinatorial_audit"]["raw_two_loop_ibp_zero_checks"],
            "independent_fresh_prime_checks": ind["mathematical_and_combinatorial_audit"]["independent_fresh_prime_checks"],
            "share_closure_and_controls": ind["mathematical_and_combinatorial_audit"]["share_closure_and_controls"],
            "paper_benchmarks_s0_s4_reviewer": ind["scalar_master_and_s95_anchor_audit"]["published_paper_benchmark_verification_s0_to_s4"],
            "scope_correction_of_producer_label": (
                "the producer listed 'induced/direct split of the spin/orientation effects (total kind only)' as not "
                "established. After the review this reads: the producer's exact spin fits are total kind only; the split "
                "exists as ONE independent reviewer evaluation from the raw packets (review_spin_split), not as an exact "
                "fit and not reproduced a second time.")}


# ----------------------------------------------------------------------------------------------- assembly
def run(data, stages=None):
    stages = {} if stages is None else stages
    t0 = time.perf_counter()
    st = structure(data)
    basis, chart, c21, c21_unc = literal_basis(data, st)
    stages["structure"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    recon, fit_primes = reconstruction(data)
    low = lowest_orders(data)
    led = ledger_checks(data, fit_primes)
    poles = pole_checks(data)
    mids = mid_checks(data)
    stages["exact_checks"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    masters = master_tables(data, chart)
    anchor = anchor_record(data, masters)
    con = Contractor(masters)
    phys, raw = physics(data, con)
    rad = {(q, f): mp.mpf(phys[q][f]["total"]["transport_radius_finite_raw_s4_table"]) for q in TARGETS for f in FLAVOURS}
    mass = mass_control(data, con, raw)
    spin = spin_ledger(data, con, raw, rad)
    split = review_spin_split(data, spin)
    stages["contractions"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    s95 = s95_control(data, masters, c21, c21_unc)
    neg = negative_controls(data, masters, phys, c21, c21_unc)
    stages["controls"] = time.perf_counter() - t0
    cov = coverage(data, st)
    t0 = time.perf_counter()
    privacy = privacy_scan(data)
    stages["privacy_scan"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    cmp = compare_external(data, phys, spin)
    rev = review_record(data)
    stages["comparisons"] = time.perf_counter() - t0
    hier = data["review"]["milestone_hierarchy"]
    uncert = {}
    for q, (row, _, _, _) in TARGETS.items():
        u = {}
        for f in FLAVOURS:
            t = phys[q][f]["total"]
            u[f] = {"transport_radius_s4_finite_raw": t["transport_radius_finite_raw_s4_table"],
                    "transport_radius_s4_finite_exp": t["transport_radius_finite_exp_s4_table"],
                    "s4_minus_s0_finite_raw": t["s4_minus_s0_finite_raw"], "s4_minus_bank_finite_raw": t["s4_minus_bank_finite_raw"],
                    "s4_minus_anchor_finite_raw": t["s4_minus_anchor_finite_raw"],
                    "binary64_mass_prefactor_signed_shift_finite_raw": mass["series"][f"{q}|{f}|total"]["signed_shift_raw"]["0"],
                    "nature": "masters (modelled radius and measured spreads) and one explicit prefactor; NOT a total error"}
        h = hier[f"T1_{row}"]
        u["n_l^0"]["spin_D0496_P_minus_L68_exact_total"] = spin[q]["n_l^0"]["P_minus_L68_full_spin_shift"]["finite_raw"]
        u["n_l^1"]["orientation_D0939_minus_D0937_exact_total"] = spin[q]["n_l^1"]["orientation_D0939_minus_D0937_col19"]["finite_raw"]
        u["n_l^0"]["col17_vanishing_colour_reviewer_only"] = split[f"T1[{row}]"]["col17_vanishing_colour_total"]
        u["n_l^0"]["cartesian_minus_route_A_reviewer_only"] = h["D0496_cartesian_col16_minus_routeA_raw0"]
        uncert[q] = u
    uncert["scopes"] = {
        "transport": "s4 table radius (modelled) and s4 - s0 / bank / anchor spreads (measured); masters only",
        "spin": "D0496 P - L68: one analytically zero quadratic c' mode of the binary64 spin fit; exact total from the "
                "producer's fit, induced/direct only from the reviewer",
        "orientation": "D0939 - D0937 column 19: exact total from the producer's fit, induced/direct only from the reviewer",
        "col17": "colour components that vanish exactly, reviewer raw-packet evaluation only (single source)",
        "cartesian": "Cartesian-level column minus route A, reviewer raw-packet evaluation only (single source)",
        "mass": "explicit 1/m_t prefactor only, regenerated here",
        "unmeasured": "common degree-0/1 binary64 bias of the numerator fits; no second physical Born event; no external "
                      "complete-247 coefficient anchor"}
    return {
        "schema": "ttH-common247-native23-86-projections-v1",
        "units": "GeV^-2",
        "observable": ("bare, unaveraged 2 Re sum_h B_h^dagger G M_h with g_s = |g_Htt| = 1, native phase "
                       "-i/[(16 pi^2)^2 m_t], m_t = mu = 173.3 GeV (decimal), raw measure d^Dk/(i pi^{D/2}) per loop, "
                       "D = 4 - 2 eps; 'finite_with_exp' multiplies the Laurent series by exp(2 gamma_E eps)"),
        "flavours": {"n_l^1": "D0937+D0939 per light flavour", "n_l^0": "D0496"},
        "classes": {"total": "all weighted native-247 words", "induced": "eight-line upper-row tails",
                    "direct": "total - induced (exact, on the coefficients)"},
        "master_sources": {"s4": INPUTS["table"], "s0": INPUTS["alternate"], "bank": INPUTS["bank_archived"],
                           "anchor": f"{PKG}/anchor.json (scalar_anchor.py)"},
        "scope": ("partial lower projections of the complete grouped native-247 row onto T1[20] (native 23) and T1[21] "
                  "(native 86) at the fixed archived 500 GeV event; building blocks, not amplitudes, not physical or "
                  "full-channel totals, not second-point results; the two directions are reported separately"),
        "structure": st, "literal_basis": basis, "reconstruction": recon, "raw_coefficients": low,
        "fresh_field_ledger": led, "modular_poles": poles, "mids_vs_released_five_line": mids,
        "born": phys, "mass_control": mass, "spin_orientation_total_kind": spin, "review_spin_split": split,
        "uncertainties_kept_separate": uncert, "scalar_anchor": anchor, "s95_convention_control": s95,
        "negative_controls": neg, "coverage": cov, "independent_review": rev, "privacy_scan": privacy,
        "comparisons": cmp,
    }


def dump(obj):
    return json.dumps(obj, indent=1, sort_keys=True, default=str) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--output", type=Path, help="write projections here instead of comparing with the tracked file")
    a = ap.parse_args(argv)
    stages = {}
    t0 = time.perf_counter()
    data = load_inputs()
    stages["load"] = time.perf_counter() - t0
    proj = run(data, stages)
    text = dump(proj)
    if a.output:
        a.output.parent.mkdir(parents=True, exist_ok=True)
        a.output.write_text(text)
    else:
        check(text == (HERE / "projections.json").read_text(), "recomputed projections differ from projections.json")
    print(json.dumps({"result": "pass", "projections_sha256": hashlib.sha256(text.encode()).hexdigest(),
                      "comparisons": proj["comparisons"], "stage_seconds": {k: round(v, 2) for k, v in stages.items()}}, indent=1))


if __name__ == "__main__":
    try:
        main()
    except ReleaseError as e:
        print(f"FAIL: {e}", file=sys.stderr)
        sys.exit(1)
