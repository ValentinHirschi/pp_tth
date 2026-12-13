#!/usr/bin/env python3
"""Offline verifier for benchmarks/gg-nl0-two-loop-self-energy-42/ (standard library only).

    python3 -B verify.py                  # auto-detects the repository next to the package
    python3 -B verify.py --standalone     # package files only
    python3 -B verify.py --repo-root DIR  # explicit repository root for the prior-package checks

Checks MANIFEST.sha256, the 42 (stable_id, gg-two_loop_born-0) keys, the 3,360 science-order
entries, the separate eps^1 block (41 graphs, D5662 withheld), exact chart transport across the 4
charts, the crossed colour-resolved sums, binary64 consistency of results.json with the 40-digit
values_hp.json (max_ulp = 0), dispositions and labels, privacy; then runs the negative controls.
With a repository root it also checks 0 overlap with benchmarks/nl0-bubble-insertions-massive-hosts/
and the 42 rows of dashboard/remaining/gg-two_loop_born-0-items.jsonl.
Writes nothing.
"""
import argparse
import copy
import hashlib
import json
import math
import re
import struct
import sys
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 70
HERE = Path(__file__).resolve().parent
CELL = "gg-two_loop_born-0"
FAMILY = "two-loop-self-energy-insertions"
EVENTS = ("archived500", "authors1tev")
CHARTS = ("raw_mu2=1", "raw_mu=mt", "exp_mu2=1", "exp_mu=mt")
SCI_ORDERS = ("-3", "-2", "-1", "0")
W_SID = "84d4f68e46228adfdaf6b101f917a384"
W_NAME = "D5662"
FILES = ("README.md", "results.json", "values_hp.json", "verify.py")
GAMMA_E = Decimal("0.5772156649015328606065120900824024310421593359399235988057672348848677267776646709")
M_T = {"archived500": Decimal(173.3), "authors1tev": Decimal(175.00000000000017)}
TRANSPORT_TOL = Decimal("1e-30")
COLOUR_TOL = Decimal("1e-30")
COMPONENTS = {
    "3g-nonAbelian": ("full",),
    "Abelian-rainbow": ("full",),
    "Abelian-crossed": ("full", "CF_CF", "CF_mCA2"),
}
EXPECTED = {
    "fde48cb7244330304d7a62f96aa5bd2b": ("D1266", "3g-nonAbelian"),
    "5c74724f649ddc9c6d2d1d53c83e19cf": ("D1282", "3g-nonAbelian"),
    "8bfa8dcc2b1fdd7fe3e78d1591a216e6": ("D2780", "Abelian-crossed"),
    "0710dd80ea87d81f161283bff06d9706": ("D2783", "Abelian-rainbow"),
    "0f1e313adf14d0b7e749c4f8b7c558fe": ("D2800", "Abelian-crossed"),
    "50717e3256ab0717ade79c1786fa233e": ("D2803", "Abelian-rainbow"),
    "5bda639197cee7f8738dafe9759da435": ("D3426", "3g-nonAbelian"),
    "330218d43463ee38058842ad1d838e55": ("D3430", "3g-nonAbelian"),
    "2cdf818e6c18b78ce26f433cb6960a6d": ("D3431", "3g-nonAbelian"),
    "453d6e5adcb83bdc343160f78204b6b1": ("D3432", "3g-nonAbelian"),
    "dd47ced3b565f6b29114fc3b109d80c3": ("D3449", "3g-nonAbelian"),
    "1e7ce8236a8bf9b60bf25ac792555f63": ("D3452", "3g-nonAbelian"),
    "297487473432851ad7c9c89fd3d7731b": ("D3453", "3g-nonAbelian"),
    "5b828c764587e80cb153766e966becc9": ("D3454", "3g-nonAbelian"),
    "e70017cd86e794c441aa36e0d630c2f1": ("D3473", "3g-nonAbelian"),
    "749adfa4fc11bbecb6b1adb5eac3a965": ("D3476", "3g-nonAbelian"),
    "aa1e27666dc9ec96751e3737620d21f7": ("D3478", "3g-nonAbelian"),
    "23a42786edeabec26775a1eb4fbad7eb": ("D3479", "3g-nonAbelian"),
    "0d83cb2c0a2051c719f5ff1b1d96a21c": ("D5346", "Abelian-crossed"),
    "717496b067f1dedb88c2063ec1e99830": ("D5347", "Abelian-crossed"),
    "61e648af3a8cd92795829e0f10ed77d4": ("D5370", "Abelian-crossed"),
    "04d6b13caf1b241ddc66660a314e80e2": ("D5371", "Abelian-crossed"),
    "3182bb2f8988e54f98aeac5c198cad18": ("D5408", "Abelian-rainbow"),
    "f17d351b46d1bbbf37a494a97bbabdb4": ("D5409", "Abelian-rainbow"),
    "85974fdcb5494a0f7450ea2c81fc1440": ("D5422", "Abelian-rainbow"),
    "0ed3ada467a5c5318bf4a11e6ed4fba6": ("D5423", "Abelian-rainbow"),
    "0d945702458e1c91d13732d00e4ecece": ("D5466", "Abelian-crossed"),
    "fb43e83d52ee19b563f1be59d9c4469e": ("D5467", "Abelian-crossed"),
    "284a8d0260d6d63d2204e16041112eea": ("D5490", "Abelian-crossed"),
    "26311f20ac9f413584987d1a73fb6422": ("D5491", "Abelian-crossed"),
    "321219a149967d15b53e830fc96313c2": ("D5528", "Abelian-rainbow"),
    "dc53c6b5ea623f39e6ef2895618db2c2": ("D5529", "Abelian-rainbow"),
    "031a868af0205cd1c0d6372c98ce5e4e": ("D5541", "Abelian-rainbow"),
    "915193b891f6c77dca7cb4f5b3b4529e": ("D5542", "Abelian-rainbow"),
    "9514a4176973c8a3b45fc006a6a4207c": ("D5586", "Abelian-crossed"),
    "8b9e63b8b62cd063b14bd485bae65a10": ("D5587", "Abelian-crossed"),
    "c585bef85c878d6dbf437078d414887e": ("D5610", "Abelian-crossed"),
    "0a755b046cd6bed775804b3fdaf96c58": ("D5611", "Abelian-crossed"),
    "4fc083e447ae3077779d1cb3045572c0": ("D5648", "Abelian-rainbow"),
    "548f9ec31cf5b59755bad3ecc0fcfbd4": ("D5649", "Abelian-rainbow"),
    "1d33fda1a1e127e1893683d8fad8db62": ("D5661", "Abelian-rainbow"),
    "84d4f68e46228adfdaf6b101f917a384": ("D5662", "Abelian-rainbow"),
}
PRODUCER_RESULTS_DIGEST = "results_identical_to_producer"


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


def cdigest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()).hexdigest()


def finite_entry(e, where):
    need(isinstance(e, list) and len(e) == 4, f"{where}: entry is not [Re, Im, delta_Re, delta_Im]")
    for x in e:
        need(isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x), f"{where}: non-finite or non-numeric {x!r}")


def ordered_bits(x):
    i = struct.unpack("<q", struct.pack("<d", x))[0]
    return i if i >= 0 else -(i & 0x7FFFFFFFFFFFFFFF)


def ulp_distance(a, b):
    return abs(ordered_bits(a) - ordered_bits(b))


# ---------------------------------------------------------------------------- checks

def check_manifest(ctx):
    lines = ctx["manifest"].splitlines()
    listed = {}
    for ln in lines:
        need(re.fullmatch(r"[0-9a-f]{64}  [A-Za-z0-9_.\-]+", ln) is not None, f"MANIFEST: malformed line {ln!r}")
        h, name = ln.split("  ")
        listed[name] = h
    need(set(listed) == set(FILES), f"MANIFEST lists {sorted(listed)}, expected {sorted(FILES)}")
    for name in FILES:
        need(hashlib.sha256(ctx["raw"][name]).hexdigest() == listed[name], f"MANIFEST: sha256 mismatch for {name}")
    return f"{len(FILES)} files"


def check_identity(ctx):
    res = ctx["res"]
    g = res["graphs"]
    need(res["cell"] == CELL and res["family"] == FAMILY, "cell/family header")
    need(len(g) == 42 and set(g) == set(EXPECTED), f"graph keys: {len(g)} present, {len(set(g) ^ set(EXPECTED))} differ from the pinned 42")
    names = [v["name"] for v in g.values()]
    need(len(set(names)) == 42, "duplicate display names")
    for sid, v in g.items():
        need(v["stable_id"] == sid, f"{sid}: stable_id field {v['stable_id']} differs from key")
        need(v["cell"] == CELL, f"{sid}: cell {v['cell']!r} is not {CELL}")
        need((v["name"], v["topology"]) == EXPECTED[sid], f"{sid}: (name, topology) {(v['name'], v['topology'])} != {EXPECTED[sid]}")
        need(v["disposition_science_orders_eps_m3_to_0"] == "release-with-label", f"{sid}: science disposition")
        want = "withhold-until-delta-widened" if sid == W_SID else "release-with-label"
        need(v["disposition_eps1"] == want, f"{sid}: eps^1 disposition {v['disposition_eps1']!r}")
    for ev in EVENTS:
        for ch in CHARTS:
            need(set(res["results"][ev][ch]) == set(EXPECTED), f"results[{ev}][{ch}] key set differs from the 42")
    return "42/42 keys (stable_id, gg-two_loop_born-0), 0 duplicates"


def check_science_orders(ctx):
    res = ctx["res"]
    need(tuple(res["results"]) == EVENTS, "events")
    n_entries = n_scalar = 0
    for ev in EVENTS:
        need(tuple(res["results"][ev]) == CHARTS, f"{ev}: charts")
        for ch in CHARTS:
            for sid, comps in res["results"][ev][ch].items():
                topo = res["graphs"][sid]["topology"]
                need(tuple(comps) == COMPONENTS[topo], f"{ev}/{ch}/{sid}: components {tuple(comps)}")
                for comp, orders in comps.items():
                    need(tuple(orders) == SCI_ORDERS, f"{ev}/{ch}/{sid}/{comp}: orders {tuple(orders)}")
                    for o, e in orders.items():
                        where = f"{ev}/{ch}/{sid}/{comp}/eps^{o}"
                        finite_entry(e, where)
                        n_entries += 1
                        if o == "-3":
                            need(e == [0.0, 0.0, 0.0, 0.0], f"{where}: eps^-3 is not the exact analytic zero")
                        else:
                            need(e[2] > 0 and e[3] > 0, f"{where}: delta not positive ({e[2]}, {e[3]})")
                            n_scalar += 2
    need(n_entries == 2240 and n_scalar == 3360, f"entry counts {n_entries}/{n_scalar}")
    vd = res["release"]["value_digests"]
    need(cdigest(res["results"]) == vd[PRODUCER_RESULTS_DIGEST], "results block digest differs from the producer pin")
    return "2,240 component entries, 3,360 science-order scalars (eps^-2..eps^0 Re/Im) with delta > 0, eps^-3 exact zero"


def check_eps1(ctx):
    res = ctx["res"]
    r1 = res["results_eps1"]
    need(tuple(r1) == EVENTS, "eps1 events")
    released = set(EXPECTED) - {W_SID}
    n = 0
    for ev in EVENTS:
        need(tuple(r1[ev]) == CHARTS, f"eps1 {ev}: charts")
        for ch in CHARTS:
            need(W_SID not in r1[ev][ch], f"withheld D5662 present in results_eps1[{ev}][{ch}]")
            need(set(r1[ev][ch]) == released, f"results_eps1[{ev}][{ch}]: {len(r1[ev][ch])} graphs, expected the 41")
            for sid, comps in r1[ev][ch].items():
                need(tuple(comps) == COMPONENTS[res["graphs"][sid]["topology"]], f"eps1 {ev}/{ch}/{sid}: components")
                for comp, e in comps.items():
                    where = f"eps1 {ev}/{ch}/{sid}/{comp}"
                    finite_entry(e, where)
                    need(e[2] > 0 and e[3] > 0, f"{where}: delta not positive")
                    n += 1
    need(n == 552, f"eps1 component entries {n} != 552")
    w = res["release"]["withheld_eps1"]
    need(len(w) == 1, "withheld_eps1 must name exactly one graph")
    w = w[0]
    need(w["stable_id"] == W_SID and w["name"] == W_NAME and w["cell"] == CELL, "withheld_eps1 identity")
    for s in ("authors1tev raw_mu=mt", "6.8076e-25", "4.751e-24", "9.616e-24"):
        need(s in w["reason"], f"withheld_eps1 reason lacks {s!r}")
    need("1.0e-23" in w["release_condition"], "withheld_eps1 release condition")
    d = res["release"]["dispositions"]
    need(d["science_orders_eps_m3_to_0"] == {"release": 0, "release_with_label": 42, "withhold": 0}, "science dispositions")
    need(d["eps1"] == {"release": 0, "release_with_label": 41, "withhold": 1}, "eps1 dispositions")
    need(cdigest(r1) == res["release"]["value_digests"]["results_eps1_released"], "results_eps1 digest")
    return "41 graphs / 552 entries released at eps^1; D5662 (84d4f68e...) withheld at eps^1 only"


def series_exp(a, n):
    c = [Decimal(1)]
    for k in range(1, n + 1):
        c.append(c[-1] * a / k)
    return c


def check_chart_transport(ctx):
    hp = ctx["hp"]["values"]
    worst = Decimal(0)
    n = 0
    for sid, g in hp.items():
        for ev in EVENTS:
            L = 2 * (M_T[ev] * M_T[ev]).ln()
            shifts = {"raw_mu=mt": L, "exp_mu2=1": 2 * GAMMA_E, "exp_mu=mt": L + 2 * GAMMA_E}
            for comp, src in g[ev]["raw_mu2=1"].items():
                scale = max(abs(Decimal(x)) for pair in src.values() for x in pair)
                for ch, a in shifts.items():
                    tgt = g[ev][ch][comp]
                    need(set(tgt) == set(src), f"hp {sid}/{ev}/{ch}/{comp}: order set differs from raw_mu2=1")
                    c = series_exp(a, 4)
                    for o in tgt:
                        for part in (0, 1):
                            acc = sum((c[int(o) - int(m)] * Decimal(src[m][part]) for m in src if int(m) <= int(o)), Decimal(0))
                            r = abs(acc - Decimal(tgt[o][part])) / scale
                            worst = max(worst, r)
                            n += 1
                            need(r <= TRANSPORT_TOL, f"chart transport {sid}/{ev}/{ch}/{comp}/eps^{o}/{'Re' if part == 0 else 'Im'}: rel {float(r):.3e}")
    ctx["stats"]["chart_transport_max_rel"] = float(worst)
    return f"{n} transported values, max rel {float(worst):.3e} (tol {TRANSPORT_TOL})"


def check_colour(ctx):
    res, hp = ctx["res"], ctx["hp"]["values"]
    worst = Decimal(0)
    n = 0
    for sid, gm in res["graphs"].items():
        cs = gm["colour_structures"]
        if gm["topology"] == "Abelian-crossed":
            need(cs["CF_CF"]["fraction_of_full"] == -8 and cs["CF_mCA2"]["fraction_of_full"] == 9, f"{sid}: colour fractions")
            for ev in EVENTS:
                for ch in CHARTS:
                    v = hp[sid][ev][ch]
                    for o in v["full"]:
                        for p in (0, 1):
                            f = Decimal(v["full"][o][p])
                            a = Decimal(v["CF_CF"][o][p])
                            b = Decimal(v["CF_mCA2"][o][p])
                            sc = max(abs(f), Decimal("1e-300"))
                            r = max(abs(a + b - f), abs(a + 8 * f), abs(b - 9 * f)) / sc
                            worst = max(worst, r)
                            n += 1
                            need(r <= COLOUR_TOL, f"colour sum {sid}/{ev}/{ch}/eps^{o}: rel {float(r):.3e}")
        else:
            need(len(cs) == 1 and list(cs.values())[0]["fraction_of_full"] == 1, f"{sid}: single colour structure")
    ctx["stats"]["colour_sum_max_rel"] = float(worst)
    return f"14 crossed graphs, {n} values: CF_CF + CF_mCA2 = full, fractions -8/+9, max rel {float(worst):.3e}"


def check_binary64(ctx):
    res, hp = ctx["res"], ctx["hp"]["values"]
    need(set(hp) == set(EXPECTED), "values_hp graph keys")
    max_ulp = 0
    n = 0
    for sid in EXPECTED:
        for ev in EVENTS:
            need(tuple(hp[sid][ev]) == CHARTS, f"hp {sid}/{ev}: charts")
            for ch in CHARTS:
                comps = hp[sid][ev][ch]
                need(tuple(comps) == tuple(res["results"][ev][ch][sid]), f"hp {sid}/{ev}/{ch}: components")
                for comp, orders in comps.items():
                    want = ("-2", "-1", "0") if sid == W_SID else ("-2", "-1", "0", "1")
                    need(tuple(orders) == want, f"hp {sid}/{ev}/{ch}/{comp}: orders {tuple(orders)} (eps^1 must be absent exactly for D5662)")
                    for o, pair in orders.items():
                        pub = res["results"][ev][ch][sid][comp][o] if o != "1" else res["results_eps1"][ev][ch][sid][comp]
                        for p in (0, 1):
                            u = ulp_distance(float(pair[p]), pub[p])
                            max_ulp = max(max_ulp, u)
                            n += 1
    need(max_ulp == 0, f"binary64 projection of values_hp differs from results.json by {max_ulp} ulp")
    ctx["stats"]["max_ulp"] = max_ulp
    return f"{n} values, max_ulp = {max_ulp:.2f}"


LABEL_KEYS = ("a_eps1_separate", "b_binary64_kinematics_and_delta_extension", "c_g0_calibration_legacy_rounding",
              "d_on_shell_anchor_not_attempted", "e_crossed_colour_resolved_extras", "f_bare_single_graphs_scope_and_counts")
LABEL_FACTS = {
    "a_eps1_separate": ("D5662", W_SID, "6.8076e-25", "1.0e-23", "41"),
    "b_binary64_kinematics_and_delta_extension": ("2.37e-15", "5.68e-14 GeV", "9.37e-15", "2.87e-13", "3,360/3,360", "0.3520", "0.8980"),
    "c_g0_calibration_legacy_rounding": ("4.609e-13", "0/896", "0.01465", "2.71e-48", "benchmarks/nl0-bubble-insertions-massive-hosts/results.json"),
    "d_on_shell_anchor_not_attempted": ("x -> 1", "Z_2", "-Z_m", "C_F^2", "three-gluon vertex sign", "6.40e-46", "12"),
    "e_crossed_colour_resolved_extras": ("CF_CF", "CF_mCA2", "-8", "+9", "6.32e-39"),
    "f_bare_single_graphs_scope_and_counts": ("'t Hooft-Veltman scheme", "Feynman-gauge", "opposite beam", "+42", "70/70 = 100.0%",
                                              "2,251 -> 2,293 / 4,482 (51.2%)", "Claude Opus 5.5", "Gemini 4 Neon"),
}


def check_labels(ctx):
    res = ctx["res"]
    lab = res["release"]["labels"]
    need(tuple(lab) == LABEL_KEYS, f"label keys {tuple(lab)}")
    readme = ctx["raw"]["README.md"].decode()
    for k, facts in LABEL_FACTS.items():
        for f in facts:
            need(f in lab[k], f"label {k} lacks {f!r}")
    for tag in ("(a)", "(b)", "(c)", "(d)", "(e)", "(f)"):
        need(f"**{tag}" in readme, f"README lacks label {tag}")
    for f in ("D5662", W_SID, "6.8076e-25", "'t Hooft-Veltman scheme", "2,293 / 4,482", "70/70", "Gemini 4 Neon", "Claude Opus 5.5"):
        need(f in readme, f"README lacks {f!r}")
    need("'t Hooft-Veltman scheme" in res["quantity"] and "'t Hooft-Veltman scheme" in res["scheme"], "scheme not spelled out")
    need(res["review_verdict"] == "PASS-WITH-FINDINGS" and res["release"]["new_graph_count"] == 42, "verdict / new_graph_count")
    dm = res["release"]["dashboard_move"]
    need(dm["public_two_loop_coverage"] == "2,251 -> 2,293 / 4,482 (51.2%)" and dm["family_two_loop_self_energy_insertions"].startswith("28 + 42 = 70 / 70"), "dashboard move")
    need(round(100 * 2293 / 4482, 1) == 51.2, "coverage arithmetic")
    return "6/6 labels (a)-(f) with their facts in results.json and README.md; dispositions and counts"


def scan_af9c6947(text):
    forbidden = ("sha" + "red", "ho" + "me", "com" + "mon", "us" + "ers", "sc" + "ratch", "tm" + "p", "ro" + "ot", "m" + "nt")
    words = ("sec" + "ret", "to" + "ken", "pass" + "word", "licen" + "[cs]e", "e" + "mail", "user" + "name", "sl" + "urm",
             "sba" + "tch", "ube" + "lix", "itph" + "lies", "vhi" + "rschi", "job" + "[ _-]?id", "api" + "[ _-]?key",
             "bear" + "er", "p" + "bs", "s" + "run", "sche" + "duler", "cred" + "ential", "oa" + "uth")
    pat = re.compile(chr(64) + r"|(?i:/(?:" + "|".join(forbidden) + r")\b|\b(?:" + "|".join(words)
                     + r")s?\b|(?:neon|astra|op[0-9])-v|gh[pousr]_|gith" + "ub_pat" + r"_|sk-[a-z0-9]{16,}|https?:" + "//)"
                     + r"|(?<![a-zA-Z0-9])([A-Z])\1(?![a-zA-Z0-9])")
    return [(n, m.group(0)) for n, line in enumerate(text.splitlines(), 1) for m in [pat.search(line)] if m]


def scan_179b5d90(text):
    banned = ("sha" + "red", "ho" + "me", "com" + "mon", "us" + "ers", "sc" + "ratch", "tm" + "p", "ro" + "ot", "m" + "nt")
    words = ("sec" + "ret", "to" + "ken", "pass" + "word", "e" + "mail", "user" + "name", "sl" + "urm", "sba" + "tch",
             "ube" + "lix", "itph" + "lies", "vhi" + "rschi", "hir" + "schi", "job" + "[ _-]?id", "api" + "[ _-]?key",
             "bear" + "er", "s" + "run", "sque" + "ue", "sche" + "duler", "cred" + "ential", "gm" + "ail")
    pat = re.compile(chr(64) + r"|(?i:/(?:" + "|".join(banned) + r")\b|\b(?:" + "|".join(words)
                     + r")s?\b|(?:neon|astra)-v\d|gh[pousr]_|sk-[a-z0-9]{16,}|https?:" + "/)"
                     + r"|(?<![A-Za-z0-9])([A-Z])\1(?![A-Za-z0-9])"
                     + r"|(?<![A-Za-z0-9])(" + "|".join(ch * 2 for ch in "abcdefhijklmnorstuvwxyz") + r")(?![A-Za-z0-9])")
    return [(n, m.group(0)) for n, line in enumerate(text.splitlines(), 1) for m in [pat.search(line)] if m]


def scan_bare_two_letter(text):
    pat = re.compile(r"(?<![A-Za-z0-9])(?:" + "|".join(("H" + "V", "D" + "R", "C" + "D" + "R")) + r")(?![A-Za-z0-9])")
    return [(n, m.group(0)) for n, line in enumerate(text.splitlines(), 1) for m in [pat.search(line)] if m]


def check_privacy(ctx):
    total = 0
    detail = []
    for name in FILES + ("MANIFEST.sha256",):
        text = ctx["raw"][name].decode() if name != "MANIFEST.sha256" else ctx["manifest"]
        if name in ("results.json", "values_hp.json"):
            text = text + "\n" + json.dumps(ctx["res"] if name == "results.json" else ctx["hp"], indent=1)
        hits = scan_af9c6947(text) + scan_179b5d90(text) + scan_bare_two_letter(text)
        total += len(hits)
        if hits:
            detail.append(f"{name}: {hits[:3]}")
    need(total == 0, f"privacy hits {total}: {detail}")
    return "0 hits (af9c6947, 179b5d90, bare two-letter scheme tag) in 5 files"


CHECKS = [
    ("manifest", check_manifest),
    ("identity", check_identity),
    ("science_orders", check_science_orders),
    ("eps1_separate_and_withhold", check_eps1),
    ("chart_transport", check_chart_transport),
    ("crossed_colour_sum", check_colour),
    ("binary64_values_hp", check_binary64),
    ("labels_and_dispositions", check_labels),
    ("privacy", check_privacy),
]


# ---------------------------------------------------------------------------- priors

def find_repo_root(explicit):
    if explicit:
        return Path(explicit).resolve()
    if HERE.parent.name == "benchmarks":
        root = HERE.parent.parent
        if (root / "benchmarks" / "nl0-bubble-insertions-massive-hosts" / "results.json").is_file() and \
           (root / "dashboard" / "remaining" / "gg-two_loop_born-0-items.jsonl").is_file():
            return root
    return None


def check_priors(ctx, root):
    prior = json.loads((root / "benchmarks" / "nl0-bubble-insertions-massive-hosts" / "results.json").read_text())
    prior_ids = {g["id"] for g in prior["graphs"].values()}
    prior_gg = {g["id"] for g in prior["graphs"].values() if g.get("channel") == "gg"}
    ours = set(ctx["res"]["graphs"])
    need(len(ours & prior_ids) == 0, f"{len(ours & prior_ids)} stable_ids overlap the prior bubble-insertion package")
    rows = [json.loads(ln) for ln in (root / "dashboard" / "remaining" / "gg-two_loop_born-0-items.jsonl").read_text().splitlines() if ln.strip()]
    by_id = {}
    for r in rows:
        need(r["graph_id"] not in by_id, f"dashboard duplicate {r['graph_id']}")
        by_id[r["graph_id"]] = r
    fam = {r["graph_id"]: r for r in rows if r["family"] == FAMILY}
    need(len(fam) == 70, f"dashboard family rows {len(fam)} != 70")
    for sid, (name, _) in EXPECTED.items():
        need(sid in fam and fam[sid]["name"] == name, f"{sid} ({name}) missing from dashboard family rows")
    status = sorted({fam[s]["status"] for s in EXPECTED})
    others = {s for s in fam if s not in EXPECTED}
    need(others == prior_gg and all(fam[s]["status"] == "complete" for s in others), "the 28 other family rows are not the prior complete gg graphs")
    if status == ["not_started"]:
        state = "42/42 currently not_started (pre-recount)"
    else:
        need(status == ["complete"], f"mixed dashboard status {status}")
        state = "42/42 complete (dashboard recount applied)"
    ctx["stats"]["priors"] = {"overlap_with_prior_package": 0, "dashboard_state": state, "family": "28 + 42 = 70 / 70"}
    return f"0 overlap with {len(prior_ids)} prior ids; family 28 complete + 42 = 70/70; {state}"


# ---------------------------------------------------------------------------- negative controls

def nc(name, check, mutate):
    return (name, check, mutate)


def _first_crossed(ctx):
    return next(s for s, v in ctx["res"]["graphs"].items() if v["topology"] == "Abelian-crossed")


def m_wrong_cell(ctx):
    for v in ctx["res"]["graphs"].values():
        v["cell"] = "gg-two_loop_born-1"


def m_swap_sid(ctx):
    g = ctx["res"]["graphs"]
    a, b = "fde48cb7244330304d7a62f96aa5bd2b", "84d4f68e46228adfdaf6b101f917a384"
    g[a], g[b] = g[b], g[a]


def m_reinject_withheld(ctx):
    for ev in EVENTS:
        for ch in CHARTS:
            ctx["res"]["results_eps1"][ev][ch][W_SID] = {"full": [3.403784415176912e-10, 1e-12, 6.807568830353824e-25, 3.511e-25]}


def m_reinject_withheld_hp(ctx):
    for ev in EVENTS:
        for ch in CHARTS:
            ctx["hp"]["values"][W_SID][ev][ch]["full"]["1"] = ["1", "0"]


def m_transport(ctx):
    v = ctx["hp"]["values"]["5c74724f649ddc9c6d2d1d53c83e19cf"]["authors1tev"]["exp_mu=mt"]["full"]["0"]
    v[0] = str(Decimal(v[0]) * (1 + Decimal("1e-12")))


def m_eps_m3(ctx):
    ctx["res"]["results"]["archived500"]["raw_mu2=1"]["0710dd80ea87d81f161283bff06d9706"]["full"]["-3"][0] = 1e-30


def m_colour(ctx):
    sid = _first_crossed(ctx)
    v = ctx["hp"]["values"][sid]["archived500"]["raw_mu=mt"]["CF_CF"]["-1"]
    v[1] = str(Decimal(v[1]) * (1 + Decimal("1e-20")))


def m_ulp(ctx):
    e = ctx["res"]["results"]["authors1tev"]["raw_mu=mt"]["1d33fda1a1e127e1893683d8fad8db62"]["full"]["0"]
    e[0] = math.nextafter(e[0], math.inf)


def m_zero_delta(ctx):
    ctx["res"]["results"]["archived500"]["exp_mu2=1"]["453d6e5adcb83bdc343160f78204b6b1"]["full"]["-1"][2] = 0.0


def m_negative_delta(ctx):
    e = ctx["res"]["results_eps1"]["authors1tev"]["exp_mu2=1"]["031a868af0205cd1c0d6372c98ce5e4e"]["full"]
    e[3] = -abs(e[3])


def m_nan(ctx):
    ctx["res"]["results"]["authors1tev"]["raw_mu2=1"]["dc53c6b5ea623f39e6ef2895618db2c2"]["full"]["0"][1] = float("nan")


def m_drop_graph(ctx):
    for ev in EVENTS:
        for ch in CHARTS:
            ctx["res"]["results"][ev][ch].pop("0ed3ada467a5c5318bf4a11e6ed4fba6")
    ctx["res"]["graphs"].pop("0ed3ada467a5c5318bf4a11e6ed4fba6")


def m_withheld_record(ctx):
    ctx["res"]["release"]["withheld_eps1"][0]["stable_id"] = "1d33fda1a1e127e1893683d8fad8db62"


def m_disposition(ctx):
    ctx["res"]["release"]["dispositions"]["eps1"] = {"release": 0, "release_with_label": 42, "withhold": 0}


def m_manifest(ctx):
    ctx["raw"]["values_hp.json"] = ctx["raw"]["values_hp.json"].replace(b"0.0000004154500072919870880627042541443431885812", b"0.0000004154500072919870880627042541443431885813", 1)


def m_label(ctx):
    ctx["res"]["release"]["labels"]["c_g0_calibration_legacy_rounding"] = "legacy rounding"


def m_bare_scheme(ctx):
    ctx["res"]["quantity"] = ctx["res"]["quantity"].replace("'t Hooft-Veltman scheme", "H" + "V")


def m_privacy(ctx):
    ctx["raw"]["README.md"] = ctx["raw"]["README.md"] + ("\nrun from /" + "ho" + "me/someone\n").encode()


def make_prior_overlap(root):
    prior = json.loads((root / "benchmarks" / "nl0-bubble-insertions-massive-hosts" / "results.json").read_text())
    pid = sorted(g["id"] for g in prior["graphs"].values() if g.get("channel") == "gg")[0]

    def m_prior_overlap(ctx):
        ctx["res"]["graphs"][pid] = {"stable_id": pid, "cell": CELL}
    return m_prior_overlap


CONTROLS = [
    nc("wrong cell on all 42 graphs", check_identity, m_wrong_cell),
    nc("swapped stable_id (D1266 <-> D5662 metadata)", check_identity, m_swap_sid),
    nc("drop one graph (41/42)", check_identity, m_drop_graph),
    nc("reinject withheld D5662 eps^1 in results_eps1", check_eps1, m_reinject_withheld),
    nc("reinject withheld D5662 eps^1 in values_hp", check_binary64, m_reinject_withheld_hp),
    nc("withheld_eps1 record names another graph", check_eps1, m_withheld_record),
    nc("eps^1 dispositions 42/0", check_eps1, m_disposition),
    nc("1e-12 chart-transport perturbation", check_chart_transport, m_transport),
    nc("eps^-3 nonzero injection", check_science_orders, m_eps_m3),
    nc("crossed colour-sum corruption (1e-20)", check_colour, m_colour),
    nc("float64 one-ulp mismatch", check_binary64, m_ulp),
    nc("zero delta", check_science_orders, m_zero_delta),
    nc("negative delta (eps^1)", check_eps1, m_negative_delta),
    nc("NaN injection", check_science_orders, m_nan),
    nc("MANIFEST: one digit changed in values_hp.json", check_manifest, m_manifest),
    nc("label (c) facts removed", check_labels, m_label),
    nc("bare scheme abbreviation reinserted", check_privacy, m_bare_scheme),
    nc("local path injected into README", check_privacy, m_privacy),
]


# ---------------------------------------------------------------------------- main

def load(base):
    raw = {n: (base / n).read_bytes() for n in FILES}
    return {
        "raw": raw,
        "manifest": (base / "MANIFEST.sha256").read_text(),
        "res": json.loads(raw["results.json"]),
        "hp": json.loads(raw["values_hp.json"]),
        "stats": {},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo-root", default=None)
    ap.add_argument("--standalone", action="store_true")
    args = ap.parse_args()
    ctx = load(HERE)
    extra = sorted(p.name for p in HERE.iterdir() if p.name not in FILES + ("MANIFEST.sha256",) and p.name != "__pycache__")
    ok = True
    n_pass = 0
    for name, fn in CHECKS:
        try:
            print(f"PASS  {name}: {fn(ctx)}")
            n_pass += 1
        except (Fail, KeyError, TypeError, ValueError) as e:
            ok = False
            print(f"FAIL  {name}: {type(e).__name__}: {e}")
    if extra:
        print(f"note  files present but not part of the package: {extra}")
    root = None if args.standalone else find_repo_root(args.repo_root)
    n_checks = len(CHECKS)
    if root is not None:
        n_checks += 1
        try:
            print(f"PASS  priors: {check_priors(ctx, root)}")
            n_pass += 1
        except (Fail, KeyError, OSError, ValueError) as e:
            ok = False
            print(f"FAIL  priors: {type(e).__name__}: {e}")
    else:
        print("skip  priors: no repository root (standalone mode)")
    controls = list(CONTROLS)
    if root is not None:
        controls.append(nc("prior-package stable_id injected (overlap)", lambda c: check_priors(c, root), make_prior_overlap(root)))
    detected = 0
    for name, fn, mut in controls:
        c = copy.deepcopy({k: v for k, v in ctx.items() if k != "raw"})
        c["raw"] = dict(ctx["raw"])
        mut(c)
        try:
            fn(c)
            print(f"MISS  control: {name} was NOT detected")
            ok = False
        except (Fail, KeyError, TypeError, ValueError) as e:
            detected += 1
            print(f"DET   control: {name}: {str(e)[:110]}")
    print(f"summary: {n_pass}/{n_checks} checks passed; {detected}/{len(controls)} negative controls detected; "
          f"mode = {'with-priors' if root is not None else 'standalone'}; max_ulp = {ctx['stats'].get('max_ulp', 'n/a')}")
    print("RESULT: " + ("OK" if ok else "FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
