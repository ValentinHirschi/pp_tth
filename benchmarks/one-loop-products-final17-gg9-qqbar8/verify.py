#!/usr/bin/env python3
"""Offline verifier for benchmarks/one-loop-products-final17-gg9-qqbar8/ (standard library only).

    python3 -B verify.py                      # auto-detects the repository around the package (prior checks)
    python3 -B verify.py --standalone         # package files only, no prior packages
    python3 -B verify.py --with-priors DIR    # DIR holds benchmarks/<prior packages> (a repository root)
    python3 -B verify.py --negative-controls  # also run the tamper/corruption controls (each must exit nonzero)

Checks MANIFEST.sha256; the 17 target graphs and 2 calibration controls; a byte-for-byte rebuild of the two
certified V2 tables (central values and allowances unchanged); the 30-digit central values; the allowance
chain Decimal(printed u_abs) >= Decimal(binary64 u_abs) >= Decimal(u_abs_35d) and rel_u for all 1,392 entries;
the exact squared zero floor of the 240 structural sub-leading entries; exact raw -> exp and mu = m_t ->
mu^2 = 1 chart transport (2,784 components); the five release labels and the corrected legacy-comparison
disclosure; the dashboard move arithmetic; privacy. With the prior packages present it also re-derives the
legacy comparison of D3310, D3120 and D652 and the event top masses. Writes nothing unless --summary-json.
"""
import argparse
import copy
import gzip
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = "one-loop-products-final17-gg9-qqbar8"
FILES = ("README.md", "results.json", "verify.py")
EVENTS = ("archived500", "authors1tev")
ORDERS = (-4, -3, -2, -1, 0, 1)
CELL = {"gg": "gg-two_loop_born-0", "qqbar": "qqbar-two_loop_born-0"}
TARGETS = {
    "gg": {"D1370": "1b287a1ce0ccd329a4b7d81911a874fa", "D1395": "1e4909db7486b11dd8d76445a4b6df0a",
           "D1399": "4d0772431ba6c7f379d7469750d53ebc", "D1318": "52fb27964edde6559b9e529a905fd7b2",
           "D1311": "8c53761f3fe0b6af91c204843e003c24", "D1366": "8ef7a242f149ddabce4ac15048eb3088",
           "D1297": "c1b2e4ec4a5b41f9870bb9b3cadbc14a", "D1301": "efcc63b4e566a84f7b2ec45b27bf9308",
           "D3310": "fb99198eae0b1c1c950854131f16ca85"},
    "qqbar": {"D554": "0f3d81c2411efa00994db24c1ff20593", "D561": "2a4a2b357d46d3b68dd6ccf0bab17d91",
              "D540": "2b7feaef06a6abd0cd5b6e78d729493b", "D544": "57bb96a13768556a1a4af6dfeea02239",
              "D589": "70917d1202b1437e1cfe63601d720635", "D604": "aaf784699937f7609b30d7863522901f",
              "D585": "ebccf184331d27fc93a2d5ce7d77bfa3", "D600": "fa4a0d8112c4f79e59ac497f4080a6d5"},
}
CALIB = {"gg": ("D3120", "80d868abb9edea4023020d19f0dfe2b9"), "qqbar": ("D652", "8d8605118930fa7b589a1886333e0c8e")}
BLOCKS = {
    "gg": [f"{mu}|{ref}|{meas}" for ref in ("helicity", "helicity_ref_top") for mu in ("mt", "1") for meas in ("raw", "exp")],
    "qqbar": [f"{mu}|{meas}" for mu in ("mt", "1") for meas in ("raw", "exp")],
}
# Certified V2 tables (Claude Opus 5.5), certified by the independent v2 review (GPT 6.3 Astra).
V2_PINS = {
    "gg": {"file_sha256": "eeb12b08adbae1cbbb63110a6888d5b2700018e79670c29b33a1c2d333054d12",
           "entries_content_sha256": "968bc6cc54b471c3d75ef511c9e279f752ab15226b8299c7d815adf9fd7fcd62"},
    "qqbar": {"file_sha256": "1a6e485a4df187fb9127865f4475fa83ab10c62a5f658e09a14dcc91deca42ff",
              "entries_content_sha256": "f9e75c93b507ed30bfca06f01fe19be0fd407fdbb3c01feaa7fb945cdbe933f1"},
}
REVIEW_PINS = {
    "v2_producer": "ec7f186ff520a3b37f2a2a5ca979cc7c4d8308a454cccdd13fd2eb1214840f32",
    "v2_independent_review": "13cdcedf9e6333151a50c25093acfd67c763e3c7af6ffb29c6822d80718a28c0",
    "v1_independent_review": "1d5ba9541cb14903173258cb9a9d10915397f29e3336f252f16b24155c261196",
}
PRIOR_PINS = {
    "benchmarks/gg-nl0-one-loop-products-stage2/fixtures/events.json":
        "59512d210b1d032ae0ef36d19ef51e146fb3b06b1459abbe1fd73706565a6200",
    "benchmarks/qqbar-nl0-one-loop-products38/fixtures/events.json":
        "cfc38552f3e8f1891b80242e17d8f0e6e7dad1eec26dde47de852cc3e6c9c680",
    "benchmarks/gg-nl0-one-loop-products-stage3-batchB2/fixtures/release-values.json.gz":
        "ec89e93ce279bc5ea01821094b5319fe8ce1d8a242e7699ae69c044f36371a4b",
    "benchmarks/qqbar-nl0-one-loop-products-stage2/fixtures/graphs/D652.json":
        "ccff4834b9cbe0b250e4f500b89a4cb820f144549d29ac8282eebd57665d0b42",
}
SCHEME = "'t Hooft-Veltman"
LABELS = [
    "Use 't Hooft-Veltman with four-dimensional external tree gluons, gg sum B*G without averaging or doubling, qqbar 2 sum B*G including external fermion ordering sign.",
    "Keep events, reference choices, scales and measures distinct. Units GeV^-2. Use exact 1 TeV masses gg 3078632557772803/17592186044416 and qqbar 175.00000000000017 GeV.",
    "Science orders eps^-4 through eps^0. Report eps^1 separately as supplemental.",
    "V2 replaces V1 allowances only. Both component and modulus covered. Relative allowances use the block component maximum including eps^1.",
    "D3310 completes partial coverage. At 1e-10 of block maximum, D3310 has 3 exceedances and D3120 has 10. Legacy allowances cover 80/80 and 96/96 respectively.",
]
STALE_DISCLOSURE = (
    "D3310 and D3120 differ from the published historical batch B2 values by more than 1e-10 of the block maximum in 3 and 10 "
    "entries respectively (independent comparison); all 80/80 compared entries lie inside the published legacy uncertainties, "
    "consistent with legacy precision. Central values here are unchanged.")
DISCLOSURE = (
    "D3310 and D3120 differ from the published historical batch B2 values by more than 1e-10 of the block maximum in 3 and 10 "
    "entries respectively (independent comparison); the legacy allowances cover D3310 80/80 and D3120 96/96 compared entries "
    "(every compared entry lies inside the published legacy uncertainties), consistent with legacy precision. "
    "Central values here are unchanged.")
# Exact top masses (GeV) of the two events, per channel (the fixtures of the prior packages are cross-checked when present).
MT = {("gg", "archived500"): Fraction(1733, 10), ("gg", "authors1tev"): Fraction(3078632557772803, 17592186044416),
      ("qqbar", "archived500"): Fraction(1733, 10), ("qqbar", "authors1tev"): Fraction(17500000000000017, 100000000000000)}
GAMMA_E_REF = Decimal("0.57721566490153286060651209008240243104215933593992359880576723488486772677766467093694706329")
PREC = 90


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


def sha256(b):
    return hashlib.sha256(b).hexdigest()


def content_sha(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode())


# ---------------------------------------------------------------------------- loading
def load(pkg, priors):
    ctx = {"pkg": pkg, "priors": priors, "raw": {}}
    for name in FILES + ("MANIFEST.sha256",):
        p = pkg / name
        ctx["raw"][name] = p.read_bytes() if p.is_file() else None
    raw = ctx["raw"]["results.json"]
    ctx["res"] = json.loads(raw) if raw is not None else None
    ctx["dec"] = json.loads(raw, parse_float=Decimal) if raw is not None else None   # printed decimals, exact
    return ctx


def iter_entries(ctx, which="dec"):
    for ch in ("gg", "qqbar"):
        for key, e in ctx[which]["channels"][ch]["entries"].items():
            for ev in EVENTS:
                for bn, blk in e["events"][ev]["blocks"].items():
                    for o, ent in blk["orders"].items():
                        yield ch, key, e, ev, bn, blk, int(o), ent


# ---------------------------------------------------------------------------- checks
def check_manifest(ctx):
    need(ctx["raw"]["MANIFEST.sha256"] is not None, "MANIFEST.sha256 missing")
    rows = {}
    for line in ctx["raw"]["MANIFEST.sha256"].decode().splitlines():
        h, name = line.split("  ", 1)
        rows[name] = h
    need(sorted(rows) == sorted(FILES), f"MANIFEST lists {sorted(rows)}, expected {sorted(FILES)}")
    for name in FILES:
        need(ctx["raw"][name] is not None, f"{name} missing")
        got = sha256(ctx["raw"][name])
        need(got == rows[name], f"{name}: sha256 {got} != MANIFEST {rows[name]}")
    return f"{len(FILES)}/{len(FILES)} files match MANIFEST.sha256"


def check_identity(ctx):
    res = ctx["res"]
    need(res["credits"] == {"producer": "Claude Opus 5.5", "independent_reviewer": "GPT 6.3 Astra",
                            "release_steward": "Claude Opus 5.5"}, "credits")
    disp = res["release"]["dispositions"]
    names = [n for ch in ("gg", "qqbar") for n in TARGETS[ch]]
    need(sorted(disp) == sorted(names), f"dispositions {sorted(disp)}")
    need(res["release"]["counts"] == {"release": 0, "release_with_label": 17, "withhold": 0}, "release counts")
    need(res["release"]["partial_to_complete"] == ["D3310"] and res["release"]["new_graph_count"] == 16, "partial/new counts")
    n_target = n_cal = 0
    for ch in ("gg", "qqbar"):
        ents = res["channels"][ch]["entries"]
        want = {f"{sid}|{CELL[ch]}": n for n, sid in TARGETS[ch].items()}
        cname, csid = CALIB[ch]
        want[f"{csid}|{CELL[ch]}"] = cname
        need(sorted(ents) == sorted(want), f"{ch}: entry keys differ from the 17 targets + calibration "
                                           f"(missing {sorted(set(want) - set(ents))}, extra {sorted(set(ents) - set(want))})")
        for key, e in ents.items():
            need(e["name"] == want[key] and f"{e['stable_id']}|{e['cell']}" == key, f"{key}: name/stable_id/cell")
            need(sorted(e["events"]) == sorted(EVENTS), f"{e['name']}: events")
            for ev in EVENTS:
                need(sorted(e["events"][ev]["blocks"]) == sorted(BLOCKS[ch]), f"{e['name']} {ev}: blocks")
                for blk in e["events"][ev]["blocks"].values():
                    need(sorted(int(o) for o in blk["orders"]) == list(ORDERS), f"{e['name']}: orders")
            if e["name"] == cname:
                need(e["role"] == "calibration-control", f"{cname}: role")
                n_cal += 1
            else:
                d = disp[e["name"]]
                need(e["role"] == "target" and d["channel"] == ch and d["cell"] == CELL[ch] and d["stable_id"] == e["stable_id"]
                     and d["status"] == "release-with-label", f"{e['name']}: disposition")
                change = "partial to complete" if e["name"] == "D3310" else "new"
                need(d["change"] == change and e["status"] == ("partial-to-complete" if change != "new" else "new-complete"),
                     f"{e['name']}: change")
                n_target += 1
    need((n_target, n_cal) == (17, 2), "graph counts")
    return "17 targets (gg 9 incl. D3310 partial -> complete, qqbar 8) + 2 calibration controls (D3120, D652), all release-with-label"


def check_v2_rebuild(ctx):
    """Rebuild the certified V2 tables byte for byte: proves every central value and allowance is unchanged."""
    out = []
    for ch in ("gg", "qqbar"):
        c = ctx["res"]["channels"][ch]
        conv = dict(c["conventions"])
        need(conv.get("legacy_precision_disclosure") == DISCLOSURE, f"{ch}: corrected disclosure missing in conventions")
        conv["legacy_precision_disclosure"] = STALE_DISCLOSURE
        doc = {"schema": c["schema"], "model": c["model"], "conventions": conv, "entries": c["entries"]}
        fs = sha256((json.dumps(doc, indent=1) + "\n").encode())
        es = content_sha(c["entries"])
        need(es == V2_PINS[ch]["entries_content_sha256"] == c["entries_content_sha256"], f"{ch}: entries content_sha256 {es}")
        need(fs == V2_PINS[ch]["file_sha256"] == c["certified_v2_file_sha256"], f"{ch}: rebuilt V2 file sha256 {fs}")
        out.append(f"{ch} {fs[:12]}/{es[:12]}")
    prov = ctx["res"]["provenance"]["review_records"]
    need({k: v["content_sha256"] for k, v in prov.items()} == REVIEW_PINS, "review record pins")
    return "certified V2 tables rebuilt byte for byte (" + ", ".join(out) + "); 0 central values or allowances changed"


def check_central(ctx):
    n = 0
    for ch, key, e, ev, bn, blk, o, ent in iter_entries(ctx, "res"):
        for s in ent["value_30d"]:
            d = Decimal(s)
            need(isinstance(s, str) and f"{d:.29e}" == s and d.is_finite(), f"{e['name']} {ev} {bn} {o}: value_30d {s!r}")
        need(ent["science_order"] is (o <= 0), f"{e['name']} {ev} {bn} {o}: science_order flag")
        n += 1
    for ch, key, e, ev, bn, blk, o, ent in iter_entries(ctx, "dec"):
        if o == ORDERS[0]:
            m = max(max(abs(Decimal(x)) for x in ob["value_30d"]) for ob in blk["orders"].values())
            need(float(m) == float(blk["block_max_abs"]), f"{e['name']} {ev} {bn}: block_max_abs")
            need(blk["leading_order"] in (-3, -2), f"{e['name']}: leading order")
    need(n == 1392, f"{n} entries")
    return f"{n} entries x 2 components: 30-digit decimal central values, science orders eps^-4..eps^0, eps^1 supplemental, block maxima"


def check_allowances(ctx):
    short = {"printed<binary64": 0, "binary64<u35": 0, "u35<=0": 0, "u35 digits": 0, "printed not repr": 0,
             "rel_u": 0}
    roles = {"target": 0, "calibration-control": 0}
    for ch, key, e, ev, bn, blk, o, ent in iter_entries(ctx, "dec"):
        roles[e["role"]] += 1
        u35 = Decimal(ent["u_abs_35d"])
        printed = ent["u_abs"]                       # exact printed decimal of the JSON literal
        f = float(printed)
        binary = Decimal(f)                          # Decimal.from_float: the exact binary64 value
        short["printed<binary64"] += not printed >= binary
        short["binary64<u35"] += not binary >= u35
        short["u35<=0"] += not u35 > 0
        short["u35 digits"] += len(u35.as_tuple().digits) != 35
        short["printed not repr"] += Decimal(repr(f)) != printed
        m = max(max(abs(Decimal(x)) for x in ob["value_30d"]) for ob in blk["orders"].values())
        ru = ent["rel_u"]
        short["rel_u"] += not (ru >= Decimal(float(ru)) and Decimal(float(ru)) * m >= u35)
    need(roles == {"target": 1248, "calibration-control": 144}, f"roles {roles}")
    need(sum(short.values()) == 0, f"allowance shortfalls {short}")
    return ("1,248 target + 144 calibration entries: Decimal(printed u_abs) >= Decimal.from_float(u_abs) >= "
            "Decimal(u_abs_35d) > 0, 35 digits, rel_u covers u_abs_35d / block maximum: 0 shortfalls")


def check_zero_floor(ctx):
    n = bad = 0
    with localcontext() as c:
        c.prec = 200
        for ch, key, e, ev, bn, blk, o, ent in iter_entries(ctx, "dec"):
            if o < blk["leading_order"]:
                n += 1
                x, y = (Decimal(s) for s in ent["value_30d"])
                u35, up = Decimal(ent["u_abs_35d"]), ent["u_abs"]
                bad += not (u35 * u35 >= x * x + y * y and up * up >= x * x + y * y)
    need(n == 240, f"{n} zero-floor candidates, expected 240")
    need(bad == 0, f"{bad} squared zero-floor shortfalls")
    return f"{n}/240 structural sub-leading entries satisfy u^2 >= Re^2 + Im^2 exactly: 0 shortfalls"


def gamma_e():
    """Euler's constant from the Brent-McMillan series (error ~ exp(-4n)), checked against GAMMA_E_REF."""
    with localcontext() as c:
        c.prec = PREC + 70
        n = 60
        a = -Decimal(n).ln()
        b = Decimal(1)
        u, v = a, b
        n2 = Decimal(n * n)
        for k in range(1, 2000):
            b = b * n2 / (k * k)
            a = (a * n2 / k + b) / k
            u += a
            v += b
            if k > 4 * n and abs(a) < abs(u) * Decimal(10) ** -(PREC + 60) and b < v * Decimal(10) ** -(PREC + 60):
                break
        g = u / v
    need(abs(g - GAMMA_E_REF) < Decimal("1e-88"), "gamma_E series disagrees with the reference digits")
    return +g


def exp_series(a, nmax=5):
    out, t = [], Decimal(1)
    for k in range(nmax + 1):
        out.append(t)
        t = t * a / (k + 1)
    return out


def check_transport(ctx):
    viol = n = 0
    worst = Decimal(0)
    with localcontext() as c:
        c.prec = PREC
        ge = gamma_e()
        tex = exp_series(2 * ge)                     # raw -> exp: exp(2 gamma_E eps) (two loops)
        for ch in ("gg", "qqbar"):
            for key, e in ctx["dec"]["channels"][ch]["entries"].items():
                for ev in EVENTS:
                    mt = MT[(ch, ev)]
                    lmt = Decimal(mt.numerator).ln() - Decimal(mt.denominator).ln()
                    tmu = exp_series(-4 * lmt)       # mu = m_t -> mu^2 = 1: (1/m_t^2)^(2 eps)
                    B = e["events"][ev]["blocks"]
                    refs = ("helicity|", "helicity_ref_top|") if ch == "gg" else ("",)
                    pairs = []
                    for ref in refs:
                        for meas in ("raw", "exp"):
                            pairs.append((f"mt|{ref}{meas}", f"1|{ref}{meas}", tmu))
                        for mu in ("mt", "1"):
                            pairs.append((f"{mu}|{ref}raw", f"{mu}|{ref}exp", tex))
                    for src, dst, T in pairs:
                        S, Dd = B[src]["orders"], B[dst]["orders"]
                        for ordn in ORDERS:
                            for comp in (0, 1):
                                acc = Decimal(0)
                                bound = Decimal(Dd[str(ordn)]["u_abs_35d"])
                                for m in ORDERS:
                                    k = ordn - m
                                    if 0 <= k < len(T):
                                        acc += T[k] * Decimal(S[str(m)]["value_30d"][comp])
                                        bound += abs(T[k]) * Decimal(S[str(m)]["u_abs_35d"])
                                bound += Decimal("1e-80") * (1 + abs(acc))
                                dev = abs(acc - Decimal(Dd[str(ordn)]["value_30d"][comp]))
                                n += 1
                                viol += dev > bound
                                worst = max(worst, dev / bound)
    need(n == 2784, f"{n} transport components, expected 2784")
    need(viol == 0, f"{viol} chart-transport violations (max dev / propagated u = {worst:.3e})")
    return f"{n} components: raw -> exp and mu = m_t -> mu^2 = 1, 0 violations (max dev / propagated u = {worst:.4e})"


def check_labels(ctx):
    res = ctx["res"]
    readme = ctx["raw"]["README.md"].decode()
    need(res["required_labels"] == LABELS, "results.json: the five required labels are not verbatim")
    flat = " ".join(readme.split())
    for i, lab in enumerate(LABELS, 1):
        need(lab in flat, f"README.md: required label {i} missing or altered")
    need(res["legacy_comparison_disclosure"] == DISCLOSURE, "results.json: corrected legacy disclosure missing")
    for ch in ("gg", "qqbar"):
        need(res["channels"][ch]["conventions"]["legacy_precision_disclosure"] == DISCLOSURE, f"{ch}: stale disclosure")
    need(DISCLOSURE in flat, "README.md: corrected legacy disclosure missing")
    raw = ctx["raw"]["results.json"].decode()
    need("all 80/80" not in raw and "all 80/80" not in readme, "stale 'all 80/80' disclosure still present")
    lc = res["legacy_comparison"]
    need(lc["D3310"]["compared"] == 80 and lc["D3310"]["above_1e-10_of_block_max"] == 3 and lc["D3310"]["outside_legacy_allowance"] == 0
         and lc["D3120"]["compared"] == 96 and lc["D3120"]["above_1e-10_of_block_max"] == 10
         and lc["D3120"]["outside_legacy_allowance"] == 0 and lc["D652"]["compared"] == 24, "legacy comparison summary")
    need(SCHEME in res["scheme"] and SCHEME in readme and all(SCHEME in res["channels"][ch]["conventions"]["scheme"]
                                                             for ch in ("gg", "qqbar")), "scheme not spelled out")
    for ch, needle in (("gg", "sum_{h,c} B^* G"), ("qqbar", "2 sum_{h,c} B^* G")):
        need(res["channels"][ch]["conventions"]["normalisation"].startswith(needle), f"{ch}: normalisation")
    for who in ("Claude Opus 5.5", "GPT 6.3 Astra"):
        need(who in readme, f"README.md: credit {who} missing")
    return "5/5 required labels verbatim in results.json and README.md; corrected D3310 80/80 / D3120 96/96 disclosure everywhere"


def check_counts(ctx):
    dm = ctx["res"]["release"]["dashboard_move"]
    need(2293 + 17 == 2310 and 288 + 9 == 297 and 121 + 8 == 129 and 1437 + 9 == 1446 and 328 + 8 == 336, "arithmetic")
    need(round(100 * 2293 / 4482, 1) == 51.2 and round(100 * 2310 / 4482, 1) == 51.5, "percentages")
    need(dm["public_two_loop_coverage"] == "2,293 -> 2,310 / 4,482 (51.2% -> 51.5%)", "coverage move")
    need(dm["gg_one_loop_products"].startswith("288 + 9 = 297 / 297") and dm["qqbar_one_loop_products"].startswith("121 + 8 = 129 / 129"),
         "family closure")
    readme = " ".join(ctx["raw"]["README.md"].decode().split())
    for s in ("2,293 -> 2,310 / 4,482", "297/297", "129/129"):
        need(s in readme, f"README.md: {s!r} missing")
    return "dashboard move 2,293 -> 2,310 / 4,482; gg one-loop-products 297/297, qqbar 129/129"


def _scanners():
    banned = ("sha" + "red", "ho" + "me", "com" + "mon", "us" + "ers", "sc" + "ratch", "tm" + "p", "ro" + "ot", "m" + "nt")
    words = ("sec" + "ret", "to" + "ken", "pass" + "word", "e" + "mail", "user" + "name", "sl" + "urm", "sba" + "tch",
             "sque" + "ue", "ube" + "lix", "itph" + "lies", "vhi" + "rschi", "hir" + "schi", "job" + "[ _-]?id",
             "api" + "[ _-]?key", "bear" + "er", "s" + "run", "sche" + "duler", "cred" + "ential", "gm" + "ail", "o" + "auth")
    general = re.compile(chr(64) + r"|(?i:/(?:" + "|".join(banned) + r")\b|\b(?:" + "|".join(words)
                         + r")s?\b|(?:neon|astra|op[0-9])-v\d|gh[pousr]_|sk-[a-z0-9]{16,}|https?:" + "/)")
    doubled = re.compile(r"(?<![A-Za-z0-9])([A-Z])\1(?![A-Za-z0-9])"
                         + r"|(?<![A-Za-z0-9])(" + "|".join(ch * 2 for ch in "abcdefhijklmnorstuvwxyz") + r")(?![A-Za-z0-9])")
    tags = re.compile(r"(?<![A-Za-z0-9])(?:" + "|".join(("H" + "V", "D" + "R", "C" + "D" + "R")) + r"|"
                      + "|".join(("c" + "c", "c" + "x", "g" + "x", "o" + "x", "o" + "a", "g" + "p", "c" + "d")) + r")(?![A-Za-z0-9])")
    return general, doubled, tags


def privacy_hits(text):
    hits = []
    for pat in _scanners():
        for n, line in enumerate(text.splitlines(), 1):
            for m in pat.finditer(line):
                hits.append((n, m.group(0)))
    return hits


def check_privacy(ctx):
    total, detail = 0, []
    for name in FILES + ("MANIFEST.sha256",):
        text = ctx["raw"][name].decode()
        hits = privacy_hits(text)
        total += len(hits)
        if hits:
            detail.append(f"{name}: {hits[:3]}")
    need(total == 0, f"privacy hits {total}: {detail}")
    return "0 privacy hits (paths, identities, batch systems, keys, bare scheme abbreviations, two-letter tags)"


def find_priors(arg_dir, standalone):
    if standalone:
        return None
    cands = [Path(arg_dir)] if arg_dir else [HERE.parent.parent, HERE.parent]
    for c in cands:
        if all((c / rel).is_file() for rel in PRIOR_PINS):
            return c.resolve()
    if arg_dir:
        raise SystemExit(f"--with-priors {arg_dir}: prior packages not found")
    return None


def check_priors(ctx):
    root = ctx["priors"]
    if root is None:
        return "SKIPPED (standalone: prior packages absent)"
    for rel, h in PRIOR_PINS.items():
        need(sha256((root / rel).read_bytes()) == h, f"prior file {rel}: sha256 mismatch")
    # event top masses
    eg = json.loads((root / "benchmarks/gg-nl0-one-loop-products-stage2/fixtures/events.json").read_bytes(), parse_float=Fraction)
    eq = json.loads((root / "benchmarks/qqbar-nl0-one-loop-products38/fixtures/events.json").read_bytes(), parse_float=Fraction)
    need(Fraction(eg["archived"]["mt_GeV"]) == MT[("gg", "archived500")] and Fraction(eg["1TeV"]["mt"]) == MT[("gg", "authors1tev")],
         "gg event top masses")
    need(Fraction(eq["events"]["archived"]["mt_GeV"]) == MT[("qqbar", "archived500")]
         and Fraction(eq["events"]["authors"]["mt_GeV"]) == MT[("qqbar", "authors1tev")], "qqbar event top masses")
    res = ctx["res"]
    byname = {e["name"]: e for ch in ("gg", "qqbar") for e in res["channels"][ch]["entries"].values()}
    pub = json.loads(gzip.decompress((root / "benchmarks/gg-nl0-one-loop-products-stage3-batchB2/fixtures/release-values.json.gz").read_bytes()))
    out = {}
    for name in ("D3310", "D3120"):
        n = above = outside = 0
        for ev, pev in (("archived500", "archived"), ("authors1tev", "1TeV")):
            pe = pub["graphs"][name]["events"][pev]["blocks"]
            for blk in pub["blocks"]:
                vals = [v for v in pe[blk]["value"] if v is not None]
                sc = max(max(abs(x) for x in v) for v in vals)
                for i, order in enumerate(pub["orders"]):
                    pv, u = pe[blk]["value"][i], pe[blk]["u"][i]
                    if pv is None:
                        continue
                    mv = byname[name]["events"][ev]["blocks"][blk]["orders"][str(order)]["value_30d"]
                    d = max(abs(float(mv[0]) - pv[0]), abs(float(mv[1]) - pv[1]))
                    n += 1
                    above += d / sc > 1e-10
                    outside += not (d / sc <= 1e-10 or d <= u)
        out[name] = (n, above, outside)
    need(out["D3310"] == (80, 3, 0), f"D3310 legacy comparison {out['D3310']}, expected (80, 3, 0)")
    need(out["D3120"] == (96, 10, 0), f"D3120 legacy comparison {out['D3120']}, expected (96, 10, 0)")
    q = json.loads((root / "benchmarks/qqbar-nl0-one-loop-products-stage2/fixtures/graphs/D652.json").read_bytes())
    n = above = 0
    worst = 0.0
    for ev, pev in (("archived500", "archived"), ("authors1tev", "authors")):
        rt = q["routes"][pev]
        for mu, pm in (("mt", "mu_mt"), ("1", "mu2_1")):
            for meas in ("raw", "exp"):
                pc = rt[pm][meas][q["central_route"]]
                sc = max(max(abs(x) for x in v) for v in pc.values())
                for order, pv in pc.items():
                    mv = byname["D652"]["events"][ev]["blocks"][f"{mu}|{meas}"]["orders"][order]["value_30d"]
                    d = max(abs(float(mv[0]) - pv[0]), abs(float(mv[1]) - pv[1])) / sc
                    n += 1
                    above += d > 1e-10
                    worst = max(worst, d)
    need((n, above) == (24, 0), f"D652 legacy comparison ({n}, {above}), expected (24, 0)")
    extra = ""
    items = root / "dashboard/remaining"
    if items.is_dir():
        seen = {}
        for ch in ("gg", "qqbar"):
            for line in (items / f"{CELL[ch]}-items.jsonl").read_text().splitlines():
                r = json.loads(line)
                if r["graph_id"] in TARGETS[ch].values():
                    need(TARGETS[ch].get(r["name"]) == r["graph_id"] and r["group"] == "one-loop-products", f"dashboard row {r['name']}")
                    need(r["status"] in (("partial", "complete") if r["name"] == "D3310" else ("not_started", "complete")),
                         f"dashboard row {r['name']} status {r['status']}")
                    seen[r["name"]] = r["status"]
        need(len(seen) == 17, f"dashboard rows found {len(seen)}/17")
        extra = f"; 17/17 dashboard rows in group one-loop-products ({sum(s == 'complete' for s in seen.values())} complete)"
    return (f"prior pins 4/4; m_t fixtures exact; D3310 80 compared / 3 above 1e-10 / 0 outside legacy allowance; "
            f"D3120 96 / 10 / 0; D652 24 / 0 above 1e-10 (max {worst:.2e})" + extra)


CHECKS = [("manifest", check_manifest), ("identity", check_identity), ("v2_rebuild", check_v2_rebuild),
          ("central_values", check_central), ("allowance_chain", check_allowances), ("zero_floor", check_zero_floor),
          ("transport", check_transport), ("labels", check_labels), ("counts", check_counts), ("privacy", check_privacy),
          ("legacy_priors", check_priors)]


def run_checks(ctx):
    results, failed = [], []
    for name, fn in CHECKS:
        try:
            msg = fn(ctx)
            results.append((name, "SKIP" if msg.startswith("SKIPPED") else "PASS", msg))
        except Fail as exc:
            results.append((name, "FAIL", str(exc)))
            failed.append(name)
        except Exception as exc:  # malformed input must fail loudly, not crash silently
            results.append((name, "FAIL", f"{type(exc).__name__}: {exc}"))
            failed.append(name)
    return results, failed


# ---------------------------------------------------------------------------- negative controls
def _res_edit(fn):
    def apply(d):
        res = json.loads((d / "results.json").read_bytes())
        fn(res)
        (d / "results.json").write_text(json.dumps(res, indent=1) + "\n")
    return apply


def _entry(res, ch, name):
    return next(e for e in res["channels"][ch]["entries"].values() if e["name"] == name)


def _shift_central(res):
    o = _entry(res, "gg", "D1370")["events"]["archived500"]["blocks"]["mt|helicity|raw"]["orders"]["0"]
    o["value_30d"][0] = f"{Decimal(o['value_30d'][0]) * (1 + Decimal('1e-24')):.29e}"


def _drop_ulp(res):
    o = _entry(res, "qqbar", "D561")["events"]["authors1tev"]["blocks"]["1|exp"]["orders"]["-1"]
    o["u_abs"] = math.nextafter(o["u_abs"], 0.0)


def _chart_scale(res):
    for o in _entry(res, "qqbar", "D554")["events"]["authors1tev"]["blocks"]["1|exp"]["orders"].values():
        o["value_30d"] = [f"{Decimal(s) * (1 + Decimal('1e-20')):.29e}" for s in o["value_30d"]]


def _missing_graph(res):
    ents = res["channels"]["qqbar"]["entries"]
    del ents[next(k for k, e in ents.items() if e["name"] == "D600")]


def _drop_label(res):
    res["required_labels"] = res["required_labels"][:4]


def _stale_disclosure(res):
    res["channels"]["gg"]["conventions"]["legacy_precision_disclosure"] = STALE_DISCLOSURE


def _zero_floor(res):
    o = _entry(res, "gg", "D1301")["events"]["authors1tev"]["blocks"]["1|helicity_ref_top|exp"]["orders"]["-4"]
    mod = max(abs(float(s)) for s in o["value_30d"])
    o["u_abs_35d"] = f"{Decimal(mod) / 2:.34e}"
    o["u_abs"] = float(Decimal(o["u_abs_35d"])) * (1 + 2 ** -50)


def _scale_gg(res):
    for e in res["channels"]["gg"]["entries"].values():
        for ev in e["events"].values():
            for blk in ev["blocks"].values():
                for o in blk["orders"].values():
                    o["value_30d"] = [f"{2 * Decimal(s):.29e}" for s in o["value_30d"]]


def _readme_edit(fn):
    def apply(d):
        p = d / "README.md"
        p.write_text(fn(p.read_text()))
    return apply


def _manifest_tamper(d):
    p = d / "README.md"
    p.write_text(p.read_text() + "\n")


NEGATIVE_CONTROLS = [
    # (name, mutation, expected failing checks, keep MANIFEST consistent?, needs priors?)
    ("manifest tamper (README byte appended, MANIFEST not updated)", _manifest_tamper, ["manifest"], False, False),
    ("central value shift 1e-24 relative (D1370)", _res_edit(_shift_central), ["v2_rebuild", "transport"], True, False),
    ("1-ULP binary64 u_abs drop (D561)", _res_edit(_drop_ulp), ["v2_rebuild", "allowance_chain"], True, False),
    ("chart scale corruption 1e-20 of the mu^2=1 exp chart (D554)", _res_edit(_chart_scale), ["v2_rebuild", "transport"], True, False),
    ("missing graph (D600 removed)", _res_edit(_missing_graph), ["identity", "v2_rebuild"], True, False),
    ("bare scheme abbreviation replaces 't Hooft-Veltman in README", _readme_edit(lambda t: t.replace(SCHEME, "H" + "V")),
     ["labels", "privacy"], True, False),
    ("required label 5 removed from results.json", _res_edit(_drop_label), ["labels"], True, False),
    ("stale R4 disclosure ('all 80/80') restored in gg conventions", _res_edit(_stale_disclosure), ["v2_rebuild", "labels"], True, False),
    ("squared zero floor breached (D1301 eps^-4)", _res_edit(_zero_floor), ["zero_floor"], True, False),
    ("local path injected into README", _readme_edit(lambda t: t + "\nsee /" + "ho" + "me/x/y\n"), ["privacy"], True, False),
    ("gg tables scaled by 2 (legacy comparison)", _res_edit(_scale_gg), ["legacy_priors"], True, True),
]


def write_manifest(d):
    (d / "MANIFEST.sha256").write_text("".join(f"{sha256((d / n).read_bytes())}  {n}\n" for n in FILES))


def run_negative_controls(priors):
    rows = []
    with tempfile.TemporaryDirectory(prefix="nc-") as tmp:
        for i, (name, mutate, expect, remanifest, need_priors) in enumerate(NEGATIVE_CONTROLS, 1):
            if need_priors and priors is None:
                rows.append((f"NC{i}", name, "SKIPPED (needs prior packages)", None))
                continue
            d = Path(tmp) / f"nc{i}" / PKG
            d.mkdir(parents=True)
            for n in FILES + ("MANIFEST.sha256",):
                shutil.copy2(HERE / n, d / n)
            mutate(d)
            if remanifest:
                write_manifest(d)
            cmd = [sys.executable, "-B", str(d / "verify.py"), "--json-only"]
            cmd += ["--with-priors", str(priors)] if priors is not None else ["--standalone"]
            p = subprocess.run(cmd, capture_output=True, text=True)
            try:
                failed = json.loads(p.stdout)["failed"]
            except Exception:
                failed = ["<unparseable>"]
            ok = p.returncode != 0 and all(x in failed for x in expect)
            rows.append((f"NC{i}", name, "DETECTED" if ok else "MISSED", {"exit": p.returncode, "failed": failed, "expected": expect}))
    return rows


# ---------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standalone", action="store_true", help="ignore prior packages even when present")
    ap.add_argument("--with-priors", default=None, help="directory holding benchmarks/<prior packages>")
    ap.add_argument("--negative-controls", action="store_true", help="run the tamper controls (each must fail loudly)")
    ap.add_argument("--json-only", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--summary-json", default=None, help="write a JSON summary to this file")
    a = ap.parse_args()
    priors = find_priors(a.with_priors, a.standalone)
    ctx = load(HERE, priors)
    results, failed = run_checks(ctx)
    summary = {"package": PKG, "mode": "with-priors" if priors else "standalone",
               "checks": [{"name": n, "verdict": v, "detail": m} for n, v, m in results], "failed": failed}
    if a.json_only:
        print(json.dumps(summary))
        sys.exit(1 if failed else 0)
    print(f"verify {PKG} ({summary['mode']})")
    for n, v, m in results:
        print(f"  [{v}] {n}: {m}")
    nc_missed = 0
    if a.negative_controls:
        rows = run_negative_controls(priors)
        print("negative controls (each tampered copy must exit nonzero with the expected checks failing):")
        for tag, name, verdict, info in rows:
            print(f"  [{verdict}] {tag} {name}" + (f" -> exit {info['exit']}, failed {info['failed']}" if info else ""))
        nc_missed = sum(r[2] == "MISSED" for r in rows)
        summary["negative_controls"] = [{"id": t, "name": n, "verdict": v, **(i or {})} for t, n, v, i in rows]
        summary["negative_controls_detected"] = sum(r[2] == "DETECTED" for r in rows)
    n_pass = sum(v == "PASS" for _, v, _ in results)
    n_skip = sum(v == "SKIP" for _, v, _ in results)
    line = f"summary: {n_pass}/{len(results) - n_skip} checks passed" + (f" ({n_skip} skipped)" if n_skip else "")
    if a.negative_controls:
        nc_skip = sum(r["verdict"].startswith("SKIPPED") for r in summary["negative_controls"])
        line += (f"; {summary['negative_controls_detected']}/{len(summary['negative_controls']) - nc_skip} negative controls detected"
                 + (f" ({nc_skip} skipped)" if nc_skip else ""))
    print(line)
    summary["verdict"] = "PASS" if not failed and not nc_missed else "FAIL"
    if a.summary_json:
        Path(a.summary_json).write_text(json.dumps(summary, indent=1) + "\n")
    sys.exit(0 if summary["verdict"] == "PASS" else 1)


if __name__ == "__main__":
    main()
