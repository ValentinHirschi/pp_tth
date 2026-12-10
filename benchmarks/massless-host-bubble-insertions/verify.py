"""Verifier of the package, with negative controls (standard library only; only the optional route-2 rerun needs numpy).

    python3 -B verify.py            quick: pins, manifest, recomputation of results.json from forms.json, relations,
                                    calibration against released partners, structural zeros, stored route-2
                                    agreement, Cauchy check of the Laurent expansion, negative controls (~1 min)
    python3 -B verify.py --full     also rederives forms.json and results.json in a temporary directory and requires
                                    identical content apart from timings (~20 s more)
    python3 -B verify.py --route2 NAME...   reruns route 2 for the named graphs and compares with route2/results.json

Exit status 0 only if every check passes and every negative control is detected for its stated reason (each control
names the check it must break and the item that must be reported).  Temporary files go to Python's tempfile directory;
set TMPDIR to choose it.  Release additions (conditions C1-C3 of the independent review): the stated per-value
uncertainty, the proof that no value changed at release, and the README wording checks.
"""
import cmath
import copy
import hashlib
import json
import math
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import common
import analyse as A
import exact as X

TOL_RECOMP = 1e-15          # relative, recomputed vs stored values (same code, same inputs)
# release: results.json was written with Python 3.14 and is reproduced bit for bit there (difference 0.0).  Python 3.11,
# 3.12 and 3.13 reproduce it to 8.1e-15 (binary64 differences between interpreter versions; cause not identified).
# Below 3.14 the recomputation is therefore held to the stated uncertainty, 2e-14, and the verifier says so.
if sys.version_info < (3, 14):
    TOL_RECOMP = 2e-14
TOL_REL = 2e-14             # relation and calibration (binary64 overlaps, two independent evaluations)
TOL_R2 = 1e-11              # route 2 (numerical, fixed eps) vs route 1 exact forms
TOL_CAUCHY = 1e-11          # contour coefficients vs Decimal Laurent coefficients, relative to the form's scale

# release (C1): sha256 of results.json as handed over by the producer; results.json with the uncertainty field removed
# must reserialise to exactly these bytes (separators (",", ":"), sorted keys, trailing newline)
PRODUCER_RESULTS_SHA256 = "1f708ffac6bde6eb41e951c58a8d7df369c033e1b886ee1c8ad577be4b44d751"
REVIEW_WORST = 1.2319862920146672e-14     # independent review, worst deviation from exact values (1328 series)
# release (C2, C3): README wording
README_FORBIDDEN = ("sit inside", "sits inside")
README_REQUIRED_C2 = ("Coordinator decision", "unmet preset check", "4.0e-15", "6.6e-15", "5.9e-15", "1.9e-15",
                      "review/check4-partners.json", "accepted as it stands")
D032_IDS = {"810feb0b9916e89b12e9448d0ddcd0de": "WP1 q q̄ ghost-loop graph",
            "9a6b855d24011a097e77176684e4bc1c": "released n_l¹ partner"}


def sha(p):
    import hashlib
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def manifest_check(override=None):
    """files whose sha256 differs from manifest.json; override = {relative path: bytes} replaces a file's content"""
    m = json.loads((common.HERE / "manifest.json").read_text())
    override = override or {}
    bad = []
    for f, h in m["files"].items():
        if f in override:
            if hashlib.sha256(override[f]).hexdigest() != h:
                bad.append(f)
        elif not (common.HERE / f).is_file() or sha(common.HERE / f) != h:
            bad.append(f)
    return bad


def series_of(fmtd, orders):
    return {o: complex(a, b) for o, a, b in zip(orders, fmtd["two_re"], fmtd["two_im"])}


def max_rel(a, b):
    keys = set(a) | set(b)
    big = max([abs(v) for v in list(a.values()) + list(b.values())] + [0])
    d = max([abs(a.get(k, 0) - b.get(k, 0)) for k in keys] + [0])
    return d / big if big else d


def recompute_check(stored, fresh, where=False):
    worst, loc = 0.0, None
    for gid, g in stored["graphs"].items():
        for ck, v in g["values"].items():
            for key in ("graph", "metric", "longitudinal"):
                if key in v:
                    r = max_rel(series_of(v[key], stored["orders"]), series_of(fresh["graphs"][gid]["values"][ck][key], stored["orders"]))
                    if r > worst:
                        worst, loc = r, (gid, ck, key)
    return (worst, loc) if where else worst


def relation_check(results, r0=-1.25, r1=-0.5, drop_long=None, flip=None, per_pair=False):
    """recheck V[GL] + V[GH] = 6 r(eps) V[Q] from the stored values (optionally with mutations for the controls)"""
    orders = results["orders"]
    G = results["graphs"]
    rs = {n: (r0 if n == 0 else r1) for n in range(12)}
    worst = 0.0
    pp = {}
    for key, p in results["pairs"].items():
        for ck in results["charts"]:
            tot = {}
            for gid in (p["gluon_loop"], p["ghost_loop"]):
                for part in ("metric", "longitudinal"):
                    if drop_long == gid and part == "longitudinal":
                        continue
                    s = series_of(G[gid]["values"][ck][part], orders)
                    f = -1 if flip == gid else 1
                    for o, x in s.items():
                        tot[o] = tot.get(o, 0) + f * x
            q = series_of(G[p["partner"]["id"]]["values"][ck]["graph"], orders)
            pred = {}
            for i, x in rs.items():
                for j, y in q.items():
                    if i + j <= max(orders):
                        pred[i + j] = pred.get(i + j, 0) + 6 * x * y
            big = max([abs(v) for v in tot.values()] + [abs(v) for v in pred.values()] + [0])
            if big < 1e-25:
                continue
            r = max_rel(tot, pred)
            worst = max(worst, r)
            pp[key] = max(pp.get(key, 0.0), r)
    return pp if per_pair else worst


def calibration_check(results):
    """own n_l^1 partner values vs the released ones (q qbar partners of benchmarks/qqbar-light-gluon-polarization14 and
    benchmarks/qqbar-incoming-nonabelian; gg D0311/D0313 are released numerical zeros)"""
    import gzip
    pol = json.load(open(common.POL14))
    ina = json.load(open(common.INA))
    short = json.load(gzip.open(common.GG_SHORT))
    worst, zero_abs, n = 0.0, 0.0, 0
    for gid, g in results["graphs"].items():
        if g["role"] != "partner-public":
            continue
        for ck in results["charts"]:
            evn, sc, ms = ck.split("|")
            rel = A.released_partner(g["name"], evn, sc, ms, pol, ina, short)
            if rel is None:
                continue
            mine = series_of(g["values"][ck]["graph"], results["orders"])
            mine = {o: v for o, v in mine.items() if o <= max(rel)}
            relc = {o: v for o, v in rel.items() if o >= min(results["orders"])}
            big = max(abs(v) for v in relc.values())
            if g["name"] in ("D0311", "D0313"):
                zero_abs = max(zero_abs, big, max(abs(v) for v in mine.values()))
                continue
            worst = max(worst, max_rel(mine, relc))
            n += 1
    return worst, zero_abs, n


def cauchy_check(F, radius=0.25, npts=64, mutate=None):
    """Laurent coefficients of every stored form by a contour integral of its exact closed form vs the Decimal expansion"""
    worst = 0.0
    count = 0
    for gid, g in F.items():
        for pn, byck in g["parts"].items():
            for ck, rows in byck.items():
                for i, (m, f) in enumerate(rows):
                    lau = {k: float(v) for k, v in f.laurent(1).items()}
                    if mutate is not None and (gid, pn, ck, i) == mutate:
                        lau[0] = lau.get(0, 0) * (1 + 1e-9) + 1e-9 * max(abs(v) for v in lau.values())
                    vals = [f(radius * cmath.exp(2j * math.pi * (j + 0.5) / npts)) for j in range(npts)]
                    scale = max(abs(v) for v in lau.values()) if lau else 1.0
                    for k in range(-4, 2):
                        ck_num = sum(v * cmath.exp(-2j * math.pi * (j + 0.5) * k / npts) for j, v in enumerate(vals)) / npts / radius ** k
                        worst = max(worst, abs(ck_num - lau.get(k, 0)) / scale)
                    count += 1
    return worst, count


def route2_check(F, r2, mutate=None):
    """stored route-2 numbers vs route-1 exact forms re-evaluated now at the same eps (archived, mu = m_t, raw)"""
    sys.path.insert(0, str(common.HERE / "route2"))
    import compare as C2
    import kinematics as K1
    ev = K1.load_event(common.EVENTS["archived"])
    mu2 = ev["mt"] ** 2
    worst, zeros, n = 0.0, 0, 0
    FF = F
    if mutate is not None:
        FF = dict(F)
        g = copy.copy(F[mutate])
        parts = {}
        for pn, byck in g["parts"].items():
            parts[pn] = {ck: [(m, f * X.Form.rf(X.RF({0: 1, 1: X.Fr(1, 1000)}))) for m, f in rows] for ck, rows in byck.items()}
        g["parts"] = parts
        FF[mutate] = g
    for gid, rec in r2["graphs"].items():
        if mutate is not None and gid != mutate:
            continue
        for e, row in rec["eps"].items():
            v1 = {pn: C2.route1_at(gid, FF, ev, float(e), mu2, pn) for pn in row}
            gscale = max(abs(x) for x in v1.values())
            for pn, x in row.items():
                x2 = complex(*x["route2"])
                x1 = v1[pn]
                big = max(abs(x1), abs(x2))
                if C2.is_zero(x1, x2, gscale):
                    zeros += 1
                    continue
                worst = max(worst, abs(x1 - x2) / big)
                n += 1
    return worst, zeros, n


def structural_zero_check(Fraw, G, keep_beam_monomials=False):
    worst_nonzero = 0
    for gid, g in G.items():
        if g["channel"] != "gg" or not any(x["id"] == gid and x["host_family_fixed"] == "H253ad5e36e" for x in common.load_graphs()):
            continue
        for pn, byck in g["parts"].items():
            acc = {}
            for ck, rows in byck.items():
                cas = Fraw["graphs"][gid]["colour"][ck]["casimir"]
                for m, f in rows:
                    keys = [k for k, n in m]
                    if not keep_beam_monomials and (("e1", "p2") in keys or ("e2", "p1") in keys):
                        continue
                    for b, (re_, im_) in cas.items():
                        for comp, c in (("re", X.Fr(re_)), ("im", X.Fr(im_))):
                            if c:
                                kk = (b, comp, m)
                                acc[kk] = acc[kk] + f * c if kk in acc else f * c
            worst_nonzero += sum(1 for f in acc.values() if not f.is_zero())
    return worst_nonzero


def shape(x):
    """the JSON structure with every float replaced by a marker (for the --full comparison below Python 3.14)"""
    if isinstance(x, dict):
        return {k: shape(v) for k, v in x.items()}
    if isinstance(x, list):
        return [shape(v) for v in x]
    return "<float>" if isinstance(x, float) else x


def uncertainty_check(results):
    """C1: top-level statement present and abs_uncertainty = 2e-14 x max |coefficient| on every value entry;
    returns (number of entries checked, list of offending (graph id, chart, part))"""
    bad, n = [], 0
    u = results.get("uncertainty")
    if not u or u.get("relative_to_largest_coefficient") != common.UNC_REL or "2e-14" not in u.get("statement", ""):
        bad.append(("<top level>", "uncertainty", "statement"))
    if common.UNC_REL < REVIEW_WORST:
        bad.append(("<top level>", "uncertainty", "below the reviewed worst deviation"))
    for gid, g in results["graphs"].items():
        for ck, v in g["values"].items():
            for part in common.VALUE_PARTS:
                if part in v:
                    n += 1
                    if v[part].get(common.UNC_FIELD) != common.entry_uncertainty(v[part]):
                        bad.append((gid, ck, part))
    return n, bad


def unchanged_check(results):
    """C1: results.json without the uncertainty field reserialises to the producer's bytes"""
    stripped = common.strip_uncertainty(copy.deepcopy(results))
    b = (json.dumps(stripped, separators=(",", ":"), sort_keys=True) + "\n").encode()
    return hashlib.sha256(b).hexdigest()


def readme_check(text):
    """C2 and C3 wording: returns a list of (condition, problem)"""
    bad = []
    low = text.lower()
    for ph in README_FORBIDDEN:
        if ph in low:
            bad.append(("C2", "forbidden wording %r" % ph))
    for ph in README_REQUIRED_C2:
        if ph not in text:
            bad.append(("C2", "missing %r" % ph))
    if "names are not unique" not in text or "ids are the key" not in text:
        bad.append(("C3", "missing the statement that names are not unique and ids are the key"))
    for line in text.splitlines():
        if line.lstrip().startswith("|") and "D032" in line:
            if not any(i in line for i in D032_IDS):
                bad.append(("C3", "table row naming D032 without an id: %s" % line.strip()[:60]))
    return bad


def main(argv):
    t0 = time.time()
    T, C = {}, {}
    pins = common.check_pins()
    T["public inputs match their pins"] = (not pins, pins)
    bad = manifest_check()
    T["package files match manifest.json"] = (not bad, bad)
    stored = json.loads((common.HERE / "results.json").read_text())
    readme = (common.HERE / "README.md").read_text(encoding="utf-8")
    nu, ub = uncertainty_check(stored)
    T["C1: stated uncertainty 2e-14 x max|coef| on every graph/metric/longitudinal entry (>= reviewed worst 1.23e-14)"] = (not ub and nu == 1328, (nu, ub[:3]))
    h = unchanged_check(stored)
    T["C1: results.json without the uncertainty field reserialises to the producer's bytes (no value changed)"] = (h == PRODUCER_RESULTS_SHA256, h)
    rb = readme_check(readme)
    T["C2/C3: README quotes the massless-72 decision, has no 'sit inside' wording, labels every D032 table row by id"] = (not rb, rb)
    Fraw, F = A.load_forms(common.HERE / "forms.json")
    # ---- recomputation from forms.json
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "results.json"
        subprocess.run([sys.executable, "-B", str(common.HERE / "analyse.py"), "forms.json", str(out)], check=True, cwd=common.HERE,
                       stdout=subprocess.DEVNULL)
        fresh = json.loads(out.read_text())
    w = recompute_check(stored, fresh)
    T["results.json recomputed from forms.json (tolerance %.0e on Python %d.%d)" % ((TOL_RECOMP,) + tuple(sys.version_info[:2]))] = (w <= TOL_RECOMP, w)
    # ---- relations, calibration, zeros
    w = relation_check(stored)
    T["pair relation V[GL]+V[GH] = 6 r(eps) V[Q], 14 non-zero pairs x 8 charts"] = (w <= TOL_REL, w)
    wc, zabs, n = calibration_check(stored)
    T["own n_l^1 partners vs released values (8 q qbar partners x 8 charts)"] = (wc <= TOL_REL and n == 64, (wc, n))
    T["released gg partners D0311/D0313 and own values are numerical zeros (< 1e-30 GeV^-2)"] = (zabs < 1e-30, zabs)
    nz = structural_zero_check(Fraw, F)
    T["gg H253 graphs vanish identically for e1.p2 = e2.p1 = 0 (exact, all N)"] = (nz == 0, nz)
    wcau, ncau = cauchy_check(F)
    T["Laurent coefficients vs contour integral of the exact forms (all forms)"] = (wcau <= TOL_CAUCHY, (wcau, ncau))
    r2 = json.loads((common.HERE / "route2" / "results.json").read_text())
    w2, z2, n2 = route2_check(F, r2)
    T["route 2 (stored) vs route 1 exact forms at eps = -0.55, -0.65, -0.8"] = (w2 <= TOL_R2 and len(r2["graphs"]) == 54, (w2, n2, z2, len(r2["graphs"])))
    # ---- negative controls: each must be detected, by the check it names and for the item it mutates
    glk, gl = next((k, p) for k, p in stored["pairs"].items() if p["channel"] == "qqbar")

    def only_pair(pp):
        return sorted(k for k, r in pp.items() if r > TOL_REL) == [glk] and pp[glk] > 1e-3
    C["flipped sign of one ghost-loop graph breaks the pair relation of that pair only"] = only_pair(relation_check(stored, flip=gl["ghost_loop"], per_pair=True))
    C["dropping one longitudinal part breaks the pair relation of that pair only"] = only_pair(relation_check(stored, drop_long=gl["gluon_loop"], per_pair=True))
    pp = relation_check(stored, r1=0.0, per_pair=True)
    C["r(eps) without its eps dependence breaks the pair relation of every non-zero pair"] = len(pp) == 14 and min(pp.values()) > 1e-3
    mut = copy.deepcopy(stored)
    gid0 = next(iter(mut["graphs"]))
    v = mut["graphs"][gid0]["values"]["archived|mu=mt|raw"]["graph"]
    v["two_re"][3] *= (1 + 1e-12)
    wm, loc = recompute_check(mut, fresh, where=True)
    C["a stored value changed by 1e-12 is detected by the recomputation, at that entry"] = wm > TOL_RECOMP and loc == (gid0, "archived|mu=mt|raw", "graph")
    C["keeping the e1.p2, e2.p1 monomials (non-beam reference) makes the H253 gg graphs non-zero"] = structural_zero_check(Fraw, F, True) > 0
    k0 = next((gid, pn, ck, i) for gid, g in F.items() for pn, byck in g["parts"].items() for ck, rows in byck.items() for i, _ in enumerate(rows))
    C["a Laurent coefficient changed by 1e-9 is detected by the contour check"] = cauchy_check({k0[0]: F[k0[0]]}, mutate=k0)[0] > TOL_CAUCHY
    gid_r2 = next(g for g, rec in r2["graphs"].items() if rec["worst_rel_diff"] > 0)
    C["route-1 forms multiplied by (1 + eps/1000) disagree with route 2"] = route2_check(F, r2, mutate=gid_r2)[0] > TOL_R2
    d = json.loads(common.GRAPHS.read_text())
    d["graphs"][0]["name"] += "x"
    C["a modified fixture fails the manifest check, for that file only"] = manifest_check({"fixtures/graphs.json": json.dumps(d).encode()}) == ["fixtures/graphs.json"]
    # release controls (C1-C3)
    mut = copy.deepcopy(stored)
    gidu = sorted(mut["graphs"])[-1]
    mut["graphs"][gidu]["values"]["authors1tev|mu2=1|exp"]["graph"][common.UNC_FIELD] *= 0.5
    C["C1: one halved abs_uncertainty is reported, for that entry only"] = uncertainty_check(mut)[1] == [(gidu, "authors1tev|mu2=1|exp", "graph")]
    mut = copy.deepcopy(stored)
    mut.pop("uncertainty")
    C["C1: a missing top-level uncertainty statement is reported"] = uncertainty_check(mut)[1] == [("<top level>", "uncertainty", "statement")]
    mut = copy.deepcopy(stored)
    x = mut["graphs"][gidu]["values"]["archived|mu=mt|exp"]["graph"]["two_re"]
    x[3] = math.nextafter(x[3], math.inf)
    C["C1: a value moved by one ulp no longer reserialises to the producer's bytes"] = unchanged_check(mut) != PRODUCER_RESULTS_SHA256
    C["C2: the producer's 'sit inside' floor wording is reported"] = readme_check(readme + "\nAll differences sit inside that floor.\n") == [("C2", "forbidden wording 'sit inside'")]
    row = next(l for l in readme.splitlines() if l.startswith("| D032"))
    bare = row
    for i in D032_IDS:
        bare = bare.replace(i, "")
    rb2 = readme_check(readme.replace(row, bare))
    C["C3: a D032 table row without its id is reported, for that row only"] = len(rb2) == 1 and rb2[0][0] == "C3" and "D032" in rb2[0][1]
    # ---- full rederivation
    if "--full" in argv:
        with tempfile.TemporaryDirectory() as td:
            subprocess.run([sys.executable, "-B", str(common.HERE / "derive.py"), str(Path(td) / "forms.json")], check=True,
                           cwd=common.HERE, stdout=subprocess.DEVNULL)
            def strip(d):
                for f in d["families"].values():
                    f.pop("seconds")
                d["totals"].pop("seconds")
                return d
            same_f = strip(json.loads((Path(td) / "forms.json").read_text())) == strip(json.loads((common.HERE / "forms.json").read_text()))
            subprocess.run([sys.executable, "-B", str(common.HERE / "analyse.py"), str(Path(td) / "forms.json"), str(Path(td) / "results.json")],
                           check=True, cwd=common.HERE, stdout=subprocess.DEVNULL)
            fr = json.loads((Path(td) / "results.json").read_text())
            fr.pop("costs_seconds")
            st = dict(stored)
            st.pop("costs_seconds")
            if sys.version_info >= (3, 14):
                same_r = fr == st
                how = "identical (timings excluded)"
                detail = same_r
            else:
                # below Python 3.14 floats differ at the 1e-14 level (see TOL_RECOMP): require the same structure and
                # every non-float entry identical, and the values within TOL_RECOMP
                ws = recompute_check(st, fr)
                same_r = shape(fr) == shape(st) and ws <= TOL_RECOMP
                how = "same structure and non-float entries, values within %.0e (timings excluded)" % TOL_RECOMP
                detail = (shape(fr) == shape(st), ws)
        T["--full: forms.json rederived identical (timings excluded)"] = (same_f, same_f)
        T["--full: results.json rederived: " + how] = (same_r, detail)
    if "--route2" in argv:
        names = argv[argv.index("--route2") + 1:]
        subprocess.run([sys.executable, "-B", str(common.HERE / "route2" / "compare.py")] + names, check=True, cwd=common.HERE / "route2")
    ok = all(v[0] for v in T.values()) and all(C.values())
    for k, (passed, detail) in T.items():
        print("%-4s %s   %s" % ("PASS" if passed else "FAIL", k, detail))
    for k, detected in C.items():
        print("%-4s control: %s" % ("PASS" if detected else "FAIL", k))
    print("verify: %s in %.1f s" % ("OK" if ok else "FAILED", time.time() - t0))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
