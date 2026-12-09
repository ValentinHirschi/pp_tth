"""Validation stages of the sector-215 upstream release (see METHOD.md).

  outer    WORK OUT.json        exact outer-stage controls at five rational regulators: route B (all 16
                                helicities = route A), H11 orientation (pair H11 = D0937 H11 + D0939 H11),
                                spin-fit packing (col19 vs (2+3eps) col20), class supports, pole orders,
                                610 structural / weighted / zero-in-all-columns proper outer labels
  anchor   WORK OUT.json        exact all-spin H11 weights vs the archived binary64 mask-223 ledgers
  fresh    WORK BIN OUT.json    every released column at fresh primes (Rust probe vs exact fit), the
                                independent stdlib replay on the e11-dotted embedding for every column,
                                route B, H11 orientation and spin-fit packing on the ordinary stage
  support  WORK OUT.json        exact support accounting and disjointness against every tracked release
  negative WORK BIN OUT.json    validation failures that must occur (mutations)

Run with python -B.  Every stage raises (non-zero exit) on any failed control.
"""

import gzip
import hashlib
import json
import lzma
import os
import pickle
import random
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "reduction/cluster"))
from pipeline import DOWNSTREAM, RELEASED, REC, coefficient_packet, pad_proper, plan_digest, read_packet  # noqa: E402

FX = ROOT / "reduction/fixtures"
EPS = [F(3, 29), F(-5, 37), F(7, 61), F(11, 13), F(-2, 31)]
SOURCE = FX / "two-loop-gg-d0409-source.json"
REPLAY = ROOT / "reduction/cluster/replay_d0409_deep.py"
# Fresh fields: none is a lifting, control or recorded check prime of the fits, the campaign
# (1210039931, 1201000061, 1300000003) or its review (1400000023); asserted below.
FRESH = [(1700000009, "29/83", False), (1800000011, "37/101", True)]
EARLIER_CHECK_PRIMES = {1210039931, 1201000061, 1300000003, 1400000023}
JOBS = int(os.environ.get("SECTOR215_CHECK_JOBS", "4"))


def dump(path, doc):
    Path(path).write_text(json.dumps(doc, indent=1, default=str) + "\n")


def load_weights(work):
    with open(Path(work) / "weights.pkl", "rb") as f:
        return pickle.load(f)


# ---------------------------------------------------------------- outer stage (exact over Q)
def ev(form, e):
    n = sum(F(c) * e**i for i, c in enumerate(form["numerator"]))
    d = sum(F(c) * e**i for i, c in enumerate(form["denominator"]))
    return n / d


def values(doc, e):
    out = {}
    for t in doc["canonical_terms"]:
        out[("T1", t["T1_row"])] = tuple(ev(c, e) for c in t["coefficient"])
    for t in doc["proper_terms"]:
        out[tuple(t["powers"])] = tuple(ev(c, e) for c in t["coefficient"])
    return out


def poles(doc):
    top = {t["T1_row"]: max((c["pole_order"] for c in t["coefficient"] if c["numerator"]), default=None)
           for t in doc["canonical_terms"]}
    hist = {}
    for t in doc["proper_terms"]:
        p = max((c["pole_order"] for c in t["coefficient"] if c["numerator"]), default=-1)
        if p >= 0:
            hist[p] = hist.get(p, 0) + 1
    return {"T1_78_79": top, "proper_pole_histogram": dict(sorted(hist.items())), "proper_nonzero": sum(hist.values())}


def outer(work, out):
    work = Path(work)
    W = load_weights(work)
    merged = work / "merged"
    labels = json.loads((work / "outer-labels.json").read_text())
    report = {"labels": {k: v for k, v in labels.items() if k not in ("zero_labels", "merged_sha256")}}
    if (labels["structural_proper_outer_labels"], labels["proper_outer_labels_zero_in_every_column"]) != (610, 46):
        raise SystemExit(f"outer label accounting changed: {labels['structural_proper_outer_labels']} / "
                         f"{labels['proper_outer_labels_zero_in_every_column']}")
    for flav, tag in (("n_l^1", "n_l1"), ("n_l^0", "n_l0")):
        P = [(F(u), F(v)) for u, v in W["flavours"][flav]["projectors"]]
        docs = {(d["class"], d["column_index"]): d for d in (json.loads(p.read_text()) for p in merged.glob(f"{tag}-*.json"))}
        r = {"route_B_component_identities": 0, "route_B_single_helicity_drops_detected": [0] * 16}
        if tag == "n_l1":
            r["H11_orientation_component_identities"] = 0
        else:
            r["spin_fit_packing_max_relative_col19_minus_(2+3eps)col20"] = {}
        for e in EPS:
            hel = [values(docs[("total", h)], e) for h in range(16)]
            route = values(docs[("total", 16)], e)
            for k, (a, b) in route.items():
                terms = [(u * hel[h][k][0] - v * hel[h][k][1], u * hel[h][k][1] + v * hel[h][k][0]) for h, (u, v) in enumerate(P)]
                sr, si = sum(t[0] for t in terms), sum(t[1] for t in terms)
                if (sr, si) != (a, b):
                    raise SystemExit(f"outer route B fails for {flav} {k} at {e}")
                for h in range(16):
                    if (sr - terms[h][0], si - terms[h][1]) != (a, b):
                        r["route_B_single_helicity_drops_detected"][h] += 1
                r["route_B_component_identities"] += 2
            if tag == "n_l1":
                v11, v17, v18 = (values(docs[("total", i)], e) for i in (11, 17, 18))
                for k in v11.keys() | v17.keys() | v18.keys():
                    z = (F(0), F(0))
                    s = tuple(x + y for x, y in zip(v17.get(k, z), v18.get(k, z)))
                    if v11.get(k, z) != s:
                        raise SystemExit(f"H11 orientation sum fails at {k}, eps={e}")
                    r["H11_orientation_component_identities"] += 2
            else:
                for cls in ("total", "induced"):
                    v19, v20 = values(docs[(cls, 19)], e), values(docs[(cls, 20)], e)
                    worst = F(0)
                    for k in v19.keys() | v20.keys():
                        z = (F(0), F(0))
                        a, c = v19.get(k, z), v20.get(k, z)
                        d = abs(a[0] - (2 + 3 * e) * c[0]) + abs(a[1] - (2 + 3 * e) * c[1])
                        s = abs(a[0]) + abs(a[1])
                        if s:
                            worst = max(worst, d / s)
                        elif d:
                            raise SystemExit("spin-fit packing: col19 vanishes where col20 does not")
                    key = f"{cls}@{e}"
                    r["spin_fit_packing_max_relative_col19_minus_(2+3eps)col20"][key] = f"{float(worst):.3e}"
                    if not worst < F(1, 10**12):
                        raise SystemExit(f"spin-fit packing outside binary64 rounding for {flav} {key}")
        if min(r["route_B_single_helicity_drops_detected"]) == 0:
            raise SystemExit("a single-helicity drop is not detected by outer route B")
        ind, tot = values(docs[("induced", 16)], EPS[0]), values(docs[("total", 16)], EPS[0])
        r["labels_where_native_direct_class_is_nonzero_at_eps_3_29"] = sum(1 for k in tot if tot[k] != ind.get(k))
        if r["labels_where_native_direct_class_is_nonzero_at_eps_3_29"] == 0:
            raise SystemExit("native-direct class vanishes identically")
        r["pole_orders"] = {f"{c}:{i}": poles(d) for (c, i), d in sorted(docs.items())}
        report[flav] = r
        print(flav, {k: v for k, v in r.items() if k != "pole_orders"}, flush=True)
    dump(out, report)


# ---------------------------------------------------------------- archived H11 anchor
def anchor(work, out):
    W = load_weights(work)
    report = {}
    for g, fl, col in (("d0937", "n_l^1", 17), ("d0496", "n_l^0", 11)):
        sv = json.load(gzip.open(FX / f"two-loop-gg-{g}-mask223-physical.json.gz", "rt"))
        fw = W["flavours"][fl]
        worst = {"total": 0.0, "induced": 0.0}
        n = 0
        for row in sv["physical_regulator_weights"]["weights"]:
            lab = tuple(row[0])
            if lab not in fw["weights"]:
                continue
            series = row[1:]
            for cls, key, ser in (("total", "weights", series[-1]),
                                  ("induced", "induced", series[0] if len(series) == 2 else series[1])):
                re, im = fw[key][lab][col]
                scale = max(1e-300, max(abs(a) + abs(b) for a, b in ser))
                for i, (a, b) in enumerate(ser):
                    d = max(abs(float(re.get(i - 4, 0)) - a), abs(float(im.get(i - 4, 0)) - b)) / scale
                    worst[cls] = max(worst[cls], d)
                    n += 1
        if n == 0 or max(worst.values()) > 1e-14:
            raise SystemExit(f"H11 anchor fails for {g}: {worst}")
        report[g] = {"compared_components": n, "max_scaled_difference": worst,
                     "archived_columns": sv["physical_regulator_weights"]["columns"]}
        print(g, report[g], flush=True)
    dump(out, report)


# ---------------------------------------------------------------- ordinary stage, fresh fields
def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def mod(q, p):
    q = F(q)
    return q.numerator % p * pow(q.denominator % p, -1, p) % p


def poly_mod(coeffs, x, p):
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + mod(c, p)) % p
    return acc


def poly_q(coeffs, x):
    acc = F(0)
    for c in reversed(coeffs):
        acc = acc * x + F(c)
    return acc


def at(bins, work, col, p, e, dest):
    subprocess.run([str(Path(bins) / "d0409_deep"), "at", str(work / f"dots/{col}-dot9.json"), str(work / "plan/plan.json"),
                    str(p), e, str(dest)], check=True, cwd=ROOT, stdout=subprocess.DEVNULL)
    return json.loads(Path(dest).read_text())


def fit_at(fit, names, p, e):
    x = mod(F(e), p)
    terms = {(t["raw_master"], t["component"]): t for t in fit["terms"]}
    out = []
    for n in names:
        for comp in ("real", "imaginary"):
            t = terms[(n, comp)]
            d = poly_mod(t["denominator"], x, p)
            if d == 0:
                raise SystemExit("fresh field hits a fit pole")
            out.append(poly_mod(t["numerator"], x, p) * pow(d, -1, p) % p)
    return out


def fresh(work, bins, out):
    work = Path(work)
    W = load_weights(work)
    res = work / "fresh"
    res.mkdir()
    fits = {c: json.loads((work / f"fits/{c}-fit.json").read_text()) for c in RELEASED}
    used = set(EARLIER_CHECK_PRIMES)
    for f in fits.values():
        used |= set(f["primes"]) | {x["prime"] for x in f["final_independent_fields"]} | {f["initial_independent_constraint"]["prime"]}
    for p, _, _ in FRESH:
        if not is_prime(p) or p in used:
            raise SystemExit(f"{p} is not a fresh prime")
    report = {"fresh_fields": [{"prime": p, "epsilon": e, "reversed_equations": r} for p, e, r in FRESH],
              "probe_vs_exact_fit": {}, "independent_e11_replay": {}, "route_B": {}, "H11_orientation": {},
              "spin_fit_packing_exact_fit": {}}
    hel = {tag: [f"{tag}-total-{h}" for h in range(16)] for tag in ("n_l1", "n_l0")}
    probe_cols = sorted(set(RELEASED) | set(hel["n_l1"]) | set(hel["n_l0"]))
    jobs = [(c, p, e) for p, e, _ in FRESH for c in probe_cols]
    with ThreadPoolExecutor(JOBS) as ex:
        probes = dict(zip(jobs, ex.map(lambda j: at(bins, work, j[0], j[1], j[2], res / f"{j[0]}-at-{j[1]}.json"), jobs)))
    # 1. every released column: Rust probe at the fresh field == exact Q(eps) fit reduced mod p
    for c in RELEASED:
        for p, e, _ in FRESH:
            pr = probes[(c, p, e)]
            if fit_at(fits[c], pr["names"], p, e) != [x % p for x in pr["weights_real_imaginary"]]:
                raise SystemExit(f"exact fit of {c} disagrees with the probe at p={p}")
            report["probe_vs_exact_fit"][f"{c}@{p}"] = len(pr["weights_real_imaginary"])

    # 2. independent stdlib replay on the e11-dotted embedding (l -> -l-k-p1), every released column
    def replay(job):
        c, (p, e, rev) = job
        cmd = [sys.executable, "-B", str(REPLAY), str(SOURCE), str(work / f"dots/{c}-dot11.json"), str(work / "plan/plan.json"),
               str(p), e, "--reference", str(res / f"{c}-at-{p}.json"), "--fit", str(work / f"fits/{c}-fit.json"),
               "--unused-prime"] + (["--reverse"] if rev else [])
        r = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT / "reduction/cluster")
        return c, p, rev, r.returncode == 0, (r.stdout if r.returncode == 0 else r.stderr).strip()[-240:]
    rjobs = [(c, field) for c in RELEASED for field in FRESH]
    with ThreadPoolExecutor(JOBS) as ex:
        for c, p, rev, ok, tail in ex.map(replay, rjobs):
            if not ok:
                raise SystemExit(f"independent e11 replay failed for {c} at {p}: {tail}")
            report["independent_e11_replay"][f"{c}@{p}"] = {"prime": p, "reversed_equations": rev, "passed": True}
    # 3. route B, 4. orientation, on the ordinary stage at both fresh fields
    for p, e, _ in FRESH:
        for tag, flav in (("n_l1", "n_l^1"), ("n_l0", "n_l^0")):
            P = W["flavours"][flav]["projectors"]
            vals = [probes[(c, p, e)]["weights_real_imaginary"] for c in hel[tag]]
            route = [x % p for x in probes[(f"{tag}-total-16", p, e)]["weights_real_imaginary"]]
            n = len(route) // 2

            def combine(skip=None, conj=False):
                acc = [0] * (2 * n)
                for h in range(16):
                    if h == skip:
                        continue
                    u, v = mod(P[h][0], p), mod(-F(P[h][1]) if conj else P[h][1], p)
                    x = vals[h]
                    for j in range(n):
                        acc[2 * j] = (acc[2 * j] + u * x[2 * j] - v * x[2 * j + 1]) % p
                        acc[2 * j + 1] = (acc[2 * j + 1] + u * x[2 * j + 1] + v * x[2 * j]) % p
                return acc
            if combine() != route:
                raise SystemExit(f"ordinary route B fails for {flav} at {p}")
            drops = sum(combine(h) != route for h in range(16))
            conj = combine(conj=True) != route
            if drops != 16 or not conj:
                raise SystemExit("route B negative controls not all detected")
            report["route_B"][f"{flav}@{p}"] = {"components": 2 * n, "single_helicity_drops_detected": drops,
                                                "conjugated_projector_detected": conj}
        a11, a17, a18 = (probes[(f"n_l1-total-{i}", p, e)]["weights_real_imaginary"] for i in (11, 17, 18))
        if [x % p for x in a11] != [(x + y) % p for x, y in zip(a17, a18)]:
            raise SystemExit(f"ordinary H11 orientation sum fails at {p}")
        report["H11_orientation"][str(p)] = {"components": len(a11), "pair_H11_equals_D0937_plus_D0939": True}
    # 5. spin-fit packing on the exact fits at fresh rational regulators
    for cls in ("total", "induced"):
        f19, f20 = fits[f"n_l0-{cls}-19"], fits[f"n_l0-{cls}-20"]
        t19 = {(t["raw_master"], t["component"]): t for t in f19["terms"]}
        for e in (F(29, 83), F(-41, 113)):
            worst = F(0)
            for t in f20["terms"]:
                u = t19[(t["raw_master"], t["component"])]
                a = poly_q(u["numerator"], e) / poly_q(u["denominator"], e)
                c = poly_q(t["numerator"], e) / poly_q(t["denominator"], e)
                if a:
                    worst = max(worst, abs(a - (2 + 3 * e) * c) / abs(a))
            if not worst < F(1, 10**12):
                raise SystemExit(f"spin-fit packing outside binary64 rounding ({cls}, eps={e})")
            report["spin_fit_packing_exact_fit"][f"{cls}@{e}"] = f"{float(worst):.3e}"
    dump(out, report)
    print(json.dumps({k: (len(v) if isinstance(v, dict) else v) for k, v in report.items()}))


# ---------------------------------------------------------------- supports and disjointness
def labels_of(strings):
    return {tuple(int(x) for x in s.split(",")) for s in strings}


def support(work, out):
    from project_light_box_helicities import decode as decode_pair
    from shared_nonplanar_requests import mask
    from shared_triangle_chain import FIVE, SIX, chain, load_sources
    from weights import decode_d0496, combine
    W = load_weights(work)
    rd = lambda p: json.loads(gzip.decompress(p.read_bytes()))  # noqa: E731
    pair = decode_pair(rd(ROOT / "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz"))
    diff = decode_pair(rd(ROOT / "benchmarks/two-loop-D0939-minus-D0937-all-helicity-numerator.json.gz"), orientation_difference=True)
    n0 = decode_d0496(rd(ROOT / "benchmarks/two-loop-D0496-all-helicity-numerator.json.gz"))
    graphs = {"D0937": [combine(s, d, F(1, 2), F(-1, 2)) for s, d in zip(pair, diff)],
              "D0939": [combine(s, d, F(1, 2), F(1, 2)) for s, d in zip(pair, diff)],
              "D0496": n0}
    t1 = {tuple(r["word"]) for r in json.loads((FX / "two-loop-gg-shared-five-line-T1-physical.json").read_text())
          ["points"]["500_GeV"]["two_boundary_scalar_integrals"]}
    l87 = json.loads((FX / "two-loop-gg-sector87-ledger.json").read_text())
    l151 = json.loads((FX / "two-loop-gg-sector151-ledger.json").read_text())
    l213 = json.loads((FX / "two-loop-gg-sector213-ledger.json").read_text())
    ledgers = {
        "sector87_ledger_labels": set().union(*(labels_of(v) for v in l87["sector87_labels"].values())),
        "sector87_ledger_open_after": set().union(*(labels_of(v) for v in l87["open_after_labels_by_mask"].values())),
        "sector151_ledger_labels": set().union(*(labels_of(v) for v in l151["sector151_labels"].values())),
        "sector213_ledger_open_after": set().union(*(labels_of(v) for v in l213["open_after_labels_by_mask"].values())),
    }
    parents247 = set(map(tuple, read_packet(ROOT / "reduction/sector247_feed/triangle-plans.json.gz")["targets"]))
    daughters247 = set(map(tuple, read_packet(ROOT / "reduction/sector247_feed/daughter215-weights.json.gz")["words"]))
    words254 = set(map(tuple, json.loads(lzma.decompress(
        (ROOT / "reduction/sector254_feed/native-words.json.xz").read_bytes()))["words"]))
    weight_receipt = json.loads((Path(work) / "weights-receipt.json").read_bytes())
    (_, chart, upper, _) = load_sources((("d0937", "n_l^1"),))
    report = {"tracked_release_inputs_sha256": {f: hashlib.sha256((FX / f).read_bytes()).hexdigest() for f in (
        "two-loop-gg-sector87-ledger.json", "two-loop-gg-sector151-ledger.json", "two-loop-gg-sector213-ledger.json",
        "two-loop-gg-shared-five-line-T1-physical.json")}, "graphs": {}, "flavours": {}}
    for flav in ("n_l^1", "n_l^0"):
        fw = W["flavours"][flav]
        lab, direct = set(fw["labels"]), set(fw["direct_words"])
        gnames = ("D0937", "D0939") if flav == "n_l^1" else ("D0496",)
        full = [c for g in gnames for c in graphs[g]]
        eq, dau, counts = chain(full, chart, upper, (223, *SIX, *FIVE))
        seeds = {w for w, _ in eq}
        four = set().union(*(dau[m] for m in FIVE))
        five = set().union(*(dau[m] for m in SIX))
        native = set().union(*full)
        direct34 = {w for w in native if mask(w).bit_count() in (3, 4)}
        prior = {"existing_chain_pivots": seeds, "five_to_four_daughters": four, "six_to_five_daughters": five,
                 "twelve_five_line_T1_words": t1, "direct_three_four_line_words": direct34,
                 "mask222_sector126_labels": {w for w in native | dau[223] if mask(w) == 222},
                 **{f"five_line_mask_{m}": {w for w in native | five if mask(w) == m} for m in (94, 158, 220)},
                 "active_mask247_parent": parents247, "active_mask254_parent": words254,
                 "open_mask255_masters": set(map(tuple, weight_receipt["flavours"][flav]["open_parents_of_215"][
                     "mask255_masters_open_after_eight_line_rows"])), **ledgers}
        parent_hash = hashlib.sha256(json.dumps(sorted(map(list, parents247))).encode()).hexdigest()
        if parent_hash != weight_receipt["flavours"][flav]["open_parents_of_215"]["active_mask247_sha256"]:
            raise ValueError("Active mask-247 parents differ from the separately published feed")
        daughter_sets = {"mask247_parents": len(parents247), "mask247_to_215_daughters": len(daughters247),
                         "shared_words": len(lab & daughters247), "only_247_feed": len(daughters247 - lab),
                         "only_native_215_plus_223": len(lab - daughters247), "union_words": len(lab | daughters247)}
        if tuple(daughter_sets.values()) != (297, 550, 115, 435, 323, 873):
            raise ValueError(f"Separate mask-247 daughter support differs: {daughter_sets}")
        r = {"mask215_labels": len(lab), "all_labels_have_mask_215": all(mask(w) == 215 for w in lab),
             "separate_247_feed": daughter_sets, "tested_support_sizes": {k: len(v) for k, v in prior.items()},
             "overlap_with": {k: len(lab & v) for k, v in prior.items()},
             "mask215_words_in": {k: sum(1 for w in v if mask(w) == 215) for k, v in prior.items()},
             "existing_chain_drops_exactly_the_induced_labels": {w for w in dau[223] if mask(w) == 215} == lab - (direct - {w for w in dau[223] if mask(w) == 215}),
             "labels_are_native_mask215_or_mask223_daughters": lab == {w for w in native if mask(w) == 215} | {w for w in dau[223] if mask(w) == 215},
             "existing_chain_sector_counts": {str(k): v for k, v in counts.items()}}
        bad = [k for k, v in r["overlap_with"].items() if v] + [k for k, v in r["mask215_words_in"].items() if v]
        if bad or not (r["all_labels_have_mask_215"] and r["existing_chain_drops_exactly_the_induced_labels"]
                       and r["labels_are_native_mask215_or_mask223_daughters"]):
            raise SystemExit(f"support accounting fails for {flav}: {bad}")
        # per released column: support (nonzero exact weight) inside the labels, classes partitioned
        r["released_column_supports"] = {}
        for c in RELEASED:
            tag, cls, idx = c.split("-")
            if (tag == "n_l1") != (flav == "n_l^1"):
                continue
            table = fw["exact" if cls == "total" else "exact_induced"]
            i = int(idx)
            sup = {w for w, v in table.items() if v and any(x[1] for x in v[2 * i: 2 * i + 2])}
            r["released_column_supports"][c] = len(sup)
            if not sup <= lab:
                raise SystemExit(f"{c} has weight outside the mask-215 labels")
        report["flavours"][flav] = r
        for g in gnames:
            gn = set().union(*graphs[g])
            geq, gdau, _ = chain(graphs[g], chart, upper, (223,))
            glab = {w for w in gn if mask(w) == 215} | {w for w in gdau[223] if mask(w) == 215}
            report["graphs"][g] = {"native_support": len(gn), "mask215_labels": len(glab),
                                   "inside_flavour_labels": glab <= lab,
                                   "overlap_with_prior_sets": sum(len(glab & v) for v in prior.values()),
                                   "native_input_words_overlapping_prior_mask215": sum(
                                       1 for w in gn if mask(w) == 215 and any(w in v for v in prior.values()))}
            if not glab <= lab or report["graphs"][g]["overlap_with_prior_sets"] or report["graphs"][g]["native_input_words_overlapping_prior_mask215"]:
                raise SystemExit(f"graph {g} support not disjoint")
        print(flav, {k: v for k, v in r.items() if k != "existing_chain_sector_counts"}, flush=True)
    report["graphs_detail"] = "D0937 and D0939 share the n_l^1 labels (their weights add); D0496 is n_l^0"
    report["by_mask_note"] = ("a word's mask is a function of the word, so mask-215 labels are disjoint from every "
                              "other-mask release by construction; the counted controls are the same-mask overlaps")
    dump(out, report)


# ---------------------------------------------------------------- negative controls
def negative(work, bins, out):
    work, bins = Path(work), Path(bins)
    neg = work / "negative"
    neg.mkdir()
    report = {}

    reasons = {
        "outer_mass_mutation": "independent transverse projector differs",
        "outer_swap_mutation": "nonplanar fibre and archived D0409 recurrences differ",
        "outer_other_event_rejected": "sector 95 outer archive needs the original event",
        "e11_source_sign_flip": "independent comparison failed for weights_real_imaginary",
        "exact_fit_coefficient_altered": "exact reconstructed weight differs from independent original-row reduction",
        "lifting_prime_as_fresh_field": "already occurs in this reconstruction or its controls",
        "removed_s84_equation": "unresolved independent source",
        "cprime_halved_at_source": "exact reconstructed weight differs from independent original-row reduction",
        "tampered_plan_rejected": "tracked plan fails its pinned SHA-256",
        "source_target_list_differs_from_plan": "wrong number of physical terms",
    }

    def must_fail(name, cmd, env=None, cwd=ROOT):
        r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, cwd=cwd,
                           env={**os.environ, **(env or {})})
        reason = reasons[name]
        if r.returncode == 0 or reason not in r.stdout + r.stderr:
            raise SystemExit(f"Expected rejection {name!r} with reason {reason!r}: {r.stderr[-400:]}")
        report[name] = {"detected": True, "reason": reason}
    outer_bin = bins / "sector215_outer"
    for m in ("mass", "swap"):
        d = neg / f"outer-{m}"
        d.mkdir()
        must_fail(f"outer_{m}_mutation", [outer_bin, work / "weights-n_l1.json", REC, d, "total:16"], env={"SECTOR215_MUTATE": m})
    # wrong event for the archived recurrence
    w = json.loads((work / "weights-n_l1.json").read_text())
    w["event"] = [str(F(w["event"][0]) + F(1, 10**6)), *w["event"][1:]]
    w["columns"] = [c for c in w["columns"] if (c["class"], c["index"]) == ("total", 16)]
    (neg / "weights-moved-event.json").write_text(json.dumps(w))
    d = neg / "outer-event"
    d.mkdir()
    must_fail("outer_other_event_rejected", [outer_bin, neg / "weights-moved-event.json", REC, d, "total:16"])
    # one e11 source term sign-flipped: the independent replay must fail
    p, e, _ = FRESH[0]
    col = "n_l1-total-16"
    dot = json.loads((work / f"dots/{col}-dot11.json").read_text())
    for t in dot["terms"]:
        if t["coefficient"][0]["numerator"]:
            t["coefficient"][0]["numerator"] = [str(-F(x)) for x in t["coefficient"][0]["numerator"]]
            break
    (neg / "mutated-dot11.json").write_text(json.dumps(dot))
    must_fail("e11_source_sign_flip", [sys.executable, "-B", REPLAY, SOURCE, neg / "mutated-dot11.json", work / "plan/plan.json",
                                        p, e, "--reference", work / f"fresh/{col}-at-{p}.json", "--fit", work / f"fits/{col}-fit.json"],
              cwd=ROOT / "reduction/cluster")
    # a fit coefficient altered: the replay's exact fit check must fail
    fit = json.loads((work / f"fits/{col}-fit.json").read_text())
    fit["terms"][0]["numerator"][0] = str(F(fit["terms"][0]["numerator"][0]) + 1)
    (neg / "altered-fit.json").write_text(json.dumps(fit))
    must_fail("exact_fit_coefficient_altered", [sys.executable, "-B", REPLAY, SOURCE, work / f"dots/{col}-dot11.json",
                                                work / "plan/plan.json", p, e, "--fit", neg / "altered-fit.json"],
              cwd=ROOT / "reduction/cluster")
    # a lifting prime is not accepted as a fresh field
    lp = fit["primes"][0]
    must_fail("lifting_prime_as_fresh_field", [sys.executable, "-B", REPLAY, SOURCE, work / f"dots/{col}-dot11.json",
                                               work / "plan/plan.json", lp, e, "--fit", work / f"fits/{col}-fit.json", "--unused-prime"],
              cwd=ROOT / "reduction/cluster")
    # tampered plan: pipeline refuses it (SHA-256 pin)
    tw = neg / "plan-tamper"
    (tw / "dots").mkdir(parents=True)
    (tw / "dots/n_l1-total-16-dot9.json").write_bytes((work / "dots/n_l1-total-16-dot9.json").read_bytes())
    fx = neg / "fixtures-tampered"
    fx.mkdir()
    plan = json.loads((HERE / "fixtures/plan.json").read_text())
    plan["epsilon"] = "3/19"
    (fx / "plan.json").write_text(json.dumps(plan))
    must_fail("tampered_plan_rejected", [sys.executable, "-B", "-c",
                                         "import sys,pipeline; pipeline.FIX=__import__('pathlib').Path(sys.argv[1]); "
                                         "import shutil; shutil.copy(sys.argv[3], sys.argv[1] + '/manifest.json'); pipeline.plan(sys.argv[2], '.', 'tracked')",
                                         fx, tw, HERE / "fixtures/manifest.json"], cwd=HERE)
    # d0409_deep fit refuses a source whose target list differs from the plan
    dot9 = json.loads((work / f"dots/{col}-dot9.json").read_text())
    dot9["terms"] = dot9["terms"][1:]
    (neg / "short-dot9.json").write_text(json.dumps(dot9))
    must_fail("source_target_list_differs_from_plan", [bins / "d0409_deep", "at", neg / "short-dot9.json", work / "plan/plan.json", p, e,
                                                        neg / "short-at.json"])
    # A weighted column can miss an equation needed by an individual source.
    plan = json.loads((work / "plan/plan.json").read_bytes())
    s84 = next(s for s in plan["sectors"] if s["paper_sector"] == 84)
    removed = s84["selected_ordinary_seed_and_operator"].pop()
    damaged_plan = neg / "last-s84-equation-removed.json"
    damaged_plan.write_text(json.dumps(plan))
    healthy = json.loads((work / f"fresh/{col}-at-{p}.json").read_bytes())["weights_real_imaginary"]
    for dot in (9, 11):
        test = neg / f"incomplete-plan-dot{dot}.json"
        subprocess.run([str(bins / "d0409_deep"), "at", str(work / f"dots/{col}-dot{dot}.json"), str(damaged_plan),
                        str(p), e, str(test)], cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
        if json.loads(test.read_bytes())["weights_real_imaginary"] != healthy:
            raise ValueError("Weighted S84 omission control no longer gives the reference combination")
    must_fail("removed_s84_equation", [sys.executable, "-B", REPLAY, SOURCE, work / f"dots/{col}-dot11.json",
                                      damaged_plan, p, e, "--fit", work / f"fits/{col}-fit.json", "--unused-prime"],
              cwd=ROOT / "reduction/cluster")
    report["removed_s84_equation"].update({"prime": p, "epsilon": e, "column": col, "removed_seed_operator": removed,
                                         "weighted_dot9_and_dot11_unchanged": True, "unweighted_e11_rejected": True})
    # Inject the curvature error into the word weights, before the outer stage.
    weights = json.loads((work / "weights-n_l0.json").read_bytes())
    column = next(c for c in weights["columns"] if (c["class"], c["index"]) == ("total", 20))
    weights["columns"] = [column]
    for _, pair in column["terms"]:
        for numerator, denominator in pair:
            if numerator:
                denominator[:] = [str(2 * F(v)) for v in denominator]
    mutated = neg / "halved-cprime.json"
    mutated.write_text(json.dumps(weights))
    folder = neg / "outer-cprime"
    folder.mkdir()
    subprocess.run([str(outer_bin), str(mutated), str(REC), str(folder), "total:20"], cwd=ROOT, check=True,
                   stdout=subprocess.DEVNULL)
    name = "n_l0-total-20"
    original = json.loads((work / f"merged/{name}.json").read_bytes())
    propagated = json.loads((folder / "canonical-total-20.json").read_bytes())
    pad_proper(propagated, [tuple(t["powers"]) for t in original["proper_terms"]])
    source = folder / "canonical-padded.json"
    source.write_text(json.dumps(propagated))
    dot9, dot11 = folder / "dot9.json", folder / "dot11.json"
    subprocess.run([str(bins / "d0409_s95_input"), str(source), str(dot9), str(dot11)], cwd=ROOT, check=True,
                   stdout=subprocess.DEVNULL)
    changed = folder / "at.json"
    subprocess.run([str(bins / "d0409_deep"), "at", str(dot9), str(work / "plan/plan.json"), str(p), e, str(changed)],
                   cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
    healthy = json.loads((work / f"fresh/{name}-at-{p}.json").read_bytes())["weights_real_imaginary"]
    faulty = json.loads(changed.read_bytes())["weights_real_imaginary"]
    changed_count = sum((a - b) % p != 0 for a, b in zip(healthy, faulty, strict=True))
    if len(healthy) != 34 or not changed_count or any((a - 2 * b) % p for a, b in zip(healthy, faulty, strict=True)):
        raise ValueError("Injected half-weight did not propagate to the ordinary components")
    must_fail("cprime_halved_at_source", [sys.executable, "-B", REPLAY, SOURCE, dot11, work / "plan/plan.json",
                                          p, e, "--fit", work / f"fits/{name}-fit.json", "--unused-prime"],
              cwd=ROOT / "reduction/cluster")
    report["cprime_halved_at_source"].update({"prime": p, "epsilon": e, "ordinary_components_exactly_halved": len(healthy),
                                            "changed_components": changed_count})
    dump(out, report)
    print(json.dumps({k: v["detected"] for k, v in report.items()}))


def zero_support(work, bins, out):
    """Reweight exactly the physical 438-word basis at the unchanged 500 GeV event."""
    work, bins = Path(work), Path(bins)
    raw = read_packet(FX / "two-loop-gg-s95-all-five-outer-reduction.json.gz")
    words = raw["ordered_targets"]
    receipt = json.loads((work / "weights-receipt.json").read_bytes())
    word_hash = hashlib.sha256(json.dumps(words).encode()).hexdigest()
    if any(f["mask215_labels_sha256"] != word_hash for f in receipt["flavours"].values()):
        raise ValueError("Synthetic and physical input words differ")
    truth = json.loads((work / "outer-labels.json").read_bytes())
    zero = set(map(tuple, truth["zero_labels"]))
    inputs = [[], [], []]
    rng = random.Random(20261209)
    for i, word in enumerate(words):
        term = [i, [[[str(rng.randint(1, 997))], ["1"]], [[str(rng.randint(1, 997))], ["1"]]]]
        inputs[0].append(term)
        if (word[2], word[4]) == (1, 1):
            inputs[1].append(term)
        elif (word[2], word[4]) == (1, 3):
            inputs[2].append(term)
    names = ["all_438", "n3_1_n5_1", "n3_1_n5_3"]
    cols = [{"class": "total", "index": i, "name": name, "terms": terms}
            for i, (name, terms) in enumerate(zip(names, inputs, strict=True))]
    folder = work / "synthetic-support"
    folder.mkdir()
    source = folder / "weights.json"
    source.write_text(json.dumps({"schema": "ttH-S95-mask215-exact-weights-v1", "flavour": "synthetic",
                                 "event": receipt["chart"], "words": words, "envelope_roots": [],
                                 "ncolumns_per_class": len(cols), "columns": cols}))
    subprocess.run([str(bins / "sector215_outer"), str(source), str(REC), str(folder), "total:0,total:1,total:2"],
                   check=True, cwd=ROOT, stdout=subprocess.DEVNULL)
    result = {"event": receipt["chart"], "seed": 20261209, "weight_range_inclusive": [1, 997],
              "physical_columns": truth["columns_in_union"], "physical_nonzero": truth["weighted_proper_outer_labels_union_all_columns"],
              "physical_zero": len(zero), "synthetic": {}}
    for i, name in enumerate(names):
        doc = json.loads((folder / f"canonical-total-{i}.json").read_bytes())
        populated = {tuple(t["powers"]) for t in doc["proper_terms"] if any(c["numerator"] for c in t["coefficient"])}
        hits = len(populated & zero)
        if (len(populated), hits) != ((610, 46), (150, 0), (610, 46))[i]:
            raise ValueError(f"Unexpected support in reweighted column {name}")
        result["synthetic"][name] = {"input_words": len(inputs[i]), "nonzero": len(populated), "physical_zeros_activated": hits}
    dump(out, result)


def planner(work, bins, out):
    """Exercise the ordinary and extended S95 entry points on one physical basis word."""
    work, bins = Path(work), Path(bins)
    control = work / "planner-control"
    control.mkdir()
    published = json.loads((HERE / "fixtures/plan.json").read_bytes())
    sector = next(s for s in published["sectors"] if s["paper_sector"] == 84)
    word = next(d["terms"][0][0] for d in sector["definitions"] if d["key"] == "S84_37")
    coefficients = [{"numerator": ["1"], "denominator": ["1"]}, {"numerator": [], "denominator": ["1"]}]
    src = control / "input.json"
    src.write_text(json.dumps({"event": published["event"], "terms": [{"powers": word, "coefficient": coefficients}]}))
    modes = ("s95-plan", "s95-extended-plan")
    content = {}
    for mode in modes:
        output = control / (mode + ".json")
        subprocess.run([str(bins / "d0409_deep"), mode, str(src), "1000000007", "3/17", "16000000", str(output)],
                       cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
        content[mode] = plan_digest(output)
        d = json.loads(output.read_bytes())
        if d["input_targets"] != 1 or not d["s95"] or [s["paper_sector"] for s in d["sectors"]] != [84]:
            raise ValueError(f"Unexpected one-word S95 control from {mode}")
    if content[modes[0]] != content[modes[1]]:
        raise ValueError("Baseline and extended S95 planners disagree on their shared first rung")
    dump(out, {"basis_word": "S84_37", "powers": word, "normalized_plan_sha256": content,
               "input_targets": 1, "sectors": [84], "shared_first_rung": [2, 5, 6]})


def handoff(work, out):
    """Run schema and coefficient mutations through the live signed-packet adapter."""
    from copy import deepcopy

    upstream = read_packet(Path(work) / "coefficients.json.gz")
    reference = read_packet(DOWNSTREAM)
    key = "n_l1-total-16"
    first = upstream["columns"][key]
    report = {}

    def reject(name, change, reason):
        candidate = dict(upstream, columns=dict(upstream["columns"]))
        candidate["columns"][key] = deepcopy(first)
        change(candidate)
        try:
            coefficient_packet(candidate, reference)
        except ValueError as exc:
            if reason not in str(exc):
                raise
            report[name] = {"detected": True, "reason": reason}
        else:
            raise ValueError(f"Handoff accepted the {name} mutation")

    reject("missing_column", lambda u: u["columns"].pop(key), "Incorrect upstream column set")
    reject("swapped_column_identity", lambda u: u["columns"][key].update(column_index=17),
           "Incorrect upstream column identity")
    reject("duplicate_ordinary_direction", lambda u: u["columns"][key]["ordinary"]["terms"].append(
        first["ordinary"]["terms"][0]), "Missing or duplicate ordinary components")
    reject("wrong_root_divisor", lambda u: u["columns"][key]["six_line"][0].update(divide_by="sqrtD5"),
           "Incorrect six-line rows")
    reject("altered_six_line_numerator", lambda u: u["columns"][key]["six_line"][0]["coefficient"][0].update(
        numerator=["1"]), "Coefficient comparison failed")
    reject("altered_ordinary_numerator", lambda u: u["columns"][key]["ordinary"]["terms"][0].update(
        numerator=["1"]), "Coefficient comparison failed")
    dump(out, report)
    print(f"Rejected {len(report)} handoff mutations")


if __name__ == "__main__":
    stage, *args = sys.argv[1:]
    {"outer": outer, "anchor": anchor, "fresh": fresh, "support": support, "negative": negative, "handoff": handoff, "planner": planner, "zero_support": zero_support}[stage](*args)
